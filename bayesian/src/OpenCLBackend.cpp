#include "Backend.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include <spdlog/spdlog.h>

#include "ResponseSet.hpp"

#ifdef GENBAYES_OPENCL
#define CL_TARGET_OPENCL_VERSION 120
#ifdef __APPLE__
#define CL_SILENCE_DEPRECATION
#include <OpenCL/opencl.h>
#else
#include <CL/cl.h>
#endif
#include "RLKernels.hpp"
#endif

namespace Bayesian {
#ifdef GENBAYES_OPENCL
	namespace {
		void Ok(cl_int e, const char* what) {
			if (e != CL_SUCCESS) {
				throw std::runtime_error(std::string("OpenCL : ") + what + " failed (error " + std::to_string(e) + ")");
			}
		}

		std::string DeviceText(cl_device_id d, cl_device_info what) {
			size_t size = 0;
			clGetDeviceInfo(d, what, 0, nullptr, &size);
			std::string s(size, '\0');
			clGetDeviceInfo(d, what, size, s.data(), nullptr);
			while (not s.empty() and s.back() == '\0') {
				s.pop_back();
			}
			return s;
		}

		template <typename T>
		T DeviceValue(cl_device_id d, cl_device_info what) {
			T v{};
			clGetDeviceInfo(d, what, sizeof(T), &v, nullptr);
			return v;
		}

		struct Gpu {
			int platform = 0, index = 0;
			cl_platform_id pid = nullptr;
			cl_device_id did = nullptr;
		};

		/// every GPU, platform by platform
		std::vector<Gpu> ListGpus() {
			std::vector<Gpu> out;
			cl_uint np = 0;
			if (clGetPlatformIDs(0, nullptr, &np) != CL_SUCCESS or np == 0) {
				return out;
			}
			std::vector<cl_platform_id> ps(np);
			clGetPlatformIDs(np, ps.data(), nullptr);
			for (cl_uint p = 0; p < np; ++p) {
				cl_uint nd = 0;
				if (clGetDeviceIDs(ps[p], CL_DEVICE_TYPE_GPU, 0, nullptr, &nd) != CL_SUCCESS or nd == 0) {
					continue;
				}
				std::vector<cl_device_id> ds(nd);
				clGetDeviceIDs(ps[p], CL_DEVICE_TYPE_GPU, nd, ds.data(), nullptr);
				for (cl_uint i = 0; i < nd; ++i) {
					out.push_back({static_cast<int>(p), static_cast<int>(i), ps[p], ds[i]});
				}
			}
			return out;
		}

		std::string Describe(const Gpu& g) {
			return "platform " + std::to_string(g.platform) + " device " + std::to_string(g.index) + " : " + DeviceText(g.did, CL_DEVICE_NAME) + " (" + std::to_string(DeviceValue<cl_ulong>(g.did, CL_DEVICE_GLOBAL_MEM_SIZE) >> 20) + " MB)";
		}

		/// a cl_mem freed with the object
		class Buffer {
			public:
				Buffer() :
					Mem(nullptr) {
				}
				Buffer(cl_context c, cl_mem_flags flags, size_t bytes, void* host, const char* what) :
					Mem(nullptr) {
					cl_int e = CL_SUCCESS;
					this->Mem = clCreateBuffer(c, flags, std::max<size_t>(bytes, 4), host, &e);
					Ok(e, what);
				}
				Buffer(const Buffer&) = delete;
				Buffer& operator=(const Buffer&) = delete;
				Buffer(Buffer&& o) noexcept :
					Mem(o.Mem) {
					o.Mem = nullptr;
				}
				Buffer& operator=(Buffer&& o) noexcept {
					std::swap(this->Mem, o.Mem);
					return *this;
				}
				~Buffer() {
					if (this->Mem != nullptr) {
						clReleaseMemObject(this->Mem);
					}
				}
				cl_mem Get() const { return this->Mem; }
				const cl_mem* Ptr() const { return &this->Mem; }

			private:
				cl_mem Mem;
		};

		/// the chunks of R are at most this many bytes (below the 2 GiB a buffer may have on an M1, and the host copy
		/// made to upload one stays small)
		constexpr size_t ChunkBytes = 256ULL << 20;
	}

	class OpenCLBackend : public RLBackend {
		public:
			OpenCLBackend(const ResponseSet& set, const Gpu& g) :
				Set(set),
				Device(g.did),
				Context(nullptr),
				Queue(nullptr),
				Program(nullptr),
				KFoldInit(nullptr),
				KFoldChunk(nullptr),
				KRatio(nullptr),
				KBack(nullptr),
				N(set.Size()),
				M(set.GetStates().size()),
				Local(64),
				Groups(64),
				Label(Describe(g)) {
				try {
					this->Setup();
				} catch (...) {
					this->Release();
					throw;
				}
			}

			~OpenCLBackend() override {
				this->Release();
			}

			std::string Name() const override { return "the GPU, OpenCL " + this->Label + " (float)"; }
			bool SinglePrecision() const override { return true; }

			void SetData(const std::vector<double>& data) override {
				std::vector<float> d(data.begin(), data.end());
				Ok(clEnqueueWriteBuffer(this->Queue, this->BD.Get(), CL_TRUE, 0, d.size() * sizeof(float), d.data(), 0, nullptr, nullptr), "uploading the data");
			}

			double SetWeights(const std::vector<double>& w) override {
				std::vector<float> f(w.begin(), w.end());
				Ok(clEnqueueWriteBuffer(this->Queue, this->BW.Get(), CL_TRUE, 0, f.size() * sizeof(float), f.data(), 0, nullptr, nullptr), "uploading the weights");
				this->Fold();
				return this->Ratio();
			}

			double Iterate() override {
				const cl_int n = static_cast<cl_int>(this->N);
				for (const auto& c : this->Chunks) {
					const cl_int j0 = static_cast<cl_int>(c.j0);
					Ok(clSetKernelArg(this->KBack, 0, sizeof(cl_mem), c.buffer.Ptr()), "back_chunk R");
					Ok(clSetKernelArg(this->KBack, 5, sizeof(cl_int), &j0), "back_chunk j0");
					Ok(clSetKernelArg(this->KBack, 6, sizeof(cl_int), &n), "back_chunk n");
					const size_t global = c.nj * this->Local, local = this->Local;
					Ok(clEnqueueNDRangeKernel(this->Queue, this->KBack, 1, nullptr, &global, &local, 0, nullptr, nullptr), "back_chunk");
				}
				this->Fold();
				return this->Ratio();
			}

			void GetWeights(std::vector<double>& w) override {
				std::vector<float> f(this->M);
				Ok(clEnqueueReadBuffer(this->Queue, this->BW.Get(), CL_TRUE, 0, f.size() * sizeof(float), f.data(), 0, nullptr, nullptr), "reading the weights");
				w.assign(f.begin(), f.end());
			}

			void SetBackground(const std::vector<double>& b) override {
				std::vector<float> f(b.begin(), b.end());
				Ok(clEnqueueWriteBuffer(this->Queue, this->BB.Get(), CL_TRUE, 0, f.size() * sizeof(float), f.data(), 0, nullptr, nullptr), "uploading the background");
			}

			void SetResponse(size_t j, const std::vector<double>& r, double sum) override {
				const State& st = this->Set.GetStates()[j];
				for (const auto& c : this->Chunks) {
					if (j >= c.j0 and j < c.j0 + c.nj and st.last > st.first) {
						std::vector<float> row(r.begin() + static_cast<long>(st.first), r.begin() + static_cast<long>(st.last));
						const size_t at = ((j - c.j0) * this->N + st.first) * sizeof(float);
						Ok(clEnqueueWriteBuffer(this->Queue, c.buffer.Get(), CL_TRUE, at, row.size() * sizeof(float), row.data(), 0, nullptr, nullptr), "uploading a response");
					}
				}
				const float s = static_cast<float>(sum);
				Ok(clEnqueueWriteBuffer(this->Queue, this->BS.Get(), CL_TRUE, j * sizeof(float), sizeof(float), &s, 0, nullptr, nullptr), "uploading a sum");
			}

			void GetFolded(std::vector<double>& out) override {
				std::vector<float> f(this->N);
				Ok(clEnqueueReadBuffer(this->Queue, this->BF.Get(), CL_TRUE, 0, f.size() * sizeof(float), f.data(), 0, nullptr, nullptr), "reading the folded spectrum");
				out.assign(f.begin(), f.end());
			}

		private:
			struct Chunk {
				size_t j0 = 0, nj = 0;
				Buffer buffer;
			};

			void Setup() {
				cl_int e = CL_SUCCESS;
				this->Context = clCreateContext(nullptr, 1, &this->Device, nullptr, nullptr, &e);
				Ok(e, "creating the context");
				this->Queue = clCreateCommandQueue(this->Context, this->Device, 0, &e);
				Ok(e, "creating the queue");
				const char* source = RLKernelSource;
				this->Program = clCreateProgramWithSource(this->Context, 1, &source, nullptr, &e);
				Ok(e, "loading the kernels");
				if (clBuildProgram(this->Program, 1, &this->Device, "", nullptr, nullptr) != CL_SUCCESS) {
					size_t size = 0;
					clGetProgramBuildInfo(this->Program, this->Device, CL_PROGRAM_BUILD_LOG, 0, nullptr, &size);
					std::string log(size, '\0');
					clGetProgramBuildInfo(this->Program, this->Device, CL_PROGRAM_BUILD_LOG, size, log.data(), nullptr);
					throw std::runtime_error("OpenCL : the kernels did not build : " + log);
				}
				this->KFoldInit = clCreateKernel(this->Program, "fold_init", &e);
				Ok(e, "fold_init");
				this->KFoldChunk = clCreateKernel(this->Program, "fold_chunk", &e);
				Ok(e, "fold_chunk");
				this->KRatio = clCreateKernel(this->Program, "ratio_chi2", &e);
				Ok(e, "ratio_chi2");
				this->KBack = clCreateKernel(this->Program, "back_chunk", &e);
				Ok(e, "back_chunk");
				// the work-group size : a power of 2, at most 256 and what every kernel allows
				size_t most = DeviceValue<size_t>(this->Device, CL_DEVICE_MAX_WORK_GROUP_SIZE);
				for (cl_kernel k : {this->KFoldInit, this->KFoldChunk, this->KRatio, this->KBack}) {
					size_t kw = 0;
					clGetKernelWorkGroupInfo(k, this->Device, CL_KERNEL_WORK_GROUP_SIZE, sizeof(size_t), &kw, nullptr);
					most = std::min(most, kw);
				}
				this->Local = 1;
				while (this->Local * 2 <= std::min<size_t>(most, 256)) {
					this->Local *= 2;
				}
				this->Groups = std::max<size_t>(1, std::min<size_t>(256, (this->N + this->Local - 1) / this->Local));
				// the memory the matrix needs, against the device's
				const size_t rbytes = this->N * this->M * sizeof(float);
				const cl_ulong have = DeviceValue<cl_ulong>(this->Device, CL_DEVICE_GLOBAL_MEM_SIZE);
				const cl_ulong maxalloc = DeviceValue<cl_ulong>(this->Device, CL_DEVICE_MAX_MEM_ALLOC_SIZE);
				if (rbytes + 8 * (this->N + this->M) * sizeof(float) > have) {
					throw std::runtime_error("the response matrix needs " + std::to_string(rbytes >> 20) + " MB as float, " + this->Label + " has " + std::to_string(have >> 20) + " MB : Compute: {Device: cpu}");
				}
				const size_t rowbytes = this->N * sizeof(float);
				if (rowbytes > maxalloc) {
					throw std::runtime_error("one response function (" + std::to_string(rowbytes >> 20) + " MB) is larger than a buffer of " + this->Label + " may be (" + std::to_string(maxalloc >> 20) + " MB)");
				}
				const size_t perchunk = std::max<size_t>(1, std::min<size_t>(std::min<size_t>(ChunkBytes, maxalloc) / rowbytes, this->M));
				const auto& states = this->Set.GetStates();
				std::vector<cl_int> first(this->M), last(this->M);
				std::vector<float> s(this->M), mu(this->M), iv(this->M);
				for (size_t j = 0; j < this->M; ++j) {
					first[j] = static_cast<cl_int>(states[j].first);
					last[j] = static_cast<cl_int>(states[j].last);
					s[j] = static_cast<float>(states[j].sum);
					mu[j] = static_cast<float>(states[j].priormean);
					iv[j] = states[j].priorsigma > 0.0 ? static_cast<float>(1.0 / (states[j].priorsigma * states[j].priorsigma)) : 0.0f;
				}
				for (size_t j0 = 0; j0 < this->M; j0 += perchunk) {
					Chunk c;
					c.j0 = j0;
					c.nj = std::min(perchunk, this->M - j0);
					std::vector<float> host(c.nj * this->N, 0.0f);
					for (size_t j = 0; j < c.nj; ++j) {
						const State& st = states[j0 + j];
						for (size_t i = st.first; i < st.last; ++i) {
							host[j * this->N + i] = static_cast<float>(st.r[i]);
						}
					}
					c.buffer = Buffer(this->Context, CL_MEM_READ_ONLY | CL_MEM_COPY_HOST_PTR, host.size() * sizeof(float), host.data(), "uploading the response functions");
					this->Chunks.push_back(std::move(c));
				}
				std::vector<float> b(this->Set.GetBackground().begin(), this->Set.GetBackground().end());
				std::vector<float> d(this->Set.GetData().begin(), this->Set.GetData().end());
				this->BB = Buffer(this->Context, CL_MEM_READ_ONLY | CL_MEM_COPY_HOST_PTR, b.size() * sizeof(float), b.data(), "the background");
				this->BD = Buffer(this->Context, CL_MEM_READ_ONLY | CL_MEM_COPY_HOST_PTR, d.size() * sizeof(float), d.data(), "the data");
				this->BF = Buffer(this->Context, CL_MEM_READ_WRITE, this->N * sizeof(float), nullptr, "the folded spectrum");
				this->BQ = Buffer(this->Context, CL_MEM_READ_WRITE, this->N * sizeof(float), nullptr, "the ratio");
				this->BW = Buffer(this->Context, CL_MEM_READ_WRITE, this->M * sizeof(float), nullptr, "the weights");
				this->BS = Buffer(this->Context, CL_MEM_READ_ONLY | CL_MEM_COPY_HOST_PTR, s.size() * sizeof(float), s.data(), "the sums");
				this->BMu = Buffer(this->Context, CL_MEM_READ_ONLY | CL_MEM_COPY_HOST_PTR, mu.size() * sizeof(float), mu.data(), "the prior means");
				this->BIv = Buffer(this->Context, CL_MEM_READ_ONLY | CL_MEM_COPY_HOST_PTR, iv.size() * sizeof(float), iv.data(), "the prior widths");
				this->BFirst = Buffer(this->Context, CL_MEM_READ_ONLY | CL_MEM_COPY_HOST_PTR, first.size() * sizeof(cl_int), first.data(), "the spans");
				this->BLast = Buffer(this->Context, CL_MEM_READ_ONLY | CL_MEM_COPY_HOST_PTR, last.size() * sizeof(cl_int), last.data(), "the spans");
				this->BPartial = Buffer(this->Context, CL_MEM_READ_WRITE, this->Groups * sizeof(float), nullptr, "the chi2 sums");
				// the arguments that do not change
				const cl_int n = static_cast<cl_int>(this->N);
				Ok(clSetKernelArg(this->KFoldInit, 0, sizeof(cl_mem), this->BF.Ptr()), "fold_init f");
				Ok(clSetKernelArg(this->KFoldInit, 1, sizeof(cl_mem), this->BB.Ptr()), "fold_init b");
				Ok(clSetKernelArg(this->KFoldInit, 2, sizeof(cl_int), &n), "fold_init n");
				Ok(clSetKernelArg(this->KFoldChunk, 1, sizeof(cl_mem), this->BW.Ptr()), "fold_chunk w");
				Ok(clSetKernelArg(this->KFoldChunk, 2, sizeof(cl_mem), this->BFirst.Ptr()), "fold_chunk first");
				Ok(clSetKernelArg(this->KFoldChunk, 3, sizeof(cl_mem), this->BLast.Ptr()), "fold_chunk last");
				Ok(clSetKernelArg(this->KFoldChunk, 6, sizeof(cl_int), &n), "fold_chunk n");
				Ok(clSetKernelArg(this->KFoldChunk, 7, sizeof(cl_mem), this->BF.Ptr()), "fold_chunk f");
				Ok(clSetKernelArg(this->KRatio, 0, sizeof(cl_mem), this->BD.Ptr()), "ratio d");
				Ok(clSetKernelArg(this->KRatio, 1, sizeof(cl_mem), this->BF.Ptr()), "ratio f");
				Ok(clSetKernelArg(this->KRatio, 2, sizeof(cl_mem), this->BQ.Ptr()), "ratio q");
				Ok(clSetKernelArg(this->KRatio, 3, sizeof(cl_int), &n), "ratio n");
				Ok(clSetKernelArg(this->KRatio, 4, sizeof(cl_mem), this->BPartial.Ptr()), "ratio partial");
				Ok(clSetKernelArg(this->KRatio, 5, this->Local * sizeof(float), nullptr), "ratio scratch");
				Ok(clSetKernelArg(this->KBack, 1, sizeof(cl_mem), this->BQ.Ptr()), "back q");
				Ok(clSetKernelArg(this->KBack, 2, sizeof(cl_mem), this->BFirst.Ptr()), "back first");
				Ok(clSetKernelArg(this->KBack, 3, sizeof(cl_mem), this->BLast.Ptr()), "back last");
				Ok(clSetKernelArg(this->KBack, 4, sizeof(cl_mem), this->BS.Ptr()), "back s");
				Ok(clSetKernelArg(this->KBack, 7, sizeof(cl_mem), this->BW.Ptr()), "back w");
				Ok(clSetKernelArg(this->KBack, 8, this->Local * sizeof(float), nullptr), "back scratch");
				Ok(clSetKernelArg(this->KBack, 9, sizeof(cl_mem), this->BMu.Ptr()), "back mu");
				Ok(clSetKernelArg(this->KBack, 10, sizeof(cl_mem), this->BIv.Ptr()), "back iv");
				spdlog::info("OpenCL {} : {} response functions x {} bins, {} MB in {} chunks, work-groups of {}", this->Label, this->M, this->N, rbytes >> 20, this->Chunks.size(), this->Local);
			}

			void Fold() {
				const cl_int n = static_cast<cl_int>(this->N);
				const size_t global = ((this->N + this->Local - 1) / this->Local) * this->Local, local = this->Local;
				Ok(clEnqueueNDRangeKernel(this->Queue, this->KFoldInit, 1, nullptr, &global, &local, 0, nullptr, nullptr), "fold_init");
				for (const auto& c : this->Chunks) {
					const cl_int j0 = static_cast<cl_int>(c.j0), nj = static_cast<cl_int>(c.nj);
					Ok(clSetKernelArg(this->KFoldChunk, 0, sizeof(cl_mem), c.buffer.Ptr()), "fold_chunk R");
					Ok(clSetKernelArg(this->KFoldChunk, 4, sizeof(cl_int), &j0), "fold_chunk j0");
					Ok(clSetKernelArg(this->KFoldChunk, 5, sizeof(cl_int), &nj), "fold_chunk nj");
					Ok(clEnqueueNDRangeKernel(this->Queue, this->KFoldChunk, 1, nullptr, &global, &local, 0, nullptr, nullptr), "fold_chunk");
				}
				(void)n;
			}

			/// q and chi2 of the fold : the partial sums of the groups added in double
			double Ratio() {
				const size_t global = this->Groups * this->Local, local = this->Local;
				Ok(clEnqueueNDRangeKernel(this->Queue, this->KRatio, 1, nullptr, &global, &local, 0, nullptr, nullptr), "ratio_chi2");
				std::vector<float> p(this->Groups);
				Ok(clEnqueueReadBuffer(this->Queue, this->BPartial.Get(), CL_TRUE, 0, p.size() * sizeof(float), p.data(), 0, nullptr, nullptr), "reading chi2");
				double c = 0.0;
				for (float v : p) {
					c += v;
				}
				return c;
			}

			void Release() {
				this->Chunks.clear();
				this->BB = Buffer();
				this->BD = Buffer();
				this->BF = Buffer();
				this->BQ = Buffer();
				this->BW = Buffer();
				this->BS = Buffer();
				this->BMu = Buffer();
				this->BIv = Buffer();
				this->BFirst = Buffer();
				this->BLast = Buffer();
				this->BPartial = Buffer();
				for (cl_kernel k : {this->KFoldInit, this->KFoldChunk, this->KRatio, this->KBack}) {
					if (k != nullptr) {
						clReleaseKernel(k);
					}
				}
				this->KFoldInit = this->KFoldChunk = this->KRatio = this->KBack = nullptr;
				if (this->Program != nullptr) {
					clReleaseProgram(this->Program);
					this->Program = nullptr;
				}
				if (this->Queue != nullptr) {
					clReleaseCommandQueue(this->Queue);
					this->Queue = nullptr;
				}
				if (this->Context != nullptr) {
					clReleaseContext(this->Context);
					this->Context = nullptr;
				}
			}

			const ResponseSet& Set;
			cl_device_id Device;
			cl_context Context;
			cl_command_queue Queue;
			cl_program Program;
			cl_kernel KFoldInit, KFoldChunk, KRatio, KBack;
			size_t N, M, Local, Groups;
			std::string Label;
			std::vector<Chunk> Chunks;
			Buffer BB, BD, BF, BQ, BW, BS, BMu, BIv, BFirst, BLast, BPartial;
	};
#endif

	std::vector<std::string> GpuDevices() {
		std::vector<std::string> out;
#ifdef GENBAYES_OPENCL
		for (const auto& g : ListGpus()) {
			out.push_back(Describe(g));
		}
#endif
		return out;
	}

	std::unique_ptr<RLBackend> MakeBackend(const ResponseSet& set, const ComputeOptions& o) {
		if (o.device == "cpu") {
			return std::make_unique<CpuBackend>(set);
		}
#ifdef GENBAYES_OPENCL
		const auto gpus = ListGpus();
		std::vector<Gpu> pick;
		for (const auto& g : gpus) {
			if (o.platform < 0 or g.platform == o.platform) {
				pick.push_back(g);
			}
		}
		if (o.index >= 0 and static_cast<size_t>(o.index) < pick.size()) {
			try {
				return std::make_unique<OpenCLBackend>(set, pick[static_cast<size_t>(o.index)]);
			} catch (const std::exception& e) {
				if (o.device == "gpu") {
					throw;
				}
				spdlog::warn("{} : the CPU is used instead", e.what());
				return std::make_unique<CpuBackend>(set);
			}
		}
		std::string list;
		for (const auto& g : gpus) {
			list += "\n  " + Describe(g);
		}
		const std::string why = gpus.empty() ? std::string("there is no OpenCL GPU") : "there is no GPU " + std::to_string(o.index) + (o.platform >= 0 ? " on platform " + std::to_string(o.platform) : std::string()) + ", the GPUs are :" + list;
#else
		const std::string why = "GenBayesUnfold was built without OpenCL";
#endif
		if (o.device == "gpu") {
			throw std::runtime_error("Compute: Device gpu : " + why);
		}
		spdlog::info("Compute auto : {}, the CPU is used", why);
		return std::make_unique<CpuBackend>(set);
	}
}
