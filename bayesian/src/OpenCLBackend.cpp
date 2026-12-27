#include "Backend.hpp"

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <cmath>
#include <stdexcept>
#include <limits>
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

		/// a count or an index the kernels hold in an int : one that does not fit is an error, never a wrap ; the
		/// headroom keeps a loop's last step (i += the work-group or grid size) from wrapping either
		constexpr size_t IntHeadroom = 1 << 24;
		cl_int ToInt(size_t v, const char* what = "a count or an index") {
			const size_t most = static_cast<size_t>(std::numeric_limits<cl_int>::max()) - IntHeadroom;
			if (v > most) {
				throw std::runtime_error(std::string("OpenCL : ") + what + " is " + std::to_string(v) + ", more than the kernels' int indices allow (" + std::to_string(most) + ") : Compute: {Device: cpu}");
			}
			return static_cast<cl_int>(v);
		}

		/// the chunks of R are at most this many bytes (below the 2 GiB a buffer may have on an M1, and the host copy
		/// made to upload one stays small)
		constexpr size_t ChunkBytes = 256ULL << 20;
	}

	class OpenCLBackend : public RLBackend, public RLBatch {
		public:
			OpenCLBackend(const ResponseSet& set, const Gpu& g, const ComputeOptions& o) :
				Set(set),
				Options(o),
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
				MResp(set.Responses()),
				NQ(set.GetStates().size() - set.Responses()),
				Local(64),
				Groups(64),
				LocalB(64),
				GroupsB(64),
				LocalBack(64),
				KBatch(0),
				XProgram(nullptr),
				XKFoldInit(nullptr),
				XKFold(nullptr),
				XKFoldScales(nullptr),
				XKRatio(nullptr),
				XKBack(nullptr),
				XKBackScales(nullptr),
				Label(Describe(g)) {
				try {
					this->Setup();
				} catch (...) {
					this->Release();
					throw;
				}
			}

			~OpenCLBackend() override {
				if (this->Profile and this->FoldCalls[0] > 0) {
					spdlog::warn("profile, one fit : the fold's kernel {:.3f} ms per fold ({} folds, the fold {})", 1000.0 * this->FoldKernel[0] / static_cast<double>(this->FoldCalls[0]), this->FoldCalls[0], this->Lists ? "by lists" : "over every state");
				}
				this->ReleaseBatch();
				this->Release();
			}

			/// the batch kernels for K replicas (built with -DKB=K) and their buffers ; again with another K rebuilds them
			void InitBatch(int k) {
				// a multiple of 4 (back_tiled : 4 replicas per work-item) ; the slots past the replicas stay inactive
				k = (k + 3) / 4 * 4;
				if (this->KBatch == k) {
					return;
				}
				this->ReleaseBatch();
				try {
					this->SetupBatch(k);
				} catch (...) {
					this->ReleaseBatch();
					throw;
				}
			}

			int BatchSize() const override { return this->KBatch; }

			void SetBatchData(int k, const std::vector<double>& d) override {
				for (size_t i = 0; i < this->N; ++i) {
					this->HD[i * this->KBatch + k] = static_cast<float>(d[i]);
				}
			}

			void SetBatchBackground(int k, const std::vector<double>& b) override {
				for (size_t i = 0; i < this->N; ++i) {
					this->HB[i * this->KBatch + k] = static_cast<float>(b[i]);
				}
			}

			void SetBatchScaleRows(int k, const std::vector<std::vector<double>>& rows) override {
				const size_t kb = this->KBatch;
				for (size_t q = 0; q < this->NQ and q < rows.size(); ++q) {
					double sum = 0.0;
					for (size_t i = 0; i < this->N; ++i) {
						this->HS[(q * this->N + i) * kb + k] = static_cast<float>(rows[q][i]);
						sum += rows[q][i];
					}
					this->HSS[q * kb + k] = static_cast<float>(sum);
				}
			}

			std::vector<double> SetBatchWeights(const std::vector<std::vector<double>>& w) override {
				const size_t kb = this->KBatch;
				std::vector<float> h(this->M * kb, 0.0f);
				for (size_t k = 0; k < kb and k < w.size(); ++k) {
					for (size_t j = 0; j < this->M; ++j) {
						h[j * kb + k] = static_cast<float>(w[k][j]);
					}
				}
				auto put = [&](const Buffer& b, const std::vector<float>& v, const char* what) {
					Ok(clEnqueueWriteBuffer(this->Queue, b.Get(), CL_TRUE, 0, v.size() * sizeof(float), v.data(), 0, nullptr, nullptr), what);
				};
				put(this->XD, this->HD, "uploading the replicas' data");
				put(this->XB, this->HB, "uploading the replicas' backgrounds");
				if (this->NQ > 0) {
					put(this->XS, this->HS, "uploading the replicas' scale rows");
					put(this->XSS, this->HSS, "uploading the replicas' scale sums");
				}
				put(this->XW, h, "uploading the replicas' weights");
				this->FoldBatch();
				return this->RatioBatch();
			}

			/// GENBAYES_PROFILE : the time of each stage of the batch (with clFinish after each), logged when it is released
			void Mark(int stage) {
				if (not this->Profile) {
					return;
				}
				clFinish(this->Queue);
				const auto now = std::chrono::steady_clock::now();
				this->StageTime[stage] += std::chrono::duration<double>(now - this->Last).count();
				this->Last = now;
			}

			std::vector<double> IterateBatch(const std::vector<int>& active) override {
				if (this->Profile) {
					clFinish(this->Queue);
					this->Last = std::chrono::steady_clock::now();
				}
				std::vector<cl_int> a(this->KBatch, 0);
				for (size_t k = 0; k < a.size() and k < active.size(); ++k) {
					a[k] = active[k] != 0 ? 1 : 0;
				}
				Ok(clEnqueueWriteBuffer(this->Queue, this->XActive.Get(), CL_TRUE, 0, a.size() * sizeof(cl_int), a.data(), 0, nullptr, nullptr), "uploading the active replicas");
				const cl_int n = ToInt(this->N);
				for (const auto& c : this->Chunks) {
					if (c.j0 >= this->MResp) {
						break;
					}
					const cl_int j0 = ToInt(c.j0);
					if (this->Tiled) {
						const size_t nj = std::min(c.nj, this->MResp - c.j0);
						const cl_int njc = ToInt(nj);
						Ok(clSetKernelArg(this->XKTiled, 0, sizeof(cl_mem), c.buffer.Ptr()), "back_tiled R");
						Ok(clSetKernelArg(this->XKTiled, 4, sizeof(cl_int), &j0), "back_tiled j0");
						Ok(clSetKernelArg(this->XKTiled, 5, sizeof(cl_int), &njc), "back_tiled nj");
						this->TableArg(this->XKTiled, 11, c);
						const size_t global[2] = {(nj + this->BSb - 1) / this->BSb * this->LocalTiled, this->NSplit}, local[2] = {this->LocalTiled, 1};
						Ok(clEnqueueNDRangeKernel(this->Queue, this->XKTiled, 2, nullptr, global, local, 0, nullptr, nullptr), "back_tiled");
						continue;
					}
					Ok(clSetKernelArg(this->XKBack, 0, sizeof(cl_mem), c.buffer.Ptr()), "back_batch R");
					Ok(clSetKernelArg(this->XKBack, 5, sizeof(cl_int), &j0), "back_batch j0");
					Ok(clSetKernelArg(this->XKBack, 6, sizeof(cl_int), &n), "back_batch n");
					this->TableArg(this->XKBack, 13, c, true);
					const size_t nj = std::min(c.nj, this->MResp - c.j0);
					const size_t global = nj * this->LocalBack, local = this->LocalBack;
					Ok(clEnqueueNDRangeKernel(this->Queue, this->XKBack, 1, nullptr, &global, &local, 0, nullptr, nullptr), "back_batch");
				}
				if (this->Tiled and this->MResp > 0) {
					const size_t local = this->LocalB, global = (this->MResp * this->KBatch + local - 1) / local * local;
					Ok(clEnqueueNDRangeKernel(this->Queue, this->XKUpdate, 1, nullptr, &global, &local, 0, nullptr, nullptr), "back_update");
				}
				if (this->NQ > 0) {
					const size_t global = this->NQ * this->KBatch * this->LocalB, local = this->LocalB;
					Ok(clEnqueueNDRangeKernel(this->Queue, this->XKBackScales, 1, nullptr, &global, &local, 0, nullptr, nullptr), "back_scales_batch");
				}
				this->Mark(0);
				this->FoldBatch();
				this->Mark(1);
				auto c = this->RatioBatch();
				this->Mark(2);
				return c;
			}

			void GetBatchWeights(std::vector<std::vector<double>>& w) override {
				const size_t kb = this->KBatch;
				std::vector<float> h(this->M * kb);
				Ok(clEnqueueReadBuffer(this->Queue, this->XW.Get(), CL_TRUE, 0, h.size() * sizeof(float), h.data(), 0, nullptr, nullptr), "reading the replicas' weights");
				w.assign(kb, std::vector<double>(this->M, 0.0));
				for (size_t k = 0; k < kb; ++k) {
					for (size_t j = 0; j < this->M; ++j) {
						w[k][j] = h[j * kb + k];
					}
				}
			}

			std::string Name() const override { return "the GPU, OpenCL " + this->Label + (this->Sparse ? " (float, the responses by runs of " + std::to_string(this->NR) + " rows)" : " (float)"); }
			bool SinglePrecision() const override { return true; }

			void SetDeviance(bool on) override {
				this->Deviance = on;
				const cl_int dev = on ? 1 : 0;
				Ok(clSetKernelArg(this->KRatio, 6, sizeof(cl_int), &dev), "ratio deviance");
				if (this->XKRatio != nullptr) {
					Ok(clSetKernelArg(this->XKRatio, 6, sizeof(cl_int), &dev), "ratio_batch deviance");
				}
			}

			void SetBatchDeviance(bool on) override {
				this->SetDeviance(on);
			}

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
				const cl_int n = ToInt(this->N);
				for (const auto& c : this->Chunks) {
					const cl_int j0 = ToInt(c.j0);
					Ok(clSetKernelArg(this->KBack, 0, sizeof(cl_mem), c.buffer.Ptr()), "back_chunk R");
					Ok(clSetKernelArg(this->KBack, 5, sizeof(cl_int), &j0), "back_chunk j0");
					Ok(clSetKernelArg(this->KBack, 6, sizeof(cl_int), &n), "back_chunk n");
					this->TableArg(this->KBack, 11, c, true);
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
					if (this->Sparse and j >= c.j0 and j < c.j0 + c.nj) {
						// the state's values are one after another, row by row : the new ones must lie in the stored runs
						const size_t nr = this->NR, jl = j - c.j0;
						const auto& starts = this->Set.RowStarts();
						const cl_int* e0 = c.tab.data() + 4 * jl * nr;
						const size_t base = static_cast<size_t>(e0[0]);
						const size_t end = static_cast<size_t>(e0[4 * (nr - 1)] + (e0[4 * (nr - 1) + 2] - e0[4 * (nr - 1) + 1]));
						std::vector<float> vals(end - base, 0.0f);
						for (size_t row = 0; row < nr; ++row) {
							const cl_int* e = e0 + 4 * row;
							for (size_t i = starts[row]; i < starts[row + 1]; ++i) {
								const bool in = ToInt(i) >= e[1] and ToInt(i) < e[2];
								if (in) {
									vals[static_cast<size_t>(e[0]) - base + i - static_cast<size_t>(e[1])] = static_cast<float>(r[i]);
								} else if (r[i] != 0.0) {
									throw std::runtime_error("OpenCL : the new response of state " + st.name + " has counts at bin " + std::to_string(i) + ", where the stored one has none (sparse layout) : Compute: {Storage: dense}");
								}
							}
						}
						if (not vals.empty()) {
							Ok(clEnqueueWriteBuffer(this->Queue, c.buffer.Get(), CL_TRUE, base * sizeof(float), vals.size() * sizeof(float), vals.data(), 0, nullptr, nullptr), "uploading a response");
						}
						continue;
					}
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
				/// sparse : each state's run of each row (start in buffer, first bin, end, 0), on the GPU and here
				Buffer table;
				std::vector<cl_int> tab;
				/// the states (chunk-local) with a value in each block of ListBins bins : list[lstart[b] .. lstart[b + 1])
				Buffer lstart, list;
			};

			/// the blocks of the lists : the fold kernels' FB
			static constexpr size_t ListBins = 256;

			/// each chunk's lists of the states per block, from the runs the host keeps (either layout)
			void BuildLists() {
				const auto& states = this->Set.GetStates();
				const size_t blocks = (this->N + ListBins - 1) / ListBins;
				size_t total = 0;
				for (auto& c : this->Chunks) {
					std::vector<std::vector<cl_int>> per(blocks);
					for (size_t jl = 0; jl < c.nj; ++jl) {
						for (const auto& run : states[c.j0 + jl].r.Runs()) {
							for (size_t b = run.lo / ListBins; b <= (run.hi - 1) / ListBins; ++b) {
								if (per[b].empty() or per[b].back() != static_cast<cl_int>(jl)) {
									per[b].push_back(ToInt(jl, "a state of a chunk"));
								}
							}
						}
					}
					std::vector<cl_int> lstart(blocks + 1, 0), list;
					for (size_t b = 0; b < blocks; ++b) {
						list.insert(list.end(), per[b].begin(), per[b].end());
						lstart[b + 1] = ToInt(list.size(), "the lists of the states");
					}
					total += list.size();
					if (list.empty()) {
						list.push_back(0);
					}
					c.lstart = Buffer(this->Context, CL_MEM_READ_ONLY | CL_MEM_COPY_HOST_PTR, lstart.size() * sizeof(cl_int), lstart.data(), "the lists of the states");
					c.list = Buffer(this->Context, CL_MEM_READ_ONLY | CL_MEM_COPY_HOST_PTR, list.size() * sizeof(cl_int), list.data(), "the lists of the states");
				}
				this->ListPairs = total;
				this->ListAll = blocks * this->M;
			}

			/// sets a chunk's table and the rows of the bins as arguments at, at + 1 of a kernel, and with local the local
			/// memory of a state's runs at at + 2 (sparse only)
			void TableArg(cl_kernel k, cl_uint at, const Chunk& c, bool local = false) {
				if (this->Sparse) {
					Ok(clSetKernelArg(k, at, sizeof(cl_mem), c.table.Ptr()), "the table of the runs");
					Ok(clSetKernelArg(k, at + 1, sizeof(cl_mem), this->BRowOf.Ptr()), "the rows of the bins");
					if (local) {
						Ok(clSetKernelArg(k, at + 2, (2 * this->NR + 1) * sizeof(cl_int), nullptr), "the runs of a state");
					}
				}
			}

			/// the options the kernels are built with (the layout of R)
			std::string LayoutOptions() const {
				return this->Sparse ? " -DRUNS -DNR=" + std::to_string(this->NR) : std::string();
			}

			void SetupBatch(int k) {
				cl_int e = CL_SUCCESS;
				const char* source = RLKernelSource;
				this->XProgram = clCreateProgramWithSource(this->Context, 1, &source, nullptr, &e);
				Ok(e, "loading the batch kernels");
				// back_tiled's blocks : BS states x BT bins, local memory (BT x K + BS x BT floats) and work-groups (BS x K / 4)
				// within the device's ; GENBAYES_BACK=simple keeps back_batch (to compare)
				const cl_ulong localmem0 = DeviceValue<cl_ulong>(this->Device, CL_DEVICE_LOCAL_MEM_SIZE);
				const size_t maxwg = DeviceValue<size_t>(this->Device, CL_DEVICE_MAX_WORK_GROUP_SIZE);
				// BS 64 states per block, work-groups of WG (128, fewer for a small K), SPI states per work-item ; BT bins per
				// tile as local memory allows
				const size_t kk4 = static_cast<size_t>(k) / 4;
				// GENBAYES_TILE=bs,bt,splits,wg overrides the choice (to tune ; 0 keeps a value)
				size_t tune[4] = {0, 0, 0, 0};
				if (const char* t = std::getenv("GENBAYES_TILE")) {
					std::string s = t;
					for (int x = 0; x < 4 and not s.empty(); ++x) {
						const size_t c = s.find(',');
						tune[x] = static_cast<size_t>(std::atoi(s.substr(0, c).c_str()));
						s = c == std::string::npos ? "" : s.substr(c + 1);
					}
				}
				// BS states per block (64), WG = quads x r work-items (r a power of 2 dividing BS, WG at most 256 : a whole
				// number of replica quads per row of states), SPI = BS / r states per work-item
				size_t bs = tune[0] > 0 ? tune[0] : 64;
				const size_t wgmax = std::min<size_t>(maxwg, tune[3] > 0 ? tune[3] : 256);
				size_t r = 1;
				while (r * 2 <= bs and kk4 * r * 2 <= wgmax) {
					r *= 2;
				}
				const size_t wg = kk4 * r;
				const size_t spi = bs / r;
				size_t bt = tune[1] > 0 ? tune[1] : 32;
				while (bt > 8 and (bt * static_cast<size_t>(k) + bs * bt + 2 * bs + 8) * sizeof(float) > localmem0 * 3 / 4) {
					bt /= 2;
				}
				const char* back = std::getenv("GENBAYES_BACK");
				this->Tiled = not (back != nullptr and std::string(back) == "simple") and wg <= maxwg and spi <= 16 and bs % r == 0 and (bt * static_cast<size_t>(k) + bs * bt + 2 * bs + 8) * sizeof(float) <= localmem0 * 3 / 4;
				this->BSb = bs;
				this->BTb = bt;
				this->LocalTiled = wg;
				this->TuneSplit = tune[2];
				const std::string options = "-DKB=" + std::to_string(k) + this->LayoutOptions() + (this->Tiled ? " -DBS=" + std::to_string(bs) + " -DBT=" + std::to_string(bt) + " -DWG=" + std::to_string(wg) + " -DSPI=" + std::to_string(spi) : std::string());
				if (clBuildProgram(this->XProgram, 1, &this->Device, options.c_str(), nullptr, nullptr) != CL_SUCCESS) {
					size_t size = 0;
					clGetProgramBuildInfo(this->XProgram, this->Device, CL_PROGRAM_BUILD_LOG, 0, nullptr, &size);
					std::string log(size, '\0');
					clGetProgramBuildInfo(this->XProgram, this->Device, CL_PROGRAM_BUILD_LOG, size, log.data(), nullptr);
					throw std::runtime_error("OpenCL : the batch kernels (K " + std::to_string(k) + ") did not build : " + log);
				}
				auto kernel = [&](const char* name) {
					cl_kernel kk = clCreateKernel(this->XProgram, name, &e);
					Ok(e, name);
					return kk;
				};
				this->XKFoldInit = kernel("fold_init_batch");
				this->XKFold = kernel("fold_batch");
				this->XKFoldList = kernel("fold_batch_list");
				this->XKFoldScales = kernel("fold_scales_batch");
				this->XKRatio = kernel("ratio_chi2_batch");
				this->XKBack = kernel("back_batch");
				this->XKBackScales = kernel("back_scales_batch");
				if (this->Tiled) {
					this->XKTiled = kernel("back_tiled");
					this->XKUpdate = kernel("back_update");
					size_t kw = 0;
					clGetKernelWorkGroupInfo(this->XKTiled, this->Device, CL_KERNEL_WORK_GROUP_SIZE, sizeof(size_t), &kw, nullptr);
					if (kw < this->LocalTiled) {
						spdlog::warn("OpenCL : back_tiled allows work-groups of {}, it needs {} : back_batch is used", kw, this->LocalTiled);
						clReleaseKernel(this->XKTiled);
						this->XKTiled = nullptr;
						this->Tiled = false;
					}
				}
				size_t most = DeviceValue<size_t>(this->Device, CL_DEVICE_MAX_WORK_GROUP_SIZE);
				for (cl_kernel kk : {this->XKFoldInit, this->XKFold, this->XKFoldScales, this->XKRatio, this->XKBack, this->XKBackScales}) {
					size_t kw = 0;
					clGetKernelWorkGroupInfo(kk, this->Device, CL_KERNEL_WORK_GROUP_SIZE, sizeof(size_t), &kw, nullptr);
					most = std::min(most, kw);
				}
				this->LocalB = 1;
				while (this->LocalB * 2 <= std::min<size_t>(most, 256)) {
					this->LocalB *= 2;
				}
				if (this->LocalB < 16) {
					throw std::runtime_error("OpenCL : the batch kernels of K " + std::to_string(k) + " allow work-groups of only " + std::to_string(this->LocalB));
				}
				this->GroupsB = std::max<size_t>(1, std::min<size_t>(256, (this->N + this->LocalB - 1) / this->LocalB));
				const size_t kb = static_cast<size_t>(k);
				// back_batch reduces K sums per work-item in local memory : its work-group as large as that allows ; the
				// fold's tile of 64 states x K weights must fit too
				const cl_ulong localmem = DeviceValue<cl_ulong>(this->Device, CL_DEVICE_LOCAL_MEM_SIZE);
				this->LocalBack = this->LocalB;
				while (this->LocalBack > 16 and this->LocalBack * kb * sizeof(float) > localmem / 2) {
					this->LocalBack /= 2;
				}
				if (this->LocalBack * kb * sizeof(float) > localmem or (64 * kb + 128) * sizeof(float) > localmem or kb > this->LocalBack) {
					throw std::runtime_error("OpenCL : " + std::to_string(k) + " replicas at once need more local memory than " + this->Label + " has (" + std::to_string(localmem >> 10) + " KB) ; a smaller Errors.Batch");
				}
				const size_t bytes = (4 * this->N * kb + this->M * kb + this->NQ * this->N * kb) * sizeof(float);
				const cl_ulong have = DeviceValue<cl_ulong>(this->Device, CL_DEVICE_GLOBAL_MEM_SIZE);
				if (this->N * this->M * sizeof(float) + bytes > have) {
					throw std::runtime_error("OpenCL : " + std::to_string(k) + " replicas at once need " + std::to_string(bytes >> 20) + " MB more than " + this->Label + " has");
				}
				this->KBatch = k;
				this->HD.assign(this->N * kb, 0.0f);
				this->HB.assign(this->N * kb, 0.0f);
				this->HS.assign(std::max<size_t>(1, this->NQ * this->N * kb), 0.0f);
				this->HSS.assign(std::max<size_t>(1, this->NQ * kb), 0.0f);
				const size_t nk = this->N * kb;
				this->XD = Buffer(this->Context, CL_MEM_READ_ONLY, nk * sizeof(float), nullptr, "the replicas' data");
				this->XB = Buffer(this->Context, CL_MEM_READ_ONLY, nk * sizeof(float), nullptr, "the replicas' backgrounds");
				this->XF = Buffer(this->Context, CL_MEM_READ_WRITE, nk * sizeof(float), nullptr, "the replicas' folds");
				this->XQ = Buffer(this->Context, CL_MEM_READ_WRITE, nk * sizeof(float), nullptr, "the replicas' ratios");
				this->XW = Buffer(this->Context, CL_MEM_READ_WRITE, this->M * kb * sizeof(float), nullptr, "the replicas' weights");
				this->XS = Buffer(this->Context, CL_MEM_READ_ONLY, this->HS.size() * sizeof(float), nullptr, "the replicas' scale rows");
				this->XSS = Buffer(this->Context, CL_MEM_READ_ONLY, this->HSS.size() * sizeof(float), nullptr, "the replicas' scale sums");
				this->XPartial = Buffer(this->Context, CL_MEM_READ_WRITE, this->GroupsB * kb * sizeof(float), nullptr, "the replicas' chi2 sums");
				this->XActive = Buffer(this->Context, CL_MEM_READ_ONLY, kb * sizeof(cl_int), nullptr, "the active replicas");
				const cl_int n = ToInt(this->N, "the bins"), nkk = ToInt(nk, "the bins x the replicas at once"), mresp = ToInt(this->MResp, "the response functions"), nq = ToInt(this->NQ, "the free scales");
				ToInt(this->MResp * static_cast<size_t>(k), "the response functions x the replicas at once");
				ToInt(this->NQ * static_cast<size_t>(k), "the free scales x the replicas at once");
				auto arg = [&](cl_kernel kk, cl_uint i, size_t size, const void* v, const char* what) {
					Ok(clSetKernelArg(kk, i, size, v), what);
				};
				arg(this->XKFoldInit, 0, sizeof(cl_mem), this->XF.Ptr(), "fold_init_batch f");
				arg(this->XKFoldInit, 1, sizeof(cl_mem), this->XB.Ptr(), "fold_init_batch b");
				arg(this->XKFoldInit, 2, sizeof(cl_int), &nkk, "fold_init_batch nk");
				arg(this->XKFold, 1, sizeof(cl_mem), this->XW.Ptr(), "fold_batch w");
				arg(this->XKFold, 2, sizeof(cl_mem), this->BFirst.Ptr(), "fold_batch first");
				arg(this->XKFold, 3, sizeof(cl_mem), this->BLast.Ptr(), "fold_batch last");
				arg(this->XKFold, 6, sizeof(cl_int), &n, "fold_batch n");
				arg(this->XKFold, 7, sizeof(cl_int), &mresp, "fold_batch mresp");
				arg(this->XKFold, 8, sizeof(cl_mem), this->XF.Ptr(), "fold_batch f");
				arg(this->XKFold, 9, 64 * kb * sizeof(float), nullptr, "fold_batch wl");
				arg(this->XKFold, 10, 2 * 64 * sizeof(cl_int), nullptr, "fold_batch fl");
				arg(this->XKFoldList, 1, sizeof(cl_mem), this->XW.Ptr(), "fold_batch_list w");
				arg(this->XKFoldList, 5, sizeof(cl_int), &n, "fold_batch_list n");
				arg(this->XKFoldList, 6, sizeof(cl_int), &mresp, "fold_batch_list mresp");
				arg(this->XKFoldList, 7, sizeof(cl_mem), this->XF.Ptr(), "fold_batch_list f");
				arg(this->XKFoldList, 8, 64 * kb * sizeof(float), nullptr, "fold_batch_list wl");
				arg(this->XKFoldList, 9, 64 * sizeof(cl_int), nullptr, "fold_batch_list il");
				arg(this->XKFoldScales, 0, sizeof(cl_mem), this->XS.Ptr(), "fold_scales srows");
				arg(this->XKFoldScales, 1, sizeof(cl_mem), this->XW.Ptr(), "fold_scales w");
				arg(this->XKFoldScales, 2, sizeof(cl_int), &nq, "fold_scales nq");
				arg(this->XKFoldScales, 3, sizeof(cl_int), &mresp, "fold_scales mresp");
				arg(this->XKFoldScales, 4, sizeof(cl_int), &n, "fold_scales n");
				arg(this->XKFoldScales, 5, sizeof(cl_mem), this->XF.Ptr(), "fold_scales f");
				arg(this->XKRatio, 0, sizeof(cl_mem), this->XD.Ptr(), "ratio_batch d");
				arg(this->XKRatio, 1, sizeof(cl_mem), this->XF.Ptr(), "ratio_batch f");
				arg(this->XKRatio, 2, sizeof(cl_mem), this->XQ.Ptr(), "ratio_batch q");
				arg(this->XKRatio, 3, sizeof(cl_int), &n, "ratio_batch n");
				arg(this->XKRatio, 4, sizeof(cl_mem), this->XPartial.Ptr(), "ratio_batch partial");
				arg(this->XKRatio, 5, this->LocalB * sizeof(float), nullptr, "ratio_batch scratch");
				{
					const cl_int dev = this->Deviance ? 1 : 0;
					arg(this->XKRatio, 6, sizeof(cl_int), &dev, "ratio_batch deviance");
				}
				arg(this->XKBack, 1, sizeof(cl_mem), this->XQ.Ptr(), "back_batch q");
				arg(this->XKBack, 2, sizeof(cl_mem), this->BFirst.Ptr(), "back_batch first");
				arg(this->XKBack, 3, sizeof(cl_mem), this->BLast.Ptr(), "back_batch last");
				arg(this->XKBack, 4, sizeof(cl_mem), this->BS.Ptr(), "back_batch s");
				arg(this->XKBack, 7, sizeof(cl_int), &mresp, "back_batch mresp");
				arg(this->XKBack, 8, sizeof(cl_mem), this->XW.Ptr(), "back_batch w");
				arg(this->XKBack, 9, this->LocalBack * kb * sizeof(float), nullptr, "back_batch scratch");
				arg(this->XKBack, 10, sizeof(cl_mem), this->BMu.Ptr(), "back_batch mu");
				arg(this->XKBack, 11, sizeof(cl_mem), this->BIv.Ptr(), "back_batch iv");
				arg(this->XKBack, 12, sizeof(cl_mem), this->XActive.Ptr(), "back_batch active");
				arg(this->XKBackScales, 0, sizeof(cl_mem), this->XS.Ptr(), "back_scales srows");
				arg(this->XKBackScales, 1, sizeof(cl_mem), this->XQ.Ptr(), "back_scales q");
				arg(this->XKBackScales, 2, sizeof(cl_mem), this->XSS.Ptr(), "back_scales ssum");
				arg(this->XKBackScales, 3, sizeof(cl_int), &nq, "back_scales nq");
				arg(this->XKBackScales, 4, sizeof(cl_int), &mresp, "back_scales mresp");
				arg(this->XKBackScales, 5, sizeof(cl_int), &n, "back_scales n");
				arg(this->XKBackScales, 6, sizeof(cl_mem), this->XW.Ptr(), "back_scales w");
				arg(this->XKBackScales, 7, sizeof(cl_mem), this->BMu.Ptr(), "back_scales mu");
				arg(this->XKBackScales, 8, sizeof(cl_mem), this->BIv.Ptr(), "back_scales iv");
				arg(this->XKBackScales, 9, sizeof(cl_mem), this->XActive.Ptr(), "back_scales active");
				arg(this->XKBackScales, 10, this->LocalB * sizeof(float), nullptr, "back_scales scratch");
				if (this->Tiled) {
					// enough work-groups to fill the GPU : the bins of each block split among NSplit of them
					const size_t blocks = std::max<size_t>(1, (this->MResp + this->BSb - 1) / this->BSb);
					this->NSplit = this->TuneSplit > 0 ? this->TuneSplit : std::max<size_t>(1, std::min<size_t>(32, (1024 + blocks - 1) / blocks));
					this->XPart = Buffer(this->Context, CL_MEM_READ_WRITE, std::max<size_t>(1, this->NSplit * this->MResp * kb) * sizeof(float), nullptr, "the back-projection's partial sums");
					const cl_int nsplit = ToInt(this->NSplit);
					arg(this->XKTiled, 1, sizeof(cl_mem), this->XQ.Ptr(), "back_tiled q");
					arg(this->XKTiled, 2, sizeof(cl_mem), this->BFirst.Ptr(), "back_tiled first");
					arg(this->XKTiled, 3, sizeof(cl_mem), this->BLast.Ptr(), "back_tiled last");
					arg(this->XKTiled, 6, sizeof(cl_int), &n, "back_tiled n");
					arg(this->XKTiled, 7, sizeof(cl_int), &mresp, "back_tiled mresp");
					arg(this->XKTiled, 8, sizeof(cl_mem), this->XPart.Ptr(), "back_tiled partial");
					arg(this->XKTiled, 9, this->BTb * kb * sizeof(float), nullptr, "back_tiled ql");
					arg(this->XKTiled, 10, this->BSb * this->BTb * sizeof(float), nullptr, "back_tiled rl");
					arg(this->XKUpdate, 0, sizeof(cl_mem), this->XPart.Ptr(), "back_update partial");
					arg(this->XKUpdate, 1, sizeof(cl_int), &nsplit, "back_update nsplit");
					arg(this->XKUpdate, 2, sizeof(cl_int), &mresp, "back_update mresp");
					arg(this->XKUpdate, 3, sizeof(cl_mem), this->BS.Ptr(), "back_update s");
					arg(this->XKUpdate, 4, sizeof(cl_mem), this->XW.Ptr(), "back_update w");
					arg(this->XKUpdate, 5, sizeof(cl_mem), this->BMu.Ptr(), "back_update mu");
					arg(this->XKUpdate, 6, sizeof(cl_mem), this->BIv.Ptr(), "back_update iv");
					arg(this->XKUpdate, 7, sizeof(cl_mem), this->XActive.Ptr(), "back_update active");
				}
				spdlog::info("OpenCL : {} replicas at once, work-groups of {}, the back-projection {}, {} MB for them", k, this->LocalB, this->Tiled ? fmt::format("tiled ({} states x {} bins, work-groups of {}, the bins in {} splits)", this->BSb, this->BTb, this->LocalTiled, this->NSplit) : fmt::format("per state (work-groups of {})", this->LocalBack), bytes >> 20);
			}

			void FoldBatch() {
				const size_t local = this->LocalB;
				const size_t nk = this->N * this->KBatch;
				const size_t gnk = ((nk + local - 1) / local) * local, gn = ((this->N + local - 1) / local) * local;
				Ok(clEnqueueNDRangeKernel(this->Queue, this->XKFoldInit, 1, nullptr, &gnk, &local, 0, nullptr, nullptr), "fold_init_batch");
				for (const auto& c : this->Chunks) {
					if (c.j0 >= this->MResp) {
						break;
					}
					const cl_int j0 = ToInt(c.j0), nj = ToInt(c.nj);
					if (this->Lists and ListBins % local == 0) {
						Ok(clSetKernelArg(this->XKFoldList, 0, sizeof(cl_mem), c.buffer.Ptr()), "fold_batch_list R");
						Ok(clSetKernelArg(this->XKFoldList, 2, sizeof(cl_mem), c.lstart.Ptr()), "fold_batch_list lstart");
						Ok(clSetKernelArg(this->XKFoldList, 3, sizeof(cl_mem), c.list.Ptr()), "fold_batch_list list");
						Ok(clSetKernelArg(this->XKFoldList, 4, sizeof(cl_int), &j0), "fold_batch_list j0");
						this->TableArg(this->XKFoldList, 10, c);
						this->StartKernel();
						Ok(clEnqueueNDRangeKernel(this->Queue, this->XKFoldList, 1, nullptr, &gn, &local, 0, nullptr, nullptr), "fold_batch_list");
						this->EndKernel(1);
						continue;
					}
					Ok(clSetKernelArg(this->XKFold, 0, sizeof(cl_mem), c.buffer.Ptr()), "fold_batch R");
					Ok(clSetKernelArg(this->XKFold, 4, sizeof(cl_int), &j0), "fold_batch j0");
					Ok(clSetKernelArg(this->XKFold, 5, sizeof(cl_int), &nj), "fold_batch nj");
					this->TableArg(this->XKFold, 11, c);
					this->StartKernel();
					Ok(clEnqueueNDRangeKernel(this->Queue, this->XKFold, 1, nullptr, &gn, &local, 0, nullptr, nullptr), "fold_batch");
					this->EndKernel(1);
				}
				++this->FoldCalls[1];
				if (this->NQ > 0) {
					Ok(clEnqueueNDRangeKernel(this->Queue, this->XKFoldScales, 1, nullptr, &gnk, &local, 0, nullptr, nullptr), "fold_scales_batch");
				}
			}

			std::vector<double> RatioBatch() {
				const size_t global = this->GroupsB * this->LocalB, local = this->LocalB;
				Ok(clEnqueueNDRangeKernel(this->Queue, this->XKRatio, 1, nullptr, &global, &local, 0, nullptr, nullptr), "ratio_chi2_batch");
				std::vector<float> p(this->GroupsB * this->KBatch);
				Ok(clEnqueueReadBuffer(this->Queue, this->XPartial.Get(), CL_TRUE, 0, p.size() * sizeof(float), p.data(), 0, nullptr, nullptr), "reading the replicas' chi2");
				std::vector<double> c(this->KBatch, 0.0);
				for (size_t g = 0; g < this->GroupsB; ++g) {
					for (size_t k = 0; k < static_cast<size_t>(this->KBatch); ++k) {
						c[k] += p[g * this->KBatch + k];
					}
				}
				return c;
			}

			void ReleaseBatch() {
				if (this->Profile and this->KBatch > 0) {
					spdlog::warn("profile K {} ({}, the fold {}) : back {:.3f} s, fold {:.3f} s, ratio {:.3f} s ; the fold's kernel {:.3f} ms per fold ({} folds)", this->KBatch, this->Tiled ? "tiled" : "per state", this->Lists ? "by lists" : "over every state", this->StageTime[0], this->StageTime[1], this->StageTime[2], this->FoldCalls[1] > 0 ? 1000.0 * this->FoldKernel[1] / static_cast<double>(this->FoldCalls[1]) : 0.0, this->FoldCalls[1]);
				}
				this->StageTime[0] = this->StageTime[1] = this->StageTime[2] = 0.0;
				this->FoldKernel[1] = 0.0;
				this->FoldCalls[1] = 0;
				this->XD = Buffer();
				this->XB = Buffer();
				this->XF = Buffer();
				this->XQ = Buffer();
				this->XW = Buffer();
				this->XS = Buffer();
				this->XSS = Buffer();
				this->XPartial = Buffer();
				this->XActive = Buffer();
				this->XPart = Buffer();
				for (cl_kernel* kk : {&this->XKFoldInit, &this->XKFold, &this->XKFoldScales, &this->XKRatio, &this->XKBack, &this->XKBackScales, &this->XKTiled, &this->XKUpdate, &this->XKFoldList}) {
					if (*kk != nullptr) {
						clReleaseKernel(*kk);
						*kk = nullptr;
					}
				}
				if (this->XProgram != nullptr) {
					clReleaseProgram(this->XProgram);
					this->XProgram = nullptr;
				}
				this->KBatch = 0;
			}

			void Setup() {
				cl_int e = CL_SUCCESS;
				this->Context = clCreateContext(nullptr, 1, &this->Device, nullptr, nullptr, &e);
				Ok(e, "creating the context");
				this->Queue = clCreateCommandQueue(this->Context, this->Device, 0, &e);
				Ok(e, "creating the queue");
				const char* source = RLKernelSource;
				this->Program = clCreateProgramWithSource(this->Context, 1, &source, nullptr, &e);
				Ok(e, "loading the kernels");
				this->ChooseLayout();
				const std::string layout = this->LayoutOptions();
				if (clBuildProgram(this->Program, 1, &this->Device, layout.c_str(), nullptr, nullptr) != CL_SUCCESS) {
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
				this->KFoldList = clCreateKernel(this->Program, "fold_list", &e);
				Ok(e, "fold_list");
				{
					const char* fold = std::getenv("GENBAYES_FOLD");
					this->Lists = not (fold != nullptr and std::string(fold) == "simple");
				}
				this->KRatio = clCreateKernel(this->Program, "ratio_chi2", &e);
				Ok(e, "ratio_chi2");
				this->KBack = clCreateKernel(this->Program, "back_chunk", &e);
				Ok(e, "back_chunk");
				// the work-group size : a power of 2, at most 256 and what every kernel allows
				size_t most = DeviceValue<size_t>(this->Device, CL_DEVICE_MAX_WORK_GROUP_SIZE);
				for (cl_kernel k : {this->KFoldInit, this->KFoldChunk, this->KFoldList, this->KRatio, this->KBack}) {
					size_t kw = 0;
					clGetKernelWorkGroupInfo(k, this->Device, CL_KERNEL_WORK_GROUP_SIZE, sizeof(size_t), &kw, nullptr);
					most = std::min(most, kw);
				}
				this->Local = 1;
				while (this->Local * 2 <= std::min<size_t>(most, 256)) {
					this->Local *= 2;
				}
				this->Groups = std::max<size_t>(1, std::min<size_t>(256, (this->N + this->Local - 1) / this->Local));
				ToInt(this->N, "the bins");
				ToInt(this->M, "the states");
				// the memory the matrix needs (as laid out), against the device's
				const size_t rbytes = this->Sparse ? this->SparseBytes : this->DenseBytes;
				const cl_ulong have = DeviceValue<cl_ulong>(this->Device, CL_DEVICE_GLOBAL_MEM_SIZE);
				const cl_ulong maxalloc = DeviceValue<cl_ulong>(this->Device, CL_DEVICE_MAX_MEM_ALLOC_SIZE);
				if (rbytes + 8 * (this->N + this->M) * sizeof(float) > have) {
					throw std::runtime_error("the response matrix needs " + std::to_string(rbytes >> 20) + " MB as float, " + this->Label + " has " + std::to_string(have >> 20) + " MB : Compute: {Device: cpu}");
				}
				const size_t rowbytes = this->Sparse ? this->Set.GetStates().empty() ? 0 : this->MaxRowBytes : this->N * sizeof(float);
				if (rowbytes > maxalloc) {
					throw std::runtime_error("one response function (" + std::to_string(rowbytes >> 20) + " MB) is larger than a buffer of " + this->Label + " may be (" + std::to_string(maxalloc >> 20) + " MB)");
				}
				const size_t perchunk = std::max<size_t>(1, std::min<size_t>(std::min<size_t>(ChunkBytes, maxalloc) / rowbytes, this->M));
				const auto& states = this->Set.GetStates();
				std::vector<cl_int> first(this->M), last(this->M);
				std::vector<float> s(this->M), mu(this->M), iv(this->M);
				for (size_t j = 0; j < this->M; ++j) {
					first[j] = ToInt(states[j].first);
					last[j] = ToInt(states[j].last);
					s[j] = static_cast<float>(states[j].sum);
					mu[j] = static_cast<float>(states[j].priormean);
					iv[j] = states[j].priorsigma > 0.0 ? static_cast<float>(1.0 / (states[j].priorsigma * states[j].priorsigma)) : 0.0f;
				}
				if (this->Sparse) {
					this->UploadSparse(std::min<size_t>(ChunkBytes, maxalloc));
				} else {
					for (size_t j0 = 0; j0 < this->M; j0 += perchunk) {
						Chunk c;
						c.j0 = j0;
						c.nj = std::min(perchunk, this->M - j0);
						std::vector<float> host(c.nj * this->N, 0.0f);
						for (size_t j = 0; j < c.nj; ++j) {
							states[j0 + j].r.Each([&](size_t i, double v) { host[j * this->N + i] = static_cast<float>(v); });
						}
						c.buffer = Buffer(this->Context, CL_MEM_READ_ONLY | CL_MEM_COPY_HOST_PTR, host.size() * sizeof(float), host.data(), "uploading the response functions");
						this->Chunks.push_back(std::move(c));
					}
				}
				// a work-group must lie in one block of the lists (a power of 2 up to 256 divides it)
				this->Lists = this->Lists and ListBins % this->Local == 0;
				this->BuildLists();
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
				const cl_int n = ToInt(this->N);
				Ok(clSetKernelArg(this->KFoldInit, 0, sizeof(cl_mem), this->BF.Ptr()), "fold_init f");
				Ok(clSetKernelArg(this->KFoldInit, 1, sizeof(cl_mem), this->BB.Ptr()), "fold_init b");
				Ok(clSetKernelArg(this->KFoldInit, 2, sizeof(cl_int), &n), "fold_init n");
				Ok(clSetKernelArg(this->KFoldChunk, 1, sizeof(cl_mem), this->BW.Ptr()), "fold_chunk w");
				Ok(clSetKernelArg(this->KFoldChunk, 2, sizeof(cl_mem), this->BFirst.Ptr()), "fold_chunk first");
				Ok(clSetKernelArg(this->KFoldChunk, 3, sizeof(cl_mem), this->BLast.Ptr()), "fold_chunk last");
				Ok(clSetKernelArg(this->KFoldChunk, 6, sizeof(cl_int), &n), "fold_chunk n");
				Ok(clSetKernelArg(this->KFoldChunk, 7, sizeof(cl_mem), this->BF.Ptr()), "fold_chunk f");
				Ok(clSetKernelArg(this->KFoldList, 1, sizeof(cl_mem), this->BW.Ptr()), "fold_list w");
				Ok(clSetKernelArg(this->KFoldList, 5, sizeof(cl_int), &n), "fold_list n");
				Ok(clSetKernelArg(this->KFoldList, 6, sizeof(cl_mem), this->BF.Ptr()), "fold_list f");
				Ok(clSetKernelArg(this->KRatio, 0, sizeof(cl_mem), this->BD.Ptr()), "ratio d");
				Ok(clSetKernelArg(this->KRatio, 1, sizeof(cl_mem), this->BF.Ptr()), "ratio f");
				Ok(clSetKernelArg(this->KRatio, 2, sizeof(cl_mem), this->BQ.Ptr()), "ratio q");
				Ok(clSetKernelArg(this->KRatio, 3, sizeof(cl_int), &n), "ratio n");
				Ok(clSetKernelArg(this->KRatio, 4, sizeof(cl_mem), this->BPartial.Ptr()), "ratio partial");
				Ok(clSetKernelArg(this->KRatio, 5, this->Local * sizeof(float), nullptr), "ratio scratch");
				{
					const cl_int dev = this->Deviance ? 1 : 0;
					Ok(clSetKernelArg(this->KRatio, 6, sizeof(cl_int), &dev), "ratio deviance");
				}
				Ok(clSetKernelArg(this->KBack, 1, sizeof(cl_mem), this->BQ.Ptr()), "back q");
				Ok(clSetKernelArg(this->KBack, 2, sizeof(cl_mem), this->BFirst.Ptr()), "back first");
				Ok(clSetKernelArg(this->KBack, 3, sizeof(cl_mem), this->BLast.Ptr()), "back last");
				Ok(clSetKernelArg(this->KBack, 4, sizeof(cl_mem), this->BS.Ptr()), "back s");
				Ok(clSetKernelArg(this->KBack, 7, sizeof(cl_mem), this->BW.Ptr()), "back w");
				Ok(clSetKernelArg(this->KBack, 8, this->Local * sizeof(float), nullptr), "back scratch");
				Ok(clSetKernelArg(this->KBack, 9, sizeof(cl_mem), this->BMu.Ptr()), "back mu");
				Ok(clSetKernelArg(this->KBack, 10, sizeof(cl_mem), this->BIv.Ptr()), "back iv");
				spdlog::info("OpenCL {} : {} response functions x {} bins, {} MB in {} chunks, work-groups of {}", this->Label, this->M, this->N, rbytes >> 20, this->Chunks.size(), this->Local);
				spdlog::info("OpenCL : the folds {}", this->Lists ? fmt::format("by the lists of the states per block of {} bins ({:.1f} % of the state x block pairs listed)", ListBins, this->ListAll > 0 ? 100.0 * static_cast<double>(this->ListPairs) / static_cast<double>(this->ListAll) : 0.0) : std::string("over every state (GENBAYES_FOLD=simple)"));
				spdlog::info("OpenCL : the responses {} : {:.1f} % of the values outside the runs ({} rows), {} MB dense, {} MB by runs", this->Sparse ? "by runs (sparse)" : "dense", 100.0 * this->Empty, this->NR, this->DenseBytes >> 20, this->SparseBytes >> 20);
			}

			void Fold() {
				const cl_int n = ToInt(this->N);
				const size_t global = ((this->N + this->Local - 1) / this->Local) * this->Local, local = this->Local;
				Ok(clEnqueueNDRangeKernel(this->Queue, this->KFoldInit, 1, nullptr, &global, &local, 0, nullptr, nullptr), "fold_init");
				for (const auto& c : this->Chunks) {
					const cl_int j0 = ToInt(c.j0), nj = ToInt(c.nj);
					if (this->Lists) {
						Ok(clSetKernelArg(this->KFoldList, 0, sizeof(cl_mem), c.buffer.Ptr()), "fold_list R");
						Ok(clSetKernelArg(this->KFoldList, 2, sizeof(cl_mem), c.lstart.Ptr()), "fold_list lstart");
						Ok(clSetKernelArg(this->KFoldList, 3, sizeof(cl_mem), c.list.Ptr()), "fold_list list");
						Ok(clSetKernelArg(this->KFoldList, 4, sizeof(cl_int), &j0), "fold_list j0");
						this->TableArg(this->KFoldList, 7, c);
						this->StartKernel();
						Ok(clEnqueueNDRangeKernel(this->Queue, this->KFoldList, 1, nullptr, &global, &local, 0, nullptr, nullptr), "fold_list");
						this->EndKernel(0);
						continue;
					}
					Ok(clSetKernelArg(this->KFoldChunk, 0, sizeof(cl_mem), c.buffer.Ptr()), "fold_chunk R");
					Ok(clSetKernelArg(this->KFoldChunk, 4, sizeof(cl_int), &j0), "fold_chunk j0");
					Ok(clSetKernelArg(this->KFoldChunk, 5, sizeof(cl_int), &nj), "fold_chunk nj");
					this->TableArg(this->KFoldChunk, 8, c);
					this->StartKernel();
					Ok(clEnqueueNDRangeKernel(this->Queue, this->KFoldChunk, 1, nullptr, &global, &local, 0, nullptr, nullptr), "fold_chunk");
					this->EndKernel(0);
				}
				++this->FoldCalls[0];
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
				this->BRowOf = Buffer();
				this->BPartial = Buffer();
				for (cl_kernel k : {this->KFoldInit, this->KFoldChunk, this->KFoldList, this->KRatio, this->KBack}) {
					if (k != nullptr) {
						clReleaseKernel(k);
					}
				}
				this->KFoldInit = this->KFoldChunk = this->KRatio = this->KBack = this->KFoldList = nullptr;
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
			size_t N, M, MResp, NQ, Local, Groups, LocalB, GroupsB, LocalBack;
			int KBatch;
			cl_program XProgram;
			cl_kernel XKFoldInit, XKFold, XKFoldScales, XKRatio, XKBack, XKBackScales;
			/// back_tiled : its kernel, block (BSb states x BTb bins) and work-group
			cl_kernel XKTiled = nullptr, XKUpdate = nullptr;
			/// the layout of R : "auto", "dense" or "sparse" asked, Sparse chosen ; the rows and the figures behind it
			ComputeOptions Options;
			bool Sparse = false;
			/// the folds walk the lists of the states per block (GENBAYES_FOLD=simple : every state of a chunk) ; the
			/// (state, block) pairs listed, of all
			bool Lists = true;
			size_t ListPairs = 0, ListAll = 0;
			cl_kernel KFoldList = nullptr, XKFoldList = nullptr;
			size_t NR = 1, DenseBytes = 0, SparseBytes = 0, MaxRowBytes = 0;
			double Empty = 0.0;
			Buffer BRowOf;
			/// the statistic : the Poisson deviance, or Pearson's chi2
			bool Deviance = false;

			void ChooseLayout() {
				this->NR = this->Set.Rows();
				const size_t stored = this->Set.StoredValues();
				this->Empty = EmptyFraction(this->Set);
				this->DenseBytes = this->N * this->M * sizeof(float);
				this->SparseBytes = (stored + 4 * this->NR * this->M + this->N) * sizeof(cl_int);
				this->MaxRowBytes = 0;
				for (const auto& st : this->Set.GetStates()) {
					this->MaxRowBytes = std::max(this->MaxRowBytes, (st.r.Stored() + 4 * this->NR) * sizeof(float));
				}
				this->Sparse = UseSparse(this->Options, this->Set);
				// a state's runs are held in local memory by the per-state kernels
				const size_t localmem = DeviceValue<cl_ulong>(this->Device, CL_DEVICE_LOCAL_MEM_SIZE);
				if (this->Sparse and (2 * this->NR + 1) * sizeof(cl_int) > localmem / 2) {
					spdlog::warn("OpenCL : {} rows of runs need more local memory than {} has : the responses dense", this->NR, this->Label);
					this->Sparse = false;
				}
			}

			/// the runs of the states, chunk by chunk (at most bytes each with its table) ; the rows of the bins
			void UploadSparse(size_t bytes) {
				const auto& states = this->Set.GetStates();
				const auto& starts = this->Set.RowStarts();
				std::vector<cl_int> rowof(this->N);
				for (size_t r = 0; r + 1 < starts.size(); ++r) {
					for (size_t i = starts[r]; i < starts[r + 1]; ++i) {
						rowof[i] = ToInt(r);
					}
				}
				this->BRowOf = Buffer(this->Context, CL_MEM_READ_ONLY | CL_MEM_COPY_HOST_PTR, rowof.size() * sizeof(cl_int), rowof.data(), "the rows of the bins");
				const size_t nr = this->NR;
				size_t j = 0;
				while (j < this->M) {
					Chunk c;
					c.j0 = j;
					std::vector<float> vals;
					while (j < this->M) {
						const State& st = states[j];
						const size_t add = (st.r.Stored() + 4 * nr) * sizeof(float);
						if (c.nj > 0 and (vals.size() + c.tab.size()) * sizeof(float) + add > bytes) {
							break;
						}
						c.tab.resize((c.nj + 1) * 4 * nr, 0);
						const auto& runs = st.r.Runs();
						size_t q = 0;
						for (size_t r = 0; r < nr; ++r) {
							cl_int* e = c.tab.data() + 4 * (c.nj * nr + r);
							e[0] = ToInt(vals.size(), "the values of a chunk of the sparse responses");
							if (q < runs.size() and runs[q].row == r) {
								ToInt(vals.size() + (runs[q].hi - runs[q].lo), "the values of a chunk of the sparse responses");
								e[1] = ToInt(runs[q].lo, "a bin");
								e[2] = ToInt(runs[q].hi, "a bin");
								for (size_t i = runs[q].lo; i < runs[q].hi; ++i) {
									vals.push_back(static_cast<float>(st.r.Values()[runs[q].offset + i - runs[q].lo]));
								}
								++q;
							}
						}
						++c.nj;
						++j;
					}
					if (vals.empty()) {
						vals.push_back(0.0f);
					}
					if (vals.size() > static_cast<size_t>(std::numeric_limits<cl_int>::max())) {
						throw std::runtime_error("OpenCL : a chunk of the sparse responses is too large");
					}
					c.buffer = Buffer(this->Context, CL_MEM_READ_ONLY | CL_MEM_COPY_HOST_PTR, vals.size() * sizeof(float), vals.data(), "uploading the response functions");
					c.table = Buffer(this->Context, CL_MEM_READ_ONLY | CL_MEM_COPY_HOST_PTR, c.tab.size() * sizeof(cl_int), c.tab.data(), "uploading the table of the runs");
					this->Chunks.push_back(std::move(c));
				}
			}
			bool Tiled = false;
			size_t BSb = 16, BTb = 64, LocalTiled = 128, NSplit = 1, TuneSplit = 0;
			Buffer XPart;
			std::string Label;
			std::vector<Chunk> Chunks;
			Buffer BB, BD, BF, BQ, BW, BS, BMu, BIv, BFirst, BLast, BPartial;
			bool Profile = std::getenv("GENBAYES_PROFILE") != nullptr;
			double StageTime[3] = {0.0, 0.0, 0.0};
			/// GENBAYES_PROFILE : the time of the folds' kernels alone, summed over the chunks, and the folds done ; [0] the
			/// one fit's (fold_list or fold_chunk), [1] the batch's (fold_batch_list or fold_batch). By the wall clock with the
			/// queue finished before and after each kernel : OpenCL's event times are not in nanoseconds on every platform
			/// (Apple's M1 gives ticks of 41.67 ns)
			double FoldKernel[2] = {0.0, 0.0};
			size_t FoldCalls[2] = {0, 0};
			std::chrono::steady_clock::time_point KernelStart;

			void StartKernel() {
				if (this->Profile) {
					clFinish(this->Queue);
					this->KernelStart = std::chrono::steady_clock::now();
				}
			}

			void EndKernel(int which) {
				if (this->Profile) {
					clFinish(this->Queue);
					this->FoldKernel[which] += std::chrono::duration<double>(std::chrono::steady_clock::now() - this->KernelStart).count();
				}
			}
			std::chrono::steady_clock::time_point Last;
			/// the batch : its buffers and the host copies its setters fill
			Buffer XD, XB, XF, XQ, XW, XS, XSS, XPartial, XActive;
			std::vector<float> HD, HB, HS, HSS;
	};
#endif

	RLBatch* MakeBatch(RLBackend& backend, int k) {
#ifdef GENBAYES_OPENCL
		auto* o = dynamic_cast<OpenCLBackend*>(&backend);
		if (o == nullptr or k < 2) {
			return nullptr;
		}
		try {
			o->InitBatch(k);
			return o;
		} catch (const std::exception& e) {
			spdlog::warn("{} : the replicas run one by one", e.what());
			return nullptr;
		}
#else
		(void)backend;
		(void)k;
		return nullptr;
#endif
	}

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
				return std::make_unique<OpenCLBackend>(set, pick[static_cast<size_t>(o.index)], o);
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
