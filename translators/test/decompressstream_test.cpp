// Test of DecompressStream : bzip2 files read through pbzip2, compared with the plain data.

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include "DecompressStream.hpp"

namespace {
	int failures = 0;
	const std::filesystem::path folder = "decompressstream_test_files";

	void Check(bool ok, const std::string& what) {
		if (not ok) {
			++failures;
			std::printf("FAIL : %s\n", what.c_str());
		}
	}

	std::string Write(const std::string& name, const std::vector<char>& data) {
		const auto path = (folder / name).string();
		std::ofstream(path, std::ofstream::binary).write(data.data(), data.size());
		return path;
	}

	/// pbzip2 -c file > file.bz2
	std::string Compress(const std::string& path) {
		const std::string command = "'" + Decompress::Program() + "' -kfc '" + path + "' > '" + path + ".bz2'";
		if (std::system(command.c_str()) != 0) {
			throw std::runtime_error("unable to run " + command);
		}
		return path + ".bz2";
	}

	std::vector<char> ReadAll(std::istream& input, size_t chunk) {
		std::vector<char> out;
		std::vector<char> part(chunk);
		while (input.read(part.data(), part.size()) or input.gcount() > 0) {
			out.insert(out.end(), part.begin(), part.begin() + input.gcount());
		}
		return out;
	}
} // namespace

int main() {
	std::filesystem::create_directories(folder);
	std::mt19937 rng(1);
	std::vector<char> data(3000000);
	for (auto& c : data) {
		c = static_cast<char>(rng() % 7); // compressible, like real data
	}
	const auto plain = Write("data.ldf", data);
	const auto bz2 = Compress(plain);

	Check(Decompress::IsCompressed(bz2, Decompress::Mode::Auto), ".bz2 is compressed");
	Check(not Decompress::IsCompressed(plain, Decompress::Mode::Auto), "a plain file is not");
	Check(Decompress::IsCompressed(plain, Decompress::Mode::Bzip2), "bzip2 : every file");
	Check(not Decompress::IsCompressed(bz2, Decompress::Mode::None), "none : no file");
	std::filesystem::copy_file(bz2, folder / "noextension", std::filesystem::copy_options::overwrite_existing);
	Check(Decompress::IsCompressed((folder / "noextension").string(), Decompress::Mode::Auto), "found by the signature BZh");
	Check(Decompress::Uncompressed("a/run-1.ldf.bz2") == "a/run-1.ldf" and Decompress::Uncompressed("run-1.ldf") == "run-1.ldf", "names without .bz2");

	for (size_t chunk : {1000003, 4096, 7}) {
		auto input = Decompress::Open(bz2, Decompress::Mode::Auto);
		Check(ReadAll(*input, chunk) == data, "the same data, read in pieces of " + std::to_string(chunk));
	}
	{
		auto input = Decompress::Open(plain, Decompress::Mode::Auto);
		Check(dynamic_cast<std::ifstream*>(input.get()) != nullptr and ReadAll(*input, 65536) == data, "a plain file is read as a file");
	}
	{
		// across the end of the first buffer : read, step back 8 bytes, read again
		auto input = Decompress::Open(bz2, Decompress::Mode::Auto);
		std::vector<char> part(PipeBuffer::BUFFERSIZE - 3);
		input->read(part.data(), part.size());
		char eight[8];
		input->read(eight, 8);
		input->seekg(-8, std::ios::cur);
		char again[8];
		input->read(again, 8);
		const size_t at = PipeBuffer::BUFFERSIZE - 3;
		Check(std::equal(again, again + 8, data.begin() + at) and std::equal(eight, eight + 8, again), "8 bytes back over a new buffer");
		Check(static_cast<size_t>(input->tellg()) == at + 8, "tellg");
		input->seekg(100000, std::ios::cur);
		input->read(eight, 8);
		Check(std::equal(eight, eight + 8, data.begin() + at + 8 + 100000), "a seek forward");
		input->seekg(-1000, std::ios::cur);
		input->read(eight, 8);
		Check(std::equal(eight, eight + 8, data.begin() + at + 8 + 100000 + 8 - 1000), "back inside of the buffer");
		input->seekg(-static_cast<std::streamoff>(PipeBuffer::BUFFERSIZE + PipeBuffer::PUTBACK), std::ios::cur);
		Check(input->fail(), "a seek back further than kept fails");
	}
	{
		// cut in the middle : the error of pbzip2 comes out at the end of the data
		std::vector<char> compressed;
		{
			std::ifstream in(bz2, std::ifstream::binary);
			compressed.assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
		}
		compressed.resize(compressed.size() / 2);
		const auto cut = Write("cut.ldf.bz2", compressed);
		std::string error;
		try {
			auto input = Decompress::Open(cut, Decompress::Mode::Auto);
			ReadAll(*input, 65536);
		} catch (const std::runtime_error& e) {
			error = e.what();
		}
		Check(error.find("corrupt or cut short") != std::string::npos, "a cut file is an error : " + error);
	}
	{
		// stopping early ends pbzip2 instead of waiting for it
		const auto start = std::chrono::steady_clock::now();
		for (int ii = 0; ii < 5; ++ii) {
			auto input = Decompress::Open(bz2, Decompress::Mode::Auto);
			char ten[10];
			input->read(ten, 10);
		}
		Check(std::chrono::steady_clock::now() - start < std::chrono::seconds(10), "stopping early does not hang");
	}
	{
		// many open at once, read in turns : every one ends (no pipe is kept open by another pbzip2)
		std::vector<std::unique_ptr<std::istream>> inputs;
		for (int ii = 0; ii < 10; ++ii) {
			inputs.push_back(Decompress::Open(bz2, Decompress::Mode::Auto));
		}
		std::vector<std::vector<char>> read(inputs.size());
		bool open = true;
		std::vector<char> part(50000);
		while (open) {
			open = false;
			for (size_t ii = 0; ii < inputs.size(); ++ii) {
				if (inputs[ii]->read(part.data(), part.size()) or inputs[ii]->gcount() > 0) {
					read[ii].insert(read[ii].end(), part.begin(), part.begin() + inputs[ii]->gcount());
					open = true;
				}
			}
		}
		bool same = true;
		for (const auto& r : read) {
			same = same and r == data;
		}
		Check(same, "10 pipes at once");
		for (auto& input : inputs) {
			Decompress::Close(*input);
		}
	}
	std::filesystem::remove_all(folder);
	std::printf("%s (%d failures)\n", failures == 0 ? "PASS" : "FAIL", failures);
	return failures == 0 ? 0 : 1;
}
