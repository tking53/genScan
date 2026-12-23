#ifndef __DECOMPRESS_STREAM_HPP__
#define __DECOMPRESS_STREAM_HPP__

#include <cstdint>
#include <istream>
#include <memory>
#include <streambuf>
#include <string>
#include <vector>

#include <sys/types.h>

/// Data files compressed with bzip2 (pbzip2) are read without writing them out : pbzip2 -dc runs as a child process
/// and its output is read through a pipe. CMake finds pbzip2, a build without it fails.
namespace Decompress {
	enum class Mode {
		Auto, ///< files that end in .bz2 or start with the bzip2 signature BZh are decompressed
		Bzip2, ///< every file is decompressed
		None ///< no file is decompressed
	};

	/// auto, bzip2 or none
	Mode ParseMode(const std::string&);
	/// the pbzip2 that CMake found
	const std::string& Program();
	/// whether the file is read through pbzip2
	bool IsCompressed(const std::string&, Mode);
	/// the name without .bz2 (run-1.ldf.bz2 -> run-1.ldf), for sorting and messages
	std::string Uncompressed(const std::string&);
	/// the file as a stream : through pbzip2, or a plain file with buffer as its read buffer (when given)
	std::unique_ptr<std::istream> Open(const std::string&, Mode, std::vector<char>* buffer = nullptr);
	/// a plain file is closed, for pbzip2 the exit status is checked (throws when the file was corrupt or cut)
	void Close(std::istream&);
} // namespace Decompress

/// The output of a program, read through a pipe.
/// Seeks relative to the current position work as for a file : forward by reading and dropping the bytes, backward by
/// up to PUTBACK bytes. Errors of the program (a corrupt or cut file) are thrown at the end of its output.
class PipeBuffer : public std::streambuf {
public:
	/// command : the program and its arguments, name : the file, for messages
	PipeBuffer(const std::vector<std::string>& command, const std::string& name);
	~PipeBuffer();
	PipeBuffer(const PipeBuffer&) = delete;
	PipeBuffer& operator=(const PipeBuffer&) = delete;

	/// waits for the program. Throws when it failed after its whole output was read; stopped early it is ended
	void Finish();

	static constexpr size_t PUTBACK = 64;
	static constexpr size_t BUFFERSIZE = 1 << 18;

protected:
	int_type underflow() override;
	pos_type seekoff(off_type, std::ios_base::seekdir, std::ios_base::openmode) override;
	pos_type seekpos(pos_type, std::ios_base::openmode) override;

private:
	std::vector<char> Buffer;
	std::string Name;
	std::string ProgramName;
	pid_t Pid;
	int Fd;
	int ErrorFd; ///< what the program writes to stderr, shown only when it fails
	std::uintmax_t Start; ///< position in the output of the first byte in the buffer
	bool AtEnd; ///< the whole output was read
	bool Finished;
};

/// std::istream over a PipeBuffer. Errors of the program are thrown out of read()
class DecompressStream : public std::istream {
public:
	DecompressStream(const std::vector<std::string>& command, const std::string& name);
	void Finish();

private:
	PipeBuffer Pipe;
};

#endif
