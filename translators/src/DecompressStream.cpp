#include "DecompressStream.hpp"

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <stdexcept>

#include <fcntl.h>
#include <signal.h>
#include <spawn.h>
#include <sys/wait.h>
#include <unistd.h>

extern char** environ;

#ifndef GENSCAN_PBZIP2
#error "GENSCAN_PBZIP2 has to be the path of pbzip2, CMake sets it"
#endif

namespace Decompress {
	Mode ParseMode(const std::string& mode) {
		if (mode == "auto") {
			return Mode::Auto;
		} else if (mode == "bzip2") {
			return Mode::Bzip2;
		} else if (mode == "none") {
			return Mode::None;
		}
		throw std::runtime_error("Unknown --decompress " + mode + ", it is auto, bzip2 or none");
	}

	const std::string& Program() {
		static const std::string program = GENSCAN_PBZIP2;
		return program;
	}

	bool IsCompressed(const std::string& path, Mode mode) {
		if (mode != Mode::Auto) {
			return mode == Mode::Bzip2;
		}
		if (std::filesystem::path(path).extension() == ".bz2") {
			return true;
		}
		// BZh and the block size 1 - 9
		char start[4] = {0, 0, 0, 0};
		std::ifstream input(path, std::ifstream::binary);
		input.read(start, sizeof(start));
		return input.gcount() == 4 and start[0] == 'B' and start[1] == 'Z' and start[2] == 'h' and start[3] >= '1' and start[3] <= '9';
	}

	std::string Uncompressed(const std::string& path) {
		std::filesystem::path p(path);
		if (p.extension() == ".bz2") {
			p.replace_extension();
		}
		return p.string();
	}

	std::unique_ptr<std::istream> Open(const std::string& path, Mode mode, std::vector<char>* buffer) {
		if (IsCompressed(path, mode)) {
			return std::make_unique<DecompressStream>(std::vector<std::string>{Program(), "-dc", path}, path);
		}
		auto file = std::make_unique<std::ifstream>();
		if (buffer != nullptr) {
			file->rdbuf()->pubsetbuf(buffer->data(), buffer->size()); // only has an effect before the file is opened
		}
		file->open(path, std::ifstream::binary);
		return file;
	}

	void Close(std::istream& input) {
		if (auto* pipe = dynamic_cast<DecompressStream*>(&input)) {
			pipe->Finish();
		} else if (auto* file = dynamic_cast<std::ifstream*>(&input)) {
			file->close();
		}
	}
} // namespace Decompress

PipeBuffer::PipeBuffer(const std::vector<std::string>& command, const std::string& name)
	: Buffer(PUTBACK + BUFFERSIZE)
	, Name(name)
	, ProgramName(std::filesystem::path(command.front()).filename().string())
	, Pid(-1)
	, Fd(-1)
	, ErrorFd(-1)
	, Start(0)
	, AtEnd(false)
	, Finished(false) {
	int fds[2];
	int errfds[2];
	if (pipe(fds) != 0) {
		throw std::runtime_error("Unable to make a pipe for " + this->Name + " : " + std::strerror(errno));
	}
	if (pipe(errfds) != 0) {
		close(fds[0]);
		close(fds[1]);
		throw std::runtime_error("Unable to make a pipe for " + this->Name + " : " + std::strerror(errno));
	}
	// other programs started later (one per file for some formats) must not keep these pipes open
	for (int fd : {fds[0], fds[1], errfds[0], errfds[1]}) {
		fcntl(fd, F_SETFD, FD_CLOEXEC);
	}
	// its messages are only read at the end : a full pipe drops them instead of stopping the program
	fcntl(errfds[0], F_SETFL, O_NONBLOCK);
	fcntl(errfds[1], F_SETFL, O_NONBLOCK);

	posix_spawn_file_actions_t actions;
	posix_spawn_file_actions_init(&actions);
	posix_spawn_file_actions_adddup2(&actions, fds[1], STDOUT_FILENO); // its output goes into the pipe
	// its messages are kept out of the terminal (stopping it early makes it print some), shown when it fails
	posix_spawn_file_actions_adddup2(&actions, errfds[1], STDERR_FILENO);
	std::vector<char*> argv;
	for (const auto& arg : command) {
		argv.push_back(const_cast<char*>(arg.c_str()));
	}
	argv.push_back(nullptr);
	// the arguments are given one by one, no shell sees the file name
	const int error = posix_spawn(&this->Pid, argv[0], &actions, nullptr, argv.data(), environ);
	posix_spawn_file_actions_destroy(&actions);
	close(fds[1]);
	close(errfds[1]);
	if (error != 0) {
		close(fds[0]);
		close(errfds[0]);
		throw std::runtime_error("Unable to start " + command.front() + " for " + this->Name + " : " + std::strerror(error));
	}
	this->Fd = fds[0];
	this->ErrorFd = errfds[0];
	char* begin = this->Buffer.data() + PUTBACK;
	this->setg(begin, begin, begin);
}

PipeBuffer::~PipeBuffer() {
	try {
		this->Finish();
	} catch (...) {
		// an error is only reported through Finish or the read that reached the end
	}
}

void PipeBuffer::Finish() {
	if (this->Finished) {
		return;
	}
	this->Finished = true;
	close(this->Fd);
	this->Fd = -1;
	if (not this->AtEnd) {
		// stopped before the end : the program is not needed anymore
		kill(this->Pid, SIGTERM);
	}
	int status = 0;
	while (waitpid(this->Pid, &status, 0) < 0 and errno == EINTR) {
	}
	std::string message;
	char part[4096];
	ssize_t n = 0;
	while ((n = read(this->ErrorFd, part, sizeof(part))) > 0) {
		message.append(part, n);
	}
	close(this->ErrorFd);
	this->ErrorFd = -1;
	if (this->AtEnd and not(WIFEXITED(status) and WEXITSTATUS(status) == 0)) {
		const std::string reason = WIFEXITED(status) ? "exit code " + std::to_string(WEXITSTATUS(status)) : "signal " + std::to_string(WTERMSIG(status));
		while (not message.empty() and std::isspace(static_cast<unsigned char>(message.back()))) {
			message.pop_back();
		}
		// one line in the log
		for (size_t at = message.find('\n'); at != std::string::npos; at = message.find('\n', at)) {
			message.replace(at, 1, "; ");
		}
		throw std::runtime_error(this->ProgramName + " failed on " + this->Name + " (" + reason + "), the file is corrupt or cut short" +
		                         (message.empty() ? "" : ", it said : " + message));
	}
}

PipeBuffer::int_type PipeBuffer::underflow() {
	if (this->gptr() < this->egptr()) {
		return traits_type::to_int_type(*this->gptr());
	}
	if (this->AtEnd) {
		return traits_type::eof();
	}
	// keep the last bytes in front of the new ones, for seeks back
	const size_t keep = std::min<size_t>(PUTBACK, this->gptr() - this->eback());
	char* begin = this->Buffer.data() + PUTBACK;
	std::memmove(begin - keep, this->gptr() - keep, keep);
	this->Start += (this->gptr() - this->eback()) - keep;

	ssize_t n = 0;
	do {
		n = read(this->Fd, begin, BUFFERSIZE);
	} while (n < 0 and errno == EINTR);
	if (n <= 0) {
		this->AtEnd = true;
		this->setg(begin - keep, begin, begin);
		this->Finish(); // throws when the program failed
		return traits_type::eof();
	}
	this->setg(begin - keep, begin, begin + n);
	return traits_type::to_int_type(*this->gptr());
}

PipeBuffer::pos_type PipeBuffer::seekoff(off_type off, std::ios_base::seekdir dir, std::ios_base::openmode which) {
	if (dir != std::ios_base::cur or not(which & std::ios_base::in)) {
		return pos_type(off_type(-1));
	}
	if (off < 0) {
		if (-off > this->gptr() - this->eback()) {
			return pos_type(off_type(-1));
		}
		this->gbump(static_cast<int>(off));
	}
	while (off > 0) {
		if (this->gptr() == this->egptr() and traits_type::eq_int_type(this->underflow(), traits_type::eof())) {
			break; // past the end, the next read fails as for a file
		}
		const off_type step = std::min<off_type>(off, this->egptr() - this->gptr());
		this->gbump(static_cast<int>(step));
		off -= step;
	}
	return pos_type(static_cast<off_type>(this->Start + (this->gptr() - this->eback())));
}

PipeBuffer::pos_type PipeBuffer::seekpos(pos_type pos, std::ios_base::openmode which) {
	const off_type now = static_cast<off_type>(this->Start + (this->gptr() - this->eback()));
	return this->seekoff(off_type(pos) - now, std::ios_base::cur, which);
}

DecompressStream::DecompressStream(const std::vector<std::string>& command, const std::string& name)
	: std::istream(nullptr)
	, Pipe(command, name) {
	this->rdbuf(&this->Pipe);
	// an error of the program is thrown in the buffer, this lets it out of read() instead of only setting badbit
	this->exceptions(std::ios::badbit);
}

void DecompressStream::Finish() {
	this->Pipe.Finish();
}
