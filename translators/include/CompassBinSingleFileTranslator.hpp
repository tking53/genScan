#ifndef __COMPASS_BIN_SINGLE_FILE_TRANSLATOR_HPP__
#define __COMPASS_BIN_SINGLE_FILE_TRANSLATOR_HPP__

#include <cstdint>
#include <fstream>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include <boost/container/devector.hpp>

#include "BitDecoder.hpp"
#include "Translator.hpp"

#include "PhysicsData.hpp"

/// CoMPASS binary data with all channels in one file (DataR_run_1.BIN).
/// The hits of one board are in time order, the boards are not in order with each other : CoMPASS writes each
/// spill of a board as it is read out. So every board has a queue of hits, and the earliest first hit of all queues is
/// the next hit of the run once every board that still has hits in the file has one queued (else that board could
/// still have an earlier hit further in the file). A first pass over the files counts the hits of every board, without
/// making PhysicsData, so the boards and the end of each board are known. The queues stay small, a spill is limited by
/// the memory of the digitizer.
/// With a size limit CoMPASS splits the file into NAME.BIN, NAME_1.BIN, NAME_2.BIN, ... Only the first one has the
/// header (0xCAEX), the pieces are read as one file. The files can be compressed with bzip2 (NAME.BIN.bz2), they are read
/// through pbzip2, twice because of the first pass.
/// Limitation : all files of a scan are read as one run, so scan one run at a time. The timestamps of a second run
/// start again near 0, its hits would be merged into the first run (reported as hits out of order, with wrong events
/// around them). A later file that starts with a header is the first file of another run, it gets a warning.
class CompassBinSingleFileTranslator : public Translator {
public:
	CompassBinSingleFileTranslator(const std::string&, const std::string&);
	~CompassBinSingleFileTranslator();
	Translator::TRANSLATORSTATE Parse(boost::container::devector<PhysicsData>&);
	virtual void FinalizeFiles();

private:
	/// the queued hits of one board
	struct BoardQueue {
		BoardQueue(uint16_t);

		uint16_t board;
		boost::container::devector<PhysicsData> hits; ///< in time order
		uint64_t lastread; ///< ps, timestamp of the last hit read
		unsigned long long numhits; ///< in the files, from the first pass
		unsigned long long numread; ///< read in the scan
		unsigned long long numbackwards; ///< hits that are earlier than the hit of the board before them
		unsigned long long numlate; ///< hits that are earlier than a hit of another board that was already used
	};

	/// the first pass : counts the hits of every board
	void CountHits();
	/// opens the first file again, for the first pass and the scan
	void Rewind();
	bool OpenNextPiece();
	/// reads one hit into the queue of its board (with count, only counts it for its board), false when the files are done
	bool ReadHit(bool count = false);
	/// the file ends inside of a hit, after the given bytes of it
	void SkipCutHit(bool quiet, std::streamsize);
	void ReportProgress();

	/// true when the first hit of a is used after the one of b, for a heap with the earliest one at the front
	static bool IsLater(const BoardQueue*, const BoardQueue*);

	std::vector<std::unique_ptr<BoardQueue>> Boards; ///< in the order they were seen
	std::map<uint16_t, BoardQueue*> BoardIndex;
	std::vector<BoardQueue*> Heap; ///< boards with a hit queued, the earliest first hit at the front
	size_t NumWaiting; ///< boards without a hit queued that still have hits in the files

	std::vector<char> Buffer; ///< read buffer of a plain file, has to exist as long as Input
	std::unique_ptr<std::istream> Input; ///< the open file, plain or through pbzip2
	size_t NextFile; ///< index of the file that is opened next
	uint16_t Header;
	CaenDecoder Decoder;
	size_t FixedSize; ///< bytes of a hit after the timestamp and before the samples

	double LastUsed; ///< ns, the time of the last hit given to an event
	std::uintmax_t TotalBytes;
	std::uintmax_t BytesRead;
	std::uintmax_t NextReport;
	bool Started;
	bool EndOfFiles;
	bool Finished;
	bool Warned; ///< about a later file with a header
	bool Compressed; ///< a file is read through pbzip2, its size says nothing about the data in it
};

#endif
