#ifndef __COMPASS_BIN_SINGLE_CHANNEL_TRANSLATOR_HPP__
#define __COMPASS_BIN_SINGLE_CHANNEL_TRANSLATOR_HPP__

#include <cstdint>
#include <fstream>
#include <memory>
#include <string>
#include <vector>

#include <boost/container/devector.hpp>

#include "BitDecoder.hpp"
#include "Translator.hpp"

#include "PhysicsData.hpp"

/// CoMPASS binary data with one file per channel, all files of one run.
/// Each channel file is in time order, so the next hit of the run is always the earliest next hit of all channels.
/// Every channel keeps its file open and knows the time of its next hit, the rest of that hit is only read when
/// it belongs to the event.
/// With a size limit CoMPASS splits a channel into NAME.BIN, NAME_1.BIN, NAME_2.BIN, ... Only the first one has the header.
/// The files can be compressed with bzip2 (NAME.BIN.bz2), they are read through pbzip2.
class CompassBinSingleChannelTranslator : public Translator {
public:
	CompassBinSingleChannelTranslator(const std::string&, const std::string&);
	~CompassBinSingleChannelTranslator();
	Translator::TRANSLATORSTATE Parse(boost::container::devector<PhysicsData>&);
	virtual void FinalizeFiles();

private:
	/// one channel of one digitizer with all of its files
	struct ChannelReader {
		ChannelReader();

		std::string name; ///< CH0@DT5730S_14693
		std::vector<std::string> files; ///< in the order they are read
		std::vector<std::uintmax_t> sizes;
		size_t nextfile; ///< index of the file that is opened next
		std::vector<char> buffer; ///< read buffer of a plain file, has to exist as long as input
		std::unique_ptr<std::istream> input; ///< the open file, plain or through pbzip2

		CaenDecoder decoder;
		size_t fixedsize; ///< bytes of a hit after the timestamp and before the samples

		// the next hit, its first 12 bytes are read already
		uint16_t board;
		uint16_t channel;
		uint64_t timestamp; ///< ps

		unsigned long long numhits;
		unsigned long long numbackwards; ///< hits that are earlier than the one before
	};

	void FindChannels();
	bool OpenNextPiece(ChannelReader&);
	/// reads board, channel and timestamp of the next hit, false when the channel has no hit left
	bool ReadNextStart(ChannelReader&);
	/// reads the rest of the hit, false when the file ends inside of it
	bool ReadHit(ChannelReader&, boost::container::devector<PhysicsData>&);
	/// the file ends inside of a hit, after the given bytes of it
	void SkipCutHit(ChannelReader&, std::streamsize);
	void ReportProgress();

	/// true when a is read after b, for a heap with the earliest hit at the front
	static bool IsLater(const ChannelReader*, const ChannelReader*);

	std::vector<std::unique_ptr<ChannelReader>> Channels;
	std::vector<ChannelReader*> Heap; ///< channels with a hit left, the earliest one is at the front

	std::uintmax_t TotalBytes;
	std::uintmax_t BytesRead;
	std::uintmax_t NextReport;
	bool Started;
	bool Finished;
	bool Compressed; ///< a file is read through pbzip2, its size says nothing about the data in it
};

#endif
