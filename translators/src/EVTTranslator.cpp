#include <stdexcept>
#include <utility>

#include "BitDecoder.hpp"
#include "EVTTranslator.hpp"
#include "Translator.hpp"

EVTTranslator::EVTTranslator(const std::string& log, const std::string& translatorname)
	: Translator(log, translatorname) {
	this->CurrEVTBuiltInfo = {.rib_size = 0, .ri_size = 0, .ri_type = 0};
	this->PrevTimeStamp = 0;
	this->LastReadEvtWithin = true;
	this->ReadBuffer.resize(1024 * 1024);
}

EVTTranslator::~EVTTranslator() {
	if (not this->Leftovers.empty()) {
		this->console->error("Still have data left in the queue");
	}
}

bool EVTTranslator::OpenNextFile() {
	const bool opened = Translator::OpenNextFile();
	if (opened and dynamic_cast<std::ifstream*>(this->CurrentFile.get()) != nullptr) {
		// a plain file : has to be set again for every file, libc++ falls back to a tiny buffer once a file has been closed
		// (a file read through pbzip2 has its own buffer)
		this->CurrentFile->rdbuf()->pubsetbuf(this->ReadBuffer.data(), this->ReadBuffer.size());
	}
	return opened;
}

Translator::TRANSLATORSTATE EVTTranslator::Parse(boost::container::devector<PhysicsData>& RawEvents) {
	if (this->FinishedCurrentFile) {
		if (not this->OpenNextFile()) {
			return Translator::TRANSLATORSTATE::COMPLETE;
		}
	}
	do {
		if (not this->Leftovers.empty()) {
			// this->console->info("leftovers push size of rawevts {}, leftovers {}",RawEvents.size(),this->Leftovers.size());
			RawEvents.push_back(std::move(this->Leftovers.back()));
			this->Leftovers.pop_back();
			const auto& evt = RawEvents.back();
			// make sure correlator is clear
			this->correlator->Clear();
			this->LastReadEvtWithin = this->correlator->IsWithinCorrelationWindow(evt.GetTimeStamp(), evt.GetCrate(), evt.GetModule(), evt.GetChannel());
		}
		if (this->ReadHeader(RawEvents) != -1) {
			this->ReadFull(RawEvents);
#ifdef TRANSLATOR_DEBUG
			this->console->debug("{}", RawEvents.back());
#endif
			if (not this->LastReadEvtWithin) {
				// this->console->info("raw push size of rawevts {}, leftovers {}",RawEvents.size(),this->Leftovers.size());
				this->Leftovers.push_back(std::move(RawEvents.back()));
				RawEvents.pop_back();
				// this->correlator->Pop();
				this->correlator->Clear();
			}
		}
		if (this->CurrentFile->eof() or not this->CurrentFile->good()) {
			if (not this->OpenNextFile()) {
				return Translator::TRANSLATORSTATE::COMPLETE;
			}
		}
	} while (this->LastReadEvtWithin);
	// Clear for now
	this->LastReadEvtWithin = true;
	return Translator::TRANSLATORSTATE::PARSING;
}

int EVTTranslator::ReadFull(boost::container::devector<PhysicsData>& RawEvents) {
#ifdef TRANSLATOR_DEBUG
	this->console->debug("{}:{}:{}", this->CurrHeaderLength, this->CurrTraceLength, RawEvents.size());
	this->correlator->DumpSelf();
#endif
	if (this->CurrHeaderLength > 4) {
		if (!this->CurrentFile->read(reinterpret_cast<char*>(&otherWords), (this->CurrHeaderLength - 4) * 4)) {
			return -1;
		}
		this->CurrDecoder->DecodeOtherWords(otherWords, &(RawEvents.back()));
	}

	if ((RawEvents.back().GetEventLength() - this->CurrHeaderLength) != 0) {
		RawEvents.back().SetRawTraceLength(this->CurrTraceLength);
		if (!(this->CurrentFile->read(reinterpret_cast<char*>(&(RawEvents.back().GetRawTraceData()[0])), (this->CurrTraceLength) * 2))) {
			return -1;
		}
	}

	return 0;
}

int EVTTranslator::ReadHeader(boost::container::devector<PhysicsData>& RawEvents) {
	if (this->FindNextFragment() < 0) {
		return -1;
	}
	if (!this->CurrentFile->read(reinterpret_cast<char*>(&firstWords), sizeof(int) * 4)) {
		return -1;
	}
	// decode the header
	uint32_t ChannelNumber = PIXIE::ChannelNumberMask(firstWords[0]);
	uint32_t ModuleNumber = (PIXIE::ModuleNumberMask(firstWords[0])) - 2;
	uint32_t CrateNumber = PIXIE::CrateNumberMask(firstWords[0]);
	this->CurrHeaderLength = PIXIE::HeaderLengthMask(firstWords[0]);
	uint32_t FinishCode = (PIXIE::FinishCodeMask(firstWords[0]) != 0);

	try {
		this->CurrDecoder = CMap->GetXiaDecoder(CrateNumber, ModuleNumber);
	} catch (const boost::container::out_of_range& e) {
		this->console->error("Ill formed config file, Crate : {} Board : {} does not exist. The next message is what boost reports", CrateNumber, ModuleNumber);
		throw std::runtime_error(e.what());
	}
	uint32_t TimeStampLow;
	uint32_t TimeStampHigh;
	uint32_t EventEnergy;
	bool OutOfRange;
	uint32_t EventLength;

	this->CurrDecoder->DecodeFirstWords(firstWords, EventLength, TimeStampLow, TimeStampHigh, EventEnergy, CurrTraceLength, OutOfRange);

	uint64_t TimeStamp = static_cast<uint64_t>(TimeStampHigh);
	TimeStamp = TimeStamp << 32;
	TimeStamp += TimeStampLow;
	double TimeStampInNS = TimeStamp * (this->CMap->GetModuleClockTicksToNS(CrateNumber, ModuleNumber));

	// note that this assumes that this isn't one of the weird firmwares where this is in wordzero
	// need to ask Toby if we actually still use those firmware versions anywhere we would want to scan this or if we should support
	// them anymore

	// this->LastReadEvtWithin = this->correlator->IsWithinCorrelationWindow(TimeStampInNS,CrateNumber,ModuleNumber,ChannelNumber);
	// built directly in the list, a temporary PhysicsData would have to be moved in
	RawEvents.emplace_back(CurrHeaderLength, EventLength, CrateNumber, ModuleNumber, ChannelNumber,
					this->CMap->GetGlobalBoardID(CrateNumber, ModuleNumber),
					this->CMap->GetGlobalChanID(CrateNumber, ModuleNumber, ChannelNumber),
					EventEnergy, TimeStamp);
	RawEvents.back().SetPileup(FinishCode);
	RawEvents.back().SetSaturation(OutOfRange);

	// word2 has CFD things
	double CFDTimeStampInNS = this->CurrDecoder->DecodeCFDParams(firstWords, TimeStamp, RawEvents.back());

#ifdef TRANSLATOR_DEBUG
	this->console->debug("TS : {}, TS(ns) : {}, CFDTS(ns) : {}", TimeStamp, TimeStampInNS, CFDTimeStampInNS);
#endif
	// always use the cfd based TimeStampInNS to event build, it is the same other if nothing is set
	RawEvents.back().SetTimeStamp(TimeStampInNS);
	RawEvents.back().SetCFDTimeStamp(CFDTimeStampInNS);

	if (TimeStamp < this->PrevTimeStamp) {
		this->console->critical("Timestamp out of order from Cra:Mod:Cha {}:{}:{}, current TS : {}, previous TS : {}", CrateNumber, ModuleNumber, ChannelNumber, TimeStamp, this->PrevTimeStamp);
	}
	this->PrevTimeStamp = TimeStamp;

	this->LastReadEvtWithin = this->correlator->IsWithinCorrelationWindow(RawEvents.back().GetTimeStamp(), CrateNumber, ModuleNumber, ChannelNumber);

	return 0;
}

int EVTTranslator::ReadRingItemHeader() {
	if (!this->CurrentFile->read(reinterpret_cast<char*>(&CurrEVTBuiltInfo.ri_size), sizeof(int))) {
		return -1;
	}
	if (!this->CurrentFile->read(reinterpret_cast<char*>(&CurrEVTBuiltInfo.ri_type), sizeof(int))) {
		return -1;
	}
#ifdef TRANSLATOR_DEBUG
	if (CurrEVTBuiltInfo.ri_type != 30) {
		switch (CurrEVTBuiltInfo.ri_type) {
		case 1:
			this->console->info("====================BEGIN RUN====================");
			break;
		case 2:
			this->console->info("=====================END RUN=====================");
			break;
		case 3:
			this->console->info("====================PAUSE RUN====================");
			break;
		case 4:
			this->console->info("===================RESUME RUN====================");
			break;
		case 11:
			this->console->info("==============MONITORED VARIABLES================");
			break;
		case 12:
			this->console->info("===================RING FORMAT===================");
			break;
		case 20:
			this->console->info("==================SCALARS FOUND==================");
			break;
		case 31:
			this->console->info("===============PHYSICS EVENT COUNT===============");
			break;
		case 40:
			this->console->info("===================EVB FRAGMENT==================");
			break;
		case 41:
			this->console->info("===============EVB UNKNOWN PAYLOAD===============");
			break;
		case 42:
			this->console->info("==================EVB GLOM INFO==================");
			break;
		case 32768:
			this->console->info("===============FIRST USER ITEM CODE==============");
			break;
		default:
			this->console->critical("UNHANDLED RING ITEM TYPE : {}", CurrEVTBuiltInfo.ri_type);
			break;
		}
	}
#endif
	return CurrEVTBuiltInfo.ri_type;
}

int EVTTranslator::ReadRingItemBodyHeader() {
	uint32_t ribh_size;
	uint64_t ribh_ts;
	uint32_t ribh_sid;
	uint32_t ribh_bt;
	if (!this->CurrentFile->read(reinterpret_cast<char*>(&ribh_size), sizeof(int))) {
		return -1;
	}
	if (!this->CurrentFile->read(reinterpret_cast<char*>(&ribh_ts), sizeof(uint64_t))) {
		return -1;
	}
	if (!this->CurrentFile->read(reinterpret_cast<char*>(&ribh_sid), sizeof(int))) {
		return -1;
	}
	if (!this->CurrentFile->read(reinterpret_cast<char*>(&ribh_bt), sizeof(int))) {
		return -1;
	}
	return ribh_size;
}

int EVTTranslator::ReadRingItemBody() {
	if (!this->CurrentFile->read(reinterpret_cast<char*>(&CurrEVTBuiltInfo.rib_size), sizeof(int))) {
		return -1;
	}
	CurrEVTBuiltInfo.rib_size -= 4;
	return CurrEVTBuiltInfo.rib_size;
}

int EVTTranslator::FindNextFragment() {
	if (CurrEVTBuiltInfo.rib_size > 0) {
		return this->ReadNextFragment();
	}
	while (true) {
		int type = this->ReadRingItemHeader();
		if (type == -1) {
			return -1;
		}
		if (type != 30) {
			this->CurrentFile->seekg(CurrEVTBuiltInfo.ri_size - 8, this->CurrentFile->cur);
			// this->CurrentFile->seekg(CurrEVTBuiltInfo.ri_size-8,std::ios::cur);
			continue;
		}
		int ribh_size = this->ReadRingItemBodyHeader();
		if (ribh_size < 0) {
			return ribh_size;
		}
		this->ReadRingItemBody();
		if (CurrEVTBuiltInfo.rib_size < 0) {
			return CurrEVTBuiltInfo.rib_size;
		}
		return this->ReadNextFragment();
	}
}

int EVTTranslator::ReadNextFragment() {
	if (CurrEVTBuiltInfo.rib_size > 48) {
		// read and ignore these bytes, a seekg here would throw away the read buffer for every hit
		char skipped[48];
		if (!this->CurrentFile->read(skipped, sizeof(skipped))) {
			return -1;
		}
		uint32_t frag_size;
		uint32_t dev_info;
		if (!this->CurrentFile->read(reinterpret_cast<char*>(&frag_size), sizeof(int))) {
			return -1;
		}
		if (!this->CurrentFile->read(reinterpret_cast<char*>(&dev_info), sizeof(int))) {
			return -1;
		}
		CurrEVTBuiltInfo.rib_size -= (48 + frag_size * 2);
		if (CurrEVTBuiltInfo.rib_size < 0) {
			this->console->error("NAVIGATION THROUGH RING BUFFER BROKEN");
			return -1;
		}
	} else if (CurrEVTBuiltInfo.rib_size < 48) {
		this->console->info("Remaining Data : ");
		int rib_tmp = CurrEVTBuiltInfo.rib_size;
		int data;
		while (rib_tmp > 0) {
			this->CurrentFile->read(reinterpret_cast<char*>(&data), sizeof(int));
			this->console->info("{}", data);
			rib_tmp -= 4;
		}
	} else {
		this->console->warn("EVTTranslator::ReadNextFragment() called when CurrEVTBuiltInfo.rib_size == 0");
	}
	return CurrEVTBuiltInfo.rib_size;
}
