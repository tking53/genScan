#include "PidProcessor.hpp"
#include "CutManager.hpp"
#include "EventSummary.hpp"
#include "HistogramManager.hpp"
#include <TTree.h>
#include <algorithm>
#include <limits>
#include <stdexcept>
#include <string>

PidProcessor::PidProcessor(const std::string& log)
	: Processor(log, "PidProcessor", {"pid"}) {
	this->h1dsettings = {
		{1, {10000, -1000, 1000}},
		{2, {10000, -1000, 1000}},
		{3, {10000, -1000, 1000}},
		{4, {10000, -1000, 1000}},
		{5, {10000, -1000, 1000}},
		{6, {10000, -1000, 1000}},
		{7, {10000, -1000, 1000}},
		{8, {10000, -1000, 1000}},

		// Start FP2 based plots
		{101, {10000, -1000, 1000}},
		{102, {10000, -1000, 1000}},
		{103, {10000, -1000, 1000}},
		{104, {10000, -1000, 1000}},
		{105, {10000, -1000, 1000}},
		{106, {10000, -1000, 1000}},
		{107, {10000, -1000, 1000}},
		{108, {10000, -1000, 1000}},

		// DB3 PPAC0
		{300, {2000, -1000, 1000}},
		{301, {2000, -1000, 1000}},

		// DB3 PPAC1
		{310, {2000, -1000, 1000}},
		{311, {2000, -1000, 1000}},

		// DB4 PPAC0
		{400, {2000, -1000, 1000}},
		{401, {2000, -1000, 1000}},

		// DB4 PPAC1
		{410, {2000, -1000, 1000}},
		{411, {2000, -1000, 1000}},

		// DB5 PPAC0
		{500, {2000, -1000, 1000}},
		{501, {2000, -1000, 1000}},

		// DB5 PPAC1
		{510, {2000, -1000, 1000}},
		{511, {2000, -1000, 1000}},

		// rate of each ion
		{9000, {65536, 0, 65536}},
		{9001, {2048, 0, 2048}},
		{9002, {256, 0, 256}}};

	this->h2dsettings = {
		{9, {2000, -1000, 1000, 2000, 0, 16000}},
		{10, {2000, -1000, 1000, 2000, 0, 16000}},
		{11, {2000, -1000, 1000, 2000, 0, 16000}},
		{12, {2000, -1000, 1000, 2000, 0, 16000}},
		{13, {2000, -1000, 1000, 2000, 0, 16000}},
		{14, {2000, -1000, 1000, 2000, 0, 16000}},
		{15, {2000, -1000, 1000, 2000, 0, 16000}},
		{16, {2000, -1000, 1000, 2000, 0, 16000}},
		{17, {2000, -1000, 1000, 2000, 0, 16000}},
		{18, {2000, -1000, 1000, 2000, 0, 16000}},
		{19, {2000, -1000, 1000, 2000, 0, 16000}},
		{20, {2000, -1000, 1000, 2000, 0, 16000}},
		{21, {2000, -1000, 1000, 2000, 0, 16000}},
		{22, {2000, -1000, 1000, 2000, 0, 16000}},
		{23, {2000, -1000, 1000, 2000, 0, 16000}},
		{24, {2000, -1000, 1000, 2000, 0, 16000}},
		{25, {2000, -1000, 1000, 2000, 0, 16000}},
		{26, {2000, -1000, 1000, 2000, 0, 16000}},
		{27, {2000, -1000, 1000, 2000, 0, 16000}},
		{28, {2000, -1000, 1000, 2000, 0, 16000}},

		// Start FP2 based plots
		{109, {2000, -1000, 1000, 2000, 0, 16000}},
		{110, {2000, -1000, 1000, 2000, 0, 16000}},
		{111, {2000, -1000, 1000, 2000, 0, 16000}},
		{112, {2000, -1000, 1000, 2000, 0, 16000}},
		{113, {2000, -1000, 1000, 2000, 0, 16000}},
		{114, {2000, -1000, 1000, 2000, 0, 16000}},
		{115, {2000, -1000, 1000, 2000, 0, 16000}},
		{116, {2000, -1000, 1000, 2000, 0, 16000}},
		{117, {2000, -1000, 1000, 2000, 0, 16000}},
		{118, {2000, -1000, 1000, 2000, 0, 16000}},
		{119, {2000, -1000, 1000, 2000, 0, 16000}},
		{120, {2000, -1000, 1000, 2000, 0, 16000}},
		{121, {2000, -1000, 1000, 2000, 0, 16000}},
		{122, {2000, -1000, 1000, 2000, 0, 16000}},
		{123, {2000, -1000, 1000, 2000, 0, 16000}},
		{124, {2000, -1000, 1000, 2000, 0, 16000}},
		{125, {2000, -1000, 1000, 2000, 0, 16000}},
		{126, {2000, -1000, 1000, 2000, 0, 16000}},
		{127, {2000, -1000, 1000, 2000, 0, 16000}},
		{128, {2000, -1000, 1000, 2000, 0, 16000}},

		// Start Pin vs Pin plots
		{200, {2000, 0, 16000, 2000, 0, 16000}},
		{201, {2000, 0, 16000, 2000, 0, 16000}},
		{202, {2000, 0, 16000, 2000, 0, 16000}},
		{203, {2000, 0, 16000, 2000, 0, 16000}},
		{204, {2000, 0, 16000, 2000, 0, 16000}},
		{205, {2000, 0, 16000, 2000, 0, 16000}},

		// DB3 PPAC0 Image
		{3000, {2000, -1000, 1000, 2000, -1000, 1000}},

		// DB3 PPAC1 Image
		{3010, {2000, -1000, 1000, 2000, -1000, 1000}},

		// DB4 PPAC0 Image
		{4000, {2000, -1000, 1000, 2000, -1000, 1000}},

		// DB3 PPAC1 Image
		{4010, {2000, -1000, 1000, 2000, -1000, 1000}},

		// DB5 PPAC0 Image
		{5000, {2000, -1000, 1000, 2000, -1000, 1000}},

		// DB3 PPAC1 Image
		{5010, {2000, -1000, 1000, 2000, -1000, 1000}}

	};

	this->fp1Tofs = std::vector<double>(10, std::numeric_limits<double>::max());
	this->fp2Tofs = std::vector<double>(10, std::numeric_limits<double>::max());
}

[[maybe_unused]] bool PidProcessor::PreProcess(EventHistoryManager* eventhistory, [[maybe_unused]] PLOTS::PlotRegistry* hismanager, [[maybe_unused]] CUTS::CutRegistry* cutmanager) {
	Processor::PreProcess();
	auto summary = eventhistory->GetCurrentEventSummary();
	summary->GetDetectorSummary(this->AllDefaultRegex["pid"], this->SummaryData);

	for (const auto& evt : this->SummaryData) {
		const auto& group = evt->GetGroup();
		const auto& subtype = evt->GetSubType();

		// Skip all events from VANDLE crate.
		// This are all duplicated channels. Will think of a clever way to handle if they become needed.
		if (evt->GetCrate() == 0 and not evt->HasTag("tas")) {
			continue;
		}

		/*pid:ppac:0:db3:left*/

		if (subtype.compare("scint") == 0) {
			this->currDETSUBTYPE = DETSUBTYPE::SCINT;
		} else if (subtype.compare("ppac") == 0 && group.compare("0") == 0) {
			this->currDETSUBTYPE = DETSUBTYPE::PPAC0;
		} else if (subtype.compare("ppac") == 0 && group.compare("1") == 0) {
			this->currDETSUBTYPE = DETSUBTYPE::PPAC1;
		} else if (subtype.compare("pin") == 0 && group.compare("1") == 0) {
			this->currDETSUBTYPE = DETSUBTYPE::PIN1;
		} else if (subtype.compare("pin") == 0 && group.compare("2") == 0) {
			this->currDETSUBTYPE = DETSUBTYPE::PIN2;
		} else if (subtype.compare("pin") == 0 && group.compare("3") == 0) {
			this->currDETSUBTYPE = DETSUBTYPE::PIN3;
		} else if (subtype.compare("pin") == 0 && group.compare("4") == 0) {
			this->currDETSUBTYPE = DETSUBTYPE::PIN4;
		}

		if (evt->HasTag("db3")) {
			this->currBOXID = BOXID::DB3;
		} else if (evt->HasTag("db4")) {
			this->currBOXID = BOXID::DB4;
		} else if (evt->HasTag("db5")) {
			this->currBOXID = BOXID::DB5;
		} else if (evt->HasTag("fp1")) {
			this->currBOXID = BOXID::FP1;
		} else if (evt->HasTag("fp2")) {
			this->currBOXID = BOXID::FP2;
		}

		if (evt->HasTag("up")) {
			this->currDETPOSITION = DETPOSITION::UP;
		} else if (evt->HasTag("down")) {
			this->currDETPOSITION = DETPOSITION::DOWN;
		} else if (evt->HasTag("left")) {
			this->currDETPOSITION = DETPOSITION::LEFT;
		} else if (evt->HasTag("right")) {
			this->currDETPOSITION = DETPOSITION::RIGHT;
		} else if (evt->HasTag("anode")) {
			this->currDETPOSITION = DETPOSITION::ANODE;
		}

		if (this->currBOXID == BOXID::DB3 && this->currDETSUBTYPE == DETSUBTYPE::SCINT && this->currDETPOSITION == DETPOSITION::LEFT) {
			FillStruct(evt, db3.scint.left);
		} else if (this->currBOXID == BOXID::DB3 && this->currDETSUBTYPE == DETSUBTYPE::SCINT && this->currDETPOSITION == DETPOSITION::RIGHT) {
			FillStruct(evt, db3.scint.right);
		}
		// Start DB3:PPAC0
		else if (this->currBOXID == BOXID::DB3 && this->currDETSUBTYPE == DETSUBTYPE::PPAC0 && this->currDETPOSITION == DETPOSITION::ANODE) {
			FillStruct(evt, db3.ppac0.anode);
		} else if (this->currBOXID == BOXID::DB3 && this->currDETSUBTYPE == DETSUBTYPE::PPAC0 && this->currDETPOSITION == DETPOSITION::UP) {
			FillStruct(evt, db3.ppac0.up);
		} else if (this->currBOXID == BOXID::DB3 && this->currDETSUBTYPE == DETSUBTYPE::PPAC0 && this->currDETPOSITION == DETPOSITION::DOWN) {
			FillStruct(evt, db3.ppac0.down);
		} else if (this->currBOXID == BOXID::DB3 && this->currDETSUBTYPE == DETSUBTYPE::PPAC0 && this->currDETPOSITION == DETPOSITION::LEFT) {
			FillStruct(evt, db3.ppac0.left);
		} else if (this->currBOXID == BOXID::DB3 && this->currDETSUBTYPE == DETSUBTYPE::PPAC0 && this->currDETPOSITION == DETPOSITION::RIGHT) {
			FillStruct(evt, db3.ppac0.right);
		}
		// Start DB3:PPAC1
		else if (this->currBOXID == BOXID::DB3 && this->currDETSUBTYPE == DETSUBTYPE::PPAC1 && this->currDETPOSITION == DETPOSITION::ANODE) {
			FillStruct(evt, db3.ppac1.anode);
		} else if (this->currBOXID == BOXID::DB3 && this->currDETSUBTYPE == DETSUBTYPE::PPAC1 && this->currDETPOSITION == DETPOSITION::UP) {
			FillStruct(evt, db3.ppac1.up);
		} else if (this->currBOXID == BOXID::DB3 && this->currDETSUBTYPE == DETSUBTYPE::PPAC1 && this->currDETPOSITION == DETPOSITION::DOWN) {
			FillStruct(evt, db3.ppac1.down);
		} else if (this->currBOXID == BOXID::DB3 && this->currDETSUBTYPE == DETSUBTYPE::PPAC1 && this->currDETPOSITION == DETPOSITION::LEFT) {
			FillStruct(evt, db3.ppac1.left);
		} else if (this->currBOXID == BOXID::DB3 && this->currDETSUBTYPE == DETSUBTYPE::PPAC1 && this->currDETPOSITION == DETPOSITION::RIGHT) {
			FillStruct(evt, db3.ppac1.right);
		}
		// Start DB4:PPAC0
		else if (this->currBOXID == BOXID::DB4 && this->currDETSUBTYPE == DETSUBTYPE::PPAC0 && this->currDETPOSITION == DETPOSITION::ANODE) {
			FillStruct(evt, db4.ppac0.anode);
		} else if (this->currBOXID == BOXID::DB4 && this->currDETSUBTYPE == DETSUBTYPE::PPAC0 && this->currDETPOSITION == DETPOSITION::UP) {
			FillStruct(evt, db4.ppac0.up);
		} else if (this->currBOXID == BOXID::DB4 && this->currDETSUBTYPE == DETSUBTYPE::PPAC0 && this->currDETPOSITION == DETPOSITION::DOWN) {
			FillStruct(evt, db4.ppac0.down);
		} else if (this->currBOXID == BOXID::DB4 && this->currDETSUBTYPE == DETSUBTYPE::PPAC0 && this->currDETPOSITION == DETPOSITION::LEFT) {
			FillStruct(evt, db4.ppac0.left);
		} else if (this->currBOXID == BOXID::DB4 && this->currDETSUBTYPE == DETSUBTYPE::PPAC0 && this->currDETPOSITION == DETPOSITION::RIGHT) {
			FillStruct(evt, db4.ppac0.right);
		}
		// Start DB4:PPAC1 (Generally unused in the FDSi but here for completeness if it ends up being needed at some point)
		else if (this->currBOXID == BOXID::DB4 && this->currDETSUBTYPE == DETSUBTYPE::PPAC1 && this->currDETPOSITION == DETPOSITION::ANODE) [[unlikely]] {
			FillStruct(evt, db4.ppac1.anode);
		} else if (this->currBOXID == BOXID::DB4 && this->currDETSUBTYPE == DETSUBTYPE::PPAC1 && this->currDETPOSITION == DETPOSITION::UP) [[unlikely]] {
			FillStruct(evt, db4.ppac1.up);
		} else if (this->currBOXID == BOXID::DB4 && this->currDETSUBTYPE == DETSUBTYPE::PPAC1 && this->currDETPOSITION == DETPOSITION::DOWN) [[unlikely]] {
			FillStruct(evt, db4.ppac1.down);
		} else if (this->currBOXID == BOXID::DB4 && this->currDETSUBTYPE == DETSUBTYPE::PPAC1 && this->currDETPOSITION == DETPOSITION::LEFT) [[unlikely]] {
			FillStruct(evt, db4.ppac1.left);
		} else if (this->currBOXID == BOXID::DB4 && this->currDETSUBTYPE == DETSUBTYPE::PPAC1 && this->currDETPOSITION == DETPOSITION::RIGHT) [[unlikely]] {
			FillStruct(evt, db4.ppac1.right);
		}
		// Start DB5:SCINT
		else if (this->currBOXID == BOXID::DB5 && this->currDETSUBTYPE == DETSUBTYPE::SCINT && this->currDETPOSITION == DETPOSITION::RIGHT) {
			FillStruct(evt, db5.scint.right);
		}
		// Start DB5:PPAC0
		else if (this->currBOXID == BOXID::DB5 && this->currDETSUBTYPE == DETSUBTYPE::PPAC0 && this->currDETPOSITION == DETPOSITION::ANODE) {
			FillStruct(evt, db5.ppac0.anode);
		} else if (this->currBOXID == BOXID::DB5 && this->currDETSUBTYPE == DETSUBTYPE::PPAC0 && this->currDETPOSITION == DETPOSITION::UP) {
			FillStruct(evt, db5.ppac0.up);
		} else if (this->currBOXID == BOXID::DB5 && this->currDETSUBTYPE == DETSUBTYPE::PPAC0 && this->currDETPOSITION == DETPOSITION::DOWN) {
			FillStruct(evt, db5.ppac0.down);
		} else if (this->currBOXID == BOXID::DB5 && this->currDETSUBTYPE == DETSUBTYPE::PPAC0 && this->currDETPOSITION == DETPOSITION::LEFT) {
			FillStruct(evt, db5.ppac0.left);
		} else if (this->currBOXID == BOXID::DB5 && this->currDETSUBTYPE == DETSUBTYPE::PPAC0 && this->currDETPOSITION == DETPOSITION::RIGHT) {
			FillStruct(evt, db5.ppac0.right);
		}
		// Start DB5:PPAC1
		else if (this->currBOXID == BOXID::DB5 && this->currDETSUBTYPE == DETSUBTYPE::PPAC1 && this->currDETPOSITION == DETPOSITION::ANODE) {
			FillStruct(evt, db5.ppac1.anode);
		} else if (this->currBOXID == BOXID::DB5 && this->currDETSUBTYPE == DETSUBTYPE::PPAC1 && this->currDETPOSITION == DETPOSITION::UP) {
			FillStruct(evt, db5.ppac1.up);
		} else if (this->currBOXID == BOXID::DB5 && this->currDETSUBTYPE == DETSUBTYPE::PPAC1 && this->currDETPOSITION == DETPOSITION::DOWN) {
			FillStruct(evt, db5.ppac1.down);
		} else if (this->currBOXID == BOXID::DB5 && this->currDETSUBTYPE == DETSUBTYPE::PPAC1 && this->currDETPOSITION == DETPOSITION::LEFT) {
			FillStruct(evt, db5.ppac1.left);
		} else if (this->currBOXID == BOXID::DB5 && this->currDETSUBTYPE == DETSUBTYPE::PPAC1 && this->currDETPOSITION == DETPOSITION::RIGHT) {
			FillStruct(evt, db5.ppac1.right);
		}
		// Start FP1
		else if (this->currBOXID == BOXID::FP1 && this->currDETSUBTYPE == DETSUBTYPE::SCINT && this->currDETPOSITION == DETPOSITION::LEFT) {
			FillStruct(evt, fp1.xplas[0]);
		} else if (this->currBOXID == BOXID::FP1 && this->currDETSUBTYPE == DETSUBTYPE::SCINT && this->currDETPOSITION == DETPOSITION::RIGHT) {
			FillStruct(evt, fp1.xplas[1]);
		} else if (this->currBOXID == BOXID::FP1 && this->currDETSUBTYPE == DETSUBTYPE::SCINT && this->currDETPOSITION == DETPOSITION::UP) {
			FillStruct(evt, fp1.xplas[2]);
		} else if (this->currBOXID == BOXID::FP1 && this->currDETSUBTYPE == DETSUBTYPE::SCINT && this->currDETPOSITION == DETPOSITION::DOWN) {
			FillStruct(evt, fp1.xplas[3]);
		} else if (this->currBOXID == BOXID::FP1 && this->currDETSUBTYPE == DETSUBTYPE::PIN1) {
			FillStruct(evt, fp1.pin[0]);
		} else if (this->currBOXID == BOXID::FP1 && this->currDETSUBTYPE == DETSUBTYPE::PIN2) {
			FillStruct(evt, fp1.pin[1]);
		} else if (this->currBOXID == BOXID::FP1 && this->currDETSUBTYPE == DETSUBTYPE::PIN3) {
			FillStruct(evt, fp1.pin[2]);
		} else if (this->currBOXID == BOXID::FP1 && this->currDETSUBTYPE == DETSUBTYPE::PIN4) {
			FillStruct(evt, fp1.pin[3]);
		}
		// Start FP2
		else if (this->currBOXID == BOXID::FP2 && this->currDETSUBTYPE == DETSUBTYPE::SCINT && this->currDETPOSITION == DETPOSITION::LEFT) {
			FillStruct(evt, fp2.xplas[0]);
		} else if (this->currBOXID == BOXID::FP2 && this->currDETSUBTYPE == DETSUBTYPE::SCINT && this->currDETPOSITION == DETPOSITION::RIGHT) {
			FillStruct(evt, fp2.xplas[1]);
		} else if (this->currBOXID == BOXID::FP2 && this->currDETSUBTYPE == DETSUBTYPE::SCINT && this->currDETPOSITION == DETPOSITION::UP) {
			FillStruct(evt, fp2.xplas[2]);
		} else if (this->currBOXID == BOXID::FP2 && this->currDETSUBTYPE == DETSUBTYPE::SCINT && this->currDETPOSITION == DETPOSITION::DOWN) {
			FillStruct(evt, fp2.xplas[3]);
		} else if (this->currBOXID == BOXID::FP2 && this->currDETSUBTYPE == DETSUBTYPE::PIN1) {
			FillStruct(evt, fp2.pin[0]);
		} else if (this->currBOXID == BOXID::FP2 && this->currDETSUBTYPE == DETSUBTYPE::PIN2) {
			FillStruct(evt, fp2.pin[1]);
		} else if (this->currBOXID == BOXID::FP2 && this->currDETSUBTYPE == DETSUBTYPE::PIN3) {
			FillStruct(evt, fp2.pin[2]);
		} else if (this->currBOXID == BOXID::FP2 && this->currDETSUBTYPE == DETSUBTYPE::PIN4) {
			FillStruct(evt, fp2.pin[3]);
		} else {
			continue;
		}
	};

	db3.ppac0.xpos = this->CalcPPACPosition(db3.ppac0.left.time, db3.ppac0.right.time);
	db3.ppac0.ypos = this->CalcPPACPosition(db3.ppac0.up.time, db3.ppac0.down.time);

	db3.ppac1.xpos = this->CalcPPACPosition(db3.ppac1.left.time, db3.ppac1.right.time);
	db3.ppac1.ypos = this->CalcPPACPosition(db3.ppac1.up.time, db3.ppac1.down.time);

	db4.ppac0.xpos = this->CalcPPACPosition(db4.ppac0.left.time, db4.ppac0.right.time);
	db4.ppac0.ypos = this->CalcPPACPosition(db4.ppac0.up.time, db4.ppac0.down.time);

	db4.ppac1.xpos = this->CalcPPACPosition(db4.ppac1.left.time, db4.ppac1.right.time);
	db4.ppac1.ypos = this->CalcPPACPosition(db4.ppac1.up.time, db4.ppac1.down.time);

	db5.ppac0.xpos = this->CalcPPACPosition(db5.ppac0.left.time, db5.ppac0.right.time);
	db5.ppac0.ypos = this->CalcPPACPosition(db5.ppac0.up.time, db5.ppac0.down.time);

	db5.ppac1.xpos = this->CalcPPACPosition(db5.ppac1.left.time, db5.ppac1.right.time);
	db5.ppac1.ypos = this->CalcPPACPosition(db5.ppac1.up.time, db5.ppac1.down.time);

	if (this->TOFFLIP) {
		// FP1 based TOFs
		this->fp1Tofs[0] = (fp1.xplas.at(0).time - db3.ppac0.anode.time) + this->fp1TofShifts[0];
		this->fp1Tofs[1] = (fp1.xplas.at(1).time - db3.ppac0.anode.time) + this->fp1TofShifts[1];
		this->fp1Tofs[2] = (fp1.xplas.at(0).time - db3.ppac1.anode.time) + this->fp1TofShifts[2];
		this->fp1Tofs[3] = (fp1.xplas.at(1).time - db3.ppac1.anode.time) + this->fp1TofShifts[3];
		this->fp1Tofs[4] = (fp1.xplas.at(0).time - db3.scint.left.time) + this->fp1TofShifts[4];
		this->fp1Tofs[5] = (fp1.xplas.at(1).time - db3.scint.left.time) + this->fp1TofShifts[5];
		this->fp1Tofs[6] = (fp1.xplas.at(0).time - db3.scint.right.time) + this->fp1TofShifts[6];
		this->fp1Tofs[7] = (fp1.xplas.at(1).time - db3.scint.right.time) + this->fp1TofShifts[7];

		// db5 scint is only single sided (Up), calling it right since thats the line we send it down (db3.scint.right)
		this->fp1Tofs[8] = (fp1.xplas.at(0).time - db5.scint.right.time) + this->fp1TofShifts[8];
		this->fp1Tofs[9] = (fp1.xplas.at(1).time - db5.scint.right.time) + this->fp1TofShifts[9];

		// FP2 based TOFs
		this->fp2Tofs[0] = (fp2.xplas.at(0).time - db3.ppac0.anode.time) + this->fp2TofShifts[0];
		this->fp2Tofs[1] = (fp2.xplas.at(1).time - db3.ppac0.anode.time) + this->fp2TofShifts[1];
		this->fp2Tofs[2] = (fp2.xplas.at(0).time - db3.ppac1.anode.time) + this->fp2TofShifts[2];
		this->fp2Tofs[3] = (fp2.xplas.at(1).time - db3.ppac1.anode.time) + this->fp2TofShifts[3];
		this->fp2Tofs[4] = (fp2.xplas.at(0).time - db3.scint.left.time) + this->fp2TofShifts[4];
		this->fp2Tofs[5] = (fp2.xplas.at(1).time - db3.scint.left.time) + this->fp2TofShifts[5];
		this->fp2Tofs[6] = (fp2.xplas.at(0).time - db3.scint.right.time) + this->fp2TofShifts[6];
		this->fp2Tofs[7] = (fp2.xplas.at(1).time - db3.scint.right.time) + this->fp2TofShifts[7];

		// db5 scint is only single sided (Up), calling it right since thats the line we send it down (db3.scint.right)
		this->fp2Tofs[8] = (fp2.xplas.at(0).time - db5.scint.right.time) + this->fp2TofShifts[8];
		this->fp2Tofs[9] = (fp2.xplas.at(1).time - db5.scint.right.time) + this->fp2TofShifts[9];
	} else {
		// FP1 based TOFs
		this->fp1Tofs[0] = (db3.ppac0.anode.time - fp1.xplas.at(0).time) + this->fp1TofShifts[0];
		this->fp1Tofs[1] = (db3.ppac0.anode.time - fp1.xplas.at(1).time) + this->fp1TofShifts[1];
		this->fp1Tofs[2] = (db3.ppac1.anode.time - fp1.xplas.at(0).time) + this->fp1TofShifts[2];
		this->fp1Tofs[3] = (db3.ppac1.anode.time - fp1.xplas.at(1).time) + this->fp1TofShifts[3];
		this->fp1Tofs[4] = (db3.scint.left.time - fp1.xplas.at(0).time) + this->fp1TofShifts[4];
		this->fp1Tofs[5] = (db3.scint.left.time - fp1.xplas.at(1).time) + this->fp1TofShifts[5];
		this->fp1Tofs[6] = (db3.scint.right.time - fp1.xplas.at(0).time) + this->fp1TofShifts[6];
		this->fp1Tofs[7] = (db3.scint.right.time - fp1.xplas.at(1).time) + this->fp1TofShifts[7];

		// db5 scint is only single sided (Up), calling it right since thats the line we send it down (db3.scint.right)
		this->fp1Tofs[8] = (db5.scint.right.time - fp1.xplas.at(0).time) + this->fp1TofShifts[8];
		this->fp1Tofs[9] = (db5.scint.right.time - fp1.xplas.at(1).time) + this->fp1TofShifts[9];

		// FP2 based TOFs
		this->fp2Tofs[0] = (db3.ppac0.anode.time - fp2.xplas.at(0).time) + this->fp2TofShifts[0];
		this->fp2Tofs[1] = (db3.ppac0.anode.time - fp2.xplas.at(1).time) + this->fp2TofShifts[1];
		this->fp2Tofs[2] = (db3.ppac1.anode.time - fp2.xplas.at(0).time) + this->fp2TofShifts[2];
		this->fp2Tofs[3] = (db3.ppac1.anode.time - fp2.xplas.at(1).time) + this->fp2TofShifts[3];
		this->fp2Tofs[4] = (db3.scint.left.time - fp2.xplas.at(0).time) + this->fp2TofShifts[4];
		this->fp2Tofs[5] = (db3.scint.left.time - fp2.xplas.at(1).time) + this->fp2TofShifts[5];
		this->fp2Tofs[6] = (db3.scint.right.time - fp2.xplas.at(0).time) + this->fp2TofShifts[6];
		this->fp2Tofs[7] = (db3.scint.right.time - fp2.xplas.at(1).time) + this->fp2TofShifts[7];

		// db5 scint is only single sided (Up), calling it right since thats the line we send it down (db3.scint.right)
		this->fp2Tofs[8] = (db5.scint.right.time - fp2.xplas.at(0).time) + this->fp2TofShifts[8];
		this->fp2Tofs[9] = (db5.scint.right.time - fp2.xplas.at(1).time) + this->fp2TofShifts[9];
	}

	hismanager->Fill("PID_001", fp1Tofs.at(0));
	hismanager->Fill("PID_002", fp1Tofs.at(1));
	hismanager->Fill("PID_003", fp1Tofs.at(2));
	hismanager->Fill("PID_004", fp1Tofs.at(3));
	hismanager->Fill("PID_005", fp1Tofs.at(4));
	hismanager->Fill("PID_006", fp1Tofs.at(5));
	hismanager->Fill("PID_007", fp1Tofs.at(6));
	hismanager->Fill("PID_008", fp1Tofs.at(7));

	hismanager->Fill("PID_009", fp1Tofs[0], fp1.pin.at(0).energy);
	hismanager->Fill("PID_010", fp1Tofs[0], fp1.pin.at(1).energy);
	hismanager->Fill("PID_011", fp1Tofs[0], fp1.pin.at(2).energy);
	hismanager->Fill("PID_012", fp1Tofs[0], fp1.pin.at(3).energy);

	hismanager->Fill("PID_013", fp1Tofs[2], fp1.pin.at(0).energy);
	hismanager->Fill("PID_014", fp1Tofs[2], fp1.pin.at(1).energy);
	hismanager->Fill("PID_015", fp1Tofs[2], fp1.pin.at(2).energy);
	hismanager->Fill("PID_016", fp1Tofs[2], fp1.pin.at(3).energy);

	hismanager->Fill("PID_017", fp1Tofs[4], fp1.pin.at(0).energy);
	hismanager->Fill("PID_018", fp1Tofs[4], fp1.pin.at(1).energy);
	hismanager->Fill("PID_019", fp1Tofs[4], fp1.pin.at(2).energy);
	hismanager->Fill("PID_020", fp1Tofs[4], fp1.pin.at(3).energy);

	hismanager->Fill("PID_021", fp1Tofs[6], fp1.pin.at(0).energy);
	hismanager->Fill("PID_022", fp1Tofs[6], fp1.pin.at(1).energy);
	hismanager->Fill("PID_023", fp1Tofs[6], fp1.pin.at(2).energy);
	hismanager->Fill("PID_024", fp1Tofs[6], fp1.pin.at(3).energy);

	hismanager->Fill("PID_025", fp1Tofs[8], fp1.pin.at(0).energy);
	hismanager->Fill("PID_026", fp1Tofs[8], fp1.pin.at(1).energy);
	hismanager->Fill("PID_027", fp1Tofs[8], fp1.pin.at(2).energy);
	hismanager->Fill("PID_028", fp1Tofs[8], fp1.pin.at(3).energy);

	hismanager->Fill("PID_101", fp2Tofs.at(0));
	hismanager->Fill("PID_102", fp2Tofs.at(1));
	hismanager->Fill("PID_103", fp2Tofs.at(2));
	hismanager->Fill("PID_104", fp2Tofs.at(3));
	hismanager->Fill("PID_105", fp2Tofs.at(4));
	hismanager->Fill("PID_106", fp2Tofs.at(5));
	hismanager->Fill("PID_107", fp2Tofs.at(6));
	hismanager->Fill("PID_108", fp2Tofs.at(7));

	hismanager->Fill("PID_109", fp2Tofs[0], fp2.pin.at(0).energy);
	hismanager->Fill("PID_110", fp2Tofs[0], fp2.pin.at(1).energy);
	hismanager->Fill("PID_111", fp2Tofs[0], fp2.pin.at(2).energy);
	hismanager->Fill("PID_112", fp2Tofs[0], fp2.pin.at(3).energy);

	hismanager->Fill("PID_113", fp2Tofs[2], fp2.pin.at(0).energy);
	hismanager->Fill("PID_114", fp2Tofs[2], fp2.pin.at(1).energy);
	hismanager->Fill("PID_115", fp2Tofs[2], fp2.pin.at(2).energy);
	hismanager->Fill("PID_116", fp2Tofs[2], fp2.pin.at(3).energy);

	hismanager->Fill("PID_117", fp2Tofs[4], fp2.pin.at(0).energy);
	hismanager->Fill("PID_118", fp2Tofs[4], fp2.pin.at(1).energy);
	hismanager->Fill("PID_119", fp2Tofs[4], fp2.pin.at(2).energy);
	hismanager->Fill("PID_120", fp2Tofs[4], fp2.pin.at(3).energy);

	hismanager->Fill("PID_121", fp2Tofs[6], fp2.pin.at(0).energy);
	hismanager->Fill("PID_122", fp2Tofs[6], fp2.pin.at(1).energy);
	hismanager->Fill("PID_123", fp2Tofs[6], fp2.pin.at(2).energy);
	hismanager->Fill("PID_124", fp2Tofs[6], fp2.pin.at(3).energy);

	hismanager->Fill("PID_125", fp2Tofs[8], fp2.pin.at(0).energy);
	hismanager->Fill("PID_126", fp2Tofs[8], fp2.pin.at(1).energy);
	hismanager->Fill("PID_127", fp2Tofs[8], fp2.pin.at(2).energy);
	hismanager->Fill("PID_128", fp2Tofs[8], fp2.pin.at(3).energy);

	// PIN vs PIN plots
	hismanager->Fill("PID_200", fp1.pin.at(0).energy, fp1.pin.at(1).energy);
	hismanager->Fill("PID_201", fp1.pin.at(0).energy, fp1.pin.at(2).energy);
	hismanager->Fill("PID_202", fp1.pin.at(0).energy, fp1.pin.at(3).energy);
	hismanager->Fill("PID_203", fp2.pin.at(0).energy, fp2.pin.at(1).energy);
	hismanager->Fill("PID_204", fp2.pin.at(0).energy, fp2.pin.at(2).energy);
	hismanager->Fill("PID_205", fp2.pin.at(0).energy, fp2.pin.at(3).energy);

	hismanager->Fill("PID_300", db3.ppac0.xpos);
	hismanager->Fill("PID_301", db3.ppac0.ypos);
	hismanager->Fill("PID_3000", db3.ppac0.xpos, db3.ppac0.ypos);

	hismanager->Fill("PID_310", db3.ppac1.xpos);
	hismanager->Fill("PID_311", db3.ppac1.ypos);
	hismanager->Fill("PID_3010", db3.ppac1.xpos, db3.ppac1.ypos);

	hismanager->Fill("PID_400", db4.ppac0.xpos);
	hismanager->Fill("PID_401", db4.ppac0.ypos);
	hismanager->Fill("PID_4000", db4.ppac0.xpos, db4.ppac0.ypos);

	hismanager->Fill("PID_410", db4.ppac1.xpos);
	hismanager->Fill("PID_411", db4.ppac1.ypos);
	hismanager->Fill("PID_4010", db4.ppac1.xpos, db4.ppac1.ypos);

	hismanager->Fill("PID_500", db5.ppac0.xpos);
	hismanager->Fill("PID_501", db5.ppac0.ypos);
	hismanager->Fill("PID_5000", db5.ppac0.xpos, db5.ppac0.ypos);

	hismanager->Fill("PID_510", db5.ppac1.xpos);
	hismanager->Fill("PID_511", db5.ppac1.ypos);
	hismanager->Fill("PID_5010", db5.ppac1.xpos, db5.ppac1.ypos);

	// in here tell it if what cut we made it in
	//  size_t isotopeidx = 0;
	for (const auto& kv : this->isotopes) {
		IncrementIsotopeCount(this->isotopecount, kv, cutmanager);
		// if( this->PIDPLOT == 21 ){
		//	if( cutmanager->IsWithin(kv.second,this->fp1Tofs[6],this->fp1.pin[0].energy) ){
		//		summary->AddEventTag(kv.first);
		//		++(this->isotopecount[kv.first]);
		//		//tdiff in seconds
		//		auto tdiff = 1.0e-9*(summary->GetRawEvents().front().GetTimeStamp() - eventhistory->GetVeryFirstTime());

		//		std::string label = "PID_9000"+std::to_string(isotopeidx);
		//		hismanager->Fill(label,tdiff);

		//		label = "PID_9001"+std::to_string(isotopeidx);
		//		hismanager->Fill(label,tdiff/60.0);

		//		label = "PID_9002"+std::to_string(isotopeidx);
		//		hismanager->Fill(label,tdiff/3600.0);
		//	}
		//}else{
		//	this->console->error("No PID used");
		//}
		// ++isotopeidx;
	}

	Processor::EndProcess();
	return true;
}

[[maybe_unused]] bool PidProcessor::Process([[maybe_unused]] EventHistoryManager* eventhistory, [[maybe_unused]] PLOTS::PlotRegistry* hismanager, [[maybe_unused]] CUTS::CutRegistry* cutmanager) {
	Processor::Process();

	auto summary = eventhistory->GetCurrentEventSummary();
	auto hasion = summary->ContainsEventTag("ion");
	if (hasion) {
		for (const auto& kv : this->isotopes) {
			IncrementIsotopeCount(this->implantedisotopecount, kv, cutmanager);
		}
	}
	Processor::EndProcess();
	return true;
}

[[maybe_unused]] bool PidProcessor::PostProcess([[maybe_unused]] EventHistoryManager* eventhistory, [[maybe_unused]] PLOTS::PlotRegistry* hismanager, [[maybe_unused]] CUTS::CutRegistry* cutmanager) {
	Reset();
	return true;
}

void PidProcessor::Init(const pugi::xml_node& config) {
	this->console->info("Init called with pugi::xml_node");
	this->LoadCustomCuts(config);
	this->LoadHistogramSettings(config);

	this->PIDPLOT = config.attribute("PIDPlot").as_int(-1);
	this->TOFFLIP = config.attribute("TofFlip").as_bool(false);

	this->fp1TofShifts = std::vector<double>(this->fp1Tofs.size(), 0.0);
	this->fp2TofShifts = std::vector<double>(this->fp2Tofs.size(), 0.0);
	for (pugi::xml_node tofshift = config.child("TofShift"); tofshift; tofshift = tofshift.next_sibling("TofShift")) {
		std::string label = tofshift.attribute("label").as_string("");
		if (label.empty()) {
			throw std::runtime_error("tofshift qualified, but no label given");
		} else {
			for (pugi::xml_node shift = tofshift.child("Shift"); shift; shift = shift.next_sibling("Shift")) {
				int id = shift.attribute("id").as_int(-1);
				double deltat = shift.attribute("delta").as_double(0.0);
				if (label.compare("fp1") == 0) {
					this->fp1TofShifts.at(id) = deltat;
				} else if (label.compare("fp2") == 0) {
					this->fp2TofShifts.at(id) = deltat;
				} else {
					throw std::runtime_error("unknown label, should be either fp1 or fp2");
				}
			}
		}
	}

	for (pugi::xml_node isotope = config.child("Isotope"); isotope; isotope = isotope.next_sibling("Isotope")) {
		std::string tagname = isotope.attribute("name").as_string("");
		if (tagname.empty()) {
			throw std::runtime_error("isotope qualified, but no name given");
		}
		std::string cutname = isotope.attribute("cutid").as_string("");
		if (cutname.empty()) {
			throw std::runtime_error("isotope qualified, but no cutname provided");
		}
		std::string filename = isotope.attribute("filename").as_string("");
		if (filename.empty()) {
			throw std::runtime_error("isotope qualified, but cut file not given");
		}

		this->isotopes[tagname] = cutname;

		this->customcuts[cutname] = filename;
		this->console->info("Found Isotope : {} associated with Cut {} using file {}", tagname, cutname, filename);
	}

	// guarantee that the vector is in the same traversal order as the map
	for (const auto& kv : this->isotopes) {
		this->isotopetags.push_back(kv.first);
		this->isotopecount[kv.first] = 0;
		this->implantedisotopecount[kv.first] = 0;
	}
}

void PidProcessor::Finalize() {
	this->console->info("{} has been finalized", this->ProcessorName);
}

void PidProcessor::DeclarePlots(PLOTS::PlotRegistry* hismanager) {
	hismanager->RegisterPlot<TH1D>("PID_001", "DB3P0 Anode - FP1XP1 TDiff; TDiff (ns)", this->h1dsettings.at(1));
	hismanager->RegisterPlot<TH1D>("PID_002", "DB3P0 Anode - FP1XP2 TDiff; TDiff (ns)", this->h1dsettings.at(2));
	hismanager->RegisterPlot<TH1D>("PID_003", "DB3P1 Anode - FP1XP1 TDiff; TDiff (ns)", this->h1dsettings.at(3));
	hismanager->RegisterPlot<TH1D>("PID_004", "DB3P1 Anode - FP1XP2 TDiff; TDiff (ns)", this->h1dsettings.at(4));
	hismanager->RegisterPlot<TH1D>("PID_005", "DB3 Scint L - FP1XP1 TDiff; TDiff (ns)", this->h1dsettings.at(5));
	hismanager->RegisterPlot<TH1D>("PID_006", "DB3 Scint L - FP1XP2 TDiff; TDiff (ns)", this->h1dsettings.at(6));
	hismanager->RegisterPlot<TH1D>("PID_007", "DB3 Scint R - FP1XP1 TDiff; TDiff (ns)", this->h1dsettings.at(7));
	hismanager->RegisterPlot<TH1D>("PID_008", "DB3 Scint R - FP1XP2 TDiff; TDiff (ns)", this->h1dsettings.at(8));

	hismanager->RegisterPlot<TH2D>("PID_009", "FP1: Pin 1 Energy vs DB3P0A-FP1XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(9));
	hismanager->RegisterPlot<TH2D>("PID_010", "FP1: Pin 2 Energy vs DB3P0A-FP1XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(10));
	hismanager->RegisterPlot<TH2D>("PID_011", "FP1: Pin 3 Energy vs DB3P0A-FP1XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(11));
	hismanager->RegisterPlot<TH2D>("PID_012", "FP1: Pin 4 Energy vs DB3P0A-FP1XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(12));

	hismanager->RegisterPlot<TH2D>("PID_013", "FP1: Pin 1 Energy vs DB3P1A-FP1XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(13));
	hismanager->RegisterPlot<TH2D>("PID_014", "FP1: Pin 2 Energy vs DB3P1A-FP1XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(14));
	hismanager->RegisterPlot<TH2D>("PID_015", "FP1: Pin 3 Energy vs DB3P1A-FP1XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(15));
	hismanager->RegisterPlot<TH2D>("PID_016", "FP1: Pin 4 Energy vs DB3P1A-FP1XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(16));

	hismanager->RegisterPlot<TH2D>("PID_017", "FP1: Pin 1 Energy vs DB3SL-FP1XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(17));
	hismanager->RegisterPlot<TH2D>("PID_018", "FP1: Pin 2 Energy vs DB3SL-FP1XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(18));
	hismanager->RegisterPlot<TH2D>("PID_019", "FP1: Pin 3 Energy vs DB3SL-FP1XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(19));
	hismanager->RegisterPlot<TH2D>("PID_020", "FP1: Pin 4 Energy vs DB3SL-FP1XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(20));

	hismanager->RegisterPlot<TH2D>("PID_021", "FP1: Pin 1 Energy vs DB3SR-FP1XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(21));
	hismanager->RegisterPlot<TH2D>("PID_022", "FP1: Pin 2 Energy vs DB3SR-FP1XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(22));
	hismanager->RegisterPlot<TH2D>("PID_023", "FP1: Pin 3 Energy vs DB3SR-FP1XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(23));
	hismanager->RegisterPlot<TH2D>("PID_024", "FP1: Pin 4 Energy vs DB3SR-FP1XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(24));

	hismanager->RegisterPlot<TH2D>("PID_025", "FP1: Pin 1 Energy vs DB5S-FP1XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(25));
	hismanager->RegisterPlot<TH2D>("PID_026", "FP1: Pin 2 Energy vs DB5S-FP1XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(26));
	hismanager->RegisterPlot<TH2D>("PID_027", "FP1: Pin 3 Energy vs DB5S-FP1XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(26));
	hismanager->RegisterPlot<TH2D>("PID_028", "FP1: Pin 4 Energy vs DB5S-FP1XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(27));

	// FP2
	hismanager->RegisterPlot<TH1D>("PID_101", "DB3P0 Anode - FP2XP1 TDiff; TDiff (ns)", this->h1dsettings.at(101));
	hismanager->RegisterPlot<TH1D>("PID_102", "DB3P0 Anode - FP2XP2 TDiff; TDiff (ns)", this->h1dsettings.at(102));
	hismanager->RegisterPlot<TH1D>("PID_103", "DB3P1 Anode - FP2XP1 TDiff; TDiff (ns)", this->h1dsettings.at(103));
	hismanager->RegisterPlot<TH1D>("PID_104", "DB3P1 Anode - FP2XP2 TDiff; TDiff (ns)", this->h1dsettings.at(104));
	hismanager->RegisterPlot<TH1D>("PID_105", "DB3 Scint L - FP2XP1 TDiff; TDiff (ns)", this->h1dsettings.at(105));
	hismanager->RegisterPlot<TH1D>("PID_106", "DB3 Scint L - FP2XP2 TDiff; TDiff (ns)", this->h1dsettings.at(106));
	hismanager->RegisterPlot<TH1D>("PID_107", "DB3 Scint R - FP2XP1 TDiff; TDiff (ns)", this->h1dsettings.at(107));
	hismanager->RegisterPlot<TH1D>("PID_108", "DB3 Scint R - FP2XP2 TDiff; TDiff (ns)", this->h1dsettings.at(108));

	hismanager->RegisterPlot<TH2D>("PID_109", "FP2: Pin 1 Energy vs DB3P0A-FP2XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(109));
	hismanager->RegisterPlot<TH2D>("PID_110", "FP2: Pin 2 Energy vs DB3P0A-FP2XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(110));
	hismanager->RegisterPlot<TH2D>("PID_111", "FP2: Pin 3 Energy vs DB3P0A-FP2XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(111));
	hismanager->RegisterPlot<TH2D>("PID_112", "FP2: Pin 4 Energy vs DB3P0A-FP2XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(112));

	hismanager->RegisterPlot<TH2D>("PID_113", "FP2: Pin 1 Energy vs DB3P1A-FP2XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(113));
	hismanager->RegisterPlot<TH2D>("PID_114", "FP2: Pin 2 Energy vs DB3P1A-FP2XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(114));
	hismanager->RegisterPlot<TH2D>("PID_115", "FP2: Pin 3 Energy vs DB3P1A-FP2XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(115));
	hismanager->RegisterPlot<TH2D>("PID_116", "FP2: Pin 4 Energy vs DB3P1A-FP2XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(116));

	hismanager->RegisterPlot<TH2D>("PID_117", "FP2: Pin 1 Energy vs DB3SL-FP2XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(117));
	hismanager->RegisterPlot<TH2D>("PID_118", "FP2: Pin 2 Energy vs DB3SL-FP2XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(118));
	hismanager->RegisterPlot<TH2D>("PID_119", "FP2: Pin 3 Energy vs DB3SL-FP2XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(119));
	hismanager->RegisterPlot<TH2D>("PID_120", "FP2: Pin 4 Energy vs DB3SL-FP2XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(120));

	hismanager->RegisterPlot<TH2D>("PID_121", "FP2: Pin 1 Energy vs DB3SR-FP2XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(121));
	hismanager->RegisterPlot<TH2D>("PID_122", "FP2: Pin 2 Energy vs DB3SR-FP2XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(122));
	hismanager->RegisterPlot<TH2D>("PID_123", "FP2: Pin 3 Energy vs DB3SR-FP2XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(123));
	hismanager->RegisterPlot<TH2D>("PID_124", "FP2: Pin 4 Energy vs DB3SR-FP2XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(124));

	hismanager->RegisterPlot<TH2D>("PID_125", "FP2: Pin 1 Energy vs DB5S-FP2XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(125));
	hismanager->RegisterPlot<TH2D>("PID_126", "FP2: Pin 2 Energy vs DB5S-FP2XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(126));
	hismanager->RegisterPlot<TH2D>("PID_127", "FP2: Pin 3 Energy vs DB5S-FP2XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(126));
	hismanager->RegisterPlot<TH2D>("PID_128", "FP2: Pin 4 Energy vs DB5S-FP2XP1; TDiff (ns); Energy (keV)", this->h2dsettings.at(127));

	hismanager->RegisterPlot<TH2D>("PID_200", "FP1: Pin 2 vs Pin 1 Energy; Energy (keV); Energy (keV)", this->h2dsettings.at(200));
	hismanager->RegisterPlot<TH2D>("PID_201", "FP1: Pin 3 vs Pin 1 Energy; Energy (keV); Energy (keV)", this->h2dsettings.at(201));
	hismanager->RegisterPlot<TH2D>("PID_202", "FP1: Pin 4 vs Pin 1 Energy; Energy (keV); Energy (keV)", this->h2dsettings.at(202));
	hismanager->RegisterPlot<TH2D>("PID_203", "FP2: Pin 2 vs Pin 1 Energy; Energy (keV); Energy (keV)", this->h2dsettings.at(203));
	hismanager->RegisterPlot<TH2D>("PID_204", "FP2: Pin 3 vs Pin 1 Energy; Energy (keV); Energy (keV)", this->h2dsettings.at(204));
	hismanager->RegisterPlot<TH2D>("PID_205", "FP2: Pin 4 vs Pin 1 Energy; Energy (keV); Energy (keV)", this->h2dsettings.at(205));

	hismanager->RegisterPlot<TH1D>("PID_300", "DB3 PPAC0 Left - Right; TDiff (ns)", this->h1dsettings.at(300));
	hismanager->RegisterPlot<TH1D>("PID_301", "DB3 PPAC0 Up - Down; TDiff (ns)", this->h1dsettings.at(301));

	hismanager->RegisterPlot<TH1D>("PID_310", "DB3 PPAC1 Left - Right; TDiff (ns)", this->h1dsettings.at(310));
	hismanager->RegisterPlot<TH1D>("PID_311", "DB3 PPAC1 Up - Down; TDiff (ns)", this->h1dsettings.at(311));

	hismanager->RegisterPlot<TH1D>("PID_400", "DB4 PPAC0 Left - Right; TDiff (ns)", this->h1dsettings.at(400));
	hismanager->RegisterPlot<TH1D>("PID_401", "DB4 PPAC0 Up - Down; TDiff (ns)", this->h1dsettings.at(401));

	hismanager->RegisterPlot<TH1D>("PID_410", "DB4 PPAC1 Left - Right; TDiff (ns)", this->h1dsettings.at(410));
	hismanager->RegisterPlot<TH1D>("PID_411", "DB4 PPAC1 Up - Down; TDiff (ns)", this->h1dsettings.at(411));

	hismanager->RegisterPlot<TH1D>("PID_500", "DB5 PPAC0 Left - Right; TDiff (ns)", this->h1dsettings.at(500));
	hismanager->RegisterPlot<TH1D>("PID_501", "DB5 PPAC0 Up - Down; TDiff (ns)", this->h1dsettings.at(501));

	hismanager->RegisterPlot<TH1D>("PID_510", "DB5 PPAC1 Left - Right; TDiff (ns)", this->h1dsettings.at(510));
	hismanager->RegisterPlot<TH1D>("PID_511", "DB5 PPAC1 Up - Down; TDiff (ns)", this->h1dsettings.at(511));

	hismanager->RegisterPlot<TH2D>("PID_3000", "DB3 PPAC0 Image; TDiff (ns); TDiff (ns)", this->h2dsettings.at(3000));
	hismanager->RegisterPlot<TH2D>("PID_3010", "DB3 PPAC1 Image; TDiff (ns); TDiff (ns)", this->h2dsettings.at(3010));

	hismanager->RegisterPlot<TH2D>("PID_4000", "DB4 PPAC0 Image; TDiff (ns); TDiff (ns)", this->h2dsettings.at(4000));
	hismanager->RegisterPlot<TH2D>("PID_4010", "DB4 PPAC1 Image; TDiff (ns); TDiff (ns)", this->h2dsettings.at(4010));

	hismanager->RegisterPlot<TH2D>("PID_5000", "DB5 PPAC0 Image; TDiff (ns); TDiff (ns)", this->h2dsettings.at(5000));
	hismanager->RegisterPlot<TH2D>("PID_5010", "DB5 PPAC1 Image; TDiff (ns); TDiff (ns)", this->h2dsettings.at(5010));

	for (size_t ii = 0; ii < this->isotopetags.size(); ++ii) {
		std::string label = "PID_9000" + std::to_string(ii);
		std::string title = "Rate of Isotope " + this->isotopetags.at(ii) + " ; Time (s); counts/s";
		hismanager->RegisterPlot<TH1D>(label, title, this->h1dsettings.at(9000));

		label = "PID_9001" + std::to_string(ii);
		title = "Rate of Isotope " + this->isotopetags.at(ii) + " ; Time (min); counts/min";
		hismanager->RegisterPlot<TH1D>(label, title, this->h1dsettings.at(9001));

		label = "PID_9002" + std::to_string(ii);
		title = "Rate of Isotope " + this->isotopetags.at(ii) + " ; Time (hr); counts/hr";
		hismanager->RegisterPlot<TH1D>(label, title, this->h1dsettings.at(9002));
	}

	this->console->info("Finished Declaring Plots");
}

void PidProcessor::RegisterTree([[maybe_unused]] std::unordered_map<std::string, TTree*>& outputtrees) {
	this->OutputTree = new TTree("Pid", "Pid Processor output");
	this->OutputTree->Branch("rf", &currRF);
	this->OutputTree->Branch("db3", &(db3));
	this->OutputTree->Branch("db4", &(db4));
	this->OutputTree->Branch("db5", &(db5));
	this->OutputTree->Branch("fp1", &(fp1));
	this->OutputTree->Branch("fp2", &(fp2));
	this->OutputTree->Branch("fp1Tof_0", &(fp1Tofs.at(0)));
	this->OutputTree->Branch("fp1Tof_1", &(fp1Tofs.at(1)));
	this->OutputTree->Branch("fp1Tof_2", &(fp1Tofs.at(2)));
	this->OutputTree->Branch("fp1Tof_3", &(fp1Tofs.at(3)));
	this->OutputTree->Branch("fp1Tof_4", &(fp1Tofs.at(4)));
	this->OutputTree->Branch("fp1Tof_5", &(fp1Tofs.at(5)));
	this->OutputTree->Branch("fp1Tof_6", &(fp1Tofs.at(6)));
	this->OutputTree->Branch("fp1Tof_7", &(fp1Tofs.at(7)));
	this->OutputTree->Branch("fp1Tof_8", &(fp1Tofs.at(8)));
	this->OutputTree->Branch("fp1Tof_9", &(fp1Tofs.at(9)));
	this->OutputTree->Branch("fp2Tof_0", &(fp2Tofs.at(0)));
	this->OutputTree->Branch("fp2Tof_1", &(fp2Tofs.at(1)));
	this->OutputTree->Branch("fp2Tof_2", &(fp2Tofs.at(2)));
	this->OutputTree->Branch("fp2Tof_3", &(fp2Tofs.at(3)));
	this->OutputTree->Branch("fp2Tof_4", &(fp2Tofs.at(4)));
	this->OutputTree->Branch("fp2Tof_5", &(fp2Tofs.at(5)));
	this->OutputTree->Branch("fp2Tof_6", &(fp2Tofs.at(6)));
	this->OutputTree->Branch("fp2Tof_7", &(fp2Tofs.at(7)));
	this->OutputTree->Branch("fp2Tof_8", &(fp2Tofs.at(8)));
	this->OutputTree->Branch("fp2Tof_9", &(fp2Tofs.at(9)));
	outputtrees[this->ProcessorName] = this->OutputTree;
}

void PidProcessor::CleanupTree() {
	this->currRF = -999;
	this->db3 = ProcessorStruct::DEFAULT_DBOX_STRUCT;
	this->db4 = ProcessorStruct::DEFAULT_DBOX_STRUCT;
	this->db5 = ProcessorStruct::DEFAULT_DBOX_STRUCT;
	// reset in place, copying DEFAULT_FP_STRUCT would copy its vectors every event
	for (auto* fp : {&this->fp1, &this->fp2}) {
		std::fill(fp->xplas.begin(), fp->xplas.end(), ProcessorStruct::DEFAULT_PIDDET_STRUCT);
		std::fill(fp->pin.begin(), fp->pin.end(), ProcessorStruct::DEFAULT_PIDDET_STRUCT);
	}
	for (auto& iter : fp1Tofs) {
		iter = std::numeric_limits<double>::max();
	}
	for (auto& iter : fp2Tofs) {
		iter = std::numeric_limits<double>::max();
	}
}

void PidProcessor::Reset() {
}

void PidProcessor::FillStruct(PhysicsData* data, ProcessorStruct::PidDet& det) {
	det.energy = data->GetEnergy();
	det.time = data->GetCFDTimeStamp();
	det.saturation = data->GetSaturation();
	det.pileup = data->GetPileup();
}

size_t PidProcessor::GetNumFP1Pins() const {
	return this->fp1.pin.size();
}

size_t PidProcessor::GetNumFP2Pins() const {
	return this->fp2.pin.size();
}

double PidProcessor::GetFP1Tof(size_t idx) const {
	return this->fp1Tofs.at(idx);
}

double PidProcessor::GetFP2Tof(size_t idx) const {
	return this->fp2Tofs.at(idx);
}

double PidProcessor::GetFP1PinEnergy(size_t idx) const {
	return this->fp1.pin.at(idx).energy;
}

double PidProcessor::GetFP2PinEnergy(size_t idx) const {
	return this->fp2.pin.at(idx).energy;
}

const std::vector<std::string>& PidProcessor::GetIsotopeTags() const {
	return this->isotopetags;
}

inline double PidProcessor::CalcPPACPosition(const double& a, const double& b) {
	if (a > 0.0 and b > 0.0) {
		return a - b;
	} else {
		return -999.0;
	}
}

const int& PidProcessor::GetNumIsotopes(const std::string& id) const {
	return this->isotopecount.at(id);
}

void PidProcessor::IncrementIsotopeCount(std::map<std::string, int>& cnt,
					 const std::pair<std::string, std::string>& kv,
					 CUTS::CutRegistry* cutmanager) {
	if (this->PIDPLOT == 21) {
		if (cutmanager->IsWithin(kv.second, this->fp1Tofs[6], this->fp1.pin[0].energy)) {
			++(cnt[kv.first]);
		}
	} else if (this->PIDPLOT == 121) {
		// hismanager->Fill("PID_121", fp2Tofs[6], fp2.pin.at(0).energy);
		if (cutmanager->IsWithin(kv.second, this->fp2Tofs[6], this->fp2.pin[0].energy)) {
			++(cnt[kv.first]);
		}
	} else if (this->PIDPLOT == 122) {
		// hismanager->Fill("PID_122", fp2Tofs[6], fp2.pin.at(1).energy);
		if (cutmanager->IsWithin(kv.second, this->fp2Tofs[6], this->fp2.pin[1].energy)) {
			++(cnt[kv.first]);
		}
	} else {
		this->console->error("No PID used");
	}
}

PidProcessor::~PidProcessor() {
	this->console->info("| Isotope |   Raw   | Implant |  Ratio  |");
	for (const auto& i : this->isotopetags) {
		auto raw = this->isotopecount[i];
		auto implant = this->implantedisotopecount[i];
		auto rat = (raw > 0) ? static_cast<float>(implant) / static_cast<float>(raw) : 0.0;
		this->console->info("|{:^9}|{:^9d}|{:^9d}|{:^9g}|", i, raw, implant, rat);
	}
}
