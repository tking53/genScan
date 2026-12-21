#include <limits>
#include <string>
#include <tuple>

#include "PhysicsData.hpp"
#include "TraceHelper.hpp"

PhysicsData::PhysicsData(int headerlength, int eventlength, int cratenum, int modnum, int channum, int gboard, int gchan, uint32_t rawerg, uint64_t rawts) {
	this->HeaderLength = headerlength;
	this->EventLength = eventlength;
	this->CrateNum = cratenum;
	this->ModNum = modnum;
	this->ChanNum = channum;
	this->globalBoardID = gboard;
	this->globalChannelID = gchan;
	this->RawEnergy = rawerg;
	this->RawTimeStamp = rawts;
	this->SpillID = 0;

	this->Labels = nullptr;

	this->Location = -1;

	this->Energy = 0.0;
	this->TimeStamp = -1.0;
	this->CFDForcedBit = false;
	this->CFDFraction = -1.0;
	this->CFDSourceBit = -1;

	this->Pileup = false;
	this->Saturation = false;

	this->Phase = -1.0;

	this->ExternalTimestamp = std::numeric_limits<uint64_t>::max();

	this->Trace = TraceHelper<uint16_t, float>();
	this->RawQDCSums = {};
	this->QDCSums = {};

	this->NSPerSample = 0.0;
	this->TraceDelayNS = -1.0;
	this->TracePSDValue = -999.0;
	this->TraceLLRValue = -999.0;
	this->TracePileupValue = PileupResult();
}

PhysicsData::PhysicsData(const PhysicsData& other)
	: HeaderLength(other.HeaderLength)
	, EventLength(other.EventLength)
	, RawEnergy(other.RawEnergy)
	, RawEnergyWRandom(other.RawEnergyWRandom)
	, RawTimeStamp(other.RawTimeStamp)
	, ExternalTimestamp(other.ExternalTimestamp)
	, SpillID(other.SpillID)
	, Energy(other.Energy)
	, TimeStamp(other.TimeStamp)
	, CFDTimeStamp(other.CFDTimeStamp)
	, CFDForcedBit(other.CFDForcedBit)
	, CFDFraction(other.CFDFraction)
	, CFDSourceBit(other.CFDSourceBit)
	, CrateNum(other.CrateNum)
	, ModNum(other.ModNum)
	, ChanNum(other.ChanNum)
	, Location(other.Location)
	, globalChannelID(other.globalChannelID)
	, globalBoardID(other.globalBoardID)
	, Pileup(other.Pileup)
	, Saturation(other.Saturation)
	, Phase(other.Phase)
	, Trace(other.Trace)
	, RawQDCSums(other.RawQDCSums)
	, QDCSums(other.QDCSums)
	, ESumTrailing(other.ESumTrailing)
	, ESumLeading(other.ESumLeading)
	, ESumGap(other.ESumGap)
	, ESumBaseLine(other.ESumBaseLine)
	, Labels(other.Labels)
	, SummaryID(other.SummaryID)
	, CMapID(other.CMapID)
	, TraceFitInfo(other.TraceFitInfo)
	, InternalFilterRaw(other.InternalFilterRaw)
	, InternalFilterEnergy(other.InternalFilterEnergy)
	, InternalIntegralRaw(other.InternalIntegralRaw)
	, InternalIntegralEnergy(other.InternalIntegralEnergy)
	, AliasValue(other.AliasValue) 
	, NSPerSample(other.NSPerSample)
	, TraceDelayNS(other.TraceDelayNS)
	, TracePSDValue(other.TracePSDValue)
	, TraceLLRValue(other.TraceLLRValue)
	, TracePileupValue(other.TracePileupValue) {
}

PhysicsData::PhysicsData(PhysicsData&& other) noexcept
	: HeaderLength(other.HeaderLength)
	, EventLength(other.EventLength)
	, RawEnergy(other.RawEnergy)
	, RawEnergyWRandom(other.RawEnergyWRandom)
	, RawTimeStamp(other.RawTimeStamp)
	, ExternalTimestamp(other.ExternalTimestamp)
	, SpillID(other.SpillID)
	, Energy(other.Energy)
	, TimeStamp(other.TimeStamp)
	, CFDTimeStamp(other.CFDTimeStamp)
	, CFDForcedBit(other.CFDForcedBit)
	, CFDFraction(other.CFDFraction)
	, CFDSourceBit(other.CFDSourceBit)
	, CrateNum(other.CrateNum)
	, ModNum(other.ModNum)
	, ChanNum(other.ChanNum)
	, Location(other.Location)
	, globalChannelID(other.globalChannelID)
	, globalBoardID(other.globalBoardID)
	, Pileup(other.Pileup)
	, Saturation(other.Saturation)
	, Phase(other.Phase)
	, Trace(std::move(other.Trace))
	, RawQDCSums(std::move(other.RawQDCSums))
	, QDCSums(std::move(other.QDCSums))
	, ESumTrailing(other.ESumTrailing)
	, ESumLeading(other.ESumLeading)
	, ESumGap(other.ESumGap)
	, ESumBaseLine(other.ESumBaseLine)
	, Labels(other.Labels)
	, SummaryID(std::move(other.SummaryID))
	, CMapID(std::move(other.CMapID))
	, TraceFitInfo(std::move(other.TraceFitInfo))
	, InternalFilterRaw(other.InternalFilterRaw)
	, InternalFilterEnergy(other.InternalFilterEnergy)
	, InternalIntegralRaw(other.InternalIntegralRaw)
	, InternalIntegralEnergy(other.InternalIntegralEnergy)
	, AliasValue(other.AliasValue) 
	, NSPerSample(other.NSPerSample)
	, TraceDelayNS(other.TraceDelayNS)
	, TracePSDValue(other.TracePSDValue)
	, TraceLLRValue(other.TraceLLRValue)
	, TracePileupValue(other.TracePileupValue) {
}

PhysicsData& PhysicsData::operator=(const PhysicsData& other) {
	if (this != &other) {
		HeaderLength = other.HeaderLength;
		EventLength = other.EventLength;
		RawEnergy = other.RawEnergy;
		RawEnergyWRandom = other.RawEnergyWRandom;
		RawTimeStamp = other.RawTimeStamp;
		ExternalTimestamp = other.ExternalTimestamp;
		SpillID = other.SpillID;
		Energy = other.Energy;
		TimeStamp = other.TimeStamp;
		CFDTimeStamp = other.CFDTimeStamp;
		CFDForcedBit = other.CFDForcedBit;
		CFDFraction = other.CFDFraction;
		CFDSourceBit = other.CFDSourceBit;
		CrateNum = other.CrateNum;
		ModNum = other.ModNum;
		ChanNum = other.ChanNum;
		Location = other.Location;
		globalChannelID = other.globalChannelID;
		globalBoardID = other.globalBoardID;
		Pileup = other.Pileup;
		Saturation = other.Saturation;
		Phase = other.Phase;
		Trace = other.Trace; // Assuming TraceHelper has a proper copy constructor
		QDCSums = other.QDCSums;
		RawQDCSums = other.RawQDCSums;
		ESumTrailing = other.ESumTrailing;
		ESumLeading = other.ESumLeading;
		ESumGap = other.ESumGap;
		ESumBaseLine = other.ESumBaseLine;
		Labels = other.Labels;
		SummaryID = other.SummaryID;
		CMapID = other.CMapID;
		TraceFitInfo = other.TraceFitInfo;
		InternalFilterRaw = other.InternalFilterRaw;
		InternalFilterEnergy = other.InternalFilterEnergy;
		InternalIntegralRaw = other.InternalIntegralRaw;
		InternalIntegralEnergy = other.InternalIntegralEnergy;
		AliasValue = other.AliasValue;
		NSPerSample = other.NSPerSample;
		TraceDelayNS = other.TraceDelayNS;
		TracePSDValue = other.TracePSDValue;
		TraceLLRValue = other.TraceLLRValue;
		TracePileupValue = other.TracePileupValue;
	}
	return *this;
}

PhysicsData& PhysicsData::operator=(PhysicsData&& other) noexcept {
	if (this != &other) {
		HeaderLength = other.HeaderLength;
		EventLength = other.EventLength;
		RawEnergy = other.RawEnergy;
		RawEnergyWRandom = other.RawEnergyWRandom;
		RawTimeStamp = other.RawTimeStamp;
		ExternalTimestamp = other.ExternalTimestamp;
		SpillID = other.SpillID;
		Energy = other.Energy;
		TimeStamp = other.TimeStamp;
		CFDTimeStamp = other.CFDTimeStamp;
		CFDForcedBit = other.CFDForcedBit;
		CFDFraction = other.CFDFraction;
		CFDSourceBit = other.CFDSourceBit;
		CrateNum = other.CrateNum;
		ModNum = other.ModNum;
		ChanNum = other.ChanNum;
		Location = other.Location;
		globalChannelID = other.globalChannelID;
		globalBoardID = other.globalBoardID;
		Pileup = other.Pileup;
		Saturation = other.Saturation;
		Phase = other.Phase;
		Trace = std::move(other.Trace); // Assuming TraceHelper has a proper move constructor
		QDCSums = std::move(other.QDCSums);
		RawQDCSums = std::move(other.RawQDCSums);
		ESumTrailing = other.ESumTrailing;
		ESumLeading = other.ESumLeading;
		ESumGap = other.ESumGap;
		ESumBaseLine = other.ESumBaseLine;
		Labels = other.Labels;
		SummaryID = std::move(other.SummaryID);
		CMapID = std::move(other.CMapID);
		TraceFitInfo = std::move(other.TraceFitInfo);
		InternalFilterRaw = other.InternalFilterRaw;
		InternalFilterEnergy = other.InternalFilterEnergy;
		InternalIntegralRaw = other.InternalIntegralRaw;
		InternalIntegralEnergy = other.InternalIntegralEnergy;
		AliasValue = other.AliasValue;
		NSPerSample = other.NSPerSample;
		TraceDelayNS = other.TraceDelayNS;
		TracePSDValue = other.TracePSDValue;
		TraceLLRValue = other.TraceLLRValue;
		TracePileupValue = other.TracePileupValue;
	}
	return *this;
}

// HeaderLength, this is mostly used for pixie data
int PhysicsData::GetHeaderLength() const {
	return this->HeaderLength;
}

int PhysicsData::GetEventLength() const {
	return this->EventLength;
}

// RawEnergy
uint32_t PhysicsData::GetRawEnergy() const {
	return this->RawEnergy;
}

// RawEnergyWRandom
double PhysicsData::GetRawEnergyWRandom() const {
	return this->RawEnergyWRandom;
}

// RawTimeStamp
uint64_t PhysicsData::GetRawTimeStamp() const {
	return this->RawTimeStamp;
}

// SpillID
void PhysicsData::SetSpillID(uint64_t id) {
	this->SpillID = id;
}

uint64_t PhysicsData::GetSpillID() const {
	return this->SpillID;
}

// Energy
void PhysicsData::SetFilterEnergy(double value1, double value2) {
	this->RawEnergyWRandom = value1;
	this->Energy = value2;
}

void PhysicsData::SetAliasValue(double value) {
	this->AliasValue = value;
}

void PhysicsData::SetInternalFilterEnergy(double value1, double value2) {
	this->InternalFilterRaw = value1;
	this->InternalFilterEnergy = value2;
}

void PhysicsData::SetInternalIntegralEnergy(double value1, double value2) {
	this->InternalIntegralRaw = value1;
	this->InternalIntegralEnergy = value2;
}

double PhysicsData::GetEnergy() const {
	return this->Energy;
}

// TimeStamp
void PhysicsData::SetTimeStamp(double value) {
	this->TimeStamp = value;
}

double PhysicsData::GetTimeStamp() const {
	return this->TimeStamp;
}

// CFDTimeStamp
void PhysicsData::SetCFDTimeStamp(double value) {
	this->CFDTimeStamp = value;
}

double PhysicsData::GetCFDTimeStamp() const {
	return this->CFDTimeStamp;
}

// CFD Forced Bit
void PhysicsData::SetCFDForcedBit(bool value) {
	this->CFDForcedBit = value;
}

bool PhysicsData::GetCFDForcedBit() const {
	return this->CFDForcedBit;
}

// CFD Fraction
void PhysicsData::SetCFDFraction(double value) {
	this->CFDFraction = value;
}

double PhysicsData::GetCFDFraction() const {
	return this->CFDFraction;
}

// CFD Source Bit
void PhysicsData::SetCFDSourceBit(int value) {
	this->CFDSourceBit = value;
}

int PhysicsData::GetCFDSourceBit() const {
	return this->CFDSourceBit;
}

// Crate
int PhysicsData::GetCrate() const {
	return this->CrateNum;
}

// Module
int PhysicsData::GetModule() const {
	return this->ModNum;
}

// Channel
int PhysicsData::GetChannel() const {
	return this->ChanNum;
}

// Location, typically this is crateID*(maxModPerCrate*maxChanPerMod) + modID*(maxChanPerMod) + chanID
// but is overridable within the config file
void PhysicsData::SetLocation(int value) {
	this->Location = value;
}

int PhysicsData::GetLocation() const {
	return this->Location;
}

// Pileup
void PhysicsData::SetPileup(bool value) {
	this->Pileup = value;
}

bool PhysicsData::GetPileup() const {
	return this->Pileup;
}

// Saturation/trace out of range
void PhysicsData::SetSaturation(bool value) {
	this->Saturation = value;
}

bool PhysicsData::GetSaturation() const {
	return this->Saturation;
}

// Phase, need to ask Toby what this means
void PhysicsData::SetPhase(double value) {
	this->Phase = value;
}

double PhysicsData::GetPhase() const {
	return this->Phase;
}

// Raw Trace
void PhysicsData::SetRawTraceLength(const unsigned int value) {
	this->Trace = TraceHelper<uint16_t, float>(value);
}

void PhysicsData::SetRawTrace(const std::vector<uint16_t>& value) {
	this->Trace = TraceHelper<uint16_t, float>(value);
}
void PhysicsData::SetRawTrace(std::vector<uint16_t>&& value) {
	this->Trace = TraceHelper<uint16_t, float>(std::move(value));
}

const std::vector<uint16_t>& PhysicsData::GetRawTrace() const {
	return this->Trace.GetData();
}

std::vector<uint16_t>& PhysicsData::GetRawTraceData() {
	return this->Trace.GetRawData();
}

void PhysicsData::SetRawQDCValue(const unsigned int& idx, const unsigned int& value) {
	this->RawQDCSums[idx] = value;
}

void PhysicsData::SetQDCSumLength(const unsigned int value) {
	this->RawQDCSums = std::vector<unsigned int>(value);
	this->QDCSums = std::vector<double>(value);
}

void PhysicsData::SetQDCValue(const unsigned int& idx, const double& value) {
	this->QDCSums[idx] = value;
}

// QDC Sums
void PhysicsData::SetRawQDCSums(const std::vector<unsigned int>& value) {
	this->RawQDCSums = value;
}
void PhysicsData::SetRawQDCSums(std::vector<unsigned int>&& value) {
	this->RawQDCSums = std::move(value);
}

const std::vector<unsigned int>& PhysicsData::GetRawQDCSums() const {
	return this->RawQDCSums;
}

void PhysicsData::SetQDCSums(const std::vector<double>& value) {
	this->QDCSums = value;
}
void PhysicsData::SetQDCSums(std::vector<double>&& value) {
	this->QDCSums = std::move(value);
}

const std::vector<double>& PhysicsData::GetQDCSums() const {
	return this->QDCSums;
}


namespace {
	// what the label getters return for a hit that has no channel-map labels yet
	const ChannelLabels NoLabels{};
}

void PhysicsData::SetChannelLabels(const ChannelLabels* labels) {
	this->Labels = labels;
}

const ChannelLabels* PhysicsData::GetChannelLabels() const {
	return this->Labels;
}

// Type
const std::string& PhysicsData::GetType() const {
	return (this->Labels != nullptr) ? this->Labels->type : NoLabels.type;
}

// SubType
const std::string& PhysicsData::GetSubType() const {
	return (this->Labels != nullptr) ? this->Labels->subtype : NoLabels.subtype;
}

// Group
const std::string& PhysicsData::GetGroup() const {
	return (this->Labels != nullptr) ? this->Labels->group : NoLabels.group;
}

// Tags
const std::string& PhysicsData::GetTags() const {
	return (this->Labels != nullptr) ? this->Labels->tags : NoLabels.tags;
}

void PhysicsData::SetSummaryID(const std::string& value) {
	this->SummaryID = value;
}

const std::string& PhysicsData::GetSummaryID() const {
	return this->SummaryID;
}

const std::string& PhysicsData::GetUniqueID() const {
	return (this->Labels != nullptr) ? this->Labels->unique_id : NoLabels.unique_id;
}

// Tag List
std::set<std::string> PhysicsData::GetTagList() const {
	return (this->Labels != nullptr) ? this->Labels->taglist : NoLabels.taglist;
}

void PhysicsData::SetESumLeading(unsigned int val) {
	this->ESumLeading = val;
}

unsigned int PhysicsData::GetESumLeading() const {
	return this->ESumLeading;
}

void PhysicsData::SetESumTrailing(unsigned int val) {
	this->ESumTrailing = val;
}

unsigned int PhysicsData::GetESumTrailing() const {
	return this->ESumTrailing;
}
void PhysicsData::SetESumGap(unsigned int val) {
	this->ESumGap = val;
}

unsigned int PhysicsData::GetESumGap() const {
	return this->ESumGap;
}
void PhysicsData::SetESumBaseline(unsigned int val) {
	this->ESumBaseLine = val;
}

unsigned int PhysicsData::GetESumBaseline() const {
	return this->ESumBaseLine;
}

int PhysicsData::GetGlobalChannelID() const {
	return this->globalChannelID;
}

int PhysicsData::GetGlobalBoardID() const {
	return this->globalBoardID;
}

bool PhysicsData::operator<(const PhysicsData& rhs) const {
	return this->TimeStamp < rhs.TimeStamp;
	// return std::tie(this->TimeStamp,this->CrateNum,this->ModNum,this->ChanNum,this->RawEnergy) < std::tie(rhs.TimeStamp,rhs.CrateNum,rhs.ModNum,rhs.ChanNum,rhs.RawEnergy);
}

bool PhysicsData::operator>(const PhysicsData& rhs) const {
	return rhs < (*this);
}

bool PhysicsData::operator<=(const PhysicsData& rhs) const {
	return !((*this) > rhs);
}

bool PhysicsData::operator>=(const PhysicsData& rhs) const {
	return !((*this) < rhs);
}

bool PhysicsData::operator==(const PhysicsData& rhs) const {
	return (this->CrateNum == rhs.CrateNum) and (this->ModNum == rhs.ModNum) and (this->ChanNum == rhs.ChanNum) and (this->RawTimeStamp == rhs.RawTimeStamp) and (this->RawEnergy == rhs.RawEnergy);
}

bool PhysicsData::operator!=(const PhysicsData& rhs) const {
	return !((*this) == rhs);
}

bool PhysicsData::HasTag(const std::string& tagid) const {
	const auto& taglist = (this->Labels != nullptr) ? this->Labels->taglist : NoLabels.taglist;
	return (taglist.find(tagid) != taglist.end());
}

void PhysicsData::SetExternalTimeStamp(uint64_t val) {
	this->ExternalTimestamp = val;
}

uint64_t PhysicsData::GetExternalTimeStamp() const {
	return this->ExternalTimestamp;
}

void PhysicsData::CalcTraceBaseline(const std::pair<size_t, size_t>& region, int polarity) {
	this->Trace.CalcBaseline(region, polarity);
}

void PhysicsData::CalcTracePostBaseline(const std::pair<size_t, size_t>& region) {
	this->Trace.CalcPostBaseline(region);
}

void PhysicsData::SubtractTraceBaseline() {
	this->Trace.SubtractBaseline();
}

void PhysicsData::SubtractTraceMovingBaseline(size_t halfwidth, float rejectthreshold) {
	this->Trace.SubtractMovingBaseline(halfwidth, rejectthreshold);
}

void PhysicsData::CalcTraceQDCSums(const std::vector<size_t>& bounds) {
	this->Trace.CalcQDCSums(bounds);
}

const std::vector<float>& PhysicsData::GetTraceQDCSums() const {
	return this->Trace.GetTQDCSums();
}

const std::vector<float>& PhysicsData::GetBaselineSubtractedTrace() const {
	return this->Trace.GetBaselineSubtractedData();
}

const std::pair<float, float>& PhysicsData::GetTracePreTriggerBaseline() const {
	return this->Trace.GetPreTriggerBaselineInfo();
}

const std::pair<float, float>& PhysicsData::GetTracePostTriggerBaseline() const {
	return this->Trace.GetPostTriggerBaselineInfo();
}

const std::pair<size_t, uint16_t>& PhysicsData::GetTraceMaxInfo() const {
	return this->Trace.GetMaxInfo();
}

const std::pair<size_t, uint16_t>& PhysicsData::GetPSDBoundedTraceMaxInfo() const {
	return this->Trace.GetPSDBoundedMaxInfo();
}

float PhysicsData::InegrateRawTrace(const std::pair<size_t, size_t>& bounds) const {
	return this->Trace.IntegrateRawTrace(bounds);
}

float PhysicsData::AverageRawTrace(const std::pair<size_t, size_t>& bounds) const {
	return this->Trace.AverageRawTrace(bounds);
}

float PhysicsData::IntegrateBaselineSubtractedTrace(const std::pair<size_t, size_t>& bounds) const {
	return this->Trace.IntegrateBaselineSubtractedTrace(bounds);
}

float PhysicsData::AverageBaselineSubtractedTrace(const std::pair<size_t, size_t>& bounds) const {
	return this->Trace.AverageBaselineSubtractedTrace(bounds);
}

void PhysicsData::CalcTraceFixedPSD(const size_t& start, const size_t& mid, const size_t& end) {
	this->Trace.CalcFixedPSD(start, mid, end);
}

const std::tuple<float, float, float>& PhysicsData::GetTraceFixedPSD() const {
	return this->Trace.GetFixedPSD();
}

void PhysicsData::CalcTraceFractionalPSD(const size_t& start, const size_t& end, const float& fraction) {
	this->Trace.CalcFractionalPSD(start, end, fraction);
}

const std::tuple<float, float, float>& PhysicsData::GetTraceFractionalPSD() const {
	return this->Trace.GetFractionalPSD();
}

const std::string& PhysicsData::GetCMapID() const {
	if (this->Labels != nullptr) [[likely]] {
		return this->Labels->cmap_id;
	}
	if (this->CMapID.empty()) {
		this->CMapID = std::to_string(this->CrateNum) + ":" + std::to_string(this->ModNum) + ":" + std::to_string(this->ChanNum);
	}
	return this->CMapID;
}

const float& PhysicsData::GetBaselineSubtractedMaxValue() const {
	return this->Trace.GetBaselineSubtractedMaxValue();
}

const float& PhysicsData::GetBaselineSubtractedPSDBoundedMaxValue() const {
	return this->Trace.GetBaselineSubtractedPSDBoundedMaxValue();
}

void PhysicsData::CalculateTraceDerivatives() {
	this->Trace.CalcRawDerivative();
	this->Trace.CalcBaselineSubtractedDerivative();
}

const std::vector<float>& PhysicsData::GetTraceDerivative() const {
	return this->Trace.GetBaselineSubtractedDataDerivative();
}

const std::vector<uint16_t>& PhysicsData::GetRawTraceDerivative() const {
	return this->Trace.GetDataDerivative();
}

bool PhysicsData::DoesTraceFitValueExist(const std::string& name) const {
	return this->TraceFitInfo.find(name) != this->TraceFitInfo.end();
}

void PhysicsData::AddTraceFitInfo(const std::string& name, double p, double e) {
	this->TraceFitInfo[name] = {p, e};
}

std::pair<double, double> PhysicsData::GetTraceFitValue(const std::string& name) const {
	return this->TraceFitInfo.at(name);
}

double PhysicsData::GetInternalFilterRaw() const {
	return this->InternalFilterRaw;
}

double PhysicsData::GetInternalFilterEnergy() const {
	return this->InternalFilterEnergy;
}

double PhysicsData::GetInternalIntegralRaw() const {
	return this->InternalIntegralRaw;
}

double PhysicsData::GetInternalIntegralEnergy() const {
	return this->InternalIntegralEnergy;
}

double PhysicsData::GetAliasValue() const {
	return this->AliasValue;
}

unsigned int PhysicsData::GetRawQDC(size_t idx) const {
	return this->RawQDCSums.at(idx);
}

double PhysicsData::GetQDC(size_t idx) const {
	return this->QDCSums.at(idx);
}

double PhysicsData::GetNSPerSample() const {
	return this->NSPerSample;
}

void PhysicsData::SetNSPerSample(double ns) {
	this->NSPerSample = ns;
}

double PhysicsData::GetTraceDelayNS() const {
	return this->TraceDelayNS;
}

void PhysicsData::SetTraceDelayNS(double ns) {
	this->TraceDelayNS = ns;
}

double PhysicsData::GetTracePSD() const {
	return this->TracePSDValue;
}

void PhysicsData::SetTracePSD(double value) {
	this->TracePSDValue = value;
}

double PhysicsData::GetTraceLLR() const {
	return this->TraceLLRValue;
}

void PhysicsData::SetTraceLLR(double value) {
	this->TraceLLRValue = value;
}

const PileupResult& PhysicsData::GetTracePileup() const {
	return this->TracePileupValue;
}

void PhysicsData::SetTracePileup(const PileupResult& value) {
	this->TracePileupValue = value;
}

int PhysicsData::GetTracePolarity() const {
	return this->Trace.GetPolarity();
}
