#ifndef __ROOT_DEV_STRUCT_HPP__
#define __ROOT_DEV_STRUCT_HPP__

#include <TString.h>

namespace ProcessorStruct {
	struct RootDev {
		double energy = -999;
		double rawEnergy = -999;
		double timeSansCfd = -999;
		double time = -999;
		bool cfdForcedBit = false;
		double cfdFraction = -999;
		int cfdSourceBit = -999;
		int crateNum = -999;
		int detNum = -999; // the instance number of RD in the xml Map
		int modNum = -999; // the physical module number
		int chanNum = -999; // the physical channel number
		int gchanid = -999;
		int gmodid = -999;
		TString type = "";
		TString subtype = "";
		TString group = "";
		TString tag = "";
		bool pileup = false; // Did pixie detect pileup in the event
		bool saturation = false; // Did the trace go out of the ADC range
		std::vector<unsigned int> trace = {}; // The trace if present
		int tracelength = 0;
		std::vector<double> qdcSums = {}; // output the onboard qdc sums if present
		std::vector<unsigned int> rawqdcSums = {}; // output the onboard qdc sums if present
		int qdclength = 0;
		double tmax = 0.0;
		// Pileup node of the WaveformAnalyzer, -1 and empty without that node
		int tpileup = -1; // other pulses in the trace (after + before), -1 when not searched or without a main pulse
		float tpileupdist = -1.0f; // samples from the main pulse to the first pulse after it, -1 without one
		int tpileupafter = -1; // pulses after the main pulse, -1 when not searched or without a main pulse
		int tpileupbefore = 0; // pulses that start before the main pulse
		float tpileupcross = -1.0f; // sample where the filter of the main pulse goes above the threshold
		float tpileupheight = 0.0f; // highest filter value of the main pulse (ADC)
		std::vector<float> tpileupdists = {}; // distance of each of the first (up to 4) pulses after the main pulse
		std::vector<float> tpileupratios = {}; // their height relative to the main pulse
	};
	static const RootDev DEFAULT_RD_STRUCT;
} // namespace ProcessorStruct

#endif
