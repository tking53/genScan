#ifndef __DLS_STRUCT_HPP__
#define __DLS_STRUCT_HPP__

#include <TString.h>

namespace ProcessorStruct {
	struct DLS {
		double psd = -999.0;
		double energy = 0.0;
		double ts = -999.0;
		double tmax = -1.0;
		bool saturate = false;
		bool pileup = false;
		TString subtype = "";
		TString group = "";
		TString tag = "";
		int det = -1; ///< detector number, the group in the xml Map. Select with this in TTree::Draw, not with the group string
		double llr = -999.0; ///< ln(likelihood of the PSD for a neutron / for a gamma), only with psd_source="trace" and bands in the weight file
		int tpileup = -1; ///< other pulses in the trace (before and after), only with the Pileup node of the WaveformAnalyzer, -1 without a main pulse
		float tpileupdist = -1.0f; ///< samples from the main pulse to the first pulse after it, -1 without one
	};
	static const DLS DEFAULT_DLS_STRUCT;


} // namespace ProcessorStruct

#endif
