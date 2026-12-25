#ifndef __GENVIEWER_BUFFERS_HPP__
#define __GENVIEWER_BUFFERS_HPP__

#include <memory>

#include "TH1.h"

namespace Viewer {
	/// damm's gain shift XF = A + B * XI from two points XI1 -> XF1 and XI2 -> XF2, NCF channels after it
	///   NCF = 0 : as many channels as the shift needs, NCF = -1 : as many as before
	struct GainShift {
		double xi1 = 0.0;
		double xi2 = 1.0;
		double xf1 = 0.0;
		double xf2 = 1.0;
		int ncf = -1;
		bool set = false;
	};

	/// the memory buffers B1 and B2 of damm, the standard crunch and gain shift
	class Buffers {
	public:
		Buffers();
		/// buffer 1 or 2, nullptr when empty
		TH1D* Get(int which) const;
		void Set(int which, std::unique_ptr<TH1D> his);
		void Zero(int which);
		void Swap();
		int Crunch;
		GainShift Gasp;

	private:
		std::unique_ptr<TH1D> B[2];
	};

	/// a TH1D copy of a 1D histogram of any type, with the same axis
	std::unique_ptr<TH1D> ToTH1D(const TH1& his, const std::string& name);

	/// the counts outside the axes, kept apart from the sums damm gives : 1D underflow and overflow,
	/// 2D the same per axis (a corner bin is in both its x and its y count), TH2Poly the counts outside the polygons
	std::string FlowText(const TH1& his, double coef = 1.0);
	/// gain shift with the counts of each initial channel spread evenly over it, channels are bins counted from 0
	/// the final channels have the bin width and origin of the initial ones, counts shifted outside are lost
	std::unique_ptr<TH1D> ShiftGain(const TH1D& his, const GainShift& shift);
	/// sums every n channels, the channels left over at the end are dropped
	std::unique_ptr<TH1D> CrunchHist(const TH1D& his, int n);
	/// target = target + fac * source channel by channel, target takes the binning of source when it is empty
	void AddScaled(std::unique_ptr<TH1D>& target, const TH1D& source, double fac);
	/// channel by channel combinations used by M2D1, MX, MN, true if both exist
	enum class Combine {
		DIVIDE,
		MAX,
		MIN
	};
	void CombineInto(TH1D& target, const TH1D& other, Combine how, double fac);
} // namespace Viewer

#endif
