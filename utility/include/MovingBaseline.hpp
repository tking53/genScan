#ifndef __MOVING_BASELINE_HPP__
#define __MOVING_BASELINE_HPP__

#include <cmath>
#include <cstddef>
#include <deque>
#include <vector>

/// Subtracts a conditional moving average (CMA, from M.F.) from a trace, the pulse is positive afterwards.
/// The average follows a baseline that moves. Samples further away from it than the threshold (the pulse) are left out.
/// Used by TraceHelper (CMA node of the WaveformAnalyzer) and TracePSD, so that both get the same values.
/// @param[in] halfwidth samples before and after the current one
/// @param[in] polarity +1 or -1
/// @return false when the trace is too short
template<class T, class U>
bool SubtractMovingBaseline(const std::vector<T>& data, const size_t halfwidth, const float threshold, const int polarity, std::vector<U>& result) {
	if (halfwidth < 1 or 2 * halfwidth > data.size()) {
		return false;
	}
	std::deque<float> filter(halfwidth, static_cast<float>(data[0]));
	float sum = static_cast<float>(data[0]) * static_cast<float>(halfwidth);
	auto close = [&](const T& val) {
		return std::abs(static_cast<float>(val) - sum / static_cast<float>(filter.size())) < threshold;
	};
	for (size_t ii = 0; ii < halfwidth; ++ii) {
		if (close(data[ii])) {
			filter.push_back(static_cast<float>(data[ii]));
			sum += static_cast<float>(data[ii]);
		}
	}

	result.resize(data.size());
	for (size_t ii = 0; ii < data.size(); ++ii) {
		if (close(data[ii])) {
			if (ii + halfwidth < data.size()) {
				if (filter.size() >= halfwidth * 2 + 1) {
					sum -= filter.front();
					filter.pop_front();
				}
				filter.push_back(static_cast<float>(data[ii]));
				sum += static_cast<float>(data[ii]);
			} else if (filter.size() > 1) {
				sum -= filter.front();
				filter.pop_front();
			}
		}
		const float diff = static_cast<float>(data[ii]) - sum / static_cast<float>(filter.size());
		result[ii] = static_cast<U>(polarity < 0 ? -diff : diff);
	}
	return true;
}

#endif
