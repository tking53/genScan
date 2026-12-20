#ifndef __TRACE_HELPER_HPP__
#define __TRACE_HELPER_HPP__

#include <algorithm>
#include <cmath>
#include <deque>
#include <stdexcept>
#include <vector>
#include <string>
#include <initializer_list>
#include <utility>
#include <tuple>
#include <numeric>
#include <iostream>

#include "MathFunctions.hpp"

template<class T, class U>
class TraceHelper final {
public:
	TraceHelper()
		: data(std::vector<T>())
		, BaselineSubMax(0.0)
		, BaselineSubPSDBoundedMax(0.0)
		, Polarity(1) {
	}

	TraceHelper(const unsigned int len)
		: data(std::vector<T>(len))
		, BaselineSubMax(0.0)
		, BaselineSubPSDBoundedMax(0.0)
		, Polarity(1) {
	}

	TraceHelper(const std::vector<T>& val)
		: data(val)
		, BaselineSubMax(0.0)
		, BaselineSubPSDBoundedMax(0.0)
		, Polarity(1) {
	}

	TraceHelper(std::initializer_list<T> val)
		: data(val)
		, BaselineSubMax(0.0)
		, BaselineSubPSDBoundedMax(0.0)
		, Polarity(1) {
	}

	TraceHelper(const TraceHelper& other)
		: data(other.data)
		, derivative_data(other.derivative_data)
		, data_baselinesub(other.data_baselinesub)
		, derivative_data_baselinesub(other.derivative_data_baselinesub)
		, TQDCSums(other.TQDCSums)
		, PreTriggerBaselineInfo(other.PreTriggerBaselineInfo)
		, PostTriggerBaselineInfo(other.PostTriggerBaselineInfo)
		, MaxInfo(other.MaxInfo)
		, PSDBoundedMaxInfo(other.PSDBoundedMaxInfo)
		, FixedPSD(other.FixedPSD)
		, FractionalPSD(other.FractionalPSD)
		, BaselineSubMax(other.BaselineSubMax)
		, BaselineSubPSDBoundedMax(other.BaselineSubPSDBoundedMax)
		, Polarity(other.Polarity) {
	}

	TraceHelper& operator=(const TraceHelper& other) {
		if (this != &other) {
			data.clear();
			data = other.data;
			derivative_data.clear();
			derivative_data = other.derivative_data;
			data_baselinesub.clear();
			data_baselinesub = other.data_baselinesub;
			derivative_data_baselinesub.clear();
			derivative_data_baselinesub = other.derivative_data_baselinesub;
			TQDCSums = other.TQDCSums;
			PreTriggerBaselineInfo = other.PreTriggerBaselineInfo;
			PostTriggerBaselineInfo = other.PostTriggerBaselineInfo;
			MaxInfo = other.MaxInfo;
			PSDBoundedMaxInfo = other.PSDBoundedMaxInfo;
			FixedPSD = other.FixedPSD;
			FractionalPSD = other.FractionalPSD;
			BaselineSubMax = other.BaselineSubMax;
			BaselineSubPSDBoundedMax = other.BaselineSubPSDBoundedMax;
			Polarity = other.Polarity;
		}
		return *this;
	}

	TraceHelper(TraceHelper&& other) noexcept
		: data(std::move(other.data))
		, derivative_data(std::move(other.derivative_data))
		, data_baselinesub(std::move(other.data_baselinesub))
		, derivative_data_baselinesub(std::move(other.derivative_data_baselinesub))
		, TQDCSums(std::move(other.TQDCSums))
		, PreTriggerBaselineInfo(std::move(other.PreTriggerBaselineInfo))
		, PostTriggerBaselineInfo(std::move(other.PostTriggerBaselineInfo))
		, MaxInfo(std::move(other.MaxInfo))
		, PSDBoundedMaxInfo(std::move(other.PSDBoundedMaxInfo))
		, FixedPSD(std::move(other.FixedPSD))
		, FractionalPSD(std::move(other.FractionalPSD))
		, BaselineSubMax(other.BaselineSubMax)
		, BaselineSubPSDBoundedMax(other.BaselineSubPSDBoundedMax)
		, Polarity(other.Polarity) {
	}

	TraceHelper& operator=(TraceHelper&& other) noexcept {
		if (this != &other) {
			data.clear();
			data = std::move(other.data);
			derivative_data.clear();
			derivative_data = std::move(other.derivative_data);
			data_baselinesub.clear();
			data_baselinesub = std::move(other.data_baselinesub);
			derivative_data_baselinesub.clear();
			derivative_data_baselinesub = std::move(other.derivative_data_baselinesub);
			TQDCSums = std::move(other.TQDCSums);
			PreTriggerBaselineInfo = std::move(other.PreTriggerBaselineInfo);
			PostTriggerBaselineInfo = std::move(other.PostTriggerBaselineInfo);
			MaxInfo = std::move(other.MaxInfo);
			PSDBoundedMaxInfo = std::move(other.PSDBoundedMaxInfo);
			FixedPSD = std::move(other.FixedPSD);
			FractionalPSD = std::move(other.FractionalPSD);
			BaselineSubMax = other.BaselineSubMax;
			BaselineSubPSDBoundedMax = other.BaselineSubPSDBoundedMax;
			Polarity = other.Polarity;
		}
		return *this;
	}

	const std::vector<T>& GetData() const {
		return data;
	}

	std::vector<T>& GetRawData() {
		return data;
	}

	const std::vector<T>& GetDataDerivative() const {
		return derivative_data;
	}

	const std::vector<U>& GetBaselineSubtractedDataDerivative() const {
		return derivative_data_baselinesub;
	}

	size_t GetSize() const {
		return data.size();
	}

	/// @brief mean and standard deviation of the trace in [first, second), and the largest sample of the whole trace
	/// @param[in] polarity +1 positive pulses, -1 negative pulses, 0 decide from the largest deviation
	/// The baseline subtracted trace is made by SubtractBaseline or SubtractMovingBaseline afterwards.
	void CalcBaseline(const std::pair<size_t, size_t>& region, const int polarity) {
		this->CheckBounds(region, "baseline");
		Math::Average(region.first, region.second, this->data, this->PreTriggerBaselineInfo.first);
		Math::StdDev(region.first, region.second, this->PreTriggerBaselineInfo.first, this->data, this->PreTriggerBaselineInfo.second);

		const auto [lowest, highest] = std::minmax_element(this->data.begin(), this->data.end());
		if (polarity == 0) {
			const U mean = this->PreTriggerBaselineInfo.first;
			this->Polarity = (mean - static_cast<U>(*lowest) > static_cast<U>(*highest) - mean) ? -1 : 1;
		} else {
			this->Polarity = polarity > 0 ? 1 : -1;
		}
		this->MaxInfo = this->FindMax(0, this->data.size());
	}

	/// @brief mean and standard deviation of the trace after the pulse
	void CalcPostBaseline(const std::pair<size_t, size_t>& region) {
		this->CheckBounds(region, "post baseline");
		Math::Average(region.first, region.second, this->data, this->PostTriggerBaselineInfo.first);
		Math::StdDev(region.first, region.second, this->PostTriggerBaselineInfo.first, this->data, this->PostTriggerBaselineInfo.second);
	}

	/// @brief subtract the mean of CalcBaseline from the trace, the pulse is positive afterwards
	void SubtractBaseline() {
		const U mean = this->PreTriggerBaselineInfo.first;
		this->data_baselinesub.resize(this->data.size());
		for (size_t ii = 0; ii < this->data.size(); ++ii) {
			const U val = static_cast<U>(this->data[ii]);
			this->data_baselinesub[ii] = (this->Polarity < 0) ? mean - val : val - mean;
		}
		// we're going to assume this does not shift from the original position
		this->BaselineSubMax = this->data_baselinesub[this->MaxInfo.first];
	}

	/// @brief subtract a conditional moving average (CMA, from M.F.) from the trace, the pulse is positive afterwards
	/// CalcBaseline has to be called first.
	/// @param[in] halfWidth samples before and after the current one
	/// @param[in] rejectThreshold samples further away from the moving average (the pulse) are not added to it
	void SubtractMovingBaseline(const size_t halfWidth, const float rejectThreshold) {
		if (halfWidth < 1 or 2 * halfWidth > this->data.size()) {
			throw std::runtime_error("TraceHelper : the CMA halfWidth does not fit in the trace");
		}
		auto preload = this->data[0];
		std::deque<float> movingbaseline_filter(halfWidth, preload);
		float movingbaseline_value = preload * halfWidth;
		for (size_t ii = 0; ii < halfWidth; ++ii) {
			if (std::abs(static_cast<float>(this->data[ii]) - movingbaseline_value / static_cast<float>(movingbaseline_filter.size())) < rejectThreshold) {
				movingbaseline_filter.push_back(this->data[ii]);
				movingbaseline_value += this->data[ii];
			}
		}

		this->data_baselinesub.resize(this->data.size());
		for (size_t ii = 0; ii < this->data.size(); ++ii) {
			if (std::abs(static_cast<float>(this->data[ii]) - movingbaseline_value / static_cast<float>(movingbaseline_filter.size())) < rejectThreshold) {
				if (ii + halfWidth < this->data.size()) {
					if (movingbaseline_filter.size() >= halfWidth * 2 + 1) {
						movingbaseline_value -= movingbaseline_filter.front();
						movingbaseline_filter.pop_front();
					}
					movingbaseline_filter.push_back(this->data[ii]);
					movingbaseline_value += this->data[ii];
				} else {
					movingbaseline_value -= movingbaseline_filter.front();
					movingbaseline_filter.pop_front();
				}
			}
			const U diff = this->data[ii] - movingbaseline_value / static_cast<float>(movingbaseline_filter.size());
			this->data_baselinesub[ii] = (this->Polarity < 0) ? -diff : diff;
		}
		// we're going to assume this does not shift from the original position
		this->BaselineSubMax = this->data_baselinesub[this->MaxInfo.first];
	}

	/// @brief sums of the baseline subtracted trace, one between each pair of neighbouring bounds
	void CalcQDCSums(const std::vector<size_t>& bounds) {
		this->TQDCSums.clear();
		for (size_t ii = 1; ii < bounds.size(); ++ii) {
			this->CheckBounds({bounds[ii - 1], bounds[ii]}, "QDC");
			const double sum = std::accumulate(this->data_baselinesub.begin() + bounds[ii - 1], this->data_baselinesub.begin() + bounds[ii], 0.0);
			this->TQDCSums.push_back(static_cast<U>(sum));
		}
	}

	/// @brief empty until SubtractBaseline or SubtractMovingBaseline is called
	const std::vector<U>& GetBaselineSubtractedData() const {
		return this->data_baselinesub;
	}

	void CalcRawDerivative() {
		derivative_data.clear();
		derivative_data = data;
		std::adjacent_difference(derivative_data.begin(), derivative_data.end(), derivative_data.begin());
	}

	void CalcBaselineSubtractedDerivative() {
		derivative_data_baselinesub.clear();
		derivative_data_baselinesub = data_baselinesub;
		std::adjacent_difference(derivative_data_baselinesub.begin(), derivative_data_baselinesub.end(), derivative_data_baselinesub.begin());
	}

	const U& GetPreTriggerBaseline() const {
		return this->PreTriggerBaselineInfo.first;
	}

	const U& GetPreTriggerBaselineSTDDev() const {
		return this->PreTriggerBaselineInfo.second;
	}

	const U& GetPostTriggerBaseline() const {
		return this->PostTriggerBaselineInfo.first;
	}

	const U& GetPostTriggerBaselineSTDDev() const {
		return this->PostTriggerBaselineInfo.second;
	}

	const std::vector<U>& GetTQDCSums() const {
		return this->TQDCSums;
	}

	const size_t& GetMaxPos() const {
		return this->MaxInfo.first;
	}

	const T& GetMaxVal() const {
		return this->MaxInfo.second;
	}

	const std::pair<size_t, T>& GetMaxInfo() const {
		return this->MaxInfo;
	}

	const size_t& GetPSDBoundedMaxPos() const {
		return this->PSDBoundedMaxInfo.first;
	}

	const T& GetPSDBoundedMaxVal() const {
		return this->PSDBoundedMaxInfo.second;
	}

	const std::pair<size_t, T>& GetPSDBoundedMaxInfo() const {
		return this->PSDBoundedMaxInfo;
	}

	const std::pair<U, U>& GetPreTriggerBaselineInfo() const {
		return this->PreTriggerBaselineInfo;
	}

	const std::pair<U, U>& GetPostTriggerBaselineInfo() const {
		return this->PostTriggerBaselineInfo;
	}

	U IntegrateRawTrace(const std::pair<size_t, size_t>& bounds) const {
		U val;
		Math::Integrate(bounds.first, bounds.second, this->data, val);
		return val;
	}

	U IntegrateRawTrace(const size_t& start, const size_t& end) const {
		U val;
		Math::Integrate(start, end, this->data, val);
		return val;
	}

	U AverageRawTrace(const std::pair<size_t, size_t>& bounds) const {
		U val;
		Math::Average(bounds.first, bounds.second, this->data, val);
		return val;
	}

	U AverageRawTrace(const size_t& start, const size_t& end) const {
		U val;
		Math::Average(start, end, this->data, val);
		return val;
	}

	U IntegrateBaselineSubtractedTrace(const std::pair<size_t, size_t>& bounds) const {
		U val;
		Math::Integrate(bounds.first, bounds.second, this->data_baselinesub, val);
		return val;
	}

	U IntegrateBaselineSubtractedTrace(const size_t& start, const size_t& end) const {
		U val;
		Math::Integrate(start, end, this->data_baselinesub, val);
		return val;
	}

	U AverageBaselineSubtractedTrace(const std::pair<size_t, size_t>& bounds) const {
		U val;
		Math::Average(bounds.first, bounds.second, this->data_baselinesub, val);
		return val;
	}

	U AverageBaselineSubtractedTrace(const size_t& start, const size_t& end) const {
		U val;
		Math::Average(start, end, this->data_baselinesub, val);
		return val;
	}

	const U& GetBaselineSubtractedMaxValue() const {
		return this->BaselineSubMax;
	}

	const U& GetBaselineSubtractedPSDBoundedMaxValue() const {
		return this->BaselineSubPSDBoundedMax;
	}

	/// @brief integrals of the baseline subtracted trace from start to mid and from mid to end, and the largest sample in between
	void CalcFixedPSD(const size_t& start, const size_t& mid, const size_t& end) {
		this->CheckBounds({start, mid}, "fixed PSD");
		this->CheckBounds({mid, end}, "fixed PSD");
		U pre = this->IntegrateBaselineSubtractedTrace(start, mid);
		U post = this->IntegrateBaselineSubtractedTrace(mid, end);

		this->PSDBoundedMaxInfo = this->FindMax(start, end);
		this->BaselineSubPSDBoundedMax = this->data_baselinesub[this->PSDBoundedMaxInfo.first];

		this->FixedPSD = std::make_tuple(pre, post, post / (pre + post));
	}

	void CalcFractionalPSD(const size_t& presize, const size_t& postsize, const float& fraction) {
		size_t mid = 0;
		U stopval = (BaselineSubMax * fraction);
		for (size_t idx = MaxInfo.first; idx < data_baselinesub.size(); ++idx) {
			if (data_baselinesub[idx] <= stopval) {
				mid = idx;
				break;
			}
		}
		size_t start = ((mid - presize) < mid) ? (mid - presize) : 0;
		size_t stop = ((mid + postsize) < data_baselinesub.size()) ? (mid + postsize) : (data_baselinesub.size() - mid);
		U pre = this->IntegrateBaselineSubtractedTrace(start, mid);
		U post = this->IntegrateBaselineSubtractedTrace(mid, stop);
		this->FractionalPSD = std::make_tuple(pre, post, post / (pre + post));
	}

	const std::tuple<U, U, U>& GetFixedPSD() const {
		return this->FixedPSD;
	}

	const std::tuple<U, U, U>& GetFractionalPSD() const {
		return this->FractionalPSD;
	}

private:
	void CheckBounds(const std::pair<size_t, size_t>& bounds, const std::string& what) const {
		if (bounds.first >= bounds.second or bounds.second > this->data.size()) {
			throw std::runtime_error("TraceHelper : " + what + " bounds " + std::to_string(bounds.first) + " to " + std::to_string(bounds.second) + " don't fit in a trace with " + std::to_string(this->data.size()) + " samples");
		}
	}

	/// position and value of the largest sample in [start, end), the smallest one for negative pulses
	std::pair<size_t, T> FindMax(const size_t start, const size_t end) const {
		const auto first = this->data.begin() + start;
		const auto last = this->data.begin() + end;
		const auto it = (this->Polarity < 0) ? std::min_element(first, last) : std::max_element(first, last);
		return {static_cast<size_t>(std::distance(this->data.begin(), it)), *it};
	}

	std::vector<T> data;
	std::vector<T> derivative_data;
	std::vector<U> data_baselinesub;
	std::vector<U> derivative_data_baselinesub;
	std::vector<U> TQDCSums;
	std::pair<U, U> PreTriggerBaselineInfo;
	std::pair<U, U> PostTriggerBaselineInfo;
	std::pair<size_t, T> MaxInfo;
	std::pair<size_t, T> PSDBoundedMaxInfo;
	std::tuple<U, U, U> FixedPSD;
	std::tuple<U, U, U> FractionalPSD;
	U BaselineSubMax;
	U BaselineSubPSDBoundedMax;
	int Polarity; ///< +1 or -1, set by CalcBaseline
};

#endif
