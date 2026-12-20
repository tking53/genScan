#ifndef __TRACE_HELPER_HPP__
#define __TRACE_HELPER_HPP__

#include <algorithm>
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
		, BaselineSubPSDBoundedMax(0.0) {
	}

	TraceHelper(const unsigned int len)
		: data(std::vector<T>(len))
		, BaselineSubMax(0.0)
		, BaselineSubPSDBoundedMax(0.0) {
	}

	TraceHelper(const std::vector<T>& val)
		: data(val)
		, BaselineSubMax(0.0)
		, BaselineSubPSDBoundedMax(0.0) {
	}

	TraceHelper(std::initializer_list<T> val)
		: data(val)
		, BaselineSubMax(0.0)
		, BaselineSubPSDBoundedMax(0.0) {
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
		, BaselineSubPSDBoundedMax(other.BaselineSubPSDBoundedMax) {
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
		, BaselineSubPSDBoundedMax(other.BaselineSubPSDBoundedMax) {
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

	void AnalyzeWaveform(const std::pair<size_t, size_t>& PreTrigRegion, const std::pair<size_t, size_t>& PostTrigRegion, const std::vector<size_t>& QDCBounds, const bool& inverttrace, const bool& usecma, const std::tuple<size_t, float>& cmaparams) {
		if (PreTrigRegion.first >= PreTrigRegion.second) {
			throw std::runtime_error("TraceHelper::AnalyzeWaveform(const std::pair<size_t,size_t>& PreTrigRegion,const std::pair<size_t,size_t>& PostTrigRegion,const std::vector<size_t>& QDCBounds) PreTrigRegion.first > PreTrigRegion.second");
		}

		if (PreTrigRegion.first > data.size()) {
			throw std::runtime_error("TraceHelper::AnalyzeWaveform(const std::pair<size_t,size_t>& PreTrigRegion,const std::pair<size_t,size_t>& PostTrigRegion,const std::vector<size_t>& QDCBounds) PreTrigRegion.first >= data.size()");
		}

		if (PreTrigRegion.second > data.size()) {
			throw std::runtime_error("TraceHelper::AnalyzeWaveform(const std::pair<size_t,size_t>& PreTrigRegion,const std::pair<size_t,size_t>& PostTrigRegion,const std::vector<size_t>& QDCBounds) PreTrigRegion.second >= data.size()");
		}

		if (PostTrigRegion.first >= PostTrigRegion.second) {
			throw std::runtime_error("TraceHelper::AnalyzeWaveform(const std::pair<size_t,size_t>& PostTrigRegion,const std::pair<size_t,size_t>& PostTrigRegion,const std::vector<size_t>& QDCBounds) PostTrigRegion.first > PostTrigRegion.second");
		}

		if (PostTrigRegion.first > data.size()) {
			throw std::runtime_error("TraceHelper::AnalyzeWaveform(const std::pair<size_t,size_t>& PostTrigRegion,const std::pair<size_t,size_t>& PostTrigRegion,const std::vector<size_t>& QDCBounds) PostTrigRegion.first >= data.size()");
		}

		if (PostTrigRegion.second > data.size()) {
			throw std::runtime_error("TraceHelper::AnalyzeWaveform(const std::pair<size_t,size_t>& PostTrigRegion,const std::pair<size_t,size_t>& PostTrigRegion,const std::vector<size_t>& QDCBounds) PostTrigRegion.second >= data.size()");
		}

		if (usecma and 2 * std::get<0>(cmaparams) > data.size()) {
			throw std::runtime_error("TraceHelper::AnalyzeWaveform(const std::pair<size_t,size_t>& PostTrigRegion,const std::pair<size_t,size_t>& PostTrigRegion,const std::vector<size_t>& QDCBounds) CMA.halfWidth >= data.size()");
		}

		for (size_t ii = 0; ii < QDCBounds.size(); ++ii) {
			if (QDCBounds.at(ii) > data.size()) {
				std::string mess = "TraceHelper::AnalyzeWaveform(const std::pair<size_t,size_t>& PostTrigRegion,const std::pair<size_t,size_t>& PostTrigRegion,const std::vector<size_t>& QDCBounds) QDCBounds[" + std::to_string(ii) + "] >= data.size()";
				throw std::runtime_error(mess);
			}
		}

		for (size_t ii = 1; ii < QDCBounds.size(); ++ii) {
			if (QDCBounds.at(ii) <= QDCBounds.at(ii - 1)) {
				std::string mess = "TraceHelper::AnalyzeWaveform(const std::pair<size_t,size_t>& PostTrigRegion,const std::pair<size_t,size_t>& PostTrigRegion,const std::vector<size_t>& QDCBounds) QDCBounds[" + std::to_string(ii) + "] <= QDCBounds[" + std::to_string(ii - 1) + "]";
				throw std::runtime_error(mess);
			}
		}

		Math::Average(PreTrigRegion.first, PreTrigRegion.second, this->data, this->PreTriggerBaselineInfo.first);
		Math::StdDev(PreTrigRegion.first, PreTrigRegion.second, this->PreTriggerBaselineInfo.first, this->data, this->PreTriggerBaselineInfo.second);

		Math::Average(PostTrigRegion.first, PostTrigRegion.second, this->data, this->PostTriggerBaselineInfo.first);
		Math::StdDev(PostTrigRegion.first, PostTrigRegion.second, this->PostTriggerBaselineInfo.first, this->data, this->PostTriggerBaselineInfo.second);
		for (size_t ii = 1; ii < QDCBounds.size(); ++ii) {
			T sum;
			Math::Integrate(QDCBounds.at(ii - 1), QDCBounds.at(ii), this->data, sum);
			this->TQDCSums.push_back(sum);
		}

		auto maxval = (inverttrace) ? std::min_element(this->data.begin(), this->data.end()) : std::max_element(this->data.begin(), this->data.end());
		this->MaxInfo = std::make_pair(std::distance(this->data.begin(), maxval), *maxval);

		this->data_baselinesub = std::vector<U>(data.size(), 0.0);
		if (not usecma) {
			size_t idx = 0;
			for (const auto& val : data) {
				this->data_baselinesub[idx] = (inverttrace) ? this->PreTriggerBaselineInfo.first - static_cast<U>(val)
									    : static_cast<U>(val) - this->PreTriggerBaselineInfo.first;
				++idx;
			}
		}else{
			// need to do CMA processing from M.F.
			auto preload = this->data[0];
			auto halfWidth = std::get<0>(cmaparams);
			auto rejectThreshold = std::get<1>(cmaparams);
			std::deque<float> movingbaseline_filter(halfWidth,preload);
			float movingbaseline_value = preload * halfWidth;
			for (size_t ii = 0; ii < halfWidth; ++ii) {
				if (abs(static_cast<float>(this->data[ii]) - movingbaseline_value / static_cast<float>(movingbaseline_filter.size())) < rejectThreshold) {
					movingbaseline_filter.push_back(this->data[ii]);
					movingbaseline_value += this->data[ii];
				}
			}

			for (size_t ii = 0; ii < this->data.size(); ++ii) {
				if (abs(static_cast<float>(this->data[ii]) - movingbaseline_value / static_cast<float>(movingbaseline_filter.size())) < rejectThreshold) {
					if ( ii + halfWidth < this->data.size() ){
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
				this->data_baselinesub[ii] = movingbaseline_value / static_cast<float>(movingbaseline_filter.size());
			}
			for (size_t ii = 0; ii < this->data.size(); ++ii) {
				this->data_baselinesub[ii] = this->data[ii] - this->data_baselinesub[ii];
			}
		}
		// we're going to assume this does not shift from the original position
		this->BaselineSubMax = this->data_baselinesub[this->MaxInfo.first];
		// std::cout << "bline: (" <<  PreTriggerBaselineInfo.first << ',' << PreTriggerBaselineInfo.second
		//	  << ") max: (" << MaxInfo.first << ',' << MaxInfo.second
		//	  << ") maxsub: " << BaselineSubMax
		//	  << std::endl;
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

	const std::vector<T>& GetTQDCSums() const {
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

	void CalcFixedPSD(const size_t& start, const size_t& mid, const size_t& end, const bool& inverttrace) {
		// U pre = this->IntegrateRawTrace(start,mid);
		// U post = this->IntegrateRawTrace(mid,end);
		U pre = this->IntegrateBaselineSubtractedTrace(start, mid);
		U post = this->IntegrateBaselineSubtractedTrace(mid, end);

		auto maxval = (inverttrace) ? std::min_element(this->data.begin() + start, this->data.begin() + end) : std::max_element(this->data.begin() + start, this->data.begin() + end);
		this->PSDBoundedMaxInfo = std::make_pair(std::distance(this->data.begin(), maxval), *maxval);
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
	std::vector<T> data;
	std::vector<T> derivative_data;
	std::vector<U> data_baselinesub;
	std::vector<U> derivative_data_baselinesub;
	std::vector<T> TQDCSums;
	std::pair<U, U> PreTriggerBaselineInfo;
	std::pair<U, U> PostTriggerBaselineInfo;
	std::pair<size_t, T> MaxInfo;
	std::pair<size_t, T> PSDBoundedMaxInfo;
	std::tuple<U, U, U> FixedPSD;
	std::tuple<U, U, U> FractionalPSD;
	U BaselineSubMax;
	U BaselineSubPSDBoundedMax;
};

#endif
