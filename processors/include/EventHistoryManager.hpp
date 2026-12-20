#ifndef __EVENT_HISTORY_MANAGER_HPP__
#define __EVENT_HISTORY_MANAGER_HPP__

#include <atomic>
#include <condition_variable>
#include <memory>
#include <mutex>
#include <set>
#include <string>
#include <thread>
#include <tuple>

#include <spdlog/common.h>
#include <spdlog/spdlog.h>
#include <spdlog/cfg/env.h>
#include <spdlog/fmt/ostr.h>
#include <spdlog/sinks/basic_file_sink.h>
#include <spdlog/sinks/stdout_color_sinks.h>

#include <boost/container/flat_map.hpp>
#include <boost/container/devector.hpp>
#include <boost/regex.hpp>
#include <boost/circular_buffer.hpp>

#include "ChannelMap.hpp"
#include "PhysicsData.hpp"
#include "EventSummary.hpp"

class ProcessorList;
class EventSummary;

class EventHistoryManager {
public:
	EventHistoryManager(const std::string&, size_t);
	~EventHistoryManager();

	void InitMappedUIDs(const ChannelMap*, const ProcessorList*);
	/// per global channel id, does the channel's unique id match the regex, built from the channel map the first
	/// time a regex is seen (e.g. processors nested inside another processor), nullptr if there is no channel map
	const std::vector<bool>* AddMappedUID(const boost::regex&, const std::string&);

	unsigned long long GetEventCount() const;

	/// log the total number of events and the events/s every given number of seconds from a separate thread,
	/// less than 1 disables the report. The thread only reads EventCount, never the events themselves.
	void StartProgressReport(int);
	/// stop the report right away (doesn't wait for the interval to end), does nothing if it isn't running
	void StopProgressReport();

	void RotateBuffer();

	EventSummary* GetCurrentEventSummary();
	bool IsCurrentEventSummaryEmpty();
	void BuildCurrentEventDetectorSummary();

	EventSummary* GetPreviousEventSummary(size_t);
	EventSummary* GetOldestEventSummary();

	inline void IncrementUIDCacheHits() {
		++(this->UIDCacheHits);
	}

	inline void IncrementUIDCacheMisses() {
		++(this->UIDCacheMisses);
	}

	inline void IncrementCacheHits() {
		++(this->CacheHits);
	}

	inline void IncrementCacheMisses() {
		++(this->CacheMisses);
	}

	size_t GetMaxHistoryID() const;
	size_t GetMaxHistorySize() const;

	void SetVeryFirstTime(double);
	double GetVeryFirstTime() const;

private:
	void ProgressReportLoop(int);

	std::string LogName;
	std::shared_ptr<spdlog::logger> console;
	size_t MaxHistorySize;
	size_t CurrHistorySize;

	std::atomic<unsigned long long> EventCount; ///< only written by the scan thread, also read by the report thread

	boost::circular_buffer<EventSummary> History;

	boost::container::flat_map<std::string, std::vector<bool>> MappedUIDs;
	const ChannelMap* CMap = nullptr;
	unsigned long long UIDCacheHits;
	unsigned long long UIDCacheMisses;
	unsigned long long CacheHits;
	unsigned long long CacheMisses;
	double FirstTime;

	std::thread ReportThread;
	std::mutex ReportMutex; ///< protects StopReport
	std::condition_variable ReportCondition;
	bool StopReport;
};

#endif
