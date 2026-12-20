#include "EventHistoryManager.hpp"
#include "ChannelMap.hpp"
#include "EventSummary.hpp"
#include "ProcessorList.hpp"
#include <chrono>
#include <stdexcept>

EventHistoryManager::EventHistoryManager(const std::string& log, size_t histsize) {
	this->MaxHistorySize = histsize;
	this->History = boost::circular_buffer<EventSummary>(this->MaxHistorySize);
	this->LogName = log;
	this->console = spdlog::get(this->LogName)->clone("EventHistoryManager");
	this->CacheHits = 0;
	this->CacheMisses = 0;
	this->UIDCacheHits = 0;
	this->UIDCacheMisses = 0;
	this->EventCount = 0;
	this->CurrHistorySize = 0;
	this->StopReport = false;
}

unsigned long long EventHistoryManager::GetEventCount() const {
	return this->EventCount.load(std::memory_order_relaxed);
}

void EventHistoryManager::StartProgressReport(int seconds) {
	if (seconds < 1 or this->ReportThread.joinable()) {
		return;
	}
	this->StopReport = false;
	this->ReportThread = std::thread(&EventHistoryManager::ProgressReportLoop, this, seconds);
}

void EventHistoryManager::StopProgressReport() {
	if (not this->ReportThread.joinable()) {
		return;
	}
	{
		std::lock_guard<std::mutex> lock(this->ReportMutex);
		this->StopReport = true;
	}
	this->ReportCondition.notify_all();
	this->ReportThread.join();
}

void EventHistoryManager::ProgressReportLoop(int seconds) {
	const auto starttime = std::chrono::steady_clock::now();
	const auto startcount = this->GetEventCount();
	auto lasttime = starttime;
	auto lastcount = startcount;
	std::unique_lock<std::mutex> lock(this->ReportMutex);
	// wait_for returns true as soon as StopReport is set, false when the interval has passed
	while (not this->ReportCondition.wait_for(lock, std::chrono::seconds(seconds), [this]() { return this->StopReport; })) {
		const auto now = std::chrono::steady_clock::now();
		const auto count = this->GetEventCount();
		// use the measured time, the thread can wake up later than asked
		const double interval = std::chrono::duration<double>(now - lasttime).count();
		const double total = std::chrono::duration<double>(now - starttime).count();
		this->console->info("Processed {} events, {:.0f} events/s (average {:.0f} events/s)", count, (count - lastcount) / interval, (count - startcount) / total);
		lasttime = now;
		lastcount = count;
	}
}

EventHistoryManager::~EventHistoryManager() {
	this->StopProgressReport();
	this->History.clear();
	this->console->info("Received {} Events", this->GetEventCount());
	this->console->info("Cache Hits : {}, Cache Misses : {}", this->CacheHits, this->CacheMisses);
	this->console->info("UID Cache Hits : {}, UID Cache Misses : {}", this->UIDCacheHits, this->UIDCacheMisses);
}

EventSummary* EventHistoryManager::GetCurrentEventSummary() {
	return &(this->History.at(0));
}

EventSummary* EventHistoryManager::GetPreviousEventSummary(size_t offset) {
	if (offset > this->History.size()) {
		throw std::runtime_error("Requested Previous EventSummary is larger than number of events currently stored");
	}
	return &(this->History.at(offset));
	// offset = 0 is the current event
}

EventSummary* EventHistoryManager::GetOldestEventSummary() {
	return &(this->History.back());
}

void EventHistoryManager::InitMappedUIDs(const ChannelMap* cmap, const ProcessorList* proclist) {
	this->CMap = cmap;
	auto config = cmap->GetChannelConfig();
	auto procs = proclist->GetProcessors();
	auto anals = proclist->GetAnalyzers();
	boost::smatch type_match;
	for (const auto& p : procs) {
		for (const auto& kv : p->GetAllDefaultRegex()) {
			auto def_regex = kv.second;
			this->MappedUIDs[def_regex.str()] = std::vector<bool>(cmap->GetMaxGCID(), false);
			for (const auto& kv : config) {
				if (boost::regex_match(kv.second.unique_id, type_match, def_regex, boost::regex_constants::match_continuous)) {
					this->MappedUIDs[def_regex.str()][kv.first] = true;
				}
			}
		}
	}
	for (const auto& a : anals) {
		for (const auto& kv : a->GetAllDefaultRegex()) {
			auto def_regex = kv.second;
			this->MappedUIDs[def_regex.str()] = std::vector<bool>(cmap->GetMaxGCID(), false);
			for (const auto& kv : config) {
				if (boost::regex_match(kv.second.unique_id, type_match, def_regex, boost::regex_constants::match_continuous)) {
					this->MappedUIDs[def_regex.str()][kv.first] = true;
				}
			}
		}
	}
}

const std::vector<bool>* EventHistoryManager::AddMappedUID(const boost::regex& rkey, const std::string& key) {
	if (this->CMap == nullptr) {
		return nullptr;
	}
	std::vector<bool> table(this->CMap->GetMaxGCID(), false);
	boost::smatch type_match;
	for (const auto& kv : this->CMap->GetChannelConfig()) {
		if (boost::regex_match(kv.second.unique_id, type_match, rkey, boost::regex_constants::match_continuous)) {
			table.at(kv.first) = true;
		}
	}
	this->console->debug("Added channel lookup table for regex {}", key);
	auto result = this->MappedUIDs.insert_or_assign(key, std::move(table));
	return &(result.first->second);
}

void EventHistoryManager::RotateBuffer() {
	if (this->History.full() and not this->History.empty()) {
		// reuse the oldest summary for the new event instead of destroying it and building a new one,
		// rotate makes it the front (current) one and keeps the order of the others
		this->History.rotate(std::prev(this->History.end()));
		this->History.front().Reset();
	} else {
		this->History.push_front(EventSummary(this, this->MappedUIDs));
	}
	// only this thread writes the count, so a plain load and store is enough
	const auto count = this->GetEventCount() + 1;
	this->EventCount.store(count, std::memory_order_relaxed);
	this->CurrHistorySize = (count > this->MaxHistorySize) ? this->MaxHistorySize : this->CurrHistorySize + 1;
}

bool EventHistoryManager::IsCurrentEventSummaryEmpty() {
	return this->History.at(0).GetRawEvents().empty();
}

void EventHistoryManager::BuildCurrentEventDetectorSummary() {
	this->History.at(0).BuildDetectorSummary();
	this->History.at(0).AddEventObservable("Event_idx", this->GetEventCount());
}

size_t EventHistoryManager::GetMaxHistorySize() const {
	return this->MaxHistorySize;
}

size_t EventHistoryManager::GetMaxHistoryID() const {
	return this->CurrHistorySize;
}

void EventHistoryManager::SetVeryFirstTime(double ts) {
	this->FirstTime = ts;
}

double EventHistoryManager::GetVeryFirstTime() const {
	return this->FirstTime;
}
