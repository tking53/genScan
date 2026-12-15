#include "EventSummary.hpp"
#include "EventHistoryManager.hpp"

EventSummary::EventSummary(EventHistoryManager* hismanager, const boost::container::flat_map<std::string, std::vector<bool>, std::less<>>& table) {
	this->parent = hismanager;
	// point at the manager's table rather than copying it into every event
	this->MappedUIDs = &table;
}

void EventSummary::BuildDetectorSummary() {
	for (auto& evt : this->RawEvents) {
		const auto& type = evt.GetType();
		if (this->KnownTypes.find(type) == this->KnownTypes.end()) {
			this->KnownTypes.insert(type);
		}
	}
}

void EventSummary::GetDetectorSummary(const boost::regex& rkey, std::vector<PhysicsData*>& vec) {
	vec.clear();
	// the regex text, read in place : rkey.str() would build a new string on every call
	const std::string_view keyview = (rkey.size() > 0) ? std::string_view(&*rkey.begin(), rkey.size()) : std::string_view();
	const std::vector<bool>* table = nullptr;
	auto UIDCacheCheck = this->MappedUIDs->find(keyview);
	if (UIDCacheCheck != this->MappedUIDs->end()) [[likely]] {
		this->parent->IncrementUIDCacheHits();
		table = &(UIDCacheCheck->second);
	} else {
		// first time this regex is seen, the manager builds its table from the channel map
		this->parent->IncrementUIDCacheMisses();
		table = this->parent->AddMappedUID(rkey, rkey.str());
	}
	if (table == nullptr) {
		const auto key = rkey.str();
		auto CacheCheck = this->Cache.find(key);
		if (CacheCheck == this->Cache.end()) {
			this->parent->IncrementCacheMisses();
			boost::smatch type_match;
			// The regex cache has been missed, i.e. it isn't a default type list
			for (auto& evt : this->RawEvents) {
				if (boost::regex_match(evt.GetUniqueID(), type_match, rkey, boost::regex_constants::match_continuous)) {
					vec.push_back(&evt);
				}
			}
			this->Cache[key] = vec;
		} else {
			this->parent->IncrementCacheHits();
			vec = CacheCheck->second;
		}
	} else {
		for (auto& evt : this->RawEvents) {
			auto gcid = evt.GetGlobalChannelID();
			if (gcid >= 0 and static_cast<size_t>(gcid) < table->size() and (*table)[gcid]) {
				vec.push_back(&evt);
			}
		}
	}
}

void EventSummary::GetDetectorSummary(const std::string& key, std::vector<PhysicsData*>& vec) {
	// need to assume the regex is correct
	boost::regex rkey(key);
	this->GetDetectorSummary(rkey, vec);
}

void EventSummary::GetDetectorTypeSummary(const std::string& key, std::vector<PhysicsData*>& vec) {
	// need to assume the regex is correct
	boost::regex rkey(key + ":.*");
	this->GetDetectorSummary(rkey, vec);
}

PhysicsData* EventSummary::GetDetectorMaxEvent(const std::vector<PhysicsData*>& evtlist) const {
	PhysicsData* maxevt = nullptr;
	double maxerg = 0.0;
	for (const auto& evt : evtlist) {
		if (evt->GetEnergy() > maxerg) {
			maxevt = evt;
			maxerg = evt->GetEnergy();
		}
	}
	return maxevt;
}

boost::container::devector<PhysicsData>& EventSummary::GetRawEvents() {
	return this->RawEvents;
}

const EventTypeSet& EventSummary::GetKnownTypes() const {
	return this->KnownTypes;
}

void EventSummary::ClearRawEvents() {
	this->RawEvents.clear();
	this->KnownTypes.clear();
	this->Cache.clear();
}

void EventSummary::Reset() {
	this->ClearRawEvents();
	this->EventTags.clear();
	this->EventObservable.clear();
}

void EventSummary::AddEventTag(const std::string& tag) {
	this->EventTags.insert(tag);
}

bool EventSummary::ContainsEventTag(const std::string& tag) const {
	return this->EventTags.find(tag) != this->EventTags.end();
}

void EventSummary::AddEventObservable(const std::string& name, const double& obs) {
	this->EventObservable[name] = obs;
}

std::optional<double> EventSummary::GetEventObservable(const std::string& name) const {
	auto search = this->EventObservable.find(name);
	if (search == this->EventObservable.end()) {
		return std::nullopt;
	} else {
		return std::optional<double>(search->second);
	}
}
