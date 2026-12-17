#include "Super3HenProcessor.hpp"

#include "EventSummary.hpp"
#include "HistogramManager.hpp"

#include <TAxis.h>
#include <TColor.h>
#include <TGraph.h>
#include <TH2.h>
#include <TH2F.h>
#include <TH2Poly.h>
#include <TList.h>
#include <TMath.h>
#include <TTree.h>

#include <array>
#include <cmath>
#include <stdexcept>

Super3HenProcessor::Super3HenProcessor(const std::string& log)
: Processor(log, "Super3HenProcessor", {"s3hen"}) {
    this->h1dsettings = {
        {1,{10000,0,10000}},
        {2,{200,0,200}},
        {3,{10000,0,10000}},
        {4,{10000,0,10000}}
    };

    this->h2dsettings = {
        {10,{10000, 0, 10000, 250, 0, 250}},
        {11,{10000, 0, 10000, 20, 0, 20}},
        {12,{10000, 0, 10000, 5, 0, 5}},
        {13,{200, 0, 200, 250, 0, 250}},
        {14,{200, 0, 200, 250, 0, 250}},
        {15,{200, 0, 200, 250, 0, 250}},

    };
    
}

[[maybe_unused]] bool Super3HenProcessor::PreProcess(EventHistoryManager* eventhistory, PLOTS::PlotRegistry* hismanager, [[maybe_unused]] CUTS::CutRegistry* cutmanager) {
    Processor::PreProcess();
    
    auto summary = eventhistory->GetCurrentEventSummary();
    summary->GetDetectorSummary(this->AllDefaultRegex["s3hen"], this->SummaryData);
    
    auto S3H_01 = hismanager->GetPlot<TH1*>("S3H_01");
    auto S3H_02 = hismanager->GetPlot<TH1*>("S3H_02");
    auto S3H_03 = hismanager->GetPlot<TH1*>("S3H_03");
    auto S3H_04 = hismanager->GetPlot<TH1*>("S3H_04");
    auto S3H_10 = hismanager->GetPlot<TH2*>("S3H_10");
    auto S3H_11 = hismanager->GetPlot<TH2*>("S3H_11");
    auto S3H_13 = hismanager->GetPlot<TH2*>("S3H_13");
    auto S3H_14 = hismanager->GetPlot<TH2*>("S3H_14");
    auto S3H_15 = hismanager->GetPlot<TH2*>("S3H_15");
    auto S3H_12 = hismanager->GetPlot<TH2*>("S3H_12");

    // take the outline drawn over an empty hole off a map once the hole is hit in it
    const auto removeEmptyOutline = [this](TH2Poly* histogram, size_t plotIndex, HolePosition& position, const std::string& holeID) {
        TGraph*& outline = position.outlines[plotIndex];
        if (outline != nullptr) {
            histogram->GetListOfFunctions()->Remove(outline);
            delete outline;
            outline = nullptr;
            this->EmptyHoleOutlines[plotIndex].erase(holeID);
        }
    };
    
    ProcessorStruct::S3H rootstruct = ProcessorStruct::DEFAULT_S3H_STRUCT;

    for (const auto& evt : this->SummaryData) {

        // what the channel labels give is worked out on the first hit of each channel
        ChannelRecord& record = this->FindChannelRecord(*evt);

        rootstruct.holeLabel = record.holeLabel;
        rootstruct.tubeClass = record.tubeClass;
        rootstruct.preamp = record.preamp;
        rootstruct.energy = evt->GetEnergy();
        rootstruct.timeStamp = evt->GetTimeStamp();
        rootstruct.pileup = evt->GetPileup();
        rootstruct.saturation = evt->GetSaturation();
        this->s3h_vec.emplace_back(rootstruct);
        rootstruct = ProcessorStruct::DEFAULT_S3H_STRUCT;

        const double energy = evt->GetEnergy();
        S3H_01->Fill(energy);

        if (energy >= this->CoarseThreshold) {
            S3H_03->Fill(energy);
        }
        if (energy >= this->PeakThresholdLow && energy <= this->PeakThresholdHigh) {
            S3H_04->Fill(energy);
        }

        if (record.preampIndex >= 0) {
            S3H_11->Fill(evt->GetEnergy(), record.preampIndex);
        }

        if (record.holeBin >= 0) {
            S3H_10->Fill(evt->GetEnergy(), record.holeBin);
        }

        if (record.multiplicity != nullptr) {
            HoleMultiplicity& multiplicity = *record.multiplicity;
            if (multiplicity.ungated == 0) {
                // first hit of this hole in the event
                this->HolesHit.emplace_back(this->HoleTypeBinRanges[record.holeTypeIndex].offset + multiplicity.bin, &multiplicity);
            }
            ++multiplicity.ungated;
            if (energy >= this->CoarseThreshold) {
                ++multiplicity.coarse;
            }
            if (energy >= this->PeakThresholdLow && energy <= this->PeakThresholdHigh) {
                ++multiplicity.peak;
            }
        }

        if (record.position != nullptr) {
            HolePosition& position = *record.position;
            if (!record.upstream) {
                hismanager->FillPolyBin(this->S3H_100, position.bins[0], position.x, position.y, 1.0);
                removeEmptyOutline(this->S3H_100, 0, position, record.holeID);
                if (energy >= this->CoarseThreshold) {
                    hismanager->FillPolyBin(this->S3H_101, position.bins[1], position.x, position.y, 1.0);
                    removeEmptyOutline(this->S3H_101, 1, position, record.holeID);
                }
                if (energy >= this->PeakThresholdLow && energy <= this->PeakThresholdHigh) {
                    hismanager->FillPolyBin(this->S3H_102, position.bins[2], position.x, position.y, 1.0);
                    removeEmptyOutline(this->S3H_102, 2, position, record.holeID);
                }
            }
            hismanager->FillPolyBin(this->S3H_110, position.bins[3], position.x, position.y, 1.0);
            removeEmptyOutline(this->S3H_110, 3, position, record.holeID);
            if (energy >= this->CoarseThreshold) {
                hismanager->FillPolyBin(this->S3H_111, position.bins[4], position.x, position.y, 1.0);
                removeEmptyOutline(this->S3H_111, 4, position, record.holeID);
            }
            if (energy >= this->PeakThresholdLow && energy <= this->PeakThresholdHigh) {
                hismanager->FillPolyBin(this->S3H_112, position.bins[5], position.x, position.y, 1.0);
                removeEmptyOutline(this->S3H_112, 5, position, record.holeID);
            }
        }

        S3H_12->Fill(energy, record.typeIndex);

    }
    
    S3H_02->Fill(this->SummaryData.size());
    // only the holes hit in this event, going through every known hole is slow
    for (auto& [flatBin, multiplicity] : this->HolesHit) {
        S3H_13->Fill(flatBin, multiplicity->ungated);
        if (multiplicity->coarse != 0) {
            S3H_14->Fill(flatBin, multiplicity->coarse);
        }
        if (multiplicity->peak != 0) {
            S3H_15->Fill(flatBin, multiplicity->peak);
        }
        multiplicity->ungated = 0;
        multiplicity->coarse = 0;
        multiplicity->peak = 0;
    }
    this->HolesHit.clear();
    Processor::EndProcess();
    return true;
}

[[maybe_unused]] bool Super3HenProcessor::Process([[maybe_unused]] EventHistoryManager* eventhistory, [[maybe_unused]] PLOTS::PlotRegistry* hismanager, [[maybe_unused]] CUTS::CutRegistry* cutmanager) {
    return true;
}

[[maybe_unused]] bool Super3HenProcessor::PostProcess([[maybe_unused]] EventHistoryManager* eventhistory, [[maybe_unused]] PLOTS::PlotRegistry* hismanager, [[maybe_unused]] CUTS::CutRegistry* cutmanager) {
    return true;
}

void Super3HenProcessor::Init(const pugi::xml_node& config) {
    this->CoarseThreshold = config.attribute("coarse_n_threshold").as_double(0.0);
    this->PeakThresholdLow = config.attribute("peak_threshold_low").as_double(0.0);
    this->PeakThresholdHigh = config.attribute("peak_threshold_high").as_double(65536.0);
    if (this->PeakThresholdLow < this->CoarseThreshold || this->PeakThresholdHigh < this->PeakThresholdLow) {
        throw std::invalid_argument("Super3HenProcessor peak thresholds must form an ordered window within the coarse selection");
    }

    this->s3h_vec.reserve(20);

    this->console->info("Super3Hen thresholds: coarse >= {}, peak in [{}, {}]", this->CoarseThreshold, this->PeakThresholdLow, this->PeakThresholdHigh);
    this->LoadHistogramSettings(config);
    this->LoadCustomCuts(config);
}

void Super3HenProcessor::Finalize() {
    this->console->info("{} has been finalized", this->ProcessorName);
}

void Super3HenProcessor::DeclarePlots(PLOTS::PlotRegistry* hismanager) {
    hismanager->RegisterPlot<TH1F>("S3H_01", "3Hen energy spectrum; Energy; Counts", this->h1dsettings.at(1));
    hismanager->RegisterPlot<TH1F>("S3H_02", "3Hen hit multiplicity spectrum; Hits per event; Counts", this->h1dsettings.at(2));
    hismanager->RegisterPlot<TH1F>("S3H_03", "3Hen energy above coarse neutron threshold; Calibrated energy; Counts", this->h1dsettings.at(3));
    hismanager->RegisterPlot<TH1F>("S3H_04", "3Hen energy within peak neutron window; Calibrated energy; Counts", this->h1dsettings.at(4));
    hismanager->RegisterPlot<TH2F>("S3H_10", "3He Energy ; Energy; Hole ID ()", this->h2dsettings.at(10));
    hismanager->RegisterPlot<TH2F>("S3H_11", "3Hen Energy by preamp; Energy; Preamp", this->h2dsettings.at(11));
    hismanager->RegisterPlot<TH2F>("S3H_12", "3Hen energy by type;  Energy; Type", this->h2dsettings.at(12));

    hismanager->RegisterPlot<TH2F>("S3H_13", "3Hen ungated hit multiplicity by moderator hole; Hole ID; Hits per event", this->h2dsettings.at(13));
    hismanager->RegisterPlot<TH2F>("S3H_14", "3He coarse-threshold hit multiplicity by moderator hole; Hole ID / Direction; Hits per event", this->h2dsettings.at(14));
    hismanager->RegisterPlot<TH2F>("S3H_15", "3He peak-window hit multiplicity by moderator hole; Hole ID / Direction; Hits per event", this->h2dsettings.at(15));
    
	
    this->S3H_100 = hismanager->RegisterPlot("S3H_100", "3Hen hit map (Downstream only); X (drawing units); Y (drawing units)");
	this->S3H_101 = hismanager->RegisterPlot("S3H_101", "3Hen coarse-window hit multiplicity by detector position (Downstream only); X (drawing units); Y (drawing units)");
	this->S3H_102 = hismanager->RegisterPlot("S3H_102", "3Hen peak-window hit multiplicity by detector position (Downstream only); X (drawing units); Y (drawing units)");
    this->S3H_110 = hismanager->RegisterPlot("S3H_110", "3Hen Complete hit map; X (drawing units); Y (drawing units)");
    this->S3H_111 = hismanager->RegisterPlot("S3H_111", "3Hen Complete coarse-window hit map; X (drawing units); Y (drawing units)");
    this->S3H_112 = hismanager->RegisterPlot("S3H_112", "3Hen Complete peak-window hit map; X (drawing units); Y (drawing units)");
    const std::array<TH2Poly*, 6> spatialMaps = {
        this->S3H_100, this->S3H_101, this->S3H_102,
        this->S3H_110, this->S3H_111, this->S3H_112
    };
    constexpr int polygonVertices = 24;
    const double pi = TMath::Pi();
    for (const auto& row : this->MechanicalHoleRows) {
        for (size_t index = 0; index < row.xPositions.size(); ++index) {
            const std::string holeID = std::string(1, row.prefix) + std::to_string(row.firstHole + static_cast<int>(index));
            const double centerX = row.xPositions[index];
            const double radius = row.diameter / 2.0;
            std::array<double, polygonVertices> polygonX{};
            std::array<double, polygonVertices> polygonY{};
            for (int vertex = 0; vertex < polygonVertices; ++vertex) {
                const double angle = 2.0 * pi * vertex / polygonVertices;
                polygonX[vertex] = centerX + radius * std::cos(angle);
                polygonY[vertex] = row.y + radius * std::sin(angle);
            }
            this->S3H_100->AddBin(polygonVertices, polygonX.data(), polygonY.data());
			this->S3H_101->AddBin(polygonVertices, polygonX.data(), polygonY.data()); 
			this->S3H_102->AddBin(polygonVertices, polygonX.data(), polygonY.data());   
            this->S3H_110->AddBin(polygonVertices, polygonX.data(), polygonY.data());
            this->S3H_111->AddBin(polygonVertices, polygonX.data(), polygonY.data());
            this->S3H_112->AddBin(polygonVertices, polygonX.data(), polygonY.data());
            HolePosition& position = this->MechanicalHolePositions.emplace(holeID, HolePosition{centerX, row.y, {}, {}}).first->second;

            std::array<double, polygonVertices + 1> outlineX{};
            std::array<double, polygonVertices + 1> outlineY{};
            for (int vertex = 0; vertex <= polygonVertices; ++vertex) {
                const double angle = 2.0 * pi * vertex / polygonVertices;
                outlineX[vertex] = centerX + radius * std::cos(angle);
                outlineY[vertex] = row.y + radius * std::sin(angle);
            }
            for (size_t plotIndex = 0; plotIndex < this->EmptyHoleOutlines.size(); ++plotIndex) {
                auto* outline = new TGraph(polygonVertices + 1, outlineX.data(), outlineY.data());
                const std::string outlineName = "Empty_" + std::to_string(plotIndex) + "_" + holeID;
                outline->SetName(outlineName.c_str());
                outline->SetFillColor(kWhite);
                outline->SetFillStyle(1001);
                outline->SetLineColor(kBlack);
                outline->SetLineWidth(1);
                (spatialMaps[plotIndex])->GetListOfFunctions()->Add(outline, "FL");
                this->EmptyHoleOutlines[plotIndex].emplace(holeID, outline);
                position.outlines[plotIndex] = outline;
            }
        }
    }
    
    // keep the bin of each hole in the six hit maps, so the fills don't search for it every time
    for (auto& [holeID, position] : this->MechanicalHolePositions) {
        const int bin = this->S3H_100->FindBin(position.x, position.y);
        for (size_t plotIndex = 0; plotIndex < spatialMaps.size(); ++plotIndex) {
            if (bin >= 1 && bin <= spatialMaps[plotIndex]->GetNumberOfBins()) {
                position.bins[plotIndex] = static_cast<TH2PolyBin*>(spatialMaps[plotIndex]->GetBins()->At(bin - 1));
            }
        }
    }

    auto preampPlot = hismanager->GetPlot<TH2*>("S3H_11");
    auto* preampAxis = preampPlot->GetYaxis();
    for (int bin = 1; bin <= 20; ++bin) {
        const char label[] = {static_cast<char>('A' + bin - 1), '\0'};
        preampAxis->SetBinLabel(bin, label);
    }
    
    // Make sure to update the S3H_12 bin labels if new tube types are added to Super3HenProcessor::ClassifyTube()
    const std::array<const char*, 5> typeLabels = {"2inch", "VPMC", "10atm-short", "4atm-short", "Unknown"};
    auto* typeAxis = (hismanager->GetPlot<TH2*>("S3H_12"))->GetYaxis();
    for (int i = 0; i < 5; ++i) {
        typeAxis->SetBinLabel(i + 1, typeLabels[i]);
    }
    
}

void Super3HenProcessor::RegisterTree(std::unordered_map<std::string, TTree*>& outputtrees) {
    this->OutputTree = new TTree("Super3Hen", "Super3Hen Processor Output");
    this->OutputTree->Branch("s3hen", &this->s3h_vec);
    outputtrees[this->ProcessorName] = this->OutputTree;
}

void Super3HenProcessor::CleanupTree() {
    this->s3h_vec.clear();
}


Super3HenProcessor::ChannelRecord& Super3HenProcessor::FindChannelRecord(const PhysicsData& evt) {
    auto [entry, isNew] = this->ChannelRecords.try_emplace(evt.GetChannelLabels());
    ChannelRecord& record = entry->second;
    if (record.complete) [[likely]] {
        return record;
    }

    if (isNew) {
        record.holeID = evt.GetSubType();
        const auto [tubeType, tubeClass] = this->ClassifyTube(evt);
        record.tubeType = tubeType;
        record.tubeClass = tubeClass;
        record.typeIndex = static_cast<int>(tubeType) - 1;
        record.upstream = evt.HasTag("U");
        record.holeLabel = (record.holeID.empty() ? "(unassigned)" : record.holeID) + (record.upstream ? " U" : " D");
        if (tubeType == TubeType::TwoIn) {
            record.holeTypeIndex = 0;
        } else if (tubeType == TubeType::VPMC) {
            record.holeTypeIndex = 1;
        } else if (tubeType == TubeType::TenatmShort) {
            // TenatmShort includes both TenatmShort and FRIB10 tubes
            record.holeTypeIndex = 2;
        } else if (tubeType == TubeType::FRIB4) {
            record.holeTypeIndex = 3;
        }
        record.preamp = evt.GetGroup();
        if (record.preamp.size() == 1 && record.preamp[0] >= 'A' && record.preamp[0] <= 'T') {
            record.preampIndex = record.preamp[0] - 'A';
        }
        const auto position = this->MechanicalHolePositions.find(record.holeID);
        if (position != this->MechanicalHolePositions.end()) {
            record.position = &position->second;
        }
    }

    // these fail while the bin range of the type is full, so they are tried again on every hit as before
    if (record.holeBin < 0) {
        const HoleKey holeKey{record.tubeType, record.holeLabel};
        auto holeBin = this->HoleBins.find(holeKey);
        if (holeBin == this->HoleBins.end()) {
            if (this->HoleBinCounts[record.typeIndex] >= this->TubeTypeBinCapacities[record.typeIndex]) [[unlikely]] {
                this->console->warn("S3H {} bin range is full; retaining hole '{}' in the output tree", record.tubeClass, record.holeLabel);
            } else {
                const int binIndex = this->TubeTypeBinOffsets[record.typeIndex] + this->HoleBinCounts[record.typeIndex]++;
                holeBin = this->HoleBins.emplace(holeKey, binIndex).first;
            }
        }
        if (holeBin != this->HoleBins.end()) {
            record.holeBin = holeBin->second;
        }
    }
    const bool countsHits = !record.upstream && record.holeTypeIndex >= 0;
    if (countsHits && record.multiplicity == nullptr) {
        auto& holes = this->HoleMultiplicitiesByType[record.holeTypeIndex];
        auto hole = holes.find(record.holeID);
        if (hole == holes.end()) {
            if (holes.size() >= static_cast<size_t>(this->HoleTypeBinRanges[record.holeTypeIndex].capacity)) {
                this->console->warn("S3H hole type {} capacity full; skipping subtype '{}'", record.holeTypeIndex + 1, record.holeID);
            } else {
                const int localBin = static_cast<int>(holes.size());
                hole = holes.emplace(record.holeID, HoleMultiplicity{localBin}).first;
            }
        }
        if (hole != holes.end()) {
            record.multiplicity = &hole->second;
        }
    }
    record.complete = record.holeBin >= 0 && (!countsHits || record.multiplicity != nullptr);
    return record;
}

std::pair<Super3HenProcessor::TubeType, std::string> Super3HenProcessor::ClassifyTube(const PhysicsData& evt) const {
    // Make sure to update the S3H_12 bin labels if new tube types are added here
    if (evt.HasTag("2in")) {
        return {TubeType::TwoIn, "2in"};
    }
    if (evt.HasTag("VPMC")) {
        return {TubeType::VPMC, "VPMC"};
    }
    if (evt.HasTag("10atmShort")) {
        return {TubeType::TenatmShort, "10atmShort"};
    }
    if (evt.HasTag("FRIB10")) {
        return {TubeType::FRIB10, "FRIB10"};
    }
    if (evt.HasTag("FRIB4")) {
        return {TubeType::FRIB4, "FRIB4"};
    }
    return {TubeType::Unknown, ""};
}