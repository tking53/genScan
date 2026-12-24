#include <algorithm>
#include <cmath>
#include <filesystem>
#include <limits>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <map>
#include <utility>
#include <random>

#include <TFile.h>
#include <TTree.h>
#include <RDataFrame.hxx>
#include <RVec.hxx>
#include <ROOT/RDF/HistoModels.hxx>
#include <ROOT/RDFHelpers.hxx>
#include <ROOT/RResultHandle.hxx>
#include <RSnapshotOptions.hxx>
#include <TMath.h>

#include <yaml-cpp/node/node.h>
#include <yaml-cpp/yaml.h>

#include "DeuteratedLiquidScintStruct.hpp"
#include "RootDevStruct.hpp"

constexpr auto group_640_upper_edges = {
	1.0000E-10, 1.0500E-10, 1.1000E-10, 1.1500E-10, 1.2000E-10, 
	1.2750E-10, 1.3500E-10, 1.4250E-10, 1.5000E-10, 1.6000E-10, 
	1.7000E-10, 1.8000E-10, 1.9000E-10, 2.0000E-10, 2.1000E-10, 
	2.2000E-10, 2.3000E-10, 2.4000E-10, 2.5500E-10, 2.7000E-10, 
	2.8000E-10, 3.0000E-10, 3.2000E-10, 3.4000E-10, 3.6000E-10, 
	3.8000E-10, 4.0000E-10, 4.2500E-10, 4.5000E-10, 4.7500E-10, 
	5.0000E-10, 5.2500E-10, 5.5000E-10, 5.7500E-10, 6.0000E-10, 
	6.3000E-10, 6.6000E-10, 6.9000E-10, 7.2000E-10, 7.6000E-10, 
	8.0000E-10, 8.4000E-10, 8.8000E-10, 9.2000E-10, 9.6000E-10, 
	1.0000E-09, 1.0500E-09, 1.1000E-09, 1.1500E-09, 1.2000E-09, 
	1.2750E-09, 1.3500E-09, 1.4250E-09, 1.5000E-09, 1.6000E-09, 
	1.7000E-09, 1.8000E-09, 1.9000E-09, 2.0000E-09, 2.1000E-09, 
	2.2000E-09, 2.3000E-09, 2.4000E-09, 2.5500E-09, 2.7000E-09, 
	2.8000E-09, 3.0000E-09, 3.2000E-09, 3.4000E-09, 3.6000E-09, 
	3.8000E-09, 4.0000E-09, 4.2500E-09, 4.5000E-09, 4.7500E-09, 
	5.0000E-09, 5.2500E-09, 5.5000E-09, 5.7500E-09, 6.0000E-09, 
	6.3000E-09, 6.6000E-09, 6.9000E-09, 7.2000E-09, 7.6000E-09, 
	8.0000E-09, 8.4000E-09, 8.8000E-09, 9.2000E-09, 9.6000E-09, 
	1.0000E-08, 1.0500E-08, 1.1000E-08, 1.1500E-08, 1.2000E-08, 
	1.2750E-08, 1.3500E-08, 1.4250E-08, 1.5000E-08, 1.6000E-08, 
	1.7000E-08, 1.8000E-08, 1.9000E-08, 2.0000E-08, 2.1000E-08, 
	2.2000E-08, 2.3000E-08, 2.4000E-08, 2.5500E-08, 2.7000E-08, 
	2.8000E-08, 3.0000E-08, 3.2000E-08, 3.4000E-08, 3.6000E-08, 
	3.8000E-08, 4.0000E-08, 4.2500E-08, 4.5000E-08, 4.7500E-08, 
	5.0000E-08, 5.2500E-08, 5.5000E-08, 5.7500E-08, 6.0000E-08, 
	6.3000E-08, 6.6000E-08, 6.9000E-08, 7.2000E-08, 7.6000E-08, 
	8.0000E-08, 8.4000E-08, 8.8000E-08, 9.2000E-08, 9.6000E-08, 
	1.0000E-07, 1.0500E-07, 1.1000E-07, 1.1500E-07, 1.2000E-07, 
	1.2750E-07, 1.3500E-07, 1.4250E-07, 1.5000E-07, 1.6000E-07, 
	1.7000E-07, 1.8000E-07, 1.9000E-07, 2.0000E-07, 2.1000E-07, 
	2.2000E-07, 2.3000E-07, 2.4000E-07, 2.5500E-07, 2.7000E-07, 
	2.8000E-07, 3.0000E-07, 3.2000E-07, 3.4000E-07, 3.6000E-07, 
	3.8000E-07, 4.0000E-07, 4.2500E-07, 4.5000E-07, 4.7500E-07, 
	5.0000E-07, 5.2500E-07, 5.5000E-07, 5.7500E-07, 6.0000E-07, 
	6.3000E-07, 6.6000E-07, 6.9000E-07, 7.2000E-07, 7.6000E-07, 
	8.0000E-07, 8.4000E-07, 8.8000E-07, 9.2000E-07, 9.6000E-07, 
	1.0000E-06, 1.0500E-06, 1.1000E-06, 1.1500E-06, 1.2000E-06, 
	1.2750E-06, 1.3500E-06, 1.4250E-06, 1.5000E-06, 1.6000E-06, 
	1.7000E-06, 1.8000E-06, 1.9000E-06, 2.0000E-06, 2.1000E-06, 
	2.2000E-06, 2.3000E-06, 2.4000E-06, 2.5500E-06, 2.7000E-06, 
	2.8000E-06, 3.0000E-06, 3.2000E-06, 3.4000E-06, 3.6000E-06, 
	3.8000E-06, 4.0000E-06, 4.2500E-06, 4.5000E-06, 4.7500E-06, 
	5.0000E-06, 5.2500E-06, 5.5000E-06, 5.7500E-06, 6.0000E-06, 
	6.3000E-06, 6.6000E-06, 6.9000E-06, 7.2000E-06, 7.6000E-06, 
	8.0000E-06, 8.4000E-06, 8.8000E-06, 9.2000E-06, 9.6000E-06, 
	1.0000E-05, 1.0500E-05, 1.1000E-05, 1.1500E-05, 1.2000E-05, 
	1.2750E-05, 1.3500E-05, 1.4250E-05, 1.5000E-05, 1.6000E-05, 
	1.7000E-05, 1.8000E-05, 1.9000E-05, 2.0000E-05, 2.1000E-05, 
	2.2000E-05, 2.3000E-05, 2.4000E-05, 2.5500E-05, 2.7000E-05, 
	2.8000E-05, 3.0000E-05, 3.2000E-05, 3.4000E-05, 3.6000E-05, 
	3.8000E-05, 4.0000E-05, 4.2500E-05, 4.5000E-05, 4.7500E-05, 
	5.0000E-05, 5.2500E-05, 5.5000E-05, 5.7500E-05, 6.0000E-05, 
	6.3000E-05, 6.6000E-05, 6.9000E-05, 7.2000E-05, 7.6000E-05, 
	8.0000E-05, 8.4000E-05, 8.8000E-05, 9.2000E-05, 9.6000E-05, 
	1.0000E-04, 1.0500E-04, 1.1000E-04, 1.1500E-04, 1.2000E-04, 
	1.2750E-04, 1.3500E-04, 1.4250E-04, 1.5000E-04, 1.6000E-04, 
	1.7000E-04, 1.8000E-04, 1.9000E-04, 2.0000E-04, 2.1000E-04, 
	2.2000E-04, 2.3000E-04, 2.4000E-04, 2.5500E-04, 2.7000E-04, 
	2.8000E-04, 3.0000E-04, 3.2000E-04, 3.4000E-04, 3.6000E-04, 
	3.8000E-04, 4.0000E-04, 4.2500E-04, 4.5000E-04, 4.7500E-04, 
	5.0000E-04, 5.2500E-04, 5.5000E-04, 5.7500E-04, 6.0000E-04, 
	6.3000E-04, 6.6000E-04, 6.9000E-04, 7.2000E-04, 7.6000E-04, 
	8.0000E-04, 8.4000E-04, 8.8000E-04, 9.2000E-04, 9.6000E-04, 
	1.0000E-03, 1.0500E-03, 1.1000E-03, 1.1500E-03, 1.2000E-03, 
	1.2750E-03, 1.3500E-03, 1.4250E-03, 1.5000E-03, 1.6000E-03, 
	1.7000E-03, 1.8000E-03, 1.9000E-03, 2.0000E-03, 2.1000E-03, 
	2.2000E-03, 2.3000E-03, 2.4000E-03, 2.5500E-03, 2.7000E-03, 
	2.8000E-03, 3.0000E-03, 3.2000E-03, 3.4000E-03, 3.6000E-03, 
	3.8000E-03, 4.0000E-03, 4.2500E-03, 4.5000E-03, 4.7500E-03, 
	5.0000E-03, 5.2500E-03, 5.5000E-03, 5.7500E-03, 6.0000E-03, 
	6.3000E-03, 6.6000E-03, 6.9000E-03, 7.2000E-03, 7.6000E-03, 
	8.0000E-03, 8.4000E-03, 8.8000E-03, 9.2000E-03, 9.6000E-03, 
	1.0000E-02, 1.0500E-02, 1.1000E-02, 1.1500E-02, 1.2000E-02, 
	1.2750E-02, 1.3500E-02, 1.4250E-02, 1.5000E-02, 1.6000E-02, 
	1.7000E-02, 1.8000E-02, 1.9000E-02, 2.0000E-02, 2.1000E-02, 
	2.2000E-02, 2.3000E-02, 2.4000E-02, 2.5500E-02, 2.7000E-02, 
	2.8000E-02, 3.0000E-02, 3.2000E-02, 3.4000E-02, 3.6000E-02, 
	3.8000E-02, 4.0000E-02, 4.2500E-02, 4.5000E-02, 4.7500E-02, 
	5.0000E-02, 5.2500E-02, 5.5000E-02, 5.7500E-02, 6.0000E-02, 
	6.3000E-02, 6.6000E-02, 6.9000E-02, 7.2000E-02, 7.6000E-02, 
	8.0000E-02, 8.4000E-02, 8.8000E-02, 9.2000E-02, 9.6000E-02, 
	1.0000E-01, 1.0500E-01, 1.1000E-01, 1.1500E-01, 1.2000E-01, 
	1.2750E-01, 1.3500E-01, 1.4250E-01, 1.5000E-01, 1.6000E-01, 
	1.7000E-01, 1.8000E-01, 1.9000E-01, 2.0000E-01, 2.1000E-01, 
	2.2000E-01, 2.3000E-01, 2.4000E-01, 2.5500E-01, 2.7000E-01, 
	2.8000E-01, 3.0000E-01, 3.2000E-01, 3.4000E-01, 3.6000E-01, 
	3.8000E-01, 4.0000E-01, 4.2500E-01, 4.5000E-01, 4.7500E-01, 
	5.0000E-01, 5.2500E-01, 5.5000E-01, 5.7500E-01, 6.0000E-01, 
	6.3000E-01, 6.6000E-01, 6.9000E-01, 7.2000E-01, 7.6000E-01, 
	8.0000E-01, 8.4000E-01, 8.8000E-01, 9.2000E-01, 9.6000E-01, 
	1.0000E+00, 1.1000E+00, 1.2000E+00, 1.3000E+00, 1.4000E+00, 
	1.5000E+00, 1.6000E+00, 1.7000E+00, 1.8000E+00, 1.9000E+00, 
	2.0000E+00, 2.1000E+00, 2.2000E+00, 2.3000E+00, 2.4000E+00, 
	2.5000E+00, 2.6000E+00, 2.7000E+00, 2.8000E+00, 2.9000E+00, 
	3.0000E+00, 3.1000E+00, 3.2000E+00, 3.3000E+00, 3.4000E+00, 
	3.5000E+00, 3.6000E+00, 3.7000E+00, 3.8000E+00, 3.9000E+00, 
	4.0000E+00, 4.1000E+00, 4.2000E+00, 4.3000E+00, 4.4000E+00, 
	4.5000E+00, 4.6000E+00, 4.7000E+00, 4.8000E+00, 4.9000E+00, 
	5.0000E+00, 5.1000E+00, 5.2000E+00, 5.3000E+00, 5.4000E+00, 
	5.5000E+00, 5.6000E+00, 5.7000E+00, 5.8000E+00, 5.9000E+00, 
	6.0000E+00, 6.1000E+00, 6.2000E+00, 6.3000E+00, 6.4000E+00, 
	6.5000E+00, 6.6000E+00, 6.7000E+00, 6.8000E+00, 6.9000E+00, 
	7.0000E+00, 7.1000E+00, 7.2000E+00, 7.3000E+00, 7.4000E+00, 
	7.5000E+00, 7.6000E+00, 7.7000E+00, 7.8000E+00, 7.9000E+00, 
	8.0000E+00, 8.1000E+00, 8.2000E+00, 8.3000E+00, 8.4000E+00, 
	8.5000E+00, 8.6000E+00, 8.7000E+00, 8.8000E+00, 8.9000E+00, 
	9.0000E+00, 9.1000E+00, 9.2000E+00, 9.3000E+00, 9.4000E+00, 
	9.5000E+00, 9.6000E+00, 9.7000E+00, 9.8000E+00, 9.9000E+00, 
	1.0000E+01, 1.0100E+01, 1.0200E+01, 1.0300E+01, 1.0400E+01, 
	1.0500E+01, 1.0600E+01, 1.0700E+01, 1.0800E+01, 1.0900E+01, 
	1.1000E+01, 1.1100E+01, 1.1200E+01, 1.1300E+01, 1.1400E+01, 
	1.1500E+01, 1.1600E+01, 1.1700E+01, 1.1800E+01, 1.1900E+01, 
	1.2000E+01, 1.2100E+01, 1.2200E+01, 1.2300E+01, 1.2400E+01, 
	1.2500E+01, 1.2600E+01, 1.2700E+01, 1.2800E+01, 1.2900E+01, 
	1.3000E+01, 1.3100E+01, 1.3200E+01, 1.3300E+01, 1.3400E+01, 
	1.3500E+01, 1.3600E+01, 1.3700E+01, 1.3800E+01, 1.3900E+01, 
	1.4000E+01, 1.4100E+01, 1.4200E+01, 1.4300E+01, 1.4400E+01, 
	1.4500E+01, 1.4600E+01, 1.4700E+01, 1.4800E+01, 1.4900E+01, 
	1.5000E+01, 1.5100E+01, 1.5200E+01, 1.5300E+01, 1.5400E+01, 
	1.5500E+01, 1.5600E+01, 1.5700E+01, 1.5800E+01, 1.5900E+01, 
	1.6000E+01, 1.6100E+01, 1.6200E+01, 1.6300E+01, 1.6400E+01, 
	1.6500E+01, 1.6600E+01, 1.6700E+01, 1.6800E+01, 1.6900E+01, 
	1.7000E+01, 1.7100E+01, 1.7200E+01, 1.7300E+01, 1.7400E+01, 
	1.7500E+01, 1.7600E+01, 1.7700E+01, 1.7800E+01, 1.7900E+01, 
	1.8000E+01, 1.8100E+01, 1.8200E+01, 1.8300E+01, 1.8400E+01, 
	1.8500E+01, 1.8600E+01, 1.8700E+01, 1.8800E+01, 1.8900E+01, 
	1.9000E+01, 1.9100E+01, 1.9200E+01, 1.9300E+01, 1.9400E+01, 
	1.9500E+01, 1.9600E+01, 1.9700E+01, 1.9800E+01, 1.9900E+01, 
	2.0000E+01,
};

constexpr auto group_129_upper_edges = {
	1.0000E-10, 1.0000E-09, 1.0000E-08, 2.3000E-08, 5.0000E-08,
	7.6000E-08, 1.1500E-07, 1.7000E-07, 2.5500E-07, 3.8000E-07,
	5.5000E-07, 8.4000E-07, 1.2800E-06, 1.9000E-06, 2.8000E-06,
	4.2500E-06, 6.3000E-06, 9.2000E-06, 1.3500E-05, 2.1000E-05,
	3.0000E-05, 4.5000E-05, 6.9000E-05, 1.0000E-04, 1.3500E-04,
	1.7000E-04, 2.2000E-04, 2.8000E-04, 3.6000E-04, 4.5000E-04,
	5.7500E-04, 7.6000E-04, 9.6000E-04, 1.2800E-03, 1.6000E-03,
	2.0000E-03, 2.7000E-03, 3.4000E-03, 4.5000E-03, 5.5000E-03,
	7.2000E-03, 9.2000E-03, 1.2000E-02, 1.5000E-02, 1.9000E-02,
	2.5500E-02, 3.2000E-02, 4.0000E-02, 5.2500E-02, 6.6000E-02,
	8.8000E-02, 1.1000E-01, 1.3500E-01, 1.6000E-01, 1.9000E-01,
	2.2000E-01, 2.5500E-01, 2.9000E-01, 3.2000E-01, 3.6000E-01,
	4.0000E-01, 4.5000E-01, 5.0000E-01, 5.5000E-01, 6.0000E-01,
	6.6000E-01, 7.2000E-01, 7.8000E-01, 8.4000E-01, 9.2000E-01,
	1.0000E+00, 1.2000E+00, 1.4000E+00, 1.6000E+00, 1.8000E+00,
	2.0000E+00, 2.3000E+00, 2.6000E+00, 2.9000E+00, 3.3000E+00,
	3.7000E+00, 4.1000E+00, 4.5000E+00, 5.0000E+00, 5.5000E+00,
	6.0000E+00, 6.7000E+00, 7.4000E+00, 8.2000E+00, 9.0000E+00,
	1.0000E+01, 1.1000E+01, 1.2000E+01, 1.2500E+01, 1.2600E+01,
	1.2700E+01, 1.2800E+01, 1.2900E+01, 1.3000E+01, 1.3100E+01,
	1.3200E+01, 1.3300E+01, 1.3400E+01, 1.3500E+01, 1.3600E+01,
	1.3700E+01, 1.3800E+01, 1.3900E+01, 1.4000E+01, 1.4100E+01,
	1.4200E+01, 1.4300E+01, 1.4400E+01, 1.4500E+01, 1.4600E+01,
	1.4700E+01, 1.4800E+01, 1.4900E+01, 1.5000E+01, 1.5100E+01,
	1.5200E+01, 1.5300E+01, 1.5400E+01, 1.5500E+01, 1.5600E+01,
	1.5700E+01, 1.5800E+01, 1.5900E+01, 1.6000E+01, 1.6500E+01,
};
// clang-format on

template<class T>
class HisHelper {
	private:
		T model;

	public:
		HisHelper(const std::string& name, const std::string& title, const int& nbinsx, const double& xlow, const double& xup)
			: model(name.c_str(), title.c_str(), nbinsx, xlow, xup) {
			}

		HisHelper(const std::string& name, const std::string& title, const int& nbinsx, const double& xlow, const double& xup, const int& nbinsy, const double& ylow, const double& yup)
			: model(name.c_str(), title.c_str(), nbinsx, xlow, xup, nbinsy, ylow, yup) {
			}

		template<class U>
			HisHelper(const std::string& name, const std::string& title, const U& xedges)
			: model(name.c_str(), title.c_str(), xedges.size() - 1, xedges.data()) {
			}

		template<class U>
			HisHelper(const std::string& name, const std::string& title, const U& xedges, const U& yedges)
			: model(name.c_str(), title.c_str(), xedges.size() - 1, xedges.data(), yedges.size() - 1, yedges.data()) {
			}

		template<class U>
			HisHelper(const std::string& name, const std::string& title, const int& nbinsx, const double& xlow, const double& xup, const U& yedges)
			: model(name.c_str(), title.c_str(), nbinsx, xlow, xup, yedges.size() - 1, yedges.data()) {
			}

		template<class U>
			HisHelper(const std::string& name, const std::string& title, const U& xedges, const int& nbinsy, const double& ylow, const double& yup)
			: model(name.c_str(), title.c_str(), xedges.size() - 1, xedges.data(), nbinsy, ylow, yup) {
			}

		HisHelper(const HisHelper&) = default;
		HisHelper(HisHelper&&) = default;
		HisHelper& operator=(const HisHelper&) = default;
		HisHelper& operator=(HisHelper&&) = default;
		~HisHelper() = default;

		T GetModel() const {
			return this->model;
		}

		void ResetModel(const std::string& name, const std::string& title, const int& nbinsx, const double& xlow, const double& xup) {
			this->model = T(name.c_str(), title.c_str(), nbinsx, xlow, xup);
		}

		void ResetModel(const std::string& name, const std::string& title, const int& nbinsx, const double& xlow, const double& xup, const int& nbinsy, const double& ylow, const double& yup) {
			this->model = T(name.c_str(), title.c_str(), nbinsx, xlow, xup, nbinsy, ylow, yup);
		}

		template<class U>
			void ResetModel(const std::string& name, const std::string& title, const U& xedges) {
				this->model = T(name.c_str(), title.c_str(), xedges.size() - 1, xedges.data());
			}

		template<class U>
			void ResetModel(const std::string& name, const std::string& title, const U& xedges, const U& yedges) {
				this->model = T(name.c_str(), title.c_str(), xedges.size() - 1, xedges.data(), yedges.size() - 1, yedges.data());
			}

		template<class U>
			void ResetModel(const std::string& name, const std::string& title, const int& nbinsx, const double& xlow, const double& xup, const U& yedges) {
				this->model = T(name.c_str(), title.c_str(), nbinsx, xlow, xup, yedges.size() - 1, yedges.data());
			}

		template<class U>
			void ResetModel(const std::string& name, const std::string& title, const U& xedges, const int& nbinsy, const double& ylow, const double& yup) {
				this->model = T(name.c_str(), title.c_str(), xedges.size() - 1, xedges.data(), nbinsy, ylow, yup);
			}
};

using h1_info = std::tuple<HisHelper<ROOT::RDF::TH1DModel>, std::string>;
using h2_info = std::tuple<HisHelper<ROOT::RDF::TH2DModel>, std::string, std::string>;
using h1d_model = std::tuple<ROOT::RDF::TH1DModel, std::string>;
using h2d_model = std::tuple<ROOT::RDF::TH2DModel, std::string, std::string>;

using RVecDLS = ROOT::RVec<ProcessorStruct::DLS>;

void GenTof(const std::string& config,const std::string& inputfile,const std::string& outputprefix) {
	// inputs from config file
	
	YAML::Node doc = YAML::LoadFile(config);
	std::string outputfile = outputprefix;
	auto dist = doc["distance"].as<double>();
	auto delta_dist = doc["length"].as<double>();
	auto delta_radius = doc["radius"].as<double>();
	if (doc["offset"] and not doc["flash"]) {
		throw std::runtime_error("offset was replaced by flash in " + config + " : give the fitted gamma flash (detector time - beam time in ns), GenTof shifts it by the gamma flight time itself");
	}
	auto flash = doc["flash"].as<double>(); // fitted gamma flash, detector time - beam time (ns)
	if (doc["light"]) {
		throw std::runtime_error("light moved into psd (and llr) in " + config + " : give psd: light: (and llr: light:), the light threshold of each selection in keVee");
	}
	// neutrons by PSD : low < psd < high and light >= light
	if (not doc["psd"] or not doc["psd"]["low"] or not doc["psd"]["high"] or not doc["psd"]["light"]) {
		throw std::runtime_error("psd in " + config + " needs low, high and light");
	}
	auto psd_high = doc["psd"]["high"].as<double>();
	auto psd_low = doc["psd"]["low"].as<double>();
	auto psd_light = doc["psd"]["light"].as<double>();
	// neutrons by the neutron likelihood llr (scan with psd_source="trace" and bands in the weight file), optional
	const bool use_llr = static_cast<bool>(doc["llr"]);
	double llr_high = 0.0;
	double llr_low = 0.0;
	double llr_light = 0.0;
	if (use_llr) {
		if (not doc["llr"]["low"] or not doc["llr"]["high"] or not doc["llr"]["light"]) {
			throw std::runtime_error("llr in " + config + " needs low, high and light");
		}
		llr_high = doc["llr"]["high"].as<double>();
		llr_low = doc["llr"]["low"].as<double>();
		llr_light = doc["llr"]["light"].as<double>();
	}
	auto tdiff_high = doc["tdiff"]["high"].as<double>();
	auto tdiff_low = doc["tdiff"]["low"].as<double>();
	auto detector = doc["detector"].as<int>(0); // group of the scintillator in the xml Map

	// random background : hits of each selection in a window of folded tdiff without beam neutrons (after the flash
	// tail, before the fastest neutrons), spread flat over the neutron window. Optional
	const bool use_background = static_cast<bool>(doc["background"]);
	double bg_low = 0.0;
	double bg_high = 0.0;
	bool bg_analytical = false;
	bool bg_monte_carlo = false;
	int bg_samples = 20;
	if (use_background) {
		const auto background = doc["background"];
		if (not background["low"] or not background["high"] or not background["methods"]) {
			throw std::runtime_error("background in " + config + " needs low, high and methods");
		}
		bg_low = background["low"].as<double>();
		bg_high = background["high"].as<double>();
		if (bg_low >= bg_high) {
			throw std::runtime_error("background in " + config + " needs low < high");
		}
		if (bg_low < tdiff_high and bg_high > tdiff_low) {
			throw std::runtime_error("background window in " + config + " overlaps the neutron tdiff window");
		}
		for (const auto& method : background["methods"]) {
			const auto name = method.as<std::string>();
			if (name == "analytical") {
				bg_analytical = true;
			} else if (name == "monte_carlo") {
				bg_monte_carlo = true;
			} else {
				throw std::runtime_error("unknown background method " + name + " in " + config + ", use analytical and/or monte_carlo");
			}
		}
		bg_samples = background["samples"].as<int>(20);
		if (bg_samples < 1) {
			throw std::runtime_error("background samples in " + config + " must be at least 1");
		}
	}

	// kinematic cut : a deuteron recoil has at most 8/9 of the neutron energy, so its light is at most the deuteron edge
	// L_d(8/9 E), plus a margin in light resolution sigma. Light output and resolution come from a GenTofEdge yaml. Optional
	const bool use_kinematic = static_cast<bool>(doc["kinematic"]);
	std::string kin_function;
	std::vector<double> kin_light; // parameters of the light output function
	double kin_alpha = 0.0;
	double kin_beta = 0.0;
	double kin_gamma = 0.0;
	double kin_sigma = 3.0;
	double kin_emin = 0.0;
	double kin_emax = 0.0;
	if (use_kinematic) {
		const auto kinematic = doc["kinematic"];
		if (not kinematic["file"]) {
			throw std::runtime_error("kinematic in " + config + " needs file, the yaml written by GenTofEdge");
		}
		std::filesystem::path edge_file(kinematic["file"].as<std::string>());
		if (edge_file.is_relative()) {
			edge_file = std::filesystem::path(config).parent_path() / edge_file;
		}
		YAML::Node edges;
		try {
			edges = YAML::LoadFile(edge_file.string());
		} catch (const std::exception& e) {
			throw std::runtime_error("can't read the kinematic file " + edge_file.string() + " : " + e.what());
		}
		kin_function = kinematic["function"].as<std::string>("cecil");
		std::vector<std::string> names;
		if (kin_function == "cecil") {
			names = {"a", "b", "c", "d"};
		} else if (kin_function == "kornilov") {
			names = {"L0", "L1"};
		} else {
			throw std::runtime_error("unknown kinematic function " + kin_function + " in " + config + ", use cecil or kornilov");
		}
		if (not edges[kin_function]) {
			throw std::runtime_error("no " + kin_function + " in " + edge_file.string());
		}
		for (const auto& name : names) {
			if (not edges[kin_function][name]) {
				throw std::runtime_error("no " + kin_function + " " + name + " in " + edge_file.string());
			}
			kin_light.push_back(edges[kin_function][name].as<double>());
		}
		if (not edges["resolution"] or not edges["neutron_energy"]) {
			throw std::runtime_error("no resolution or neutron_energy in " + edge_file.string());
		}
		kin_alpha = edges["resolution"]["alpha"].as<double>();
		kin_beta = edges["resolution"]["beta"].as<double>();
		kin_gamma = edges["resolution"]["gamma"].as<double>();
		kin_emin = edges["neutron_energy"]["min"].as<double>();
		kin_emax = edges["neutron_energy"]["max"].as<double>();
		kin_sigma = kinematic["sigma"].as<double>(3.0);
		if (kin_sigma < 0.0) {
			throw std::runtime_error("kinematic sigma in " + config + " can't be negative");
		}
		std::cout << "kinematic cut from " << edge_file.string() << " : light <= L_d(8/9 E) (" << kin_function << ") + " << kin_sigma << " sigma, for neutrons from " << kin_emin << " to " << kin_emax << " MeV" << std::endl;
	}

	// energy axis : uniform with bins, or with resolution bins as wide as the energy resolution of the time of flight
	const auto energy_axis = doc["axis"]["energy"];
	const bool energy_by_resolution = static_cast<bool>(energy_axis["resolution"]);
	auto ebins = energy_by_resolution ? 0 : energy_axis["bins"].as<int>();
	auto emin = energy_axis["min"].as<double>();
	auto emax = energy_axis["max"].as<double>();
	if (emin < 0.0 or emax <= emin) {
		throw std::runtime_error("axis: energy: in " + config + " needs 0 <= min < max");
	}
	
	auto lbins = doc["axis"]["light"]["bins"].as<int>();
	auto lmin = doc["axis"]["light"]["min"].as<double>();
	auto lmax = doc["axis"]["light"]["max"].as<double>();

	// std::string inputfile = "/Users/truland/run3merged.root";
	// std::string outputfile = "/Users/truland/run3response.root";
	// double dist = 7.86; // m 
	// double flash = 46.596; // 46.4914 for run 2, 45.8008 for run 3
	// double psd_low = 0.15;
	// double psd_high = 0.5;
	// double light_low = 100.0;
	// double tdiff_low = 95.0;
	// double tdiff_high = 988.0;
	
	// constants and fixed values no matter what
	std::string neutrontree = "DeutLS";
	std::string beamtree = "RootDev";
	double mass = 939.56542194; // MeV / c^2
	double c = 0.299792458; // m / ns

	// distance is to the center of the detector, length is its half length, radius its radius. The interaction point is
	// uniform in the cylinder (same model as the distance of each neutron below), so the gammas of the flash fly the mean
	// of the path to it. Time zero is the flash minus their flight time, tof = tdiff - offset.
	auto mean_path = [&]() {
		constexpr int nz = 400;
		constexpr int nr = 400;
		double sum = 0.0;
		for (int iz = 0; iz < nz; ++iz) {
			const double z = dist - delta_dist + (iz + 0.5) * 2.0 * delta_dist / nz;
			for (int ir = 0; ir < nr; ++ir) {
				// equal steps in r^2 : equal areas of the cross section
				const double rho = delta_radius * std::sqrt((ir + 0.5) / nr);
				sum += std::sqrt(z * z + rho * rho);
			}
		}
		return sum / (static_cast<double>(nz) * nr);
	}();
	// energy bin edges from the resolution, same model as nToFCalc : timing sigma, and the path uncertainty from the
	// half length (axial) and the RMS of the extra path of hits off the axis (radial). Widths are rounded to whole keV
	std::vector<double> energy_edges;
	if (energy_by_resolution) {
		const double sigma_time = energy_axis["resolution"]["time"].as<double>(); // ns
		const double width = energy_axis["resolution"]["width"].as<double>(1.0); // bin width in sigma
		if (sigma_time < 0.0 or width <= 0.0) {
			throw std::runtime_error("axis: energy: resolution: in " + config + " needs time >= 0 and width > 0");
		}
		const double radial_rms = [&]() {
			const int nz = 400;
			const int nr = 400;
			double sum = 0.0;
			for (int iz = 0; iz < nz; ++iz) {
				const double z = dist - delta_dist + (iz + 0.5) * 2.0 * delta_dist / nz;
				for (int ir = 0; ir < nr; ++ir) {
					const double rho = delta_radius * std::sqrt((ir + 0.5) / nr);
					const double extra = rho * rho / (std::sqrt(z * z + rho * rho) + z);
					sum += extra * extra;
				}
			}
			return std::sqrt(sum / (static_cast<double>(nz) * nr));
		}();
		const double sigma_path = std::sqrt(delta_dist * delta_dist + radial_rms * radial_rms);
		// sigma of the energy (MeV) at energy (MeV) : dE/dL = m gamma^3 beta^2 / L and dE/dt = m gamma^3 beta^2 / t
		auto sigma_energy = [&](const double& energy) {
			const double gamma_e = 1.0 + energy / mass;
			const double beta_e = std::sqrt(1.0 - 1.0 / (gamma_e * gamma_e));
			const double time = dist / (beta_e * c);
			const double slope = mass * gamma_e * gamma_e * gamma_e * beta_e * beta_e;
			return slope * std::sqrt((sigma_path / dist) * (sigma_path / dist) + (sigma_time / time) * (sigma_time / time));
		};
		double edge_kev = std::round(emin * 1000.0);
		energy_edges.push_back(edge_kev / 1000.0);
		while (edge_kev < emax * 1000.0) {
			edge_kev += std::max(1.0, std::round(width * sigma_energy(edge_kev / 1000.0) * 1000.0));
			energy_edges.push_back(edge_kev / 1000.0);
		}
		std::cout << "energy bins from the resolution : timing sigma " << sigma_time << " ns, path sigma " << sigma_path * 100.0 << " cm (radial " << radial_rms * 1000.0 << " mm), " << width << " sigma per bin, " << energy_edges.size() - 1 << " bins from " << energy_edges.front() << " to " << energy_edges.back() << " MeV" << std::endl;
		for (const double energy : {0.5, 1.0, 2.0, 6.0, 10.0}) {
			std::cout << "    sigma at " << energy << " MeV : " << sigma_energy(energy) * 1000.0 << " keV" << std::endl;
		}
	}

	const double gamma_tof = mean_path / c;
	const double offset = flash - gamma_tof;
	std::cout << "gamma flash " << flash << " ns, mean flight path " << mean_path << " m, gamma flight time " << gamma_tof << " ns, time offset (tof = tdiff - offset) " << offset << " ns" << std::endl;

	// beam period : a hit before time zero (negative tof) belongs to an earlier beam pulse, so tdiff is folded back into
	// [offset, offset + period). Measure it with the rf_spacing plot : peaks at multiples of the period. 0 : no folding
	const double period = doc["period"] ? doc["period"].as<double>() : 0.0;
	if (period < 0.0) {
		throw std::runtime_error("period in " + config + " can't be negative");
	}
	if (period > 0.0) {
		std::cout << "beam period " << period << " ns, tdiff is folded into [" << offset << ", " << offset + period << ") ns" << std::endl;
	} else {
		std::cout << "no beam period in " << config << ", tdiff is not folded. The rf_spacing plot shows the period" << std::endl;
	}
	const double folded_high = period > 0.0 ? offset + period + 100.0 : 1500.0;

	// pulses / keep : the rf marks only one of every pulses beam pulses (period is then the time between two pulses, not
	// between two rf hits). The pulse a hit came from is counted from the rf hit, floor((tdiff - offset) / period), and
	// only the hits of pulse keep (mod pulses) are used. Without them (pulses 1) every pulse is folded into one period.
	// The slow neutrons of the pulses that are left out still arrive during the kept one, so the frame stays one period
	const int pulses = doc["pulses"] ? doc["pulses"].as<int>() : 1;
	const int keep = doc["keep"] ? doc["keep"].as<int>() : 0;
	if (pulses < 1) {
		throw std::runtime_error("pulses in " + config + " has to be at least 1");
	}
	if (keep < 0 or keep >= pulses) {
		throw std::runtime_error("keep in " + config + " has to be from 0 to pulses - 1 = " + std::to_string(pulses - 1));
	}
	if (pulses > 1 and period <= 0.0) {
		throw std::runtime_error("pulses in " + config + " needs the period, the time between two beam pulses");
	}
	if (pulses > 1) {
		std::cout << "beam pulses : the rf marks one of every " << pulses << ", only the hits of pulse " << keep << " (from the rf hit, mod " << pulses << ") are used" << std::endl;
	}
	if (period > 0.0 and (tdiff_high > offset + period or (use_background and bg_high > offset + period))) {
		std::cerr << "warning : the tdiff window (or the background window) ends after " << offset + period << " ns, the end of the folded period, hits there would come from the next pulse" << std::endl;
	}

	std::cout << "neutrons by psd : " << psd_low << " < psd < " << psd_high << ", light >= " << psd_light << " keVee" << std::endl;
	if (use_llr) {
		std::cout << "neutrons by llr : " << llr_low << " < llr < " << llr_high << ", light >= " << llr_light << " keVee" << std::endl;
	} else {
		std::cout << "no llr in " << config << ", only the psd response matrices are made" << std::endl;
	}
			
	std::random_device rd;
	std::mt19937 gen(rd());
	std::uniform_real_distribution<float> uniform_h(-delta_dist,delta_dist);
	std::uniform_real_distribution<float> uniform_r(0,1); // r^2 / radius^2, uniform over the cross section
	std::uniform_real_distribution<float> uniform_t(0,2.0*TMath::Pi());
	std::uniform_real_distribution<double> uniform_window(tdiff_low, tdiff_high); // monte_carlo background times

	std::map<std::string,h1_info> h1_singles_map {
		{"tdiff",{HisHelper<ROOT::RDF::TH1DModel>("tdiff","tdiff Neutron - #gamma; Time Difference (ns)",3000,-1500,1500),"tdiff"}},
		{"tdiff_folded",{HisHelper<ROOT::RDF::TH1DModel>("tdiff_folded","tdiff folded into one beam period; Time Difference (ns)",static_cast<int>(std::ceil(folded_high + 100.0)),-100,std::ceil(folded_high)),"tdiff_folded"}},
	};
	std::map<std::string,h1_info> h1_neutrons_map {
		{"beta",{HisHelper<ROOT::RDF::TH1DModel>("beta","#beta; Relativistic Velocity (arb.)",1000,0,1.0),"beta"}},
		{"gamma",{HisHelper<ROOT::RDF::TH1DModel>("gamma","#gamma; Lorentz Factor (arb.)",1000,1,2),"gamma"}},
	};

	std::map<std::string,h2_info> h2_singles_map {
		{"bands",{HisHelper<ROOT::RDF::TH2DModel>("bands","bands; Light (keVee); PSD (arb.)",5000,0,5000,1000,0,1),"light","psd"}},
	};
	if (use_llr) {
		h2_singles_map.insert({"bands_llr",{HisHelper<ROOT::RDF::TH2DModel>("bands_llr","bands llr; Light (keVee); llr (arb.)",5000,0,5000,800,-20,20),"light","llr"}});
	}
	auto response_model = [&](const std::string& name, const std::string& title) {
		if (energy_by_resolution) {
			return HisHelper<ROOT::RDF::TH2DModel>(name,title,lbins,lmin,lmax,energy_edges);
		}
		return HisHelper<ROOT::RDF::TH2DModel>(name,title,lbins,lmin,lmax,ebins,emin,emax);
	};
	std::map<std::string,h2_info> h2_neutrons_map {
		{"response_classical",{response_model("response_classical","response classical; Light (keVee); Energy (MeV);"),"light","nerg_classical"}},
		{"response_relativistic",{response_model("response_relativistic","response relativistic; Light (keVee); Energy (MeV);"),"light","nerg_relativistic"}},
	};

	auto input = TFile::Open(inputfile.c_str(),"READ");
	auto DeutLS = input->Get<TTree>(neutrontree.c_str());
	auto RootDev = input->Get<TTree>(beamtree.c_str());
	// only the beam hit times are used. RDataFrame reads a member of a split collection by reading the whole collection
	// (traces included, most of the file), so every other member of the beam tree is switched off
	RootDev->SetBranchStatus("*", false);
	RootDev->SetBranchStatus("data_vec", true);
	RootDev->SetBranchStatus("data_vec.*", false);
	RootDev->SetBranchStatus("data_vec.time", true);

	DeutLS->AddFriend(RootDev);

	// the tree has every hit of every scintillator, take the ones of the chosen detector
	auto num_hits = [detector](const RVecDLS& dls) {
		int num = 0;
		for (const auto& hit : dls) {
			num += hit.det == detector;
		}
		return num;
	};

	// beam_times : the time of each beam hit in the event (data_vec.time, only that sub-branch of RootDev is read)
	auto single_event = [](const int& num, const ROOT::RVecD& beam_times) {
		return num == 1 and beam_times.size() == 1;
	};

	// only used after single_event, so there is exactly one
	auto get_hit = [detector](const RVecDLS& dls) -> const ProcessorStruct::DLS& {
		size_t idx = 0;
		while (dls[idx].det != detector) {
			++idx;
		}
		return dls[idx];
	};

	auto light = [&](const RVecDLS& dls) {
		return get_hit(dls).energy;
	};

	auto psd = [&](const RVecDLS& dls) {
		return get_hit(dls).psd;
	};

	auto llr = [&](const RVecDLS& dls) {
		return get_hit(dls).llr;
	};

	auto in_time = [&](const double& tdiff_folded) {
		return tdiff_folded < tdiff_high and tdiff_folded > tdiff_low;
	};

	auto psd_neutrons = [&](const double& light, const double& psd, const double& tdiff_folded) {
		return light >= psd_light and psd < psd_high and psd > psd_low and in_time(tdiff_folded);
	};

	// hits without llr have -999
	auto llr_neutrons = [&](const double& light, const double& llr, const double& tdiff_folded) {
		return light >= llr_light and llr < llr_high and llr > llr_low and in_time(tdiff_folded);
	};

	// the same selections in the background window
	auto in_background = [&](const double& tdiff_folded) {
		return tdiff_folded < bg_high and tdiff_folded > bg_low;
	};

	auto psd_background = [&](const double& light, const double& psd, const double& tdiff_folded) {
		return light >= psd_light and psd < psd_high and psd > psd_low and in_background(tdiff_folded);
	};

	auto llr_background = [&](const double& light, const double& llr, const double& tdiff_folded) {
		return light >= llr_light and llr < llr_high and llr > llr_low and in_background(tdiff_folded);
	};

	auto tdiff = [&](const RVecDLS& dls, const ROOT::RVecD& beam_times) {
		return get_hit(dls).ts - beam_times[0];
	};

	// hits before time zero came from an earlier pulse : move them by whole periods into [offset, offset + period)
	auto tdiff_folded = [&](const double& tdiff) {
		if (period <= 0.0) {
			return tdiff;
		}
		const double since_zero = tdiff - offset;
		return offset + since_zero - period * std::floor(since_zero / period);
	};

	// the beam pulse of the hit, counted from the rf hit (pulse 0 : the period after time zero of the rf hit) mod pulses
	auto pulse = [&](const double& tdiff) {
		if (period <= 0.0) {
			return 0;
		}
		const long long n = static_cast<long long>(std::floor((tdiff - offset) / period));
		return static_cast<int>(((n % pulses) + pulses) % pulses);
	};
	auto kept_pulse = [&](const int& p) {
		return p == keep;
	};

	// time between consecutive beam hits of the whole run (all events, in time order), for the period. Keeps the time of
	// the last beam hit, so the data frame has to run on one thread
	double last_beam = -1.0;
	auto rf_spacing = [&last_beam](const ROOT::RVecD& beam_times) {
		ROOT::RVecD times = beam_times;
		std::sort(times.begin(), times.end());
		ROOT::RVecD spacings;
		for (const auto& t : times) {
			if (last_beam >= 0.0) {
				spacings.push_back(t - last_beam);
			}
			last_beam = t;
		}
		return spacings;
	};

	auto tof = [&](const double& tdiff) {
		return tdiff - offset;
	};	

	// let's do something stupid
	// let's alias the distance based on the half-lenfth of the detector
	// we could probably also add in an angle alias based on the radius 
	// and then solve for the new "distance" of interaction
	// Ideally this isn't uniformly sampled across the length it has an exponential 
	// modulation based on the length and the cross section but then we 
	// would need to know the energy apriori, but if we assume our interaction volume 
	// is much less than the path length across the entire energy range, then we 
	// can assume it's a flat bias 
	auto distance = [&]() {
		auto t = uniform_t(gen);
		auto r = uniform_r(gen);
		auto z = dist + uniform_h(gen);
		auto x = delta_radius*TMath::Sqrt(r)*TMath::Cos(t);
		auto y = delta_radius*TMath::Sqrt(r)*TMath::Sin(t);
		return TMath::Sqrt(x*x + y*y + z*z);
	};

	auto beta = [&](const double& tof,const double& distr) {
		return distr / (c * tof);
	};

	auto gamma = [&](const double& beta) {
		return 1.0 / TMath::Sqrt(1.0 - beta * beta);
	};

	auto nerg_classical = [&](const double& tof,const double& distr) {
		return 0.5 * mass * (distr / tof) * (distr / tof) / (c * c);
	};

	auto nerg_relativistic = [&](const double& gamma) {
		return (gamma - 1.0) * mass;
	};

	// monte_carlo background : every background hit gets bg_samples random folded tdiffs in the neutron window and goes
	// through the same chain as the neutrons, weighted so the sum is the expected background in the neutron window
	const double mc_weight = use_background ? (tdiff_high - tdiff_low) / ((bg_high - bg_low) * bg_samples) : 0.0;
	auto mc_tdiff_folded = [&]() {
		ROOT::RVecD times(bg_samples);
		for (auto& time : times) {
			time = uniform_window(gen);
		}
		return times;
	};
	auto mc_tof = [&](const ROOT::RVecD& times) {
		return times - offset;
	};
	auto mc_distance = [&](const ROOT::RVecD& times) {
		ROOT::RVecD distances(times.size());
		for (auto& value : distances) {
			value = distance();
		}
		return distances;
	};
	auto mc_beta = [&](const ROOT::RVecD& tofs, const ROOT::RVecD& distances) {
		ROOT::RVecD values(tofs.size());
		for (size_t ii = 0; ii < tofs.size(); ++ii) {
			values[ii] = beta(tofs[ii], distances[ii]);
		}
		return values;
	};
	auto mc_gamma = [&](const ROOT::RVecD& betas) {
		ROOT::RVecD values(betas.size());
		for (size_t ii = 0; ii < betas.size(); ++ii) {
			values[ii] = gamma(betas[ii]);
		}
		return values;
	};
	auto mc_nerg_classical = [&](const ROOT::RVecD& tofs, const ROOT::RVecD& distances) {
		ROOT::RVecD values(tofs.size());
		for (size_t ii = 0; ii < tofs.size(); ++ii) {
			values[ii] = nerg_classical(tofs[ii], distances[ii]);
		}
		return values;
	};
	auto mc_nerg_relativistic = [&](const ROOT::RVecD& gammas) {
		ROOT::RVecD values(gammas.size());
		for (size_t ii = 0; ii < gammas.size(); ++ii) {
			values[ii] = nerg_relativistic(gammas[ii]);
		}
		return values;
	};
	auto mc_light = [&](const double& light) {
		return ROOT::RVecD(bg_samples, light);
	};
	auto mc_weights = [&]() {
		return ROOT::RVecD(bg_samples, mc_weight);
	};
	auto add_monte_carlo_columns = [&](ROOT::RDF::RNode node) -> ROOT::RDF::RNode {
		return node.Define("mc_tdiff_folded",mc_tdiff_folded,{})
			   .Define("mc_tof",mc_tof,{"mc_tdiff_folded"})
			   .Define("mc_distance",mc_distance,{"mc_tdiff_folded"})
			   .Define("mc_beta",mc_beta,{"mc_tof","mc_distance"})
			   .Define("mc_gamma",mc_gamma,{"mc_beta"})
			   .Define("mc_nerg_classical",mc_nerg_classical,{"mc_tof","mc_distance"})
			   .Define("mc_nerg_relativistic",mc_nerg_relativistic,{"mc_gamma"})
			   .Define("mc_light",mc_light,{"light"})
			   .Define("mc_weight",mc_weights,{});
	};

	// analytical background : time of flight of a neutron with this beta, gamma or energy over the mean flight path.
	// 0 or below (and the underflow) : never arrives
	auto tof_of = [&](const std::string& column, const double& value) {
		double speed = 0.0; // beta
		if (column == "beta") {
			speed = value;
		} else if (column == "gamma") {
			speed = value > 1.0 ? std::sqrt(1.0 - 1.0 / (value * value)) : 0.0;
		} else if (column == "nerg_classical") {
			speed = value > 0.0 ? std::sqrt(2.0 * value / mass) : 0.0;
		} else if (column == "nerg_relativistic") {
			const double gamma_value = 1.0 + value / mass;
			speed = value > 0.0 ? std::sqrt(1.0 - 1.0 / (gamma_value * gamma_value)) : 0.0;
		} else {
			throw std::runtime_error("no time of flight for the column " + column);
		}
		return speed > 0.0 ? mean_path / (c * speed) : std::numeric_limits<double>::infinity();
	};
	// time of flight in the neutron window that falls in the bin [low, high) of column
	auto tof_in_window = [&](const std::string& column, const double& low, const double& high) {
		const double tof_a = tof_of(column, low);
		const double tof_b = tof_of(column, high);
		const double first = std::max(std::min(tof_a, tof_b), tdiff_low - offset);
		const double last = std::min(std::max(tof_a, tof_b), tdiff_high - offset);
		return std::max(0.0, last - first);
	};

	// light of the deuteron edge (keVee) for a deuteron energy (MeV), same functions as GenTofEdge
	auto deuteron_light = [&](const double& energy) {
		if (kin_function == "cecil") {
			return kin_light[0] * energy - kin_light[1] * (1.0 - std::exp(-kin_light[2] * std::pow(energy, kin_light[3])));
		}
		return kin_light[0] * energy * energy / (energy + kin_light[1]);
	};
	// largest light a neutron of this energy (MeV) can give; outside the energy range of the edge fit there is no cut
	auto light_max = [&](const double& energy) {
		const double unlimited = std::numeric_limits<double>::infinity();
		if (energy < kin_emin or energy > kin_emax) {
			return unlimited;
		}
		const double edge = deuteron_light(8.0 / 9.0 * energy);
		if (edge <= 0.0) {
			return unlimited;
		}
		const double resolution = std::sqrt(kin_alpha * kin_alpha + kin_beta * kin_beta / edge + kin_gamma * kin_gamma / (edge * edge));
		return edge * (1.0 + kin_sigma * resolution);
	};
	auto kinematic_cut = [&](const double& light, const double& energy) {
		return light <= light_max(energy);
	};
	if (use_kinematic) {
		for (const double energy : {1.0, 2.0, 5.0, 8.0}) {
			std::cout << "    light max at " << energy << " MeV : " << light_max(energy) << " keVee" << std::endl;
		}
	}

	auto df = ROOT::RDataFrame(*DeutLS); 
	auto df_hits = df.Define("num_hits",num_hits,{"arr"}); // Number of hits in the chosen detector
	auto total_hits = df_hits.Sum<int>("num_hits");
	auto df_pulses = df_hits.Filter(single_event,{"num_hits","data_vec.time"}) // Filter down to single events in each detector
			   .Define("light",light,{"arr"}) // Define light as an alias to help
			   .Define("psd",psd,{"arr"}) // Define psd as an alias to help
			   .Define("llr",llr,{"arr"}) // neutron likelihood, -999 without
			   .Define("tdiff",tdiff,{"arr","data_vec.time"}) // Define the tdiff between the det and beam
			   .Define("tdiff_folded",tdiff_folded,{"tdiff"}) // tdiff of the beam pulse the hit came from
			   .Define("pulse",pulse,{"tdiff"}); // which of the pulses of one rf hit
	// only the kept pulse from here on (every hit with pulses 1)
	ROOT::RDF::RNode df_filter = pulses > 1 ? ROOT::RDF::RNode(df_pulses.Filter(kept_pulse,{"pulse"})) : ROOT::RDF::RNode(df_pulses);

	// the same neutron columns for every selection
	auto add_neutron_columns = [&](ROOT::RDF::RNode node) -> ROOT::RDF::RNode {
		return node.Define("tof",tof,{"tdiff_folded"}) // Define the tof for the neutrons
			   .Define("distance",distance,{}) // Define distance we will use
			   .Define("beta",beta,{"tof","distance"}) // Define beta helper to get the relativistic ToF
			   .Define("gamma",gamma,{"beta"}) // Define gamma helper to get the relativistic ToF
			   .Define("nerg_classical",nerg_classical,{"tof","distance"}) // Define the neutron energy classically
			   .Define("nerg_relativistic",nerg_relativistic,{"gamma"}); // Define the neutron energy relativistically
	};

	// the neutron plots of each selection get its name as suffix : response_relativistic_psd, response_relativistic_llr, ...
	struct Selection {
		std::string name;
		ROOT::RDF::RNode neutrons;
		ROOT::RDF::RNode background; // the same cuts in the background window
	};
	std::vector<Selection> selections;
	selections.push_back({"psd", add_neutron_columns(df_filter.Filter(psd_neutrons,{"light","psd","tdiff_folded"})), df_filter.Filter(psd_background,{"light","psd","tdiff_folded"})});
	if (use_llr) {
		selections.push_back({"llr", add_neutron_columns(df_filter.Filter(llr_neutrons,{"light","llr","tdiff_folded"})), df_filter.Filter(llr_background,{"light","llr","tdiff_folded"})});
	}
	// the same selections with the kinematic cut, <name>_kin; their background is the one of the base selection
	if (use_kinematic) {
		const size_t base_selections = selections.size();
		for (size_t ii = 0; ii < base_selections; ++ii) {
			Selection kinematic_selection{selections[ii].name + "_kin", selections[ii].neutrons.Filter(kinematic_cut,{"light","nerg_relativistic"}), selections[ii].background};
			selections.push_back(kinematic_selection);
		}
		if (use_background) {
			std::cerr << "warning : the background is computed without the kinematic cut, the *_kin_sub_* plots subtract too much where the cut removes hits" << std::endl;
		}
	}

	ROOT::RDF::Experimental::AddProgressBar(df);

	auto get_model = [](const auto& info) {
		return std::get<0>(info).GetModel();
	};
	auto get_xvalue = [](const auto& info) {
		return std::get<1>(info);
	};
	auto get_yvalue = [](const auto& info) {
		return std::get<2>(info);
	};


	std::vector<ROOT::RDF::RResultHandle> plots;
	std::vector<size_t> axis;
	std::vector<h1d_model> models_1d;
	for (auto& kv : h1_singles_map) {
		auto model = get_model(kv.second);
		auto x = get_xvalue(kv.second);
		models_1d.push_back({model, x.c_str()});
	}
	std::vector<h2d_model> models_2d;
	for (auto& kv : h2_singles_map) {
		auto model = get_model(kv.second);
		auto x = get_xvalue(kv.second);
		auto y = get_yvalue(kv.second);
		models_2d.push_back({model, x.c_str(), y.c_str()});
	}
	for (const auto& h1 : models_1d) {
		plots.push_back(df_filter.Histo1D(std::get<0>(h1), std::get<1>(h1)));
		axis.push_back(1);
	}
	for (const auto& h2 : models_2d) {
		plots.push_back(df_filter.Histo2D(std::get<0>(h2), std::get<1>(h2), std::get<2>(h2)));
		axis.push_back(2);
	}

	// plots for each neutron selection, with the background ones
	struct NeutronPlot {
		size_t selection;
		std::string name; // raw plot
		std::string column; // column of the time of flight axis : x of 1D, y of 2D
		size_t raw; // index in plots
		size_t monte_carlo; // index in plots of the monte_carlo background
	};
	std::vector<NeutronPlot> neutron_plots;
	std::vector<ROOT::RDF::RResultPtr<ULong64_t>> neutron_counts;
	std::vector<ROOT::RDF::RResultPtr<TH1D>> bg_light;
	for (size_t isel = 0; isel < selections.size(); ++isel) {
		auto& selection = selections[isel];
		const std::string& name = selection.name;
		ROOT::RDF::RNode node = selection.neutrons;
		ROOT::RDF::RNode mc_node = (use_background and bg_monte_carlo) ? add_monte_carlo_columns(selection.background) : selection.background;
		for (auto& kv : h1_neutrons_map) {
			auto model = get_model(kv.second);
			model.fName = model.fName + "_" + name.c_str();
			model.fTitle = TString(name.c_str()) + " : " + model.fTitle;
			NeutronPlot plot{isel, model.fName.Data(), get_xvalue(kv.second), plots.size(), 0};
			plots.push_back(node.Histo1D(model, get_xvalue(kv.second)));
			axis.push_back(1);
			if (use_background and bg_monte_carlo) {
				model.fName = model.fName + "_bg_monte_carlo";
				model.fTitle = model.fTitle + " (background, monte carlo)";
				plot.monte_carlo = plots.size();
				plots.push_back(mc_node.Histo1D(model, "mc_" + get_xvalue(kv.second), "mc_weight"));
				axis.push_back(1);
			}
			neutron_plots.push_back(plot);
		}
		for (auto& kv : h2_neutrons_map) {
			auto model = get_model(kv.second);
			model.fName = model.fName + "_" + name.c_str();
			model.fTitle = TString(name.c_str()) + " : " + model.fTitle;
			NeutronPlot plot{isel, model.fName.Data(), get_yvalue(kv.second), plots.size(), 0};
			plots.push_back(node.Histo2D(model, get_xvalue(kv.second), get_yvalue(kv.second)));
			axis.push_back(2);
			if (use_background and bg_monte_carlo) {
				model.fName = model.fName + "_bg_monte_carlo";
				model.fTitle = model.fTitle + " (background, monte carlo)";
				plot.monte_carlo = plots.size();
				plots.push_back(mc_node.Histo2D(model, "mc_" + get_xvalue(kv.second), "mc_" + get_yvalue(kv.second), "mc_weight"));
				axis.push_back(2);
			}
			neutron_plots.push_back(plot);
		}
		neutron_counts.push_back(node.Count());
		if (use_background) {
			// light of the background hits, binned as the response
			const std::string bg_name = "bg_light_" + name;
			const std::string bg_title = name + " : light in the background window " + std::to_string(bg_low) + " - " + std::to_string(bg_high) + " ns; Light (keVee)";
			bg_light.push_back(selection.background.Histo1D({bg_name.c_str(), bg_title.c_str(), lbins, lmin, lmax}, "light"));
			plots.push_back(bg_light.back());
			axis.push_back(1);
		}
	}

	// hits of every pulse, before only the kept one is selected
	if (pulses > 1) {
		plots.push_back(df_pulses.Histo1D({"pulse","Hits of each beam pulse of an rf hit (all are counted, only keep is used); Pulse",pulses,-0.5,pulses - 0.5},"pulse"));
		axis.push_back(1);
	}
	// beam period from all events, not only the single ones
	plots.push_back(df.Define("rf_spacing",rf_spacing,{"data_vec.time"}).Histo1D({"rf_spacing","Time between consecutive beam hits, peaks at multiples of the period; Time (ns)",100000,0,10000},"rf_spacing"));
	axis.push_back(1);

	// one pass over the tree for the plots and the counts
	std::vector<ROOT::RDF::RResultHandle> results = plots;
	for (auto& count : neutron_counts) {
		results.push_back(count);
	}
	results.push_back(total_hits);
	ROOT::RDF::RunGraphs(results);
	for (size_t ii = 0; ii < selections.size(); ++ii) {
		std::cout << "neutrons by " << selections[ii].name << " : " << *neutron_counts[ii];
		const std::string kin_suffix = "_kin";
		const std::string& selection_name = selections[ii].name;
		if (selection_name.size() > kin_suffix.size() and selection_name.compare(selection_name.size() - kin_suffix.size(), kin_suffix.size(), kin_suffix) == 0) {
			for (size_t jj = 0; jj < selections.size(); ++jj) {
				if (selections[jj].name + kin_suffix == selection_name and *neutron_counts[jj] > 0) {
					std::cout << " (" << 100.0 * (1.0 - static_cast<double>(*neutron_counts[ii]) / *neutron_counts[jj]) << " % of " << selections[jj].name << " removed)";
				}
			}
		}
		std::cout << std::endl;
		if (use_background) {
			const double hits = bg_light[ii]->Integral(0, bg_light[ii]->GetNbinsX() + 1);
			const double rate = hits / (bg_high - bg_low);
			const double expected = rate * (tdiff_high - tdiff_low);
			std::cout << "    background : " << hits << " hits in " << bg_low << " - " << bg_high << " ns, " << rate << " per ns, " << expected << " expected in the neutron window (" << 100.0 * expected / std::max<double>(1.0, *neutron_counts[ii]) << " % of the neutrons)" << std::endl;
		}
	}

	// background and subtracted plots : name_bg_method and name_sub_method (raw - background)
	std::vector<TH1*> background_plots;
	for (const auto& plot : neutron_plots) {
		TH1* raw = axis[plot.raw] == 1 ? static_cast<TH1*>(plots[plot.raw].GetPtr<TH1D>()) : static_cast<TH1*>(plots[plot.raw].GetPtr<TH2D>());
		if (raw->GetSumw2N() == 0) {
			raw->Sumw2();
		}
		auto subtract = [&](TH1* background, const std::string& method) {
			auto sub = static_cast<TH1*>(raw->Clone((plot.name + "_sub_" + method).c_str()));
			sub->SetDirectory(0);
			sub->SetTitle((std::string(raw->GetTitle()) + " (background subtracted, " + method + ")").c_str());
			sub->Add(background, -1.0);
			background_plots.push_back(sub);
		};
		if (bg_analytical) {
			auto background = static_cast<TH1*>(raw->Clone((plot.name + "_bg_analytical").c_str()));
			background->SetDirectory(0);
			background->Reset();
			background->SetTitle((std::string(raw->GetTitle()) + " (background, analytical)").c_str());
			TH1D* light_hits = bg_light[plot.selection].GetPtr();
			const bool two_d = axis[plot.raw] == 2;
			TAxis* time_axis = two_d ? background->GetYaxis() : background->GetXaxis();
			const int nbins = time_axis->GetNbins();
			for (int jj = 0; jj <= nbins + 1; ++jj) {
				const double low = jj == 0 ? -std::numeric_limits<double>::infinity() : time_axis->GetBinLowEdge(jj);
				const double high = jj == nbins + 1 ? std::numeric_limits<double>::infinity() : time_axis->GetBinUpEdge(jj);
				const double scale = tof_in_window(plot.column, low, high) / (bg_high - bg_low);
				if (scale <= 0.0) {
					continue;
				}
				if (two_d) {
					for (int ii = 0; ii <= light_hits->GetNbinsX() + 1; ++ii) {
						const double hits = light_hits->GetBinContent(ii);
						background->SetBinContent(ii, jj, hits * scale);
						background->SetBinError(ii, jj, std::sqrt(hits) * scale);
					}
				} else {
					const double hits = light_hits->Integral(0, light_hits->GetNbinsX() + 1);
					background->SetBinContent(jj, hits * scale);
					background->SetBinError(jj, std::sqrt(hits) * scale);
				}
			}
			background->ResetStats();
			background_plots.push_back(background);
			subtract(background, "analytical");
		}
		if (bg_monte_carlo) {
			TH1* background = axis[plot.monte_carlo] == 1 ? static_cast<TH1*>(plots[plot.monte_carlo].GetPtr<TH1D>()) : static_cast<TH1*>(plots[plot.monte_carlo].GetPtr<TH2D>());
			subtract(background, "monte_carlo");
		}
	}
	if (*total_hits == 0) {
		std::cerr << "No hits of detector " << detector << " in the DeutLS tree. Check detector in the config, files from older scans have no detector number and need a new scan" << std::endl;
	}

	std::filesystem::path outputpath(outputfile);
	outputpath.replace_extension(".root");
	outputfile = outputpath.string();

	auto ofile = new TFile(outputfile.c_str(), "RECREATE");
	std::cout << "Writing spectra" << std::endl;

	auto write_plot = [](TH1* plot) {
		plot->SetDirectory(0);
		plot->GetXaxis()->SetTitleSize(0.04);
		plot->GetXaxis()->SetLabelSize(0.04);
		plot->GetYaxis()->SetTitleSize(0.04);
		plot->GetYaxis()->SetLabelSize(0.04);
		plot->GetXaxis()->CenterTitle();
		plot->GetYaxis()->CenterTitle();
		plot->Write(0, 2, 0);
	};
	for (size_t ii = 0; ii < plots.size(); ++ii) {
		if (axis[ii] == 1) {
			write_plot(plots[ii].GetPtr<TH1D>());
		} else if (axis[ii] == 2) {
			write_plot(plots[ii].GetPtr<TH2D>());
		}
	}
	for (auto plot : background_plots) {
		write_plot(plot);
	}
	ofile->Close();

	// std::cout << "Writing slimmed tree" << std::endl;
	// ROOT::RDF::RSnapshotOptions options;
	// options.fMode = "UPDATE";
	// df_neutrons.Snapshot("response",outputfile,{"tdiff","tof","beta","gamma","distance","light","psd","nerg_classical","nerg_relativistic"},options);
}
