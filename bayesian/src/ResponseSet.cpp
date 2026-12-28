#include "ResponseSet.hpp"

#include <cmath>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <filesystem>

#include <spdlog/spdlog.h>
#include <spdlog/fmt/ranges.h>

#include <TArrayF.h>
#include <TAxis.h>
#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TParameter.h>
#include <TTree.h>

#include "BayesConfig.hpp"

namespace Bayesian {
	Segment MakeSegment1D(const std::string& name, const std::vector<double>& edges) {
		Segment s;
		s.name = name;
		s.dim = 1;
		s.xedges = edges;
		for (size_t i = 0; i + 1 < edges.size(); ++i) {
			s.cells.push_back({static_cast<int>(i), 0});
		}
		return s;
	}

	Row::Row() :
		N(0) {
	}

	Row::Row(const std::vector<double>& dense, const std::vector<size_t>& starts) :
		N(dense.size()) {
		if (starts.empty() or starts.back() != dense.size()) {
			throw std::runtime_error("a response of " + std::to_string(dense.size()) + " values on rows of " + std::to_string(starts.empty() ? 0 : starts.back()));
		}
		for (size_t r = 0; r + 1 < starts.size(); ++r) {
			size_t lo = starts[r + 1], hi = starts[r];
			for (size_t i = starts[r]; i < starts[r + 1]; ++i) {
				if (dense[i] != 0.0) {
					lo = std::min(lo, i);
					hi = i + 1;
				}
			}
			if (hi > lo) {
				this->RunList.push_back({r, lo, hi, this->Vals.size()});
				this->Vals.insert(this->Vals.end(), dense.begin() + static_cast<long>(lo), dense.begin() + static_cast<long>(hi));
			}
		}
		this->Vals.shrink_to_fit();
		this->RunList.shrink_to_fit();
	}

	double Row::At(size_t i) const {
		// the last run starting at or before i
		auto it = std::upper_bound(this->RunList.begin(), this->RunList.end(), i, [](size_t v, const Run& r) { return v < r.lo; });
		if (it == this->RunList.begin()) {
			return 0.0;
		}
		--it;
		return i < it->hi ? this->Vals[it->offset + i - it->lo] : 0.0;
	}

	std::vector<double> Row::Dense() const {
		std::vector<double> d(this->N, 0.0);
		this->Each([&](size_t i, double v) { d[i] = v; });
		return d;
	}

	Segment MakeSegment2D(const std::string& name, const std::vector<double>& xedges, const std::vector<double>& yedges, bool triangle) {
		Segment s;
		s.name = name;
		s.dim = 2;
		s.triangle = triangle;
		s.xedges = xedges;
		s.yedges = yedges;
		for (size_t iy = 0; iy + 1 < yedges.size(); ++iy) {
			for (size_t ix = 0; ix + 1 < xedges.size(); ++ix) {
				if (triangle and 0.5 * (yedges[iy] + yedges[iy + 1]) > 0.5 * (xedges[ix] + xedges[ix + 1])) {
					continue;
				}
				s.cells.push_back({static_cast<int>(ix), static_cast<int>(iy)});
			}
		}
		return s;
	}

	ResponseSet::ResponseSet() :
		HaveBackground(false),
		NumResponses(0),
		Starts(1, 0) {
	}

	size_t ResponseSet::StoredValues() const {
		size_t s = 0;
		for (const auto& st : this->States) {
			s += st.r.Stored();
		}
		return s;
	}

	void ResponseSet::Backgrounds(const std::vector<std::vector<double>>& raws, std::vector<double>& fixed, std::vector<std::vector<double>>& rows) const {
		fixed.assign(this->Data.size(), 0.0);
		rows.assign(this->States.size() - this->NumResponses, std::vector<double>(this->Data.size(), 0.0));
		for (size_t k = 0; k < this->components.size(); ++k) {
			const BackgroundComponent& c = this->components[k];
			const size_t off = this->Segments[c.segment].offset;
			std::vector<double>& to = c.state < 0 ? fixed : rows[static_cast<size_t>(c.state) - this->NumResponses];
			const double f = c.state < 0 ? c.factor : 1.0;
			for (size_t i = 0; i < raws[k].size(); ++i) {
				to[off + i] += f * raws[k][i];
			}
		}
	}

	size_t ResponseSet::AddSegment(const Segment& s, const std::vector<double>& data, const std::vector<double>& background) {
		if (data.size() != s.Size()) {
			throw std::runtime_error("the data of " + s.name + " have " + std::to_string(data.size()) + " values, the segment " + std::to_string(s.Size()) + " cells");
		}
		Segment seg = s;
		seg.offset = this->Data.size();
		this->Data.insert(this->Data.end(), data.begin(), data.end());
		if (not background.empty()) {
			if (background.size() != data.size()) {
				throw std::runtime_error("the background of " + s.name + " has " + std::to_string(background.size()) + " values, the data " + std::to_string(data.size()));
			}
			this->HaveBackground = true;
		}
		this->Background.resize(seg.offset);
		if (background.empty()) {
			this->Background.insert(this->Background.end(), data.size(), 0.0);
		} else {
			this->Background.insert(this->Background.end(), background.begin(), background.end());
		}
		// the rows : each y row of a TH2's cells, a TH1 in rows of RowBins
		this->Starts.pop_back();
		if (seg.dim == 2) {
			for (size_t q = 0; q < seg.cells.size(); ++q) {
				if (q == 0 or seg.cells[q].second != seg.cells[q - 1].second) {
					this->Starts.push_back(seg.offset + q);
				}
			}
		} else {
			for (size_t q = 0; q < seg.cells.size(); q += RowBins) {
				this->Starts.push_back(seg.offset + q);
			}
		}
		this->Starts.push_back(this->Data.size());
		this->Segments.push_back(seg);
		this->backgrounds.push_back(not background.empty());
		this->excludeddata.push_back(0.0);
		this->excludedresponse.push_back(0.0);
		return seg.offset;
	}

	void ResponseSet::AddState(State s, const std::vector<double>& r) {
		if (r.size() != this->Data.size()) {
			throw std::runtime_error("state " + s.name + " has " + std::to_string(r.size()) + " values, the measured spectra " + std::to_string(this->Data.size()));
		}
		s.r = Row(r, this->Starts);
		s.first = r.size();
		s.last = 0;
		s.sum = 0.0;
		s.sums.assign(this->Segments.size(), 0.0);
		for (size_t k = 0; k < this->Segments.size(); ++k) {
			const Segment& seg = this->Segments[k];
			for (size_t ii = seg.offset; ii < seg.offset + seg.Size(); ++ii) {
				if (r[ii] != 0.0) {
					s.first = std::min(s.first, ii);
					s.last = ii + 1;
					s.sum += r[ii];
					s.sums[k] += r[ii];
				}
			}
		}
		if (s.last == 0) {
			s.first = 0;
		}
		if (not s.scale) {
			if (this->NumResponses != this->States.size()) {
				throw std::runtime_error("a response function after the background scales");
			}
			++this->NumResponses;
		}
		this->States.push_back(std::move(s));
	}

	void ResponseSet::ReplaceResponses(std::vector<State> states, const std::vector<std::vector<double>>& rs) {
		const size_t old = this->NumResponses;
		std::vector<State> scales(std::make_move_iterator(this->States.begin() + static_cast<long>(old)), std::make_move_iterator(this->States.end()));
		this->States.clear();
		this->NumResponses = 0;
		for (size_t j = 0; j < states.size(); ++j) {
			this->AddState(std::move(states[j]), rs[j]);
		}
		for (auto& s : scales) {
			this->States.push_back(std::move(s));
		}
		// the components' free scales moved with the responses before them
		for (auto& comp : this->components) {
			if (comp.state >= 0) {
				comp.state = comp.state - static_cast<int>(old) + static_cast<int>(this->NumResponses);
			}
		}
	}

	void ApplyLevels(const Config& c, ResponseSet& set) {
		const auto& l = c.levels;
		const auto& states = set.GetStates();
		const size_t m = set.Responses();
		const double from = l.continuum ? l.from : std::numeric_limits<double>::infinity();
		// each listed level : its states (a y bin containing it, or tags within 0.5 keV : a level's cascades)
		std::vector<int> discrete(m, -1);
		for (size_t q = 0; q < l.discrete.size(); ++q) {
			const double e = l.discrete[q];
			size_t found = 0;
			for (size_t j = 0; j < m; ++j) {
				const State& s = states[j];
				const bool in = s.hasedges ? (s.lo <= e and (e < s.hi or (e == s.hi and j + 1 == m))) : std::fabs(s.tag - e) <= 0.5;
				if (not in) {
					continue;
				}
				if (discrete[j] >= 0) {
					throw std::runtime_error(fmt::format("Levels.Discrete : the levels {:g} and {:g} keV are both in the response function {} : they cannot be fitted apart", l.discrete[static_cast<size_t>(discrete[j])], e, s.name));
				}
				discrete[j] = static_cast<int>(q);
				++found;
			}
			if (found == 0) {
				std::vector<std::pair<double, std::string>> near;
				for (size_t j = 0; j < m; ++j) {
					near.emplace_back(std::fabs(states[j].tag - e), fmt::format("{:g}", states[j].tag));
				}
				std::sort(near.begin(), near.end());
				std::vector<std::string> named;
				for (size_t k = 0; k < near.size() and k < 3; ++k) {
					named.push_back(near[k].second);
				}
				throw std::runtime_error(fmt::format("Levels.Discrete : no response function is at the level {:g} keV (the nearest at {} keV ; ResponseRange may have left it out)", e, fmt::join(named, ", ")));
			}
		}
		// the windows of the pseudo-levels : the states not listed from From up, by tag
		std::vector<int> window(m, -1);
		std::vector<double> edges;
		double top = from;
		for (size_t j = 0; j < m; ++j) {
			if (discrete[j] < 0 and states[j].tag >= from) {
				top = std::max(top, states[j].tag);
			}
		}
		if (l.continuum) {
			edges = WindowEdges(l.windows, from, top);
			for (size_t j = 0; j < m; ++j) {
				const double t = states[j].tag;
				if (discrete[j] >= 0 or t < from) {
					continue;
				}
				const auto it = std::upper_bound(edges.begin(), edges.end(), t);
				long k = static_cast<long>(it - edges.begin()) - 1;
				if (k == static_cast<long>(edges.size()) - 1 and t == edges.back()) {
					--k;
				}
				if (k < 0 or k >= static_cast<long>(edges.size()) - 1) {
					throw std::runtime_error(fmt::format("Levels.Continuum.Edges [{:g}, {:g}] leave out the response function {} at {:g} keV", edges.front(), edges.back(), states[j].name, t));
				}
				window[j] = static_cast<int>(k);
			}
		}
		// the new states in the order of their energies : the discrete ones as they are, one per window not empty
		struct Item {
			double key;
			bool pseudo;
			size_t index;
		};
		std::vector<Item> items;
		for (size_t j = 0; j < m; ++j) {
			if (discrete[j] >= 0) {
				items.push_back({states[j].hasedges ? states[j].lo : states[j].tag, false, j});
			}
		}
		std::vector<std::vector<size_t>> members(edges.empty() ? 0 : edges.size() - 1);
		for (size_t j = 0; j < m; ++j) {
			if (window[j] >= 0) {
				members[static_cast<size_t>(window[j])].push_back(j);
			}
		}
		for (size_t k = 0; k < members.size(); ++k) {
			if (not members[k].empty()) {
				items.push_back({edges[k], true, k});
			}
		}
		std::stable_sort(items.begin(), items.end(), [](const Item& a, const Item& b) { return a.key < b.key; });
		std::vector<State> out;
		std::vector<std::vector<double>> rs;
		std::vector<LevelUse> used(m);
		for (size_t j = 0; j < m; ++j) {
			used[j].name = states[j].name;
			used[j].tag = states[j].tag;
			used[j].lo = states[j].lo;
			used[j].hi = states[j].hi;
			used[j].what = 1;
		}
		size_t pseudos = 0, inpseudo = 0;
		for (const Item& it : items) {
			if (not it.pseudo) {
				State s = states[it.index];
				std::vector<double> r = s.r.Dense();
				used[it.index] = {s.name, s.tag, s.lo, s.hi, 0, static_cast<int>(out.size()), 1.0};
				out.push_back(std::move(s));
				rs.push_back(std::move(r));
				continue;
			}
			const auto& mem = members[it.index];
			// the levels of the window (a level's cascades share its tag), their shares : equal, or e^(E / T)
			std::map<double, size_t> cascades;
			for (size_t j : mem) {
				++cascades[states[j].tag];
			}
			double total = 0.0;
			const double emax = cascades.rbegin()->first;
			std::map<double, double> share;
			for (const auto& [e, n] : cascades) {
				share[e] = l.temperature > 0.0 ? std::exp((e - emax) / l.temperature) : 1.0;
				total += share[e];
			}
			double norm = 0.0, simulated = 0.0, mean = 0.0;
			for (size_t j : mem) {
				norm += states[j].norm;
				simulated += states[j].simulated;
			}
			norm /= static_cast<double>(mem.size());
			simulated /= static_cast<double>(mem.size());
			// weight x norm x simulated is the pseudo-level's incident counts : member j gets share_j of them, so its part
			// of the response is share_j (norm x simulated) / (norm_j x simulated_j) r_j
			State p;
			p.members.reserve(cascades.size());
			for (auto& [e, v] : share) {
				v /= total;
				p.members.emplace_back(e, v);
				mean += e * v;
			}
			std::vector<double> r(set.Size(), 0.0);
			for (size_t j : mem) {
				const State& s = states[j];
				const double f = share[s.tag] / static_cast<double>(cascades[s.tag]);
				const double scale = f * norm * simulated / (s.norm * s.simulated);
				s.r.Each([&](size_t i, double v) { r[i] += scale * v; });
				used[j] = {s.name, s.tag, s.lo, s.hi, 2, static_cast<int>(out.size()), f};
			}
			const double lo = edges[it.index], hi = edges[it.index + 1];
			p.index = static_cast<int>(out.size()) + 1;
			p.name = fmt::format("pseudo_{:g}_{:g}", lo, hi);
			p.tag = mean;
			p.cascade = fmt::format("a pseudo-level of {} levels ({} response functions), {:g} to {:g} keV", cascades.size(), mem.size(), lo, hi);
			p.lo = lo;
			p.hi = hi;
			p.hasedges = true;
			p.norm = norm;
			p.simulated = simulated;
			out.push_back(std::move(p));
			rs.push_back(std::move(r));
			++pseudos;
			inpseudo += mem.size();
		}
		size_t dropped = 0;
		std::vector<std::string> named;
		for (size_t j = 0; j < m; ++j) {
			if (used[j].what == 1) {
				++dropped;
				if (named.size() < 5) {
					named.push_back(fmt::format("{} ({:g} keV)", states[j].name, states[j].tag));
				}
			}
		}
		size_t kept = 0;
		for (int d : discrete) {
			kept += d >= 0 ? 1 : 0;
		}
		spdlog::info("Levels : {} discrete level{} ({} response functions), {} pseudo-level{} of {} response functions from {:g} keV ({}), {} response functions below it not listed dropped{}{}", l.discrete.size(), l.discrete.size() == 1 ? "" : "s", kept, pseudos, pseudos == 1 ? "" : "s", inpseudo, from, l.temperature > 0.0 ? fmt::format("their levels as e^(E / {:g} keV)", l.temperature) : std::string("equal incident counts per level"), dropped, named.empty() ? "" : " : ", fmt::format("{}{}", fmt::join(named, ", "), dropped > named.size() ? fmt::format(" and {} more", dropped - named.size()) : std::string()));
		if (out.empty()) {
			throw std::runtime_error("Levels : no response function is left (no listed level, and none from Continuum.From up)");
		}
		set.ReplaceResponses(std::move(out), rs);
		set.levelsused = std::move(used);
	}

	bool ParseCascade(const std::string& name, std::string& nucleus, std::vector<int>& levels) {
		// NUCLEUS_E1L_E2L_..._0L : the nucleus up to the first _, then only whole keV levels
		static const std::regex level("^[0-9]+L$");
		levels.clear();
		const size_t first = name.find('_');
		if (first == 0 or first == std::string::npos) {
			return false;
		}
		nucleus = name.substr(0, first);
		size_t start = first + 1;
		while (true) {
			const size_t next = name.find('_', start);
			const std::string token = name.substr(start, next == std::string::npos ? std::string::npos : next - start);
			if (not std::regex_match(token, level)) {
				levels.clear();
				return false;
			}
			levels.push_back(std::stoi(token.substr(0, token.size() - 1)));
			if (next == std::string::npos) {
				break;
			}
			start = next + 1;
		}
		return not levels.empty();
	}

	namespace {
		std::unique_ptr<TFile> Open(const std::string& path) {
			std::unique_ptr<TFile> f(TFile::Open(path.c_str(), "READ"));
			if (not f or f->IsZombie()) {
				throw std::runtime_error("cannot open the ROOT file " + path);
			}
			return f;
		}

		/// a histogram of a file, taken out of it (it stays when the file closes)
		std::unique_ptr<TH1> Get(TFile& f, const std::string& hist, const std::string& file, const std::string& what) {
			TObject* o = f.Get(hist.c_str());
			if (o == nullptr) {
				throw std::runtime_error(what + " : there is no " + hist + " in " + file);
			}
			TH1* h = dynamic_cast<TH1*>(o);
			if (h == nullptr) {
				throw std::runtime_error(what + " : " + hist + " in " + file + " is a " + o->ClassName() + ", not a histogram");
			}
			// taken out of the file (not copied : a large matrix once in memory)
			h->SetDirectory(nullptr);
			return std::unique_ptr<TH1>(h);
		}

		std::string Describe(const TAxis& a) {
			std::ostringstream t;
			t << a.GetNbins() << " bins from " << a.GetXmin() << " to " << a.GetXmax() << (a.GetXbins()->GetSize() > 0 ? " (variable)" : "");
			return t.str();
		}

		/// the same bin edges, or a message naming both binnings and the first edge that differs
		void SameBinning(const TAxis& a, const std::string& an, const TAxis& b, const std::string& bn) {
			const double tol = 1e-9 * std::max(1.0, std::fabs(a.GetXmax() - a.GetXmin()));
			if (a.GetNbins() != b.GetNbins()) {
				throw std::runtime_error("the binning of " + bn + " (" + Describe(b) + ") is not that of " + an + " (" + Describe(a) + ") : rebin one of them, GenBayesUnfold does not");
			}
			for (int ii = 1; ii <= a.GetNbins() + 1; ++ii) {
				if (std::fabs(a.GetBinLowEdge(ii) - b.GetBinLowEdge(ii)) > tol) {
					std::ostringstream t;
					t << "the binning of " << bn << " (" << Describe(b) << ") is not that of " << an << " (" << Describe(a) << ") : edge " << ii - 1 << " is " << b.GetBinLowEdge(ii) << " against " << a.GetBinLowEdge(ii) << " ; rebin one of them, GenBayesUnfold does not";
					throw std::runtime_error(t.str());
				}
			}
		}

		/// a histogram like the data's : the same dimension and binning on every axis
		void SameAs(const TH1& data, const std::string& dn, const TH1& h, const std::string& hn) {
			if (h.GetDimension() != data.GetDimension()) {
				throw std::runtime_error(hn + " is " + std::to_string(h.GetDimension()) + "D, " + dn + " is " + std::to_string(data.GetDimension()) + "D");
			}
			SameBinning(*data.GetXaxis(), dn + " (x)", *h.GetXaxis(), hn + " (x)");
			if (data.GetDimension() == 2) {
				SameBinning(*data.GetYaxis(), dn + " (y)", *h.GetYaxis(), hn + " (y)");
			}
		}

		/// the bins (ROOT numbering) whose centre is in the range, all without
		std::pair<int, int> CutBins(const TAxis& a, const std::optional<std::pair<double, double>>& range, const std::string& what) {
			int lo = 1, hi = a.GetNbins();
			if (range) {
				lo = a.GetNbins() + 1;
				hi = 0;
				for (int ii = 1; ii <= a.GetNbins(); ++ii) {
					const double c = a.GetBinCenter(ii);
					if (c >= range->first and c <= range->second) {
						lo = std::min(lo, ii);
						hi = std::max(hi, ii);
					}
				}
			}
			if (hi < lo) {
				throw std::runtime_error("no bin of " + what + " has its centre in its Range [" + std::to_string(range->first) + ", " + std::to_string(range->second) + "]");
			}
			return {lo, hi};
		}

		double Content(const TH1& h, const Segment& s, int ix, int iy) {
			return s.dim == 1 ? h.GetBinContent(s.firstx + ix) : h.GetBinContent(s.firstx + ix, s.firsty + iy);
		}

		/// the values of a histogram at the segment's cells
		std::vector<double> Cells(const TH1& h, const Segment& s) {
			std::vector<double> v;
			v.reserve(s.Size());
			for (const auto& [ix, iy] : s.cells) {
				v.push_back(Content(h, s, ix, iy));
			}
			return v;
		}

		/// the counts in the cut but above the diagonal (Triangle : left out)
		double Above(const TH1& h, const Segment& s) {
			if (not s.triangle) {
				return 0.0;
			}
			double sum = 0.0;
			for (size_t iy = 0; iy + 1 < s.yedges.size(); ++iy) {
				const double yc = 0.5 * (s.yedges[iy] + s.yedges[iy + 1]);
				for (size_t ix = 0; ix + 1 < s.xedges.size(); ++ix) {
					const double xc = 0.5 * (s.xedges[ix] + s.xedges[ix + 1]);
					if (yc > xc) {
						sum += Content(h, s, static_cast<int>(ix), static_cast<int>(iy));
					}
				}
			}
			return sum;
		}

		/// the whole sum of a histogram (all its bins, not the under- and overflows)
		double Whole(const TH1& h) {
			double s = 0.0;
			if (h.GetDimension() == 1) {
				for (int i = 1; i <= h.GetNbinsX(); ++i) {
					s += h.GetBinContent(i);
				}
			} else {
				for (int j = 1; j <= h.GetNbinsY(); ++j) {
					for (int i = 1; i <= h.GetNbinsX(); ++i) {
						s += h.GetBinContent(i, j);
					}
				}
			}
			return s;
		}

		/// the segment of a data spectrum, its data and background
		Segment MakeSegment(const SpectrumConfig& sc, const TH1& data, std::vector<double>& d, std::vector<double>& bg, double& above, std::vector<BackgroundComponent>& comps, bool keep) {
			Segment s;
			s.name = sc.name;
			s.dim = data.GetDimension();
			if (s.dim != 1 and s.dim != 2) {
				throw std::runtime_error("Data " + sc.name + " : " + sc.data.hist + " is " + std::to_string(s.dim) + "D, a spectrum must be a TH1 or a TH2");
			}
			if (s.dim == 1 and (sc.yrange or sc.triangle)) {
				throw std::runtime_error("Data " + sc.name + " : " + sc.data.hist + " is a TH1, a y Range or Triangle is for a TH2");
			}
			s.triangle = sc.triangle;
			const auto [b1, b2] = CutBins(*data.GetXaxis(), sc.xrange, "the data " + sc.name + " (x)");
			s.firstx = b1;
			for (int i = b1; i <= b2; ++i) {
				s.xedges.push_back(data.GetXaxis()->GetBinLowEdge(i));
			}
			s.xedges.push_back(data.GetXaxis()->GetBinUpEdge(b2));
			int c1 = 1, c2 = 1;
			if (s.dim == 2) {
				std::tie(c1, c2) = CutBins(*data.GetYaxis(), sc.yrange, "the data " + sc.name + " (y)");
				s.firsty = c1;
				for (int j = c1; j <= c2; ++j) {
					s.yedges.push_back(data.GetYaxis()->GetBinLowEdge(j));
				}
				s.yedges.push_back(data.GetYaxis()->GetBinUpEdge(c2));
			}
			for (int iy = 0; iy <= c2 - c1; ++iy) {
				for (int ix = 0; ix <= b2 - b1; ++ix) {
					if (s.triangle) {
						const double xc = data.GetXaxis()->GetBinCenter(b1 + ix), yc = data.GetYaxis()->GetBinCenter(c1 + iy);
						if (yc > xc) {
							continue;
						}
					}
					s.cells.push_back({ix, iy});
				}
			}
			if (s.cells.empty()) {
				throw std::runtime_error("Data " + sc.name + " : no cell is left in its Range (and below the diagonal)");
			}
			d = Cells(data, s);
			s.storedfloat = dynamic_cast<const TArrayF*>(&data) != nullptr;
			for (size_t k = 0; k < d.size(); ++k) {
				if (d[k] < 0.0) {
					throw std::runtime_error("Data " + sc.name + " : " + sc.data.hist + " has negative counts : Richardson-Lucy needs counts ; give the background as Background instead of subtracting it");
				}
			}
			above = Above(data, s);
			// the background components : fixed ones summed (times their factor) into bg, free ones kept for their scale
			for (const auto& bc : sc.backgrounds) {
				auto bf = Open(bc.ref.file);
				auto b = Get(*bf, bc.ref.hist, bc.ref.file, "a Background of " + sc.name);
				SameAs(data, "the data " + sc.name, *b, "the background " + bc.ref.hist + " of " + bc.ref.file);
				BackgroundComponent comp;
				comp.file = bc.ref.file;
				comp.hist = bc.ref.hist;
				comp.raw = Cells(*b, s);
				comp.free = bc.free;
				comp.factor = bc.factor;
				comp.resample = bc.resample;
				comp.storedfloat = dynamic_cast<const TArrayF*>(b.get()) != nullptr;
				int fractional = 0;
				for (double& v : comp.raw) {
					v = std::max(0.0, v);
					fractional += std::fabs(v - std::round(v)) > 1e-6 ? 1 : 0;
				}
				if (bc.resample and fractional > 0) {
					spdlog::warn("the background {} of {} has {} cells that are not whole counts : the replicas Poisson-sample it as counts ; Resample: false if it is not counts", bc.ref.hist, bc.ref.file, fractional);
				}
				const double ab = Above(*b, s);
				if (ab > 0.0) {
					spdlog::warn("the background {} of {} : {} counts above the diagonal are left out by Triangle: lower", bc.ref.hist, bc.ref.file, ab);
				}
				if (not bc.free) {
					bg.resize(comp.raw.size(), 0.0);
					for (size_t i = 0; i < comp.raw.size(); ++i) {
						bg[i] += bc.factor * comp.raw[i];
					}
				}
				if (keep) {
					comp.original = std::shared_ptr<const TH1>(b.release());
				}
				comps.push_back(std::move(comp));
			}
			return s;
		}

		/// the number of events simulated for a response : by name, from an object of its file, the Default, 1 without
		double Simulated(const SimulatedConfig& sc, const std::string& name, TFile* file, const std::string& path) {
			if (not sc.given) {
				return 1.0;
			}
			const auto it = sc.byname.find(name);
			if (it != sc.byname.end()) {
				return it->second;
			}
			if (not sc.object.empty() and file != nullptr) {
				TObject* o = file->Get(sc.object.c_str());
				if (o == nullptr) {
					throw std::runtime_error("Simulated.Object : there is no " + sc.object + " in " + path + " (and no Simulated." + name + ")");
				}
				if (auto* p = dynamic_cast<TParameter<double>*>(o)) {
					return p->GetVal();
				}
				if (auto* p = dynamic_cast<TParameter<float>*>(o)) {
					return p->GetVal();
				}
				if (auto* p = dynamic_cast<TParameter<int>*>(o)) {
					return p->GetVal();
				}
				if (auto* p = dynamic_cast<TParameter<Long64_t>*>(o)) {
					return static_cast<double>(p->GetVal());
				}
				if (auto* p = dynamic_cast<TParameter<long>*>(o)) {
					return static_cast<double>(p->GetVal());
				}
				if (auto* t = dynamic_cast<TTree*>(o)) {
					return static_cast<double>(t->GetEntries());
				}
				throw std::runtime_error("Simulated.Object : " + sc.object + " in " + path + " is a " + o->ClassName() + " : a TParameter or a TTree (its entries)");
			}
			if (sc.fallback > 0.0) {
				return sc.fallback;
			}
			throw std::runtime_error("Simulated : no number of events for " + name + " (no Simulated." + name + ", no Default" + (sc.object.empty() ? "" : ", no " + sc.object) + ")");
		}
	}

	namespace {
		/// the bins of values (the cells of segment s) above FloatExact, as a FloatBins named what
		FloatBins CountFloat(const Segment& s, const std::vector<double>& values, size_t offset, const std::string& what, bool storedfloat) {
			FloatBins f;
			f.what = what;
			f.storedfloat = storedfloat;
			for (size_t q = 0; q < s.cells.size(); ++q) {
				const double v = values[offset + q];
				if (not (std::fabs(v) > FloatExact)) {
					continue;
				}
				++f.bins;
				f.largest = std::max(f.largest, std::fabs(v));
				// every float converts to double exactly : the difference is the rounding, exactly
				const double round = std::fabs(static_cast<double>(static_cast<float>(v)) - v);
				f.worstround = std::max(f.worstround, round);
				f.worstfraction = std::max(f.worstfraction, round / std::sqrt(std::fabs(v)));
				if (f.named.size() < 5) {
					const auto [ix, iy] = s.cells[q];
					const double x = 0.5 * (s.xedges[static_cast<size_t>(ix)] + s.xedges[static_cast<size_t>(ix) + 1]);
					if (s.dim == 2) {
						const double y = 0.5 * (s.yedges[static_cast<size_t>(iy)] + s.yedges[static_cast<size_t>(iy) + 1]);
						f.named.push_back(fmt::format("({:g}, {:g}) {:.0f}", x, y, v));
					} else {
						f.named.push_back(fmt::format("{:g} {:.0f}", x, v));
					}
				}
			}
			return f;
		}
	}

	std::vector<FloatBins> FindFloatBins(const ResponseSet& set) {
		std::vector<FloatBins> out;
		const auto& segs = set.GetSegments();
		auto keep = [&out](FloatBins f) {
			if (f.bins > 0) {
				out.push_back(std::move(f));
			}
		};
		for (size_t k = 0; k < segs.size(); ++k) {
			keep(CountFloat(segs[k], set.GetData(), segs[k].offset, "the data of " + segs[k].name, segs[k].storedfloat));
			if (k < set.backgrounds.size() and set.backgrounds[k]) {
				keep(CountFloat(segs[k], set.GetBackground(), segs[k].offset, "the fixed background of " + segs[k].name, false));
			}
		}
		for (const auto& comp : set.components) {
			if (comp.segment < segs.size()) {
				keep(CountFloat(segs[comp.segment], comp.raw, 0, "the background " + comp.hist + " of " + comp.file + " (" + segs[comp.segment].name + ")", comp.storedfloat));
			}
		}
		return out;
	}

	ResponseSet LoadResponses(const Config& c) {
		ResponseSet set;
		std::vector<std::unique_ptr<TH1>> datas;
		size_t normk = 0;
		for (size_t k = 0; k < c.spectra.size(); ++k) {
			const SpectrumConfig& sc = c.spectra[k];
			if (sc.name == c.normalizeon) {
				normk = k;
			}
			auto df = Open(sc.data.file);
			auto data = Get(*df, sc.data.hist, sc.data.file, "Data " + sc.name);
			std::vector<double> d, bg;
			double above = 0.0;
			std::vector<BackgroundComponent> comps;
			Segment s = MakeSegment(sc, *data, d, bg, above, comps, c.originals);
			if (bg.empty() and not comps.empty()) {
				// only free components : the fixed part is 0, but the segment has a background
				bg.assign(d.size(), 0.0);
			}
			set.AddSegment(s, d, bg);
			for (auto& comp : comps) {
				comp.segment = k;
				set.components.push_back(std::move(comp));
			}
			set.excludeddata.back() = above;
			if (above > 0.0) {
				spdlog::warn("Data {} : {} counts above the diagonal (y > x) are left out by Triangle: lower", sc.name, above);
			}
			spdlog::info("spectrum {} : {} {}, {} cells used{}", sc.name, sc.data.hist, s.dim == 1 ? "(TH1)" : "(TH2)", s.Size(), s.triangle ? " (y <= x)" : "");
			datas.push_back(std::move(data));
		}
		const auto& segs = set.GetSegments();
		auto inrange = [&](double tag) { return not c.responserange or (tag >= c.responserange->first and tag <= c.responserange->second); };
		int outside = 0;
		std::vector<int> abovestates(segs.size(), 0);
		// one state from its histograms, one per spectrum (comps[k] for segment k)
		auto build = [&](State& s, const std::vector<const TH1*>& comps, const std::vector<std::string>& names) {
			std::vector<double> r;
			r.reserve(set.Size());
			double inside = 0.0;
			for (size_t k = 0; k < segs.size(); ++k) {
				SameAs(*datas[k], "the data " + segs[k].name, *comps[k], names[k]);
				const auto v = Cells(*comps[k], segs[k]);
				for (double x : v) {
					if (x < 0.0) {
						throw std::runtime_error(names[k] + " has negative contents : a response function must not");
					}
					inside += x;
				}
				r.insert(r.end(), v.begin(), v.end());
				const double above = Above(*comps[k], segs[k]);
				if (above > 0.0) {
					set.excludedresponse[k] += above;
					++abovestates[k];
				}
			}
			const double whole = Whole(*comps[normk]);
			double any = 0.0;
			for (const TH1* h : comps) {
				any += Whole(*h);
			}
			if (not (any > 0.0)) {
				set.dropped.push_back(s.name + " : empty");
				return;
			}
			if (not (inside > 0.0)) {
				set.dropped.push_back(s.name + " : no counts in the ranges");
				return;
			}
			if (c.normalize and not (whole > 0.0)) {
				set.dropped.push_back(s.name + " : empty in " + c.normalizeon + " (NormalizeOn)");
				return;
			}
			s.norm = c.normalize ? 1.0 / whole : 1.0;
			for (double& x : r) {
				x *= s.norm;
			}
			set.AddState(std::move(s), r);
		};
		if (c.mode == ResponseMode::Matrix2D) {
			if (segs.size() != 1 or segs[0].dim != 1) {
				throw std::runtime_error("Response Mode Matrix2D unfolds one 1D spectrum");
			}
			auto mf = Open(c.matrix.file);
			auto mh = Get(*mf, c.matrix.hist, c.matrix.file, "Response");
			TH2* m = dynamic_cast<TH2*>(mh.get());
			if (m == nullptr) {
				throw std::runtime_error("Response : " + c.matrix.hist + " in " + c.matrix.file + " is not a TH2");
			}
			// the measured energy along x and the states along y, or the other way with States: x
			const char* const measuredaxis = c.statesx ? "y" : "x";
			const char* const statesaxis = c.statesx ? "x" : "y";
			const TAxis& measured = c.statesx ? *m->GetYaxis() : *m->GetXaxis();
			const TAxis& ay = c.statesx ? *m->GetXaxis() : *m->GetYaxis();
			try {
				SameBinning(*datas[0]->GetXaxis(), "the data " + segs[0].name, measured, "the response " + c.matrix.hist + " (its " + measuredaxis + " axis)");
			} catch (const std::runtime_error& e) {
				// the data match the other axis : the matrix is the other way round
				bool other = true;
				try {
					SameBinning(*datas[0]->GetXaxis(), "the data", ay, "the response");
				} catch (const std::runtime_error&) {
					other = false;
				}
				if (other) {
					throw std::runtime_error(std::string(e.what()) + " ; the data match its " + statesaxis + " axis : " + (c.statesx ? "States: y (the default) reads its states along y" : "Response States: x reads its states along x"));
				}
				throw;
			}
			for (int jj = 1; jj <= ay.GetNbins(); ++jj) {
				State s;
				s.index = jj;
				s.tag = ay.GetBinCenter(jj);
				s.lo = ay.GetBinLowEdge(jj);
				s.hi = ay.GetBinUpEdge(jj);
				s.hasedges = true;
				std::ostringstream name;
				name << statesaxis << " bin " << jj << " (" << s.tag << ")";
				s.name = name.str();
				if (not inrange(s.tag)) {
					++outside;
					continue;
				}
				std::unique_ptr<TH1> slice(c.statesx ? m->ProjectionY("__genbayes_slice", jj, jj) : m->ProjectionX("__genbayes_slice", jj, jj));
				slice->SetDirectory(nullptr);
				s.simulated = Simulated(c.simulated, s.name, nullptr, c.matrix.file);
				build(s, {slice.get()}, {s.name});
			}
		} else if (c.mode == ResponseMode::List) {
			for (size_t kk = 0; kk < c.list.size(); ++kk) {
				const ListEntry& e = c.list[kk];
				State s;
				s.index = static_cast<int>(kk) + 1;
				s.tag = e.tag ? *e.tag : static_cast<double>(kk + 1);
				s.lo = s.hi = s.tag;
				s.name = e.name;
				if (not inrange(s.tag)) {
					++outside;
					continue;
				}
				auto lf = Open(e.ref.file);
				std::vector<std::unique_ptr<TH1>> hs;
				std::vector<const TH1*> comps;
				std::vector<std::string> names;
				for (const auto& seg : segs) {
					const std::string hname = e.hists.empty() ? e.ref.hist : e.hists.at(seg.name);
					hs.push_back(Get(*lf, hname, e.ref.file, "Response.Hists[" + std::to_string(kk) + "]"));
					comps.push_back(hs.back().get());
					names.push_back(hname + " of " + e.ref.file);
				}
				s.simulated = Simulated(c.simulated, s.name, lf.get(), e.ref.file);
				build(s, comps, names);
			}
		} else {
			const auto files = ExpandGlob(c.files);
			if (files.empty()) {
				throw std::runtime_error("Response.Files : no file matches " + c.files);
			}
			int index = 0;
			for (const auto& path : files) {
				++index;
				State s;
				s.index = index;
				s.name = std::filesystem::path(path).stem().string();
				std::string nucleus;
				std::vector<int> levels;
				if (not ParseCascade(s.name, nucleus, levels)) {
					throw std::runtime_error("Response.Files : " + path + " is not named as a cascade (NUCLEUS_E1L_E2L_..._0L, the levels whole keV)");
				}
				s.tag = levels.front();
				s.lo = s.hi = s.tag;
				for (size_t l = 0; l < levels.size(); ++l) {
					s.cascade += (l == 0 ? "" : " ") + std::to_string(levels[l]);
				}
				if (not inrange(s.tag)) {
					++outside;
					continue;
				}
				auto f = Open(path);
				std::vector<std::unique_ptr<TH1>> hs;
				std::vector<const TH1*> comps;
				std::vector<std::string> names;
				for (size_t k = 0; k < segs.size(); ++k) {
					const std::string hname = c.spectra[k].responsehist;
					hs.push_back(Get(*f, hname, path, "the response of " + s.name + " for " + segs[k].name));
					comps.push_back(hs.back().get());
					names.push_back(hname + " of " + path);
				}
				s.simulated = Simulated(c.simulated, s.name, f.get(), path);
				build(s, comps, names);
			}
			spdlog::info("Response.Files : {} cascade files", files.size());
		}
		// the free scales : one state per group, its response its components in their spectra
		{
			std::vector<std::string> groups;
			std::map<std::string, std::vector<size_t>> members;
			std::map<std::string, const BackgroundConfig*> firststart, firstprior;
			size_t ci = 0;
			for (const auto& sc : c.spectra) {
				for (const auto& bc : sc.backgrounds) {
					if (bc.free) {
						if (not members.count(bc.group)) {
							groups.push_back(bc.group);
						}
						members[bc.group].push_back(ci);
						if (bc.start and not firststart.count(bc.group)) {
							firststart[bc.group] = &bc;
						}
						if (bc.prior and not firstprior.count(bc.group)) {
							firstprior[bc.group] = &bc;
						}
					}
					++ci;
				}
			}
			int index = 0;
			for (const auto& g : groups) {
				State s;
				s.scale = true;
				s.index = ++index;
				s.name = g;
				std::vector<double> row(set.Size(), 0.0);
				for (size_t k : members[g]) {
					const BackgroundComponent& comp = set.components[k];
					const size_t off = segs[comp.segment].offset;
					for (size_t i = 0; i < comp.raw.size(); ++i) {
						row[off + i] += comp.raw[i];
					}
					set.components[k].state = static_cast<int>(set.GetStates().size());
					if (not s.cascade.empty()) {
						s.cascade += ", ";
					}
					s.cascade += segs[comp.segment].name + ":" + comp.hist;
				}
				if (firststart.count(g)) {
					s.start = *firststart[g]->start;
				}
				if (firstprior.count(g)) {
					s.priormean = firstprior[g]->prior->first;
					s.priorsigma = firstprior[g]->prior->second;
					if (not firststart.count(g)) {
						s.start = std::max(s.priormean, 1e-6);
					}
				}
				double sum = 0.0;
				for (double v : row) {
					sum += v;
				}
				if (not (sum > 0.0)) {
					throw std::runtime_error("the free background " + g + " (" + s.cascade + ") has no counts in its ranges : its scale cannot be fitted");
				}
				set.AddState(std::move(s), row);
			}
			if (not groups.empty()) {
				spdlog::info("{} free background scales : {}", groups.size(), fmt::format("{}", fmt::join(groups, ", ")));
			}
		}
		if (outside > 0) {
			spdlog::info("{} response functions outside ResponseRange [{}, {}] left out", outside, c.responserange->first, c.responserange->second);
		}
		for (size_t k = 0; k < segs.size(); ++k) {
			if (abovestates[k] > 0) {
				spdlog::warn("{} response functions have counts above the diagonal of {} ({} in all), left out by Triangle: lower", abovestates[k], segs[k].name, set.excludedresponse[k]);
			}
		}
		for (const auto& d : set.dropped) {
			spdlog::warn("left out {}", d);
		}
		if (set.Responses() == 0) {
			throw std::runtime_error("no response function is left to unfold with (see the ones left out above)");
		}
		if (c.levels.given) {
			ApplyLevels(c, set);
		}
		if (not c.simulated.given) {
			spdlog::info("no Simulated : the incident counts and the feeding take the same number of simulated events for every response");
		}
		// the data as read, whole, for original/ in the output
		if (c.originals) {
			for (auto& d : datas) {
				set.originals.push_back(std::shared_ptr<const TH1>(d.release()));
			}
		}
		return set;
	}
}
