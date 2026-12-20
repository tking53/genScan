// Synthetic tests for GaussianMixture2D.hpp (GenPIDCuts).
// Basic: tilted blobs with intensities spread by 100x, a weak blob on the tail of a strong one, a
// weak blob at a row end, a non-Gaussian blob made of two close Gaussians, and a flat halo. Checks
// that every blob is found once, that the centroids are right, that the cuts are closed ellipses
// and that purity and efficiency are sensible.
// Lattice: blobs on a regular isotope lattice whose shape changes smoothly across the plot, with a
// 1500 count blob (its shape must come from the trend) and two 200 count blobs (below the seed and
// residual thresholds, only the lattice search can find them), one filling a hole in a row and one
// at a row end. Checks the lattice steps, the trend shape, the significances, that nothing else is
// added, and that without the lattice search the two small blobs are not found.
// Seeded: the lattice plot with four user seeds (weak blob, strong blob, empty space, the 200 count
// hole) given out of order and slightly off centre. Checks seed order numbering, that each seed is
// on its blob with the right shape treatment, that the empty seed stays put and is not significant,
// and that the automatic search still finds every other blob.
#include "GaussianMixture2D.hpp"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace {
	struct Blob {
		double x, y, sx, sy, rho, n;
	};

	int failures = 0;

	void Check(bool ok, const char* what) {
		if (not ok) {
			std::printf("FAIL: %s\n", what);
			++failures;
		}
	}

	// deterministic noise so the test never depends on the platform's random engine
	struct LCG {
		uint64_t state = 12345;
		double Uniform() {
			this->state = this->state * 6364136223846793005ULL + 1442695040888963407ULL;
			return static_cast<double>(this->state >> 11) / 9007199254740992.0;
		}
		double Gauss() {
			double u = std::max(this->Uniform(), 1e-12);
			double v = this->Uniform();
			return std::sqrt(-2.0 * std::log(u)) * std::cos(2.0 * M_PI * v);
		}
	};

	double Density(const Blob& b, double x, double y) {
		double u = (x - b.x) / b.sx;
		double v = (y - b.y) / b.sy;
		double q = (u * u - 2.0 * b.rho * u * v + v * v) / (1.0 - b.rho * b.rho);
		return b.n * std::exp(-0.5 * q) / (2.0 * M_PI * b.sx * b.sy * std::sqrt(1.0 - b.rho * b.rho));
	}

	PIDClustering::Grid MakeGrid(const std::vector<Blob>& blobs, double halo, uint64_t seed = 12345) {
		PIDClustering::Grid grid;
		grid.nx = 200;
		grid.ny = 200;
		grid.x0 = 0.0;
		grid.dx = 0.05;
		grid.y0 = 0.0;
		grid.dy = 0.05;
		grid.z.assign(static_cast<size_t>(grid.nx) * grid.ny, 0.0);
		LCG rng;
		rng.state = seed;
		for (int j = 0; j < grid.ny; ++j) {
			for (int i = 0; i < grid.nx; ++i) {
				double mu = halo;
				for (const auto& b : blobs) {
					mu += Density(b, grid.X(i), grid.Y(j)) * grid.dx * grid.dy;
				}
				// Poisson-like noise (normal approximation), never negative
				double v = std::round(mu + std::sqrt(mu) * rng.Gauss());
				grid.z[grid.Index(i, j)] = std::max(v, 0.0);
			}
		}
		return grid;
	}
} // namespace

void RunBasic() {
	std::printf("---- basic\n");
	// true groups; the last entry is the second half of the non-Gaussian blob and belongs to group 8
	std::vector<Blob> blobs = {
	    {2.0, 2.0, 0.25, 0.25, -0.3, 2.0e5}, // 0 strong
	    {3.6, 2.4, 0.25, 0.25, -0.3, 8.0e4}, // 1 overlapping neighbour of 0
	    {5.2, 2.8, 0.25, 0.25, -0.3, 2.0e4}, // 2
	    {6.8, 3.2, 0.25, 0.25, -0.3, 5.0e3}, // 3 row end
	    {2.5, 5.0, 0.25, 0.25, -0.3, 1.0e5}, // 4 strong
	    {3.4, 5.0, 0.25, 0.25, -0.3, 2.0e3}, // 5 weak (2%) on the tail of 4
	    {4.4, 5.4, 0.25, 0.25, -0.3, 3.0e4}, // 6
	    {8.0, 5.8, 0.25, 0.25, -0.3, 2.0e3}, // 7 weak, isolated at a row end
	    {3.0, 7.8, 0.25, 0.25, -0.3, 4.0e4}, // 8 non-Gaussian (with the next entry)
	    {3.15, 8.0, 0.25, 0.25, -0.3, 2.0e4}, //   second half of 8
	};
	const size_t ngroups = 9;
	PIDClustering::Grid grid = MakeGrid(blobs, 0.2);

	PIDClustering::Parameters params;
	params.mincounts = 300.0;
	PIDClustering::Mixture mixture(grid, params);
	auto status = mixture.Run();
	Check(status == PIDClustering::Status::OK, "status OK");
	const auto& groups = mixture.GetGroups();
	std::printf("found %zu groups (expected %zu)\n", groups.size(), ngroups);
	Check(groups.size() == ngroups, "number of groups");

	// every true group matched by exactly one found group, within 0.5 sigma
	std::vector<int> used(groups.size(), 0);
	for (size_t t = 0; t < ngroups; ++t) {
		double tx = blobs[t].x;
		double ty = blobs[t].y;
		if (t == 8) { // the merged blob: its count weighted mean
			tx = (blobs[8].x * blobs[8].n + blobs[9].x * blobs[9].n) / (blobs[8].n + blobs[9].n);
			ty = (blobs[8].y * blobs[8].n + blobs[9].y * blobs[9].n) / (blobs[8].n + blobs[9].n);
		}
		int best = -1;
		double bestd = 1e300;
		for (size_t g = 0; g < groups.size(); ++g) {
			double d = std::hypot((groups[g].mx - tx) / blobs[t].sx, (groups[g].my - ty) / blobs[t].sy);
			if (d < bestd) {
				bestd = d;
				best = static_cast<int>(g);
			}
		}
		std::printf("true %zu (%.2f, %.2f) -> G%02d at %.2f sigma", t, tx, ty, best, bestd);
		if (best >= 0) {
			const auto& g = groups[best];
			std::printf(", cut %zu points, eff %.3f purity %.3f\n", g.cut.size(), g.metrics.efficiency, g.metrics.purity);
			++used[best];
			Check(bestd < 0.5, "centroid within 0.5 sigma");
			Check(g.cut.size() >= 4, "closed cut");
			Check(g.metrics.purity > 0.7, "purity above 0.7");
			Check(PIDClustering::IsInside(g.cut, tx, ty), "cut contains the true centre");
			Check(g.metrics.efficiency > 0.3, "efficiency above 0.3");
			Check(g.nsigma >= params.minsigma and g.nsigma <= params.maxsigma, "ellipse size within limits");
			if (t == 0 or t == 4 or t == 6) { // strong groups
				Check(g.metrics.efficiency > 0.8 and g.metrics.purity > 0.95, "strong group eff > 0.8 and purity > 0.95");
			}
		} else {
			std::printf("\n");
			Check(false, "true group matched");
		}
	}
	for (int u : used) {
		Check(u <= 1, "a found group matched twice");
	}

	// numbering is by energy (y) then x, and a second run gives the same result
	for (size_t g = 1; g < groups.size(); ++g) {
		Check(groups[g - 1].modey <= groups[g].modey + 1e-9, "groups ordered by y");
	}
	// sigma mode: every cut is the 2 sigma ellipse
	PIDClustering::Parameters sparams = params;
	sparams.sigma = 2.0;
	PIDClustering::Mixture sigma(grid, sparams);
	sigma.Run();
	Check(sigma.GetGroups().size() == groups.size(), "sigma mode group count");
	if (sigma.GetGroups().size() == groups.size()) {
		for (size_t g = 0; g < groups.size(); ++g) {
			const auto& sg = sigma.GetGroups()[g];
			std::printf("sigma mode G%02zu: eff %.3f purity %.3f\n", g, sg.metrics.efficiency, sg.metrics.purity);
			Check(sg.cut.size() >= 4 and PIDClustering::IsInside(sg.cut, sg.mx, sg.my), "sigma mode cut contains the group mean");
			Check(std::abs(sg.nsigma - 2.0) < 1e-12, "sigma mode ellipse size");
			// every ellipse point is at exactly 2 sigma
			for (const auto& p : sg.cut) {
				Check(std::abs(std::sqrt(sg.D2(p.first, p.second)) - 2.0) < 1e-6, "ellipse point at 2 sigma");
			}
		}
	}

	PIDClustering::Mixture again(grid, params);
	again.Run();
	Check(again.GetGroups().size() == groups.size(), "deterministic group count");
	for (size_t g = 0; g < std::min(groups.size(), again.GetGroups().size()); ++g) {
		Check(again.GetGroups()[g].cut == groups[g].cut, "deterministic cuts");
	}

}

struct LatticeTruth {
	int a, b;
	double n;
	const char* what;
};
const double ux = 1.2, uy = 0.35, vx = 0.3, vy = 1.6;

/// blobs on a regular lattice p0 + a u + b v whose shape changes smoothly with position
std::vector<Blob> LatticeBlobs(std::vector<LatticeTruth>& truth) {
	auto shapeAt = [](double x, double y, Blob& b) {
		b.sx = 0.20 + 0.01 * x;
		b.sy = 0.22 + 0.01 * y;
		b.rho = -0.3;
	};
	// rows b = 0..3, a = 0..4; (2, 2) and (5, 1) are the 200 count blobs, (4, 3) the 1500 count one
	truth.clear();
	const double strong[4][5] = {{3.0e4, 1.2e4, 5.0e4, 8.0e3, 2.0e4},
				     {1.5e4, 4.0e4, 9.0e3, 2.5e4, 6.0e3},
				     {7.0e3, 2.0e4, 0.0, 3.5e4, 1.0e4},
				     {2.2e4, 5.0e3, 1.8e4, 1.1e4, 1500.0}};
	for (int b = 0; b < 4; ++b) {
		for (int a = 0; a < 5; ++a) {
			if (strong[b][a] > 0.0) {
				truth.push_back({a, b, strong[b][a], strong[b][a] < 3000.0 ? "weak (trend shape)" : "strong"});
			}
		}
	}
	truth.push_back({2, 2, 200.0, "200 counts in a hole"});
	truth.push_back({5, 1, 200.0, "200 counts at a row end"});
	std::vector<Blob> blobs;
	for (const auto& t : truth) {
		Blob bl;
		bl.x = 1.0 + t.a * ux + t.b * vx;
		bl.y = 1.0 + t.a * uy + t.b * vy;
		bl.n = t.n;
		shapeAt(bl.x, bl.y, bl);
		blobs.push_back(bl);
	}
	return blobs;
}

void RunLattice() {
	std::printf("---- lattice\n");
	std::vector<LatticeTruth> truth;
	std::vector<Blob> blobs = LatticeBlobs(truth);
	PIDClustering::Grid grid = MakeGrid(blobs, 0.2, 777);

	PIDClustering::Parameters params;
	params.mincounts = 300.0;
	PIDClustering::Mixture mixture(grid, params);
	Check(mixture.Run() == PIDClustering::Status::OK, "lattice status OK");
	const auto& groups = mixture.GetGroups();
	std::printf("found %zu groups (expected %zu)\n", groups.size(), truth.size());
	Check(groups.size() == truth.size(), "lattice: number of groups (nothing spurious added)");

	// lattice steps: each true step matches one found step (up to sign) within 5%
	const auto& lat = mixture.GetLattice();
	Check(lat.valid, "lattice found");
	auto matches = [](double fx, double fy, double tx, double ty) {
		double len = std::hypot(tx, ty);
		return std::hypot(fx - tx, fy - ty) < 0.05 * len or std::hypot(fx + tx, fy + ty) < 0.05 * len;
	};
	std::printf("lattice steps (%.3f, %.3f) and (%.3f, %.3f), true (%.3f, %.3f) and (%.3f, %.3f), %d sites tested, %d added\n", lat.ux, lat.uy, lat.vx,
		    lat.vy, ux, uy, vx, vy, lat.tested, lat.added);
	Check((matches(lat.ux, lat.uy, ux, uy) and matches(lat.vx, lat.vy, vx, vy)) or (matches(lat.ux, lat.uy, vx, vy) and matches(lat.vx, lat.vy, ux, uy)),
	      "lattice steps within 5%");
	Check(lat.added == 2, "lattice search added exactly the two small blobs");

	const auto& trend = mixture.GetShapeTrend();
	Check(trend.valid, "shape trend fitted");
	std::vector<int> used(groups.size(), 0);
	for (size_t t = 0; t < truth.size(); ++t) {
		const auto& bl = blobs[t];
		int best = -1;
		double bestd = 1e300;
		for (size_t g = 0; g < groups.size(); ++g) {
			double d = std::hypot((groups[g].mx - bl.x) / bl.sx, (groups[g].my - bl.y) / bl.sy);
			if (d < bestd) {
				bestd = d;
				best = static_cast<int>(g);
			}
		}
		if (best < 0) {
			Check(false, "lattice: true blob matched");
			continue;
		}
		const auto& g = groups[best];
		++used[best];
		std::printf("(%d,%d) %-24s n %7.0f -> G%02d at %.2f sigma, n %8.1f, sigma (%.3f, %.3f) true (%.3f, %.3f), signif %8.1f%s%s\n", truth[t].a, truth[t].b,
			    truth[t].what, truth[t].n, best, bestd, g.n, g.SigmaX(), g.SigmaY(), bl.sx, bl.sy, g.significance, g.fromlattice ? " [lattice]" : "",
			    g.trendshape ? " [trend shape]" : "");
		Check(bestd < 0.5, "lattice: centroid within 0.5 sigma");
		Check(g.cut.size() >= 4 and PIDClustering::IsInside(g.cut, bl.x, bl.y), "lattice: cut contains the true centre");
		Check(g.significance >= 5.0, "lattice: every group at least 5 sigma");
		Check(std::abs(g.n - truth[t].n) < 0.25 * truth[t].n + 50.0, "lattice: counts within 25% (+50)");
		if (truth[t].n <= 200.0) {
			Check(g.fromlattice, "small blob found by the lattice search");
		} else {
			Check(not g.fromlattice, "seeded blob not attributed to the lattice search");
		}
		if (truth[t].n < params.shapecounts) {
			Check(g.trendshape, "weak blob takes the trend shape");
			Check(std::abs(g.SigmaX() / bl.sx - 1.0) < 0.1 and std::abs(g.SigmaY() / bl.sy - 1.0) < 0.1, "trend shape within 10% of the true shape");
		} else {
			Check(not g.trendshape, "strong blob keeps its own shape");
		}
	}
	for (int u : used) {
		Check(u <= 1, "lattice: a found group matched twice");
	}

	// without the lattice search the two small blobs are not found
	PIDClustering::Parameters nolat = params;
	nolat.lattice = false;
	PIDClustering::Mixture without(grid, nolat);
	without.Run();
	std::printf("without the lattice search: %zu groups\n", without.GetGroups().size());
	Check(without.GetGroups().size() == truth.size() - 2, "without the lattice search the two small blobs are missed");
}

void RunSeeded() {
	std::printf("---- seeded\n");
	std::vector<LatticeTruth> truth;
	std::vector<Blob> blobs = LatticeBlobs(truth);
	PIDClustering::Grid grid = MakeGrid(blobs, 0.2, 777);
	auto blobAt = [&](int a, int b) -> const Blob& {
		for (size_t t = 0; t < truth.size(); ++t) {
			if (truth[t].a == a and truth[t].b == b) {
				return blobs[t];
			}
		}
		std::printf("no blob at (%d,%d)\n", a, b);
		std::abort();
	};
	// seeds in an arbitrary order, slightly off the true centres: the weak 1500 count blob, a strong
	// blob, empty space, and the 200 count blob in the hole
	const Blob& weak = blobAt(4, 3);
	const Blob& strongb = blobAt(2, 0);
	const Blob& hole = blobAt(2, 2);
	PIDClustering::Parameters params;
	params.seeds = {{weak.x + 0.3 * weak.sx, weak.y - 0.2 * weak.sy},
			{strongb.x - 0.3 * strongb.sx, strongb.y + 0.3 * strongb.sy},
			{8.5, 2.0},
			{hole.x + 0.4 * hole.sx, hole.y + 0.2 * hole.sy}};
	PIDClustering::Mixture mixture(grid, params);
	Check(mixture.Run() == PIDClustering::Status::OK, "seeded status OK");
	const auto& groups = mixture.GetGroups();
	std::printf("found %zu groups (expected %zu = %zu blobs + 1 empty seed)\n", groups.size(), truth.size() + 1, truth.size());
	Check(groups.size() == truth.size() + 1, "seeded: every blob plus the empty seed");
	for (const auto& g : groups) {
		std::printf("G%02d seed %2d at (%.3f, %.3f) n %9.1f signif %8.1f%s%s\n", g.id, g.seed, g.mx, g.my, g.n, g.significance, g.trendshape ? " [trend shape]" : "",
			    g.fromlattice ? " [lattice]" : "");
	}
	if (groups.size() < 4) {
		return;
	}
	for (int s = 0; s < 4; ++s) {
		Check(groups[s].seed == s, "seeded groups first, in seed order");
	}
	for (size_t g = 4; g < groups.size(); ++g) {
		Check(groups[g].seed == -1, "groups no seed claimed come after the seeded ones");
		if (g > 4) {
			const auto& p = groups[g - 1];
			const auto& q = groups[g];
			Check(p.my < q.my or (p.my == q.my and p.mx <= q.mx), "unseeded groups ordered by y then x");
		}
	}
	auto dist = [](const PIDClustering::Group& g, const Blob& b) { return std::hypot((g.mx - b.x) / b.sx, (g.my - b.y) / b.sy); };
	Check(dist(groups[0], weak) < 0.5 and groups[0].trendshape, "weak seed: on its blob, trend shape");
	Check(std::abs(groups[0].n - 1500.0) < 0.25 * 1500.0, "weak seed: counts within 25%");
	Check(dist(groups[1], strongb) < 0.5 and not groups[1].trendshape, "strong seed: on its blob, own shape");
	Check(std::abs(groups[1].n - 50000.0) < 0.05 * 50000.0, "strong seed: counts within 5%");
	Check(groups[2].trendshape and groups[2].n < 50.0 and groups[2].significance < 5.0, "empty seed: kept, few counts, not significant");
	Check(std::hypot((groups[2].mx - 8.5) / mixture.GetScaleX(), (groups[2].my - 2.0) / mixture.GetScaleY()) <= params.maxshift + 1e-9,
	      "empty seed: stays within maxshift of the seed");
	Check(dist(groups[3], hole) < 0.5 and std::abs(groups[3].n - 200.0) < 60.0 and groups[3].significance >= 5.0, "200 count seed: on its blob, ~200 counts, significant");
	// every true blob matched by exactly one group
	std::vector<int> used(groups.size(), 0);
	for (const auto& b : blobs) {
		int best = -1;
		double bestd = 1e300;
		for (size_t g = 0; g < groups.size(); ++g) {
			double d = dist(groups[g], b);
			if (d < bestd) {
				bestd = d;
				best = static_cast<int>(g);
			}
		}
		Check(bestd < 0.5, "seeded: every blob found");
		if (best >= 0) {
			++used[best];
		}
	}
	for (int u : used) {
		Check(u <= 1, "seeded: a group matched twice");
	}
	// deterministic
	PIDClustering::Mixture again(grid, params);
	again.Run();
	Check(again.GetGroups().size() == groups.size(), "seeded: deterministic group count");
}

int main() {
	RunBasic();
	RunLattice();
	RunSeeded();
	std::printf("%s (%d failures)\n", failures == 0 ? "PASS" : "FAIL", failures);
	return failures == 0 ? 0 : 1;
}
