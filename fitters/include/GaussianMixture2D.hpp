/// @file GaussianMixture2D.hpp
/// @brief ROOT independent grouping of the "blobs" of a 2D histogram (e.g. a PID plot) using a
/// binned 2D Gaussian mixture model, and construction of one polygon cut per group.
/// @details
///   1. Seeds are the local maxima of the smoothed sqrt(counts) above a minimum number of counts.
///   2. A mixture of full covariance Gaussians plus a flat background is fitted to the binned
///      counts with EM (Poisson likelihood). Each component is only evaluated inside a box of
///      +-boxsigma around its mean, which keeps the cost proportional to the occupied area.
///   3. Structure the model misses (weak blobs, non-Gaussian shoulders and tails of strong ones) is
///      found as the most significant cluster of the smoothed residual, a component is added there
///      and the mixture refitted, until nothing significant is left.
///   4. Very broad components are classed as halo. The remaining components are grouped by the
///      mode of the mixture density they climb to (modal clustering), so a non-Gaussian blob that
///      needed several components is still one group, and every density mode is a group.
///   5. Weak groups (below shapecounts) cannot pin down their own shape, so they get sigma x,
///      sigma y and correlation from a smooth trend fitted to the strong groups (linear in x and y),
///      and only their position (within maxshift blob scales) and counts are refitted.
///   5b. User seeds (optional): each user position claims the groups within maxshift blob scales
///      of it. A seed keeps a strong group's own shape; a seed on a weak group or on nothing gets
///      one trend shaped component that may move at most maxshift blob scales. Every seed is a
///      group (even an empty one, which then shows a low significance), numbered in seed order;
///      groups no seed claimed are kept after them.
///   6. Isotopes sit on a near-regular lattice. Two lattice steps are found from the groups,
///      every empty lattice site next to a group is tested with a local likelihood ratio (all
///      nearby counts refitted, shapes fixed) and kept as a new group when significant.
///   7. Every group gets a significance: the local likelihood ratio for removing it.
///   8. Every group is described by a single bivariate Gaussian (the BiGauss of GenPeakFit's
///      BiGaussFlatBkg): the best fitting one to the group's counts, i.e. the moments of its
///      components. The full mixture is kept to evaluate purity and efficiency.
///   9. Each cut is the N sigma ellipse of its group's BiGauss, drawn like GenPeakFit's
///      uncertainty ellipse. N is either given (sigma), or the largest N up to maxsigma for which
///      the ellipse still has the requested purity against the other groups.
///  10. Efficiency and purity of every cut are evaluated from the fitted model, the data counts
///      inside the cut from the histogram.
/// All x/y values are in histogram units, internally distances are scaled by the blob scale.

#ifndef __GAUSSIAN_MIXTURE_2D_HPP__
#define __GAUSSIAN_MIXTURE_2D_HPP__

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

namespace PIDClustering {
	enum class Status {
		OK,
		NO_GROUPS,
		EMPTY_HISTOGRAM,
		BAD_PARAMETERS
	};

	inline std::string StatusToString(Status s) {
		switch (s) {
		case Status::OK:
			return "OK";
		case Status::NO_GROUPS:
			return "NO_GROUPS";
		case Status::EMPTY_HISTOGRAM:
			return "EMPTY_HISTOGRAM";
		case Status::BAD_PARAMETERS:
			return "BAD_PARAMETERS";
		}
		return "UNKNOWN";
	}

	using Point = std::pair<double, double>;
	using Polygon = std::vector<Point>;

	/// regular grid of counts, z[j*nx + i] is the bin with centre (X(i),Y(j))
	struct Grid {
		int nx = 0;
		int ny = 0;
		double x0 = 0.0; ///< low edge of the first x bin
		double dx = 1.0;
		double y0 = 0.0; ///< low edge of the first y bin
		double dy = 1.0;
		std::vector<double> z;

		double X(int i) const {
			return this->x0 + (i + 0.5) * this->dx;
		}
		double Y(int j) const {
			return this->y0 + (j + 0.5) * this->dy;
		}
		size_t Index(int i, int j) const {
			return static_cast<size_t>(j) * this->nx + i;
		}
		double Sum() const {
			return std::accumulate(this->z.begin(), this->z.end(), 0.0);
		}
	};

	struct Parameters {
		/// typical blob sigma in x and y, <= 0 means estimate it from the strongest blob
		double scalex = 0.0;
		double scaley = 0.0;
		/// minimum counts for a seed, an added component and a group
		double mincounts = 300.0;
		/// significance (in sigma of the smoothed residual) needed to add a component
		double addsignificance = 5.0;
		/// an added component also needs its smoothed excess to be this fraction of the local model
		double addfraction = 0.2;
		/// maximum number of components added from the residual
		int maxadd = 80;
		/// EM iterations and log-likelihood change used to stop
		int maxiter = 300;
		int additer = 60;
		double tolerance = 0.05;
		/// components whose largest principal sigma is above halo times the median are halo, not groups
		double halo = 2.0;
		/// modes closer than this (in scale units) are the same group
		double modemerge = 0.5;
		/// a component whose mean is further than this (in scale units) from the mode it climbs to is
		/// its own group (a weak blob on the shoulder of a strong one does not make its own mode),
		/// provided it is at least this fraction of the model density at its own mean (otherwise it is
		/// only reshaping the overlap of its neighbours)
		double split = 2.0;
		double dominance = 0.5;
		/// components are evaluated within +- boxsigma of their mean
		double boxsigma = 5.0;
		/// user supplied group positions: one group each, numbered in this order, in addition to the
		/// automatic search (see AssignSeeds)
		std::vector<Point> seeds;
		/// keep at most this many groups (largest counts), 0 keeps all
		int maxgroups = 0;
		/// cut = N sigma ellipse of the group: N = sigma when > 0, otherwise the largest N in
		/// [minsigma, maxsigma] whose ellipse has at least this purity against the other groups
		double purity = 0.95;
		double sigma = 0.0;
		double minsigma = 1.0;
		double maxsigma = 3.0;
		/// number of ellipse points, the last one repeats the first (as GenPeakFit)
		int npoints = 30;
		/// groups with fewer counts take their shape from the trend of the stronger groups (0 = off)
		double shapecounts = 3000.0;
		/// a weak or lattice group may move at most this many blob scales from where it started
		double maxshift = 1.0;
		/// search empty lattice sites for weak groups, and the significance needed to add one
		bool lattice = true;
		double latticesignificance = 5.0;
		int latticerounds = 3;
	};

	struct Component {
		double mx = 0.0;
		double my = 0.0;
		double cxx = 1.0;
		double cxy = 0.0;
		double cyy = 1.0;
		double n = 0.0;
		// cached inverse and normalisation
		double ixx = 1.0;
		double ixy = 0.0;
		double iyy = 1.0;
		double norm = 0.0;
		bool halo = false;
		int group = -1;
		/// shape held fixed in the fit (weak and lattice groups), mean kept near (ax, ay)
		bool fixedshape = false;
		double ax = 0.0;
		double ay = 0.0;

		bool Prepare() {
			double det = this->cxx * this->cyy - this->cxy * this->cxy;
			if (not(det > 0.0) or not std::isfinite(det)) {
				return false;
			}
			this->ixx = this->cyy / det;
			this->iyy = this->cxx / det;
			this->ixy = -this->cxy / det;
			this->norm = 1.0 / (2.0 * M_PI * std::sqrt(det));
			return true;
		}
		double Q(double x, double y) const {
			double ex = x - this->mx;
			double ey = y - this->my;
			return this->ixx * ex * ex + 2.0 * this->ixy * ex * ey + this->iyy * ey * ey;
		}
		/// density per unit area times the number of counts
		double Density(double x, double y) const {
			return this->n * this->norm * std::exp(-0.5 * this->Q(x, y));
		}
		double SqrtDet() const {
			return std::sqrt(std::max(this->cxx * this->cyy - this->cxy * this->cxy, 0.0));
		}
	};

	/// half open bin range [i0,i1) x [j0,j1)
	struct Box {
		int i0 = 0;
		int i1 = 0;
		int j0 = 0;
		int j1 = 0;
		int Width() const {
			return std::max(this->i1 - this->i0, 0);
		}
		int Height() const {
			return std::max(this->j1 - this->j0, 0);
		}
		bool Contains(int i, int j) const {
			return i >= this->i0 and i < this->i1 and j >= this->j0 and j < this->j1;
		}
	};

	/// what a polygon cut contains according to the model and the data
	struct CutMetrics {
		int group = -1;			///< group with the most model counts inside
		double efficiency = 0.0;	///< fraction of that group's model counts inside
		double purity = 0.0;		///< fraction of the model counts inside that belong to it
		double halofraction = 0.0;	///< fraction of the model counts inside from halo/background
		int contaminant = -1;		///< other group with the most model counts inside
		double contaminantfraction = 0.0;
		double datacounts = 0.0;	///< histogram counts inside
		double modelcounts = 0.0;	///< model counts inside
	};

	/// the two lattice steps and what the lattice search did
	struct LatticeInfo {
		bool valid = false;
		double ux = 0.0;
		double uy = 0.0;
		double vx = 0.0;
		double vy = 0.0;
		int ongroups = 0; ///< groups placed on the lattice
		int tested = 0;   ///< empty sites tested
		int added = 0;	  ///< sites added as groups
	};

	/// shape trend of the strong groups: log sigma x, log sigma y and atanh(correlation), each
	/// linear in the scaled position (x - x0) / scalex and (y - y0) / scaley
	struct ShapeTrend {
		bool valid = false;
		int ngroups = 0;
		double x0 = 0.0;
		double y0 = 0.0;
		double lsx[3] = {0.0, 0.0, 0.0};
		double lsy[3] = {0.0, 0.0, 0.0};
		double zr[3] = {0.0, 0.0, 0.0};
		double lo[3] = {0.0, 0.0, 0.0}; ///< smallest value of each quantity among the strong groups
		double hi[3] = {0.0, 0.0, 0.0}; ///< largest value
	};

	/// least squares of v = p0 + p1 a + p2 b, false when degenerate
	inline bool FitPlane(const std::vector<double>& a, const std::vector<double>& b, const std::vector<double>& v, double p[3]) {
		double m[3][4] = {};
		for (size_t ii = 0; ii < v.size(); ++ii) {
			double r[3] = {1.0, a[ii], b[ii]};
			for (int jj = 0; jj < 3; ++jj) {
				for (int kk = 0; kk < 3; ++kk) {
					m[jj][kk] += r[jj] * r[kk];
				}
				m[jj][3] += r[jj] * v[ii];
			}
		}
		for (int col = 0; col < 3; ++col) {
			int piv = col;
			for (int row = col + 1; row < 3; ++row) {
				if (std::abs(m[row][col]) > std::abs(m[piv][col])) {
					piv = row;
				}
			}
			if (std::abs(m[piv][col]) < 1.0e-12) {
				return false;
			}
			for (int kk = 0; kk < 4; ++kk) {
				std::swap(m[col][kk], m[piv][kk]);
			}
			for (int row = 0; row < 3; ++row) {
				if (row == col) {
					continue;
				}
				double f = m[row][col] / m[col][col];
				for (int kk = col; kk < 4; ++kk) {
					m[row][kk] -= f * m[col][kk];
				}
			}
		}
		for (int ii = 0; ii < 3; ++ii) {
			p[ii] = m[ii][3] / m[ii][ii];
		}
		return true;
	}

	inline double Median(std::vector<double> v) {
		if (v.empty()) {
			return 0.0;
		}
		std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
		return v[v.size() / 2];
	}

	struct Group {
		int id = -1;
		double modex = 0.0;
		double modey = 0.0;
		/// the mixture components that make up the group
		std::vector<int> components;
		/// moments of the group's mixture = its BiGauss (counts, mean, covariance)
		double n = 0.0;
		double mx = 0.0;
		double my = 0.0;
		double cxx = 0.0;
		double cxy = 0.0;
		double cyy = 0.0;
		Box box;
		std::vector<double> density; ///< model counts per bin inside box
		Polygon cut;
		CutMetrics metrics;
		/// size of the cut ellipse in sigma
		double nsigma = 0.0;
		/// false when even the minsigma ellipse is below the purity target (the cut is that ellipse)
		bool purityreached = true;
		/// local likelihood ratio significance (sigma) of the group against its absence
		double significance = 0.0;
		/// shape taken from the trend of the strong groups
		bool trendshape = false;
		/// found by testing an empty lattice site
		bool fromlattice = false;
		/// index of the user seed this group belongs to, -1 for groups no seed claimed
		int seed = -1;
		/// lattice coordinates (step along u, step along v), valid when onlattice
		bool onlattice = false;
		int la = 0;
		int lb = 0;

		double SigmaX() const {
			return std::sqrt(std::max(this->cxx, 0.0));
		}
		double SigmaY() const {
			return std::sqrt(std::max(this->cyy, 0.0));
		}
		double Correlation() const {
			double d = this->SigmaX() * this->SigmaY();
			return d > 0.0 ? this->cxy / d : 0.0;
		}
		/// squared Mahalanobis distance from the group moments
		double D2(double x, double y) const {
			double det = this->cxx * this->cyy - this->cxy * this->cxy;
			if (det <= 0.0) {
				return std::numeric_limits<double>::infinity();
			}
			double ex = x - this->mx;
			double ey = y - this->my;
			return (this->cyy * ex * ex - 2.0 * this->cxy * ex * ey + this->cxx * ey * ey) / det;
		}
		double DensityAt(int i, int j) const {
			if (not this->box.Contains(i, j)) {
				return 0.0;
			}
			return this->density[static_cast<size_t>(j - this->box.j0) * this->box.Width() + (i - this->box.i0)];
		}
	};

	// ---------------------------------------------------------------- grid helpers

	/// normalised 1D Gaussian kernel of width sigma (in bins), truncated at 3 sigma
	inline std::vector<double> GaussianKernel(double sigma) {
		int h = std::max(1, static_cast<int>(std::ceil(3.0 * sigma)));
		std::vector<double> k(2 * h + 1);
		double sum = 0.0;
		for (int ii = -h; ii <= h; ++ii) {
			k[ii + h] = std::exp(-0.5 * (ii / sigma) * (ii / sigma));
			sum += k[ii + h];
		}
		for (auto& v : k) {
			v /= sum;
		}
		return k;
	}

	/// separable convolution with zero padding
	inline std::vector<double> Convolve(const std::vector<double>& z, int nx, int ny, const std::vector<double>& kx, const std::vector<double>& ky) {
		std::vector<double> tmp(z.size(), 0.0);
		std::vector<double> out(z.size(), 0.0);
		int hx = static_cast<int>(kx.size() / 2);
		int hy = static_cast<int>(ky.size() / 2);
		for (int jj = 0; jj < ny; ++jj) {
			const double* row = z.data() + static_cast<size_t>(jj) * nx;
			double* trow = tmp.data() + static_cast<size_t>(jj) * nx;
			for (int ii = 0; ii < nx; ++ii) {
				double s = 0.0;
				int lo = std::max(0, ii - hx);
				int hi = std::min(nx - 1, ii + hx);
				for (int kk = lo; kk <= hi; ++kk) {
					s += row[kk] * kx[kk - ii + hx];
				}
				trow[ii] = s;
			}
		}
		for (int jj = 0; jj < ny; ++jj) {
			int lo = std::max(0, jj - hy);
			int hi = std::min(ny - 1, jj + hy);
			double* orow = out.data() + static_cast<size_t>(jj) * nx;
			for (int kk = lo; kk <= hi; ++kk) {
				const double w = ky[kk - jj + hy];
				const double* trow = tmp.data() + static_cast<size_t>(kk) * nx;
				for (int ii = 0; ii < nx; ++ii) {
					orow[ii] += w * trow[ii];
				}
			}
		}
		return out;
	}

	/// separable maximum filter over a (2hx+1)x(2hy+1) window
	inline std::vector<double> MaxFilter(const std::vector<double>& z, int nx, int ny, int hx, int hy) {
		std::vector<double> tmp(z.size());
		std::vector<double> out(z.size());
		for (int jj = 0; jj < ny; ++jj) {
			for (int ii = 0; ii < nx; ++ii) {
				double m = -std::numeric_limits<double>::infinity();
				for (int kk = std::max(0, ii - hx); kk <= std::min(nx - 1, ii + hx); ++kk) {
					m = std::max(m, z[static_cast<size_t>(jj) * nx + kk]);
				}
				tmp[static_cast<size_t>(jj) * nx + ii] = m;
			}
		}
		for (int jj = 0; jj < ny; ++jj) {
			for (int ii = 0; ii < nx; ++ii) {
				double m = -std::numeric_limits<double>::infinity();
				for (int kk = std::max(0, jj - hy); kk <= std::min(ny - 1, jj + hy); ++kk) {
					m = std::max(m, tmp[static_cast<size_t>(kk) * nx + ii]);
				}
				out[static_cast<size_t>(jj) * nx + ii] = m;
			}
		}
		return out;
	}

	// ---------------------------------------------------------------- polygon helpers

	/// crossing number test, the polygon may or may not repeat its first point at the end
	inline bool IsInside(const Polygon& poly, double x, double y) {
		bool inside = false;
		size_t n = poly.size();
		if (n < 3) {
			return false;
		}
		for (size_t ii = 0, jj = n - 1; ii < n; jj = ii++) {
			const auto& a = poly[ii];
			const auto& b = poly[jj];
			if (((a.second > y) != (b.second > y)) and
			    (x < (b.first - a.first) * (y - a.second) / (b.second - a.second) + a.first)) {
				inside = not inside;
			}
		}
		return inside;
	}

	inline double Area(const Polygon& poly) {
		double a = 0.0;
		size_t n = poly.size();
		for (size_t ii = 0, jj = n - 1; ii < n; jj = ii++) {
			a += (poly[jj].first + poly[ii].first) * (poly[jj].second - poly[ii].second);
		}
		return std::abs(0.5 * a);
	}

	// ---------------------------------------------------------------- the mixture

	class Mixture {
	public:
		Mixture(const Grid& grid, const Parameters& params)
			: grid(grid)
			, params(params) {
		}

		Status Run() {
			if (this->grid.nx < 3 or this->grid.ny < 3 or this->grid.z.size() != static_cast<size_t>(this->grid.nx) * this->grid.ny or
			    this->params.mincounts <= 0.0 or this->params.purity <= 0.0 or this->params.purity >= 1.0 or this->params.maxsigma <= 0.0 or
			    this->params.minsigma <= 0.0 or this->params.minsigma > this->params.maxsigma) {
				this->status = Status::BAD_PARAMETERS;
				return this->status;
			}
			this->total = this->grid.Sum();
			if (this->total <= 0.0) {
				this->status = Status::EMPTY_HISTOGRAM;
				return this->status;
			}
			this->EstimateScale();
			this->Seed();
			if (this->components.empty()) {
				this->status = Status::NO_GROUPS;
				return this->status;
			}
			this->background = 1.0e-3 * this->total;
			this->EM(this->params.maxiter);
			this->Prune();
			this->AddFromResidual();
			this->EM(this->params.maxiter);
			this->Prune();
			this->FormGroups();
			if (this->groups.empty()) {
				this->status = Status::NO_GROUPS;
				return this->status;
			}
			this->ApplyShapeTrend();
			this->AssignSeeds();
			this->LatticeSearch();
			if (this->groups.empty()) {
				this->status = Status::NO_GROUPS;
				return this->status;
			}
			this->BuildModelGrids();
			for (auto& g : this->groups) {
				g.significance = this->GroupSignificance(g);
				g.cut = this->MakeCut(g);
				g.metrics = this->Evaluate(g.cut, g.id);
			}
			this->status = Status::OK;
			return this->status;
		}

		/// model content of an arbitrary polygon (e.g. a hand made cut)
		/// group < 0 evaluates the cut for the group with the most model counts inside (a reference cut)
		CutMetrics Evaluate(const Polygon& poly, int group = -1) const {
			CutMetrics m;
			if (poly.size() < 3 or this->groups.empty()) {
				return m;
			}
			double xlo = std::numeric_limits<double>::infinity();
			double xhi = -xlo;
			double ylo = xlo;
			double yhi = -xlo;
			for (const auto& p : poly) {
				xlo = std::min(xlo, p.first);
				xhi = std::max(xhi, p.first);
				ylo = std::min(ylo, p.second);
				yhi = std::max(yhi, p.second);
			}
			int i0 = std::max(0, static_cast<int>(std::floor((xlo - this->grid.x0) / this->grid.dx)));
			int i1 = std::min(this->grid.nx, static_cast<int>(std::ceil((xhi - this->grid.x0) / this->grid.dx)) + 1);
			int j0 = std::max(0, static_cast<int>(std::floor((ylo - this->grid.y0) / this->grid.dy)));
			int j1 = std::min(this->grid.ny, static_cast<int>(std::ceil((yhi - this->grid.y0) / this->grid.dy)) + 1);
			std::vector<double> ingroup(this->groups.size(), 0.0);
			double inmodel = 0.0;
			for (int jj = j0; jj < j1; ++jj) {
				double y = this->grid.Y(jj);
				for (int ii = i0; ii < i1; ++ii) {
					double x = this->grid.X(ii);
					if (not IsInside(poly, x, y)) {
						continue;
					}
					size_t idx = this->grid.Index(ii, jj);
					m.datacounts += this->grid.z[idx];
					inmodel += this->model[idx];
					for (size_t gg = 0; gg < this->groups.size(); ++gg) {
						ingroup[gg] += this->groups[gg].DensityAt(ii, jj);
					}
				}
			}
			m.modelcounts = inmodel;
			if (inmodel <= 0.0) {
				return m;
			}
			long best = std::max_element(ingroup.begin(), ingroup.end()) - ingroup.begin();
			if (group >= 0 and group < static_cast<int>(ingroup.size())) {
				best = group;
			}
			m.group = static_cast<int>(best);
			double groupsum = this->groupgridsum[best];
			m.efficiency = groupsum > 0.0 ? ingroup[best] / groupsum : 0.0;
			double allgroups = std::accumulate(ingroup.begin(), ingroup.end(), 0.0);
			// purity against the other groups; the halo/background share of the cut is separate
			m.purity = allgroups > 0.0 ? ingroup[best] / allgroups : 0.0;
			m.halofraction = std::max(0.0, inmodel - allgroups) / inmodel;
			double second = 0.0;
			for (size_t gg = 0; gg < ingroup.size(); ++gg) {
				if (static_cast<long>(gg) != best and ingroup[gg] > second) {
					second = ingroup[gg];
					m.contaminant = static_cast<int>(gg);
				}
			}
			m.contaminantfraction = allgroups > 0.0 ? second / allgroups : 0.0;
			return m;
		}

		Status GetStatus() const {
			return this->status;
		}
		const Grid& GetGrid() const {
			return this->grid;
		}
		const std::vector<Component>& GetComponents() const {
			return this->components;
		}
		const std::vector<Group>& GetGroups() const {
			return this->groups;
		}
		/// expected counts per bin of the full model
		const std::vector<double>& GetModel() const {
			return this->model;
		}
		/// index of the group with the highest posterior per bin, -1 where halo/background wins
		const std::vector<int>& GetLabels() const {
			return this->labels;
		}
		double GetScaleX() const {
			return this->scalex;
		}
		double GetScaleY() const {
			return this->scaley;
		}
		double GetBackground() const {
			return this->background;
		}
		double GetLogLikelihood() const {
			return this->loglikelihood;
		}
		int GetNumAdded() const {
			return this->numadded;
		}
		const LatticeInfo& GetLattice() const {
			return this->latticeinfo;
		}
		const ShapeTrend& GetShapeTrend() const {
			return this->trend;
		}

	private:
		Grid grid;
		Parameters params;
		Status status = Status::NO_GROUPS;
		double total = 0.0;
		double scalex = 0.0;
		double scaley = 0.0;
		double background = 0.0; ///< flat background counts over the whole grid
		double loglikelihood = 0.0;
		int numadded = 0;
		std::vector<Component> components;
		std::vector<Group> groups;
		std::vector<double> model;
		std::vector<double> groupgridsum;
		std::vector<int> labels;
		ShapeTrend trend;
		LatticeInfo latticeinfo;

		Box ComponentBox(const Component& c, double nsig) const {
			double hx = nsig * std::sqrt(c.cxx);
			double hy = nsig * std::sqrt(c.cyy);
			Box b;
			b.i0 = std::max(0, static_cast<int>(std::floor((c.mx - hx - this->grid.x0) / this->grid.dx)));
			b.i1 = std::min(this->grid.nx, static_cast<int>(std::ceil((c.mx + hx - this->grid.x0) / this->grid.dx)) + 1);
			b.j0 = std::max(0, static_cast<int>(std::floor((c.my - hy - this->grid.y0) / this->grid.dy)));
			b.j1 = std::min(this->grid.ny, static_cast<int>(std::ceil((c.my + hy - this->grid.y0) / this->grid.dy)) + 1);
			return b;
		}

		/// blob scale from the half width at half maximum of the strongest (lightly smoothed) blob
		void EstimateScale() {
			this->scalex = this->params.scalex;
			this->scaley = this->params.scaley;
			if (this->scalex > 0.0 and this->scaley > 0.0) {
				return;
			}
			auto k = GaussianKernel(1.5);
			auto s = Convolve(this->grid.z, this->grid.nx, this->grid.ny, k, k);
			auto it = std::max_element(s.begin(), s.end());
			size_t idx = it - s.begin();
			int ic = static_cast<int>(idx % this->grid.nx);
			int jc = static_cast<int>(idx / this->grid.nx);
			double half = 0.5 * (*it);
			auto walk = [&](int di, int dj) {
				int ii = ic;
				int jj = jc;
				int steps = 0;
				while (ii > 0 and jj > 0 and ii < this->grid.nx - 1 and jj < this->grid.ny - 1 and s[this->grid.Index(ii, jj)] > half) {
					ii += di;
					jj += dj;
					++steps;
				}
				return steps;
			};
			double hwx = 0.5 * (walk(1, 0) + walk(-1, 0));
			double hwy = 0.5 * (walk(0, 1) + walk(0, -1));
			if (this->scalex <= 0.0) {
				this->scalex = std::max(1.0, hwx / 1.1774) * this->grid.dx;
			}
			if (this->scaley <= 0.0) {
				this->scaley = std::max(1.0, hwy / 1.1774) * this->grid.dy;
			}
		}

		double BinsX() const {
			return this->scalex / this->grid.dx;
		}
		double BinsY() const {
			return this->scaley / this->grid.dy;
		}

		Component NewComponent(double x, double y, double n) const {
			Component c;
			c.mx = x;
			c.my = y;
			c.cxx = this->scalex * this->scalex;
			c.cyy = this->scaley * this->scaley;
			c.cxy = 0.0;
			c.n = n;
			c.Prepare();
			return c;
		}

		/// counts within about one blob of every bin (smoothed density times the blob area)
		std::vector<double> BlobCounts() const {
			auto kx = GaussianKernel(this->BinsX());
			auto ky = GaussianKernel(this->BinsY());
			auto s = Convolve(this->grid.z, this->grid.nx, this->grid.ny, kx, ky);
			double area = 2.0 * M_PI * this->BinsX() * this->BinsY();
			for (auto& v : s) {
				v *= area;
			}
			return s;
		}

		void Seed() {
			this->components.clear();
			auto counts = this->BlobCounts();
			// local maxima of the smoothed sqrt(counts), which compresses the large intensity range
			std::vector<double> sq(this->grid.z.size());
			for (size_t ii = 0; ii < sq.size(); ++ii) {
				sq[ii] = std::sqrt(std::max(this->grid.z[ii], 0.0));
			}
			auto kx = GaussianKernel(this->BinsX());
			auto ky = GaussianKernel(this->BinsY());
			auto s = Convolve(sq, this->grid.nx, this->grid.ny, kx, ky);
			int hx = std::max(1, static_cast<int>(std::round(this->BinsX())));
			int hy = std::max(1, static_cast<int>(std::round(this->BinsY())));
			auto mf = MaxFilter(s, this->grid.nx, this->grid.ny, hx, hy);
			std::vector<std::pair<double, size_t>> seeds;
			for (size_t ii = 0; ii < s.size(); ++ii) {
				if (s[ii] > 0.0 and s[ii] >= mf[ii] and counts[ii] >= this->params.mincounts) {
					seeds.emplace_back(counts[ii], ii);
				}
			}
			std::sort(seeds.begin(), seeds.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
			for (const auto& sd : seeds) {
				int ii = static_cast<int>(sd.second % this->grid.nx);
				int jj = static_cast<int>(sd.second / this->grid.nx);
				this->components.push_back(this->NewComponent(this->grid.X(ii), this->grid.Y(jj), sd.first));
			}
		}

		/// expected counts per bin of all components plus the flat background
		std::vector<double> ModelCounts() const {
			double area = this->grid.dx * this->grid.dy;
			std::vector<double> m(this->grid.z.size(), this->background / static_cast<double>(this->grid.z.size()));
			for (const auto& c : this->components) {
				Box b = this->ComponentBox(c, this->params.boxsigma);
				for (int jj = b.j0; jj < b.j1; ++jj) {
					double y = this->grid.Y(jj);
					double* row = m.data() + static_cast<size_t>(jj) * this->grid.nx;
					for (int ii = b.i0; ii < b.i1; ++ii) {
						row[ii] += c.Density(this->grid.X(ii), y) * area;
					}
				}
			}
			return m;
		}

		/// binned Poisson EM, returns the number of iterations
		int EM(int maxiter) {
			double area = this->grid.dx * this->grid.dy;
			double floorx = this->grid.dx * this->grid.dx / 12.0;
			double floory = this->grid.dy * this->grid.dy / 12.0;
			double last = 0.0;
			int it = 0;
			for (it = 0; it < maxiter; ++it) {
				auto m = this->ModelCounts();
				double ll = 0.0;
				double wsum = 0.0;
				std::vector<double> w(m.size());
				for (size_t ii = 0; ii < m.size(); ++ii) {
					double mm = std::max(m[ii], 1.0e-300);
					w[ii] = this->grid.z[ii] / mm;
					wsum += w[ii];
					if (this->grid.z[ii] > 0.0) {
						ll += this->grid.z[ii] * std::log(mm);
					}
					ll -= m[ii];
				}
				this->loglikelihood = ll;
				for (auto& c : this->components) {
					Box b = this->ComponentBox(c, this->params.boxsigma);
					double s0 = 0.0, sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0, syy = 0.0;
					for (int jj = b.j0; jj < b.j1; ++jj) {
						double ey = this->grid.Y(jj) - c.my;
						const double* wrow = w.data() + static_cast<size_t>(jj) * this->grid.nx;
						for (int ii = b.i0; ii < b.i1; ++ii) {
							double ex = this->grid.X(ii) - c.mx;
							double q = c.ixx * ex * ex + 2.0 * c.ixy * ex * ey + c.iyy * ey * ey;
							double r = c.n * c.norm * std::exp(-0.5 * q) * area * wrow[ii];
							s0 += r;
							sx += r * ex;
							sy += r * ey;
							sxx += r * ex * ex;
							sxy += r * ex * ey;
							syy += r * ey * ey;
						}
					}
					if (s0 <= 1.0e-9) {
						c.n = 0.0;
						continue;
					}
					double mx = sx / s0;
					double my = sy / s0;
					c.mx += mx;
					c.my += my;
					if (c.fixedshape) {
						// only position (kept within maxshift of its anchor) and counts
						double ex = (c.mx - c.ax) / this->scalex;
						double ey = (c.my - c.ay) / this->scaley;
						double d = std::hypot(ex, ey);
						if (d > this->params.maxshift) {
							c.mx = c.ax + ex * this->params.maxshift / d * this->scalex;
							c.my = c.ay + ey * this->params.maxshift / d * this->scaley;
						}
						c.n = s0;
						continue;
					}
					c.cxx = sxx / s0 - mx * mx + floorx;
					c.cyy = syy / s0 - my * my + floory;
					c.cxy = sxy / s0 - mx * my;
					c.n = s0;
					if (not c.Prepare()) {
						c.n = 0.0;
					}
				}
				this->background *= wsum / static_cast<double>(m.size());
				this->components.erase(std::remove_if(this->components.begin(), this->components.end(), [](const Component& c) { return not(c.n > 0.0); }),
						       this->components.end());
				if (it > 0 and std::abs(ll - last) < this->params.tolerance) {
					break;
				}
				last = ll;
			}
			return it + 1;
		}

		void Prune() {
			this->components.erase(std::remove_if(this->components.begin(), this->components.end(),
							      [&](const Component& c) { return not(c.n >= 0.25 * this->params.mincounts) or not std::isfinite(c.mx) or not std::isfinite(c.my); }),
					       this->components.end());
		}

		/// add components where the smoothed residual is significant, refitting after each one
		void AddFromResidual() {
			this->numadded = 0;
			auto kx = GaussianKernel(this->BinsX());
			auto ky = GaussianKernel(this->BinsY());
			std::vector<double> kx2(kx.size());
			std::vector<double> ky2(ky.size());
			for (size_t ii = 0; ii < kx.size(); ++ii) {
				kx2[ii] = kx[ii] * kx[ii];
			}
			for (size_t ii = 0; ii < ky.size(); ++ii) {
				ky2[ii] = ky[ii] * ky[ii];
			}
			// counts of a blob of the kernel's size from its smoothed excess at the centre
			double blobfactor = 4.0 * M_PI * this->BinsX() * this->BinsY();
			std::vector<bool> blocked(this->grid.z.size(), false);
			int bx = std::max(1, static_cast<int>(std::round(this->BinsX())));
			int by = std::max(1, static_cast<int>(std::round(this->BinsY())));
			// each round adds every separate candidate at once (strongest first), then refits
			while (this->numadded < this->params.maxadd) {
				auto m = this->ModelCounts();
				std::vector<double> diff(m.size());
				for (size_t ii = 0; ii < m.size(); ++ii) {
					diff[ii] = this->grid.z[ii] - m[ii];
				}
				auto excess = Convolve(diff, this->grid.nx, this->grid.ny, kx, ky);
				auto var = Convolve(m, this->grid.nx, this->grid.ny, kx2, ky2);
				auto smooth = Convolve(m, this->grid.nx, this->grid.ny, kx, ky);
				// significance, kept only where the excess is a real fraction of the local model (at
				// high statistics the shape mismatch of a strong blob is very significant but small)
				std::vector<double> z(m.size(), 0.0);
				for (size_t ii = 0; ii < m.size(); ++ii) {
					if (blocked[ii] or excess[ii] * blobfactor < this->params.mincounts or
					    excess[ii] < this->params.addfraction * smooth[ii]) {
						continue;
					}
					z[ii] = excess[ii] / std::sqrt(std::max(var[ii], 1.0e-12));
				}
				auto zmax = MaxFilter(z, this->grid.nx, this->grid.ny, 2 * bx, 2 * by);
				std::vector<std::pair<double, size_t>> candidates;
				for (size_t ii = 0; ii < m.size(); ++ii) {
					if (z[ii] > this->params.addsignificance and z[ii] >= zmax[ii]) {
						candidates.emplace_back(z[ii], ii);
					}
				}
				if (candidates.empty()) {
					break;
				}
				std::sort(candidates.begin(), candidates.end(), [](const auto& l, const auto& r) {
					return l.first > r.first or (l.first == r.first and l.second < r.second);
				});
				for (const auto& cand : candidates) {
					if (this->numadded >= this->params.maxadd) {
						break;
					}
					size_t idx = cand.second;
					int ic = static_cast<int>(idx % this->grid.nx);
					int jc = static_cast<int>(idx / this->grid.nx);
					this->components.push_back(this->NewComponent(this->grid.X(ic), this->grid.Y(jc), excess[idx] * blobfactor));
					++this->numadded;
					// never try the same spot twice
					for (int jj = std::max(0, jc - by); jj <= std::min(this->grid.ny - 1, jc + by); ++jj) {
						for (int ii = std::max(0, ic - bx); ii <= std::min(this->grid.nx - 1, ic + bx); ++ii) {
							blocked[this->grid.Index(ii, jj)] = true;
						}
					}
				}
				this->EM(this->params.additer);
				this->Prune();
			}
		}

		/// fixed point iteration to the mode of the (non halo) mixture starting at (x,y)
		Point FindMode(double x, double y) const {
			for (int it = 0; it < 500; ++it) {
				double axx = 0.0, axy = 0.0, ayy = 0.0, bx = 0.0, by = 0.0;
				for (const auto& c : this->components) {
					if (c.halo) {
						continue;
					}
					double w = c.Density(x, y);
					axx += w * c.ixx;
					axy += w * c.ixy;
					ayy += w * c.iyy;
					bx += w * (c.ixx * c.mx + c.ixy * c.my);
					by += w * (c.ixy * c.mx + c.iyy * c.my);
				}
				double det = axx * ayy - axy * axy;
				if (not(det > 0.0)) {
					break;
				}
				double nx = (ayy * bx - axy * by) / det;
				double ny = (axx * by - axy * bx) / det;
				double step = std::hypot((nx - x) / this->scalex, (ny - y) / this->scaley);
				x = nx;
				y = ny;
				if (step < 1.0e-4) {
					break;
				}
			}
			return {x, y};
		}

		/// largest principal sigma of a component in units of the blob scale
		double ScaledLength(const Component& c) const {
			double a = c.cxx / (this->scalex * this->scalex);
			double b = c.cxy / (this->scalex * this->scaley);
			double d = c.cyy / (this->scaley * this->scaley);
			double tr = 0.5 * (a + d);
			double disc = std::sqrt(std::max(0.0, 0.25 * (a - d) * (a - d) + b * b));
			return std::sqrt(std::max(tr + disc, 0.0));
		}

		/// smallest principal sigma of a component in units of the blob scale
		double ScaledWidth(const Component& c) const {
			double a = c.cxx / (this->scalex * this->scalex);
			double b = c.cxy / (this->scalex * this->scaley);
			double d = c.cyy / (this->scaley * this->scaley);
			double tr = 0.5 * (a + d);
			double disc = std::sqrt(std::max(0.0, 0.25 * (a - d) * (a - d) + b * b));
			return std::sqrt(std::max(tr - disc, 0.0));
		}

		/// fraction of the model density at a component's mean that comes from the component
		double Dominance(int k) const {
			const auto& c = this->components[k];
			double area = this->grid.dx * this->grid.dy;
			double total = this->background / static_cast<double>(this->grid.z.size());
			for (const auto& o : this->components) {
				total += o.Density(c.mx, c.my) * area;
			}
			return total > 0.0 ? c.Density(c.mx, c.my) * area / total : 0.0;
		}

		void FormGroups() {
			this->groups.clear();
			if (this->components.empty()) {
				return;
			}
			// halo = components much longer (largest principal sigma in scale units) than the typical one
			std::vector<double> lengths;
			for (const auto& c : this->components) {
				lengths.push_back(this->ScaledLength(c));
			}
			std::vector<double> sorted = lengths;
			std::nth_element(sorted.begin(), sorted.begin() + sorted.size() / 2, sorted.end());
			double median = sorted[sorted.size() / 2];
			for (size_t ii = 0; ii < this->components.size(); ++ii) {
				this->components[ii].halo = lengths[ii] > this->params.halo * median;
				this->components[ii].group = -1;
			}
			std::vector<Group> found;
			for (size_t ii = 0; ii < this->components.size(); ++ii) {
				auto& c = this->components[ii];
				if (c.halo) {
					continue;
				}
				Point mode = this->FindMode(c.mx, c.my);
				if (std::hypot((mode.first - c.mx) / this->scalex, (mode.second - c.my) / this->scaley) > this->params.split and
				    this->Dominance(static_cast<int>(ii)) >= this->params.dominance) {
					mode = {c.mx, c.my};
				}
				bool merged = false;
				for (auto& g : found) {
					if (std::hypot((mode.first - g.modex) / this->scalex, (mode.second - g.modey) / this->scaley) < this->params.modemerge) {
						g.components.push_back(static_cast<int>(ii));
						merged = true;
						break;
					}
				}
				if (not merged) {
					Group g;
					g.modex = mode.first;
					g.modey = mode.second;
					g.components.push_back(static_cast<int>(ii));
					found.push_back(g);
				}
			}
			for (auto& g : found) {
				this->Moments(g);
			}
			// too small to be a group: leave its components in the model as halo
			std::vector<Group> kept;
			for (auto& g : found) {
				if (g.n >= this->params.mincounts) {
					kept.push_back(g);
				} else {
					for (int k : g.components) {
						this->components[k].halo = true;
					}
				}
			}
			if (this->params.maxgroups > 0 and static_cast<int>(kept.size()) > this->params.maxgroups) {
				std::sort(kept.begin(), kept.end(), [](const Group& a, const Group& b) { return a.n > b.n; });
				for (size_t ii = this->params.maxgroups; ii < kept.size(); ++ii) {
					for (int k : kept[ii].components) {
						this->components[k].halo = true;
					}
				}
				kept.resize(this->params.maxgroups);
			}
			// deterministic numbering: by mode y (energy), then x
			std::sort(kept.begin(), kept.end(), [](const Group& a, const Group& b) {
				if (a.modey != b.modey) {
					return a.modey < b.modey;
				}
				return a.modex < b.modex;
			});
			for (size_t ii = 0; ii < kept.size(); ++ii) {
				kept[ii].id = static_cast<int>(ii);
				for (int k : kept[ii].components) {
					this->components[k].group = static_cast<int>(ii);
				}
			}
			this->groups = kept;
		}

		void Moments(Group& g) const {
			g.n = g.mx = g.my = g.cxx = g.cxy = g.cyy = 0.0;
			for (int k : g.components) {
				const auto& c = this->components[k];
				g.n += c.n;
				g.mx += c.n * c.mx;
				g.my += c.n * c.my;
			}
			if (g.n <= 0.0) {
				return;
			}
			g.mx /= g.n;
			g.my /= g.n;
			for (int k : g.components) {
				const auto& c = this->components[k];
				double ex = c.mx - g.mx;
				double ey = c.my - g.my;
				g.cxx += c.n * (c.cxx + ex * ex);
				g.cxy += c.n * (c.cxy + ex * ey);
				g.cyy += c.n * (c.cyy + ey * ey);
			}
			g.cxx /= g.n;
			g.cxy /= g.n;
			g.cyy /= g.n;
		}

		void BuildModelGrids() {
			double area = this->grid.dx * this->grid.dy;
			this->model = this->ModelCounts();
			this->groupgridsum.assign(this->groups.size(), 0.0);
			for (auto& g : this->groups) {
				Box b;
				b.i0 = this->grid.nx;
				b.j0 = this->grid.ny;
				for (int k : g.components) {
					Box cb = this->ComponentBox(this->components[k], this->params.boxsigma);
					b.i0 = std::min(b.i0, cb.i0);
					b.i1 = std::max(b.i1, cb.i1);
					b.j0 = std::min(b.j0, cb.j0);
					b.j1 = std::max(b.j1, cb.j1);
				}
				g.box = b;
				g.density.assign(static_cast<size_t>(b.Width()) * b.Height(), 0.0);
				for (int k : g.components) {
					const auto& c = this->components[k];
					Box cb = this->ComponentBox(c, this->params.boxsigma);
					for (int jj = cb.j0; jj < cb.j1; ++jj) {
						double y = this->grid.Y(jj);
						for (int ii = cb.i0; ii < cb.i1; ++ii) {
							g.density[static_cast<size_t>(jj - b.j0) * b.Width() + (ii - b.i0)] += c.Density(this->grid.X(ii), y) * area;
						}
					}
				}
				this->groupgridsum[g.id] = std::accumulate(g.density.begin(), g.density.end(), 0.0);
			}
			this->labels.assign(this->model.size(), -1);
			std::vector<double> bestp(this->model.size(), 0.0);
			for (const auto& g : this->groups) {
				for (int jj = g.box.j0; jj < g.box.j1; ++jj) {
					for (int ii = g.box.i0; ii < g.box.i1; ++ii) {
						size_t idx = this->grid.Index(ii, jj);
						double d = g.DensityAt(ii, jj);
						if (d > bestp[idx]) {
							bestp[idx] = d;
							this->labels[idx] = g.id;
						}
					}
				}
			}
			// halo/background wins where it is larger than every group
			for (size_t idx = 0; idx < this->model.size(); ++idx) {
				double rest = this->model[idx];
				if (this->labels[idx] >= 0) {
					double groupsum = 0.0;
					int ii = static_cast<int>(idx % this->grid.nx);
					int jj = static_cast<int>(idx / this->grid.nx);
					for (const auto& g : this->groups) {
						groupsum += g.DensityAt(ii, jj);
					}
					rest -= groupsum;
					if (rest > bestp[idx]) {
						this->labels[idx] = -1;
					}
				}
			}
		}

		// ------------------------------------------------------------ weak groups

		/// groups from the components' group ids (moments, numbered by y then x); a group whose
		/// components all vanished is dropped
		void RebuildGroups() {
			std::vector<Group> kept;
			for (auto g : this->groups) {
				g.components.clear();
				for (size_t k = 0; k < this->components.size(); ++k) {
					if (this->components[k].group == g.id and not this->components[k].halo) {
						g.components.push_back(static_cast<int>(k));
					}
				}
				if (g.components.empty()) {
					continue;
				}
				this->Moments(g);
				g.modex = g.mx;
				g.modey = g.my;
				kept.push_back(g);
			}
			// seeded groups first in seed order, the others by y then x
			std::sort(kept.begin(), kept.end(), [](const Group& a, const Group& b) {
				if ((a.seed >= 0) != (b.seed >= 0)) {
					return a.seed >= 0;
				}
				if (a.seed >= 0) {
					return a.seed < b.seed;
				}
				if (a.my != b.my) {
					return a.my < b.my;
				}
				return a.mx < b.mx;
			});
			for (size_t ii = 0; ii < kept.size(); ++ii) {
				kept[ii].id = static_cast<int>(ii);
				for (int k : kept[ii].components) {
					this->components[k].group = static_cast<int>(ii);
				}
			}
			this->groups = kept;
		}

		/// one group per user seed. A seed claims every group whose mean is within maxshift blob
		/// scales and closer to it than to any other seed. A claimed group fitted with its own shape
		/// keeps its components; otherwise (weak or nothing claimed) the seed gets one trend shaped
		/// component anchored at the seed, so it cannot stretch into the halo. Unclaimed groups stay.
		void AssignSeeds() {
			const auto& seeds = this->params.seeds;
			if (seeds.empty()) {
				return;
			}
			std::vector<int> owner(this->groups.size(), -1);
			for (size_t g = 0; g < this->groups.size(); ++g) {
				double best = this->params.maxshift;
				for (size_t s = 0; s < seeds.size(); ++s) {
					double d = std::hypot((this->groups[g].mx - seeds[s].first) / this->scalex, (this->groups[g].my - seeds[s].second) / this->scaley);
					if (d <= best) {
						best = d;
						owner[g] = static_cast<int>(s);
					}
				}
			}
			std::vector<double> counts;
			std::vector<bool> drop(this->components.size(), false);
			std::vector<Group> next;
			std::vector<Component> added;
			for (size_t s = 0; s < seeds.size(); ++s) {
				Group ng;
				ng.seed = static_cast<int>(s);
				ng.id = static_cast<int>(next.size());
				double claimedn = 0.0;
				bool own = false;
				for (size_t g = 0; g < this->groups.size(); ++g) {
					if (owner[g] != static_cast<int>(s)) {
						continue;
					}
					claimedn += this->groups[g].n;
					own = own or not this->groups[g].trendshape;
				}
				for (size_t g = 0; g < this->groups.size(); ++g) {
					if (owner[g] != static_cast<int>(s)) {
						continue;
					}
					const auto& old = this->groups[g];
					for (int k : old.components) {
						if (own and not old.trendshape) {
							this->components[k].group = ng.id;
						} else {
							drop[k] = true;
						}
					}
					ng.fromlattice = ng.fromlattice or old.fromlattice;
				}
				if (not own) {
					if (not(claimedn > 0.0)) {
						if (counts.empty()) {
							counts = this->BlobCounts();
						}
						int ii = std::clamp(static_cast<int>((seeds[s].first - this->grid.x0) / this->grid.dx), 0, this->grid.nx - 1);
						int jj = std::clamp(static_cast<int>((seeds[s].second - this->grid.y0) / this->grid.dy), 0, this->grid.ny - 1);
						claimedn = std::max(counts[this->grid.Index(ii, jj)], 1.0);
					}
					added.push_back(this->FixedComponent(seeds[s].first, seeds[s].second, claimedn, ng.id));
					ng.trendshape = true;
				}
				next.push_back(ng);
			}
			for (size_t g = 0; g < this->groups.size(); ++g) {
				if (owner[g] >= 0) {
					continue;
				}
				Group ng = this->groups[g];
				ng.id = static_cast<int>(next.size());
				for (int k : ng.components) {
					this->components[k].group = ng.id;
				}
				next.push_back(ng);
			}
			std::vector<Component> kept;
			for (size_t k = 0; k < this->components.size(); ++k) {
				if (not drop[k]) {
					kept.push_back(this->components[k]);
				}
			}
			kept.insert(kept.end(), added.begin(), added.end());
			this->components = kept;
			this->groups = next;
			this->EM(this->params.maxiter);
			this->RebuildGroups();
		}

		/// shape trend from the groups with at least shapecounts counts, one pass of outlier rejection
		void FitShapeTrend() {
			this->trend = ShapeTrend();
			std::vector<const Group*> strong;
			for (const auto& g : this->groups) {
				if (g.n >= this->params.shapecounts) {
					strong.push_back(&g);
				}
			}
			if (strong.empty()) {
				return;
			}
			for (const auto* g : strong) {
				this->trend.x0 += g->mx / static_cast<double>(strong.size());
				this->trend.y0 += g->my / static_cast<double>(strong.size());
			}
			std::vector<double> a, b, v[3];
			for (const auto* g : strong) {
				a.push_back((g->mx - this->trend.x0) / this->scalex);
				b.push_back((g->my - this->trend.y0) / this->scaley);
				v[0].push_back(std::log(g->SigmaX()));
				v[1].push_back(std::log(g->SigmaY()));
				v[2].push_back(std::atanh(std::clamp(g->Correlation(), -0.95, 0.95)));
			}
			for (int q = 0; q < 3; ++q) {
				this->trend.lo[q] = *std::min_element(v[q].begin(), v[q].end());
				this->trend.hi[q] = *std::max_element(v[q].begin(), v[q].end());
			}
			double* out[3] = {this->trend.lsx, this->trend.lsy, this->trend.zr};
			this->trend.ngroups = static_cast<int>(strong.size());
			bool fitted = strong.size() >= 4;
			for (int q = 0; q < 3 and fitted; ++q) {
				fitted = FitPlane(a, b, v[q], out[q]);
			}
			if (fitted) {
				// drop groups more than 3 robust sigma off the trend in any quantity, then refit
				std::vector<bool> keep(strong.size(), true);
				for (int q = 0; q < 3; ++q) {
					std::vector<double> res(strong.size());
					for (size_t ii = 0; ii < strong.size(); ++ii) {
						res[ii] = v[q][ii] - (out[q][0] + out[q][1] * a[ii] + out[q][2] * b[ii]);
					}
					std::vector<double> absres(res.size());
					std::transform(res.begin(), res.end(), absres.begin(), [](double x) { return std::abs(x); });
					double sigma = std::max(1.4826 * Median(absres), 1.0e-6);
					for (size_t ii = 0; ii < strong.size(); ++ii) {
						if (std::abs(res[ii]) > 3.0 * sigma) {
							keep[ii] = false;
						}
					}
				}
				std::vector<double> ka, kb, kv[3];
				for (size_t ii = 0; ii < strong.size(); ++ii) {
					if (keep[ii]) {
						ka.push_back(a[ii]);
						kb.push_back(b[ii]);
						for (int q = 0; q < 3; ++q) {
							kv[q].push_back(v[q][ii]);
						}
					}
				}
				if (ka.size() >= 4 and ka.size() < strong.size()) {
					double p[3][3];
					bool ok = true;
					for (int q = 0; q < 3 and ok; ++q) {
						ok = FitPlane(ka, kb, kv[q], p[q]);
					}
					if (ok) {
						for (int q = 0; q < 3; ++q) {
							std::copy(p[q], p[q] + 3, out[q]);
						}
						this->trend.ngroups = static_cast<int>(ka.size());
					}
				}
			} else {
				// too few strong groups for a trend: their median shape everywhere
				for (int q = 0; q < 3; ++q) {
					out[q][0] = Median(v[q]);
					out[q][1] = 0.0;
					out[q][2] = 0.0;
				}
			}
			this->trend.valid = true;
		}

		void TrendCovariance(double x, double y, double& cxx, double& cxy, double& cyy) const {
			double a = (x - this->trend.x0) / this->scalex;
			double b = (y - this->trend.y0) / this->scaley;
			auto eval = [&](const double p[3], int q) { return std::clamp(p[0] + p[1] * a + p[2] * b, this->trend.lo[q], this->trend.hi[q]); };
			double sx = std::exp(eval(this->trend.lsx, 0));
			double sy = std::exp(eval(this->trend.lsy, 1));
			double r = std::tanh(eval(this->trend.zr, 2));
			cxx = sx * sx;
			cyy = sy * sy;
			cxy = r * sx * sy;
		}

		/// a fixed shape component (trend shape, or the blob scale without a trend) anchored at (x, y)
		Component FixedComponent(double x, double y, double n, int group) const {
			Component c = this->NewComponent(x, y, n);
			if (this->trend.valid) {
				this->TrendCovariance(x, y, c.cxx, c.cxy, c.cyy);
				c.Prepare();
			}
			c.group = group;
			c.fixedshape = true;
			c.ax = x;
			c.ay = y;
			return c;
		}

		/// every weak group becomes one component with the trend shape, then the model is refitted
		void ApplyShapeTrend() {
			if (not(this->params.shapecounts > 0.0)) {
				return;
			}
			this->FitShapeTrend();
			if (not this->trend.valid) {
				return;
			}
			std::vector<bool> drop(this->components.size(), false);
			std::vector<Component> weak;
			for (auto& g : this->groups) {
				if (g.n >= this->params.shapecounts) {
					continue;
				}
				for (int k : g.components) {
					drop[k] = true;
				}
				weak.push_back(this->FixedComponent(g.mx, g.my, g.n, g.id));
				g.trendshape = true;
			}
			if (weak.empty()) {
				return;
			}
			std::vector<Component> next;
			for (size_t k = 0; k < this->components.size(); ++k) {
				if (not drop[k]) {
					next.push_back(this->components[k]);
				}
			}
			next.insert(next.end(), weak.begin(), weak.end());
			this->components = next;
			this->EM(this->params.maxiter);
			this->RebuildGroups();
		}

		struct LocalTest {
			double z = 0.0; ///< significance in sigma, sqrt of the likelihood ratio statistic
			double n = 0.0; ///< fitted counts of the target
		};

		/// likelihood ratio of 'target' (its components scaled together, shapes and positions fixed)
		/// in the region around it: every other component reaching the region (except 'excluded')
		/// and the flat background refit only their counts, once with and once without the target
		LocalTest LocalSignificance(const std::vector<Component>& target, const std::vector<bool>& excluded) const {
			LocalTest res;
			Box r;
			r.i0 = this->grid.nx;
			r.j0 = this->grid.ny;
			for (const auto& t : target) {
				Box b = this->ComponentBox(t, 3.0);
				r.i0 = std::min(r.i0, b.i0);
				r.i1 = std::max(r.i1, b.i1);
				r.j0 = std::min(r.j0, b.j0);
				r.j1 = std::max(r.j1, b.j1);
			}
			int w = r.Width();
			size_t nb = static_cast<size_t>(w) * r.Height();
			if (nb == 0) {
				return res;
			}
			double area = this->grid.dx * this->grid.dy;
			// counts per bin of a component with one count, inside the region
			auto profile = [&](const Component& c, std::vector<double>& f) {
				Box b = this->ComponentBox(c, this->params.boxsigma);
				int i0 = std::max(b.i0, r.i0);
				int i1 = std::min(b.i1, r.i1);
				int j0 = std::max(b.j0, r.j0);
				int j1 = std::min(b.j1, r.j1);
				if (i0 >= i1 or j0 >= j1) {
					return false;
				}
				f.assign(nb, 0.0);
				for (int jj = j0; jj < j1; ++jj) {
					double y = this->grid.Y(jj);
					for (int ii = i0; ii < i1; ++ii) {
						f[static_cast<size_t>(jj - r.j0) * w + (ii - r.i0)] = c.norm * std::exp(-0.5 * c.Q(this->grid.X(ii), y)) * area;
					}
				}
				return true;
			};
			std::vector<double> ft(nb, 0.0);
			double tn = 0.0;
			for (const auto& t : target) {
				tn += std::max(t.n, 0.0);
			}
			for (const auto& t : target) {
				std::vector<double> f;
				if (profile(t, f)) {
					double wt = tn > 0.0 ? std::max(t.n, 0.0) / tn : 1.0 / static_cast<double>(target.size());
					for (size_t ii = 0; ii < nb; ++ii) {
						ft[ii] += wt * f[ii];
					}
				}
			}
			std::vector<std::vector<double>> fo;
			std::vector<double> ao;
			for (size_t k = 0; k < this->components.size(); ++k) {
				if (k < excluded.size() and excluded[k]) {
					continue;
				}
				std::vector<double> f;
				if (profile(this->components[k], f)) {
					fo.push_back(std::move(f));
					ao.push_back(std::max(this->components[k].n, 1.0e-6));
				}
			}
			double bkg = this->background / static_cast<double>(this->grid.z.size());
			std::vector<double> z(nb);
			for (int jj = r.j0; jj < r.j1; ++jj) {
				for (int ii = r.i0; ii < r.i1; ++ii) {
					z[static_cast<size_t>(jj - r.j0) * w + (ii - r.i0)] = this->grid.z[this->grid.Index(ii, jj)];
				}
			}
			std::vector<double> sumf(fo.size(), 0.0);
			for (size_t k = 0; k < fo.size(); ++k) {
				sumf[k] = std::accumulate(fo[k].begin(), fo[k].end(), 0.0);
			}
			double sumt = std::accumulate(ft.begin(), ft.end(), 0.0);
			// counts only EM (shapes fixed), returns the log likelihood
			auto fit = [&](bool with, std::vector<double> a, double& at) {
				std::vector<double> m(nb);
				double ll = 0.0;
				double last = 0.0;
				for (int it = 0; it < 300; ++it) {
					for (size_t ii = 0; ii < nb; ++ii) {
						double v = bkg + (with ? at * ft[ii] : 0.0);
						for (size_t k = 0; k < fo.size(); ++k) {
							v += a[k] * fo[k][ii];
						}
						m[ii] = std::max(v, 1.0e-300);
					}
					ll = 0.0;
					for (size_t ii = 0; ii < nb; ++ii) {
						if (z[ii] > 0.0) {
							ll += z[ii] * std::log(m[ii]);
						}
						ll -= m[ii];
					}
					if (it > 0 and std::abs(ll - last) < 1.0e-4) {
						break;
					}
					last = ll;
					for (size_t k = 0; k < fo.size(); ++k) {
						if (sumf[k] <= 0.0) {
							continue;
						}
						double num = 0.0;
						for (size_t ii = 0; ii < nb; ++ii) {
							num += fo[k][ii] * z[ii] / m[ii];
						}
						a[k] *= num / sumf[k];
					}
					if (with and sumt > 0.0) {
						double num = 0.0;
						for (size_t ii = 0; ii < nb; ++ii) {
							num += ft[ii] * z[ii] / m[ii];
						}
						at *= num / sumt;
					}
				}
				return ll;
			};
			double none = 0.0;
			double ll0 = fit(false, ao, none);
			// start the target from its share of the excess over the rest of the model
			double num = 0.0;
			double den = 0.0;
			for (size_t ii = 0; ii < nb; ++ii) {
				double rest = bkg;
				for (size_t k = 0; k < fo.size(); ++k) {
					rest += ao[k] * fo[k][ii];
				}
				num += (z[ii] - rest) * ft[ii];
				den += ft[ii] * ft[ii];
			}
			double at = den > 0.0 ? std::max(num / den, 1.0) : 1.0;
			double ll1 = fit(true, ao, at);
			double ts = 2.0 * (ll1 - ll0);
			res.z = ts > 0.0 ? std::sqrt(ts) : 0.0;
			res.n = at;
			return res;
		}

		/// significance of a group: the local likelihood ratio for removing all its components
		double GroupSignificance(const Group& g) const {
			std::vector<Component> target;
			std::vector<bool> excluded(this->components.size(), false);
			for (int k : g.components) {
				target.push_back(this->components[k]);
				excluded[k] = true;
			}
			return this->LocalSignificance(target, excluded).z;
		}

		// ------------------------------------------------------------ lattice

		Point lu{0.0, 0.0}; ///< lattice step along a row, scaled units
		Point lv{0.0, 0.0}; ///< lattice step between rows, scaled units

		/// the two lattice steps from the most common differences between groups, then every group
		/// that can be reached from the strongest one by lattice steps gets lattice coordinates
		bool EstimateLattice() {
			this->latticeinfo.valid = false;
			this->latticeinfo.ongroups = 0;
			for (auto& g : this->groups) {
				g.onlattice = false;
			}
			size_t ng = this->groups.size();
			if (ng < 4) {
				return false;
			}
			std::vector<Point> steps;
			for (size_t ii = 0; ii < ng; ++ii) {
				for (size_t jj = ii + 1; jj < ng; ++jj) {
					double dx = (this->groups[jj].mx - this->groups[ii].mx) / this->scalex;
					double dy = (this->groups[jj].my - this->groups[ii].my) / this->scaley;
					if (dy < 0.0 or (dy == 0.0 and dx < 0.0)) {
						dx = -dx;
						dy = -dy;
					}
					double len = std::hypot(dx, dy);
					if (len >= 1.5 and len <= 15.0) {
						steps.emplace_back(dx, dy);
					}
				}
			}
			const double tol = 0.75;
			auto support = [&](const Point& s, Point& mean) {
				int n = 0;
				double sx = 0.0;
				double sy = 0.0;
				for (const auto& t : steps) {
					if (std::hypot(t.first - s.first, t.second - s.second) < tol) {
						++n;
						sx += t.first;
						sy += t.second;
					}
				}
				mean = n > 0 ? Point{sx / n, sy / n} : s;
				return n;
			};
			Point u{0.0, 0.0};
			Point v{0.0, 0.0};
			int bestu = 0;
			int bestv = 0;
			double lenu = std::numeric_limits<double>::infinity();
			double lenv = lenu;
			for (const auto& s : steps) {
				Point m;
				int n = support(s, m);
				double len = std::hypot(m.first, m.second);
				if (n > bestu or (n == bestu and len < lenu)) {
					bestu = n;
					u = m;
					lenu = len;
				}
			}
			if (bestu < 2) {
				return false;
			}
			for (const auto& s : steps) {
				Point m;
				int n = support(s, m);
				double len = std::hypot(m.first, m.second);
				double sine = std::abs(u.first * m.second - u.second * m.first) / (lenu * len);
				if (sine < 0.5) {
					continue;
				}
				if (n > bestv or (n == bestv and len < lenv)) {
					bestv = n;
					v = m;
					lenv = len;
				}
			}
			if (bestv < 2) {
				return false;
			}
			// walk the lattice from the strongest group
			size_t start = 0;
			for (size_t ii = 1; ii < ng; ++ii) {
				if (this->groups[ii].n > this->groups[start].n) {
					start = ii;
				}
			}
			this->groups[start].onlattice = true;
			this->groups[start].la = 0;
			this->groups[start].lb = 0;
			const int moves[10][2] = {{1, 0}, {-1, 0}, {0, 1}, {0, -1}, {1, 1}, {-1, -1}, {1, -1}, {-1, 1}, {2, 0}, {-2, 0}};
			double ptol = 0.3 * std::min(lenu, lenv);
			auto taken = [&](int a, int b) {
				for (const auto& g : this->groups) {
					if (g.onlattice and g.la == a and g.lb == b) {
						return true;
					}
				}
				return false;
			};
			std::vector<size_t> queue{start};
			for (size_t q = 0; q < queue.size(); ++q) {
				size_t gi = queue[q];
				for (size_t hi = 0; hi < ng; ++hi) {
					if (this->groups[hi].onlattice) {
						continue;
					}
					double dx = (this->groups[hi].mx - this->groups[gi].mx) / this->scalex;
					double dy = (this->groups[hi].my - this->groups[gi].my) / this->scaley;
					for (const auto& mv : moves) {
						double ex = mv[0] * u.first + mv[1] * v.first;
						double ey = mv[0] * u.second + mv[1] * v.second;
						int a = this->groups[gi].la + mv[0];
						int b = this->groups[gi].lb + mv[1];
						if (std::hypot(dx - ex, dy - ey) < ptol and not taken(a, b)) {
							this->groups[hi].onlattice = true;
							this->groups[hi].la = a;
							this->groups[hi].lb = b;
							queue.push_back(hi);
							break;
						}
					}
				}
			}
			// refine the steps by least squares over the placed groups
			std::vector<double> la, lb, px, py;
			for (const auto& g : this->groups) {
				if (g.onlattice) {
					la.push_back(g.la);
					lb.push_back(g.lb);
					px.push_back(g.mx / this->scalex);
					py.push_back(g.my / this->scaley);
				}
			}
			double fx[3];
			double fy[3];
			if (la.size() >= 4 and FitPlane(la, lb, px, fx) and FitPlane(la, lb, py, fy)) {
				u = {fx[1], fy[1]};
				v = {fx[2], fy[2]};
			}
			this->lu = u;
			this->lv = v;
			this->latticeinfo.valid = la.size() >= 3;
			this->latticeinfo.ux = u.first * this->scalex;
			this->latticeinfo.uy = u.second * this->scaley;
			this->latticeinfo.vx = v.first * this->scalex;
			this->latticeinfo.vy = v.second * this->scaley;
			this->latticeinfo.ongroups = static_cast<int>(la.size());
			return this->latticeinfo.valid;
		}

		struct Site {
			int a = 0;
			int b = 0;
			double x = 0.0;
			double y = 0.0;
		};

		/// empty lattice sites next to placed groups, positioned from the placed groups within two
		/// steps (so a slowly changing lattice is followed), not on top of a group, inside the grid
		std::vector<Site> ProposeSites() const {
			std::vector<Site> sites;
			double ptol = 0.3 * std::min(std::hypot(this->lu.first, this->lu.second), std::hypot(this->lv.first, this->lv.second));
			auto occupied = [&](int a, int b) {
				for (const auto& g : this->groups) {
					if (g.onlattice and g.la == a and g.lb == b) {
						return true;
					}
				}
				for (const auto& s : sites) {
					if (s.a == a and s.b == b) {
						return true;
					}
				}
				return false;
			};
			const int moves[4][2] = {{1, 0}, {-1, 0}, {0, 1}, {0, -1}};
			double xhi = this->grid.x0 + this->grid.nx * this->grid.dx;
			double yhi = this->grid.y0 + this->grid.ny * this->grid.dy;
			for (const auto& g : this->groups) {
				if (not g.onlattice) {
					continue;
				}
				for (const auto& mv : moves) {
					int a = g.la + mv[0];
					int b = g.lb + mv[1];
					if (occupied(a, b)) {
						continue;
					}
					double sx = 0.0;
					double sy = 0.0;
					double sw = 0.0;
					for (const auto& h : this->groups) {
						if (not h.onlattice) {
							continue;
						}
						int d = std::abs(a - h.la) + std::abs(b - h.lb);
						if (d > 2) {
							continue;
						}
						double wt = 1.0 / d;
						sx += wt * (h.mx / this->scalex + (a - h.la) * this->lu.first + (b - h.lb) * this->lv.first);
						sy += wt * (h.my / this->scaley + (a - h.la) * this->lu.second + (b - h.lb) * this->lv.second);
						sw += wt;
					}
					Site s{a, b, sx / sw * this->scalex, sy / sw * this->scaley};
					bool near = false;
					for (const auto& h : this->groups) {
						if (std::hypot((h.mx - s.x) / this->scalex, (h.my - s.y) / this->scaley) < ptol) {
							near = true;
							break;
						}
					}
					Component c = this->FixedComponent(s.x, s.y, 1.0, -1);
					double hx = 2.0 * std::sqrt(c.cxx);
					double hy = 2.0 * std::sqrt(c.cyy);
					if (near or s.x - hx < this->grid.x0 or s.x + hx > xhi or s.y - hy < this->grid.y0 or s.y + hy > yhi) {
						continue;
					}
					sites.push_back(s);
				}
			}
			return sites;
		}

		/// the best significance for a group at a site, scanning +-0.4 blob scales around it
		LocalTest TestSite(Site& s) const {
			LocalTest best;
			double bx = s.x;
			double by = s.y;
			std::vector<bool> excluded(this->components.size(), false);
			for (int ix = -1; ix <= 1; ++ix) {
				for (int iy = -1; iy <= 1; ++iy) {
					double tx = s.x + 0.4 * ix * this->scalex;
					double ty = s.y + 0.4 * iy * this->scaley;
					auto r = this->LocalSignificance({this->FixedComponent(tx, ty, 1.0, -1)}, excluded);
					if (r.z > best.z) {
						best = r;
						bx = tx;
						by = ty;
					}
				}
			}
			s.x = bx;
			s.y = by;
			return best;
		}

		/// add groups at empty lattice sites that are significant, a few rounds since a new group
		/// opens new neighbouring sites
		void LatticeSearch() {
			this->latticeinfo = LatticeInfo();
			if (not this->params.lattice) {
				return;
			}
			bool any = false;
			for (int round = 0; round < this->params.latticerounds; ++round) {
				if (not this->EstimateLattice()) {
					break;
				}
				auto sites = this->ProposeSites();
				std::vector<std::pair<double, size_t>> order;
				for (size_t s = 0; s < sites.size(); ++s) {
					auto r = this->TestSite(sites[s]);
					++this->latticeinfo.tested;
					if (r.z >= this->params.latticesignificance and r.n >= 0.25 * this->params.mincounts) {
						order.emplace_back(r.z, s);
					}
				}
				std::sort(order.begin(), order.end(), [](const auto& l, const auto& r) { return l.first > r.first or (l.first == r.first and l.second < r.second); });
				int added = 0;
				double ptol = 0.3 * std::min(std::hypot(this->lu.first, this->lu.second), std::hypot(this->lv.first, this->lv.second));
				for (const auto& o : order) {
					if (this->params.maxgroups > 0 and static_cast<int>(this->groups.size()) >= this->params.maxgroups) {
						break;
					}
					Site s = sites[o.second];
					bool close = false;
					for (const auto& g : this->groups) {
						if (std::hypot((g.mx - s.x) / this->scalex, (g.my - s.y) / this->scaley) < ptol) {
							close = true;
							break;
						}
					}
					if (close) {
						continue;
					}
					// retest against the model including the groups added just before
					auto r = this->TestSite(s);
					if (r.z < this->params.latticesignificance or r.n < 0.25 * this->params.mincounts) {
						continue;
					}
					Group g;
					g.id = static_cast<int>(this->groups.size());
					g.fromlattice = true;
					g.trendshape = this->trend.valid;
					this->components.push_back(this->FixedComponent(s.x, s.y, r.n, g.id));
					g.components = {static_cast<int>(this->components.size()) - 1};
					this->Moments(g);
					this->groups.push_back(g);
					++added;
				}
				this->latticeinfo.added += added;
				if (added == 0) {
					break;
				}
				any = true;
				this->EM(this->params.additer);
				this->RebuildGroups();
			}
			if (any) {
				this->EM(this->params.maxiter);
				this->RebuildGroups();
			}
			int tested = this->latticeinfo.tested;
			int added = this->latticeinfo.added;
			this->EstimateLattice(); // lattice coordinates of the final groups
			this->latticeinfo.tested = tested;
			this->latticeinfo.added = added;
		}

		/// N sigma ellipse of the group, the same construction as GenPeakFit's uncertainty ellipse
		Polygon Ellipse(const Group& g, double nsigma) const {
			double tr = 0.5 * (g.cxx + g.cyy);
			double disc = std::sqrt(std::max(0.0, 0.25 * (g.cxx - g.cyy) * (g.cxx - g.cyy) + g.cxy * g.cxy));
			double l1 = tr + disc;
			double l2 = std::max(tr - disc, 0.0);
			double v1x = 1.0;
			double v1y = 0.0;
			if (std::abs(g.cxy) > 0.0) {
				double norm = std::hypot(l1 - g.cyy, g.cxy);
				v1x = (l1 - g.cyy) / norm;
				v1y = g.cxy / norm;
			} else if (g.cyy > g.cxx) {
				v1x = 0.0;
				v1y = 1.0;
			}
			double v2x = -v1y;
			double v2y = v1x;
			double a = nsigma * std::sqrt(l1);
			double b = nsigma * std::sqrt(l2);
			Polygon poly;
			int npts = std::max(this->params.npoints, 4);
			for (int ii = 0; ii < npts; ++ii) {
				double t = 2.0 * M_PI * static_cast<double>(ii) / static_cast<double>(npts - 1);
				poly.emplace_back(g.mx + a * v1x * std::cos(t) + b * v2x * std::sin(t), g.my + a * v1y * std::cos(t) + b * v2y * std::sin(t));
			}
			return poly;
		}

		/// largest N in [minsigma, maxsigma] whose ellipse has at least the purity target against the
		/// other groups and takes at most (1 - purity) of any other group's counts, from the model
		/// counts of the bins sorted by their distance in sigma
		double ChooseSigma(Group& g) const {
			double hx = this->params.maxsigma * g.SigmaX();
			double hy = this->params.maxsigma * g.SigmaY();
			Box b;
			b.i0 = std::max(0, static_cast<int>(std::floor((g.mx - hx - this->grid.x0) / this->grid.dx)));
			b.i1 = std::min(this->grid.nx, static_cast<int>(std::ceil((g.mx + hx - this->grid.x0) / this->grid.dx)) + 1);
			b.j0 = std::max(0, static_cast<int>(std::floor((g.my - hy - this->grid.y0) / this->grid.dy)));
			b.j1 = std::min(this->grid.ny, static_cast<int>(std::ceil((g.my + hy - this->grid.y0) / this->grid.dy)) + 1);
			// the other groups that reach into this box
			std::vector<int> others;
			for (const auto& o : this->groups) {
				if (o.id != g.id and o.box.i0 < b.i1 and b.i0 < o.box.i1 and o.box.j0 < b.j1 and b.j0 < o.box.j1) {
					others.push_back(o.id);
				}
			}
			double max2 = this->params.maxsigma * this->params.maxsigma;
			std::vector<std::pair<double, size_t>> order; // (d2, bin)
			for (int jj = b.j0; jj < b.j1; ++jj) {
				for (int ii = b.i0; ii < b.i1; ++ii) {
					double d2 = g.D2(this->grid.X(ii), this->grid.Y(jj));
					if (d2 <= max2) {
						order.emplace_back(d2, this->grid.Index(ii, jj));
					}
				}
			}
			std::sort(order.begin(), order.end());
			double mine = 0.0;
			std::vector<double> taken(others.size(), 0.0);
			double best = -1.0;
			for (const auto& entry : order) {
				int ii = static_cast<int>(entry.second % this->grid.nx);
				int jj = static_cast<int>(entry.second / this->grid.nx);
				mine += g.DensityAt(ii, jj);
				double all = mine;
				bool ok = true;
				for (size_t oo = 0; oo < others.size(); ++oo) {
					taken[oo] += this->groups[others[oo]].DensityAt(ii, jj);
					all += taken[oo];
					double total = this->groupgridsum[others[oo]];
					if (total > 0.0 and taken[oo] > (1.0 - this->params.purity) * total) {
						ok = false;
					}
				}
				if (not ok) {
					break; // taking more of a neighbour only gets worse with a larger ellipse
				}
				if (all > 0.0 and mine / all >= this->params.purity) {
					best = entry.first;
				}
			}
			if (order.empty() or best < 0.0 or std::sqrt(best) < this->params.minsigma) {
				g.purityreached = false;
				return this->params.minsigma;
			}
			// every bin up to maxsigma passed: the ellipse may use the full maxsigma
			if (best >= order.back().first) {
				return this->params.maxsigma;
			}
			return std::sqrt(best);
		}

		Polygon MakeCut(Group& g) const {
			g.purityreached = true;
			g.nsigma = this->params.sigma > 0.0 ? this->params.sigma : this->ChooseSigma(g);
			return this->Ellipse(g, g.nsigma);
		}
	};
} // namespace PIDClustering

#endif
