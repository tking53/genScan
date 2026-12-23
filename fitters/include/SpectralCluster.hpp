/// @file SpectralCluster.hpp
/// @brief ROOT independent spectral clustering of points in a few dimensions (clusters of any shape, no labels).
/// @details
///   1. The k nearest neighbours of every point (brute force, fine for some 10^4 points).
///   2. Noise : the given share of points with the largest distance to their k-th neighbour are noise (label 0) and
///      stay out of the graph, so thin bridges of sparse points don't join two clusters.
///   3. Graph : symmetric kNN graph (pieces smaller than min_share of the points are noise), weight exp(-d^2 / (s_i s_j)) with s_i the distance of point i to its 7th
///      neighbour (self tuning, Zelnik-Manor and Perona), normalised affinity D^-1/2 W D^-1/2.
///   4. The largest eigenvalues and eigenvectors of the affinity (Spectra). Without a given number of clusters it is
///      where the Laplacian eigenvalue 1 - lambda jumps by the largest ratio.
///   5. k-means (k-means++ start, restarts) on the row normalised eigenvectors (Ng, Jordan and Weiss).
///   The points should be scaled to comparable spreads before.
#ifndef __SPECTRALCLUSTER_HPP__
#define __SPECTRALCLUSTER_HPP__

#include <algorithm>
#include <cmath>
#include <limits>
#include <random>
#include <stdexcept>
#include <utility>
#include <vector>

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include <Spectra/MatOp/SparseSymMatProd.h>
#include <Spectra/SymEigsSolver.h>

class SpectralCluster {
	public:
		struct Result {
			std::vector<int> labels; ///< per point : 0 noise, 1 .. clusters
			std::vector<double> eigenvalues; ///< largest eigenvalues of the normalised affinity, descending
			int clusters; ///< number of clusters
			double noise_distance; ///< distance to the k-th neighbour above which a point is noise (infinity : no noise)
		};

		/// @param neighbours k of the kNN graph
		/// @param noise share of the points that are noise, in [0, 1)
		/// @param eigenvalues number of eigenvalues computed, the most clusters that can be found
		/// @param seed of the k-means starts
		/// @param min_share pieces of the graph with fewer points than this share (and than neighbours) are noise
		SpectralCluster(int neighbours, double noise, int eigenvalues, unsigned int seed, double min_share = 0.005)
			: neighbours(neighbours), noise(noise), eigenvalues(eigenvalues), seed(seed), min_share(min_share) {
			if (this->neighbours < 2 or this->noise < 0.0 or this->noise >= 1.0 or this->eigenvalues < 2) {
				throw std::invalid_argument("SpectralCluster needs neighbours >= 2, 0 <= noise < 1 and eigenvalues >= 2");
			}
		}

		/// @param points one row per point
		/// @param clusters number of clusters, 0 : from the largest eigengap
		Result Run(const Eigen::MatrixXd& points, int clusters = 0) const {
			const int npoints = static_cast<int>(points.rows());
			if (npoints < this->neighbours + 2) {
				throw std::invalid_argument("SpectralCluster needs more points than neighbours + 1");
			}
			Result result;
			std::vector<std::vector<int>> index;
			std::vector<std::vector<double>> distance;
			NearestNeighbours(points, this->neighbours, index, distance);

			// noise : the largest distances to the k-th neighbour
			std::vector<double> kth(npoints);
			for (int ii = 0; ii < npoints; ++ii) {
				kth[ii] = distance[ii].back();
			}
			result.noise_distance = std::numeric_limits<double>::infinity();
			if (this->noise > 0.0) {
				std::vector<double> sorted = kth;
				const size_t quantile = static_cast<size_t>((1.0 - this->noise) * (npoints - 1));
				std::nth_element(sorted.begin(), sorted.begin() + quantile, sorted.end());
				result.noise_distance = sorted[quantile];
			}
			std::vector<int> node(npoints, -1);
			int nodes = 0;
			for (int ii = 0; ii < npoints; ++ii) {
				if (kth[ii] <= result.noise_distance) {
					node[ii] = nodes++;
				}
			}

			// kNN graph between the points that aren't noise, self tuning scale
			const int scale_neighbour = std::min(7, this->neighbours) - 1;
			std::vector<Eigen::Triplet<double>> triplets;
			triplets.reserve(2 * static_cast<size_t>(nodes) * this->neighbours);
			for (int ii = 0; ii < npoints; ++ii) {
				if (node[ii] < 0) {
					continue;
				}
				const double scale_i = std::max(distance[ii][scale_neighbour], 1.0e-12);
				for (int jj = 0; jj < this->neighbours; ++jj) {
					const int other = index[ii][jj];
					if (node[other] < 0) {
						continue;
					}
					const double scale_j = std::max(distance[other][scale_neighbour], 1.0e-12);
					const double weight = std::exp(-distance[ii][jj] * distance[ii][jj] / (scale_i * scale_j));
					triplets.emplace_back(node[ii], node[other], weight);
					triplets.emplace_back(node[other], node[ii], weight);
				}
			}
			Eigen::SparseMatrix<double> graph(nodes, nodes);
			graph.setFromTriplets(triplets.begin(), triplets.end(), [](const double& first, const double& second) {
				return std::max(first, second);
			});

			// pieces of the graph smaller than the smallest cluster are noise : a few isolated points would otherwise
			// take a whole eigenvector and a cluster
			std::vector<int> component(nodes, -1);
			std::vector<int> component_size;
			for (int start = 0; start < nodes; ++start) {
				if (component[start] >= 0) {
					continue;
				}
				const int id = static_cast<int>(component_size.size());
				component_size.push_back(0);
				std::vector<int> stack = {start};
				component[start] = id;
				while (not stack.empty()) {
					const int current = stack.back();
					stack.pop_back();
					++component_size[id];
					for (Eigen::SparseMatrix<double>::InnerIterator it(graph, current); it; ++it) {
						if (component[it.row()] < 0) {
							component[it.row()] = id;
							stack.push_back(static_cast<int>(it.row()));
						}
					}
				}
			}
			const int smallest = std::max(this->neighbours, static_cast<int>(this->min_share * nodes));
			std::vector<int> kept_node(nodes, -1);
			int kept = 0;
			for (int ii = 0; ii < nodes; ++ii) {
				if (component_size[component[ii]] >= smallest) {
					kept_node[ii] = kept++;
				}
			}
			for (int ii = 0; ii < npoints; ++ii) {
				if (node[ii] >= 0) {
					node[ii] = kept_node[node[ii]];
				}
			}
			std::vector<Eigen::Triplet<double>> kept_triplets;
			kept_triplets.reserve(triplets.size());
			for (const auto& triplet : triplets) {
				if (kept_node[triplet.row()] >= 0 and kept_node[triplet.col()] >= 0) {
					kept_triplets.emplace_back(kept_node[triplet.row()], kept_node[triplet.col()], triplet.value());
				}
			}
			nodes = kept;
			if (nodes < this->eigenvalues + 3) {
				throw std::runtime_error("SpectralCluster : too few connected points");
			}
			Eigen::SparseMatrix<double> affinity(nodes, nodes);
			affinity.setFromTriplets(kept_triplets.begin(), kept_triplets.end(), [](const double& first, const double& second) {
				return std::max(first, second);
			});
			const Eigen::VectorXd degree = affinity * Eigen::VectorXd::Ones(nodes);
			Eigen::VectorXd inverse_root(nodes);
			for (int ii = 0; ii < nodes; ++ii) {
				inverse_root[ii] = degree[ii] > 0.0 ? 1.0 / std::sqrt(degree[ii]) : 0.0;
			}
			for (int outer = 0; outer < affinity.outerSize(); ++outer) {
				for (Eigen::SparseMatrix<double>::InnerIterator it(affinity, outer); it; ++it) {
					it.valueRef() *= inverse_root[it.row()] * inverse_root[it.col()];
				}
			}

			// largest eigenvalues of the normalised affinity
			const int nev = std::min(this->eigenvalues, nodes - 2);
			const int ncv = std::min(nodes, std::max(2 * nev + 1, 30));
			Spectra::SparseSymMatProd<double> product(affinity);
			Spectra::SymEigsSolver<Spectra::SparseSymMatProd<double>> solver(product, nev, ncv);
			solver.init();
			solver.compute(Spectra::SortRule::LargestAlge, 2000, 1.0e-10);
			if (solver.info() != Spectra::CompInfo::Successful) {
				throw std::runtime_error("SpectralCluster : the eigenvalues didn't converge");
			}
			const Eigen::VectorXd values = solver.eigenvalues();
			const Eigen::MatrixXd vectors = solver.eigenvectors();
			result.eigenvalues.assign(values.data(), values.data() + values.size());

			// number of clusters : the largest ratio between consecutive Laplacian eigenvalues 1 - lambda (an absolute gap
			// misleads for elongated clusters, whose own smooth modes come close to 1 one after the other)
			int count = clusters;
			if (count <= 0) {
				double gap = -1.0;
				for (int kk = 2; kk < nev; ++kk) {
					const double ratio = (1.0 - values[kk]) / std::max(1.0 - values[kk - 1], 1.0e-9);
					if (ratio > gap) {
						gap = ratio;
						count = kk;
					}
				}
			}
			if (count < 1 or count > nev) {
				throw std::invalid_argument("SpectralCluster : the number of clusters must be between 1 and the eigenvalues computed");
			}
			result.clusters = count;

			Eigen::MatrixXd embedding = vectors.leftCols(count);
			for (int ii = 0; ii < nodes; ++ii) {
				const double norm = embedding.row(ii).norm();
				if (norm > 0.0) {
					embedding.row(ii) /= norm;
				}
			}
			std::mt19937_64 generator(this->seed);
			const std::vector<int> groups = KMeans(embedding, count, 10, generator);

			result.labels.assign(npoints, 0);
			for (int ii = 0; ii < npoints; ++ii) {
				if (node[ii] >= 0 and degree[node[ii]] > 0.0) {
					result.labels[ii] = groups[node[ii]] + 1;
				}
			}
			return result;
		}

		/// k nearest neighbours of every point (itself excluded), sorted by distance
		static void NearestNeighbours(const Eigen::MatrixXd& points, int k, std::vector<std::vector<int>>& index, std::vector<std::vector<double>>& distance) {
			const int npoints = static_cast<int>(points.rows());
			index.assign(npoints, std::vector<int>(k));
			distance.assign(npoints, std::vector<double>(k));
			std::vector<std::pair<double, int>> candidates(npoints - 1);
			for (int ii = 0; ii < npoints; ++ii) {
				int filled = 0;
				for (int jj = 0; jj < npoints; ++jj) {
					if (jj != ii) {
						candidates[filled++] = {(points.row(ii) - points.row(jj)).squaredNorm(), jj};
					}
				}
				std::partial_sort(candidates.begin(), candidates.begin() + k, candidates.end());
				for (int jj = 0; jj < k; ++jj) {
					index[ii][jj] = candidates[jj].second;
					distance[ii][jj] = std::sqrt(candidates[jj].first);
				}
			}
		}

		/// k-means with k-means++ starts, the best of restarts (smallest sum of squared distances), labels 0 .. k - 1
		static std::vector<int> KMeans(const Eigen::MatrixXd& points, int k, int restarts, std::mt19937_64& generator) {
			const int npoints = static_cast<int>(points.rows());
			std::vector<int> best(npoints, 0);
			double best_cost = std::numeric_limits<double>::infinity();
			std::uniform_int_distribution<int> first_center(0, npoints - 1);
			for (int restart = 0; restart < restarts; ++restart) {
				Eigen::MatrixXd centers(k, points.cols());
				centers.row(0) = points.row(first_center(generator));
				std::vector<double> nearest(npoints, std::numeric_limits<double>::infinity());
				for (int cc = 1; cc < k; ++cc) {
					for (int ii = 0; ii < npoints; ++ii) {
						nearest[ii] = std::min(nearest[ii], (points.row(ii) - centers.row(cc - 1)).squaredNorm());
					}
					std::discrete_distribution<int> pick(nearest.begin(), nearest.end());
					centers.row(cc) = points.row(pick(generator));
				}
				std::vector<int> labels(npoints, -1);
				double cost = 0.0;
				for (int iteration = 0; iteration < 300; ++iteration) {
					bool changed = false;
					cost = 0.0;
					for (int ii = 0; ii < npoints; ++ii) {
						int closest = 0;
						double closest_distance = std::numeric_limits<double>::infinity();
						for (int cc = 0; cc < k; ++cc) {
							const double value = (points.row(ii) - centers.row(cc)).squaredNorm();
							if (value < closest_distance) {
								closest_distance = value;
								closest = cc;
							}
						}
						cost += closest_distance;
						if (labels[ii] != closest) {
							labels[ii] = closest;
							changed = true;
						}
					}
					if (not changed) {
						break;
					}
					Eigen::MatrixXd sums = Eigen::MatrixXd::Zero(k, points.cols());
					std::vector<int> counts(k, 0);
					for (int ii = 0; ii < npoints; ++ii) {
						sums.row(labels[ii]) += points.row(ii);
						++counts[labels[ii]];
					}
					for (int cc = 0; cc < k; ++cc) {
						if (counts[cc] > 0) {
							centers.row(cc) = sums.row(cc) / counts[cc];
						}
					}
				}
				if (cost < best_cost) {
					best_cost = cost;
					best = labels;
				}
			}
			return best;
		}

	private:
		int neighbours;
		double noise;
		int eigenvalues;
		unsigned int seed;
		double min_share;
};

#endif
