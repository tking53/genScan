// Two concentric rings with a few noise points : k-means on the points can't separate them, spectral clustering must.
// Written by Claude.
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <random>

#include "SpectralCluster.hpp"

int main() {
	std::mt19937_64 generator(7);
	std::normal_distribution<double> spread(0.0, 0.05);
	std::uniform_real_distribution<double> angle(0.0, 2.0 * M_PI);
	std::uniform_real_distribution<double> box(-3.0, 3.0);
	const int per_ring = 600;
	const int noise_points = 20;
	Eigen::MatrixXd points(2 * per_ring + noise_points, 2);
	for (int ii = 0; ii < 2 * per_ring; ++ii) {
		const double radius = ii < per_ring ? 1.0 : 2.5;
		const double phi = angle(generator);
		points(ii, 0) = (radius + spread(generator)) * std::cos(phi);
		points(ii, 1) = (radius + spread(generator)) * std::sin(phi);
	}
	for (int ii = 2 * per_ring; ii < 2 * per_ring + noise_points; ++ii) {
		points(ii, 0) = box(generator);
		points(ii, 1) = box(generator);
	}

	int failures = 0;
	const SpectralCluster clustering(15, 0.02, 8, 11);
	for (const int requested : {2, 0}) {
		const auto result = clustering.Run(points, requested);
		if (result.clusters != 2) {
			std::cerr << "requested " << requested << " clusters : found " << result.clusters << ", expected 2, eigenvalues";
			for (const auto& value : result.eigenvalues) {
				std::cerr << " " << value;
			}
			std::cerr << std::endl;
			++failures;
			continue;
		}
		// every ring must be (almost) one label, the two rings different labels
		int inner[3] = {0, 0, 0};
		int outer[3] = {0, 0, 0};
		for (int ii = 0; ii < 2 * per_ring; ++ii) {
			(ii < per_ring ? inner : outer)[result.labels[ii]]++;
		}
		const int inner_label = inner[1] > inner[2] ? 1 : 2;
		const int outer_label = outer[1] > outer[2] ? 1 : 2;
		const double inner_purity = static_cast<double>(inner[inner_label]) / per_ring;
		const double outer_purity = static_cast<double>(outer[outer_label]) / per_ring;
		if (inner_label == outer_label or inner_purity < 0.95 or outer_purity < 0.95) {
			std::cerr << "requested " << requested << " clusters : inner ring " << inner_purity << " in label " << inner_label << ", outer ring " << outer_purity << " in label " << outer_label << std::endl;
			++failures;
		}
	}
	if (failures == 0) {
		std::cout << "SpectralCluster : ok" << std::endl;
	}
	return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
