// MDTools
//     Copyright (C)  2024  Pablo Galaviz
//
//     This program is free software: you can redistribute it and/or modify
//     it under the terms of the GNU General Public License as published by
//     the Free Software Foundation, either version 3 of the License, or
//     (at your option) any later version.
//
//     This program is distributed in the hope that it will be useful,
//     but WITHOUT ANY WARRANTY; without even the implied warranty of
//     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//     GNU General Public License for more details.
//
//     You should have received a copy of the GNU General Public License
//     along with this program.  If not, see <https://www.gnu.org/licenses/>.

//
// Created by galavizp on 12/12/2024.
//

#include "mainPairDistributionHistogram.h"
#include "trajectoryReader.h"
#include "logger.h"
#include <string>
#include <boost/histogram.hpp>

namespace mdtools {

    void mainPairDistributionHistogram(const pair_distribution_histogram_options_t &pair_distribution_histogram,
                                       const io_options_t &io_options, simulation_options_t simulation_options) {

        auto trajectory = trajectoryReader(io_options.trajectory_input_file, io_options.coordinates_input_file).get(
                simulation_options.time_step, simulation_options.start_iteration, simulation_options.delta_iteration,
                simulation_options.end_iteration);

        if (trajectory.empty()) {
            LOGGER.error << "PairDistributionHistogram failed" << std::endl;
            return;
        }

        auto number_of_frames = trajectory.number_of_frames();
        LOGGER.info << "Reading done. Number of frames: " << number_of_frames << std::endl;
        auto number_of_atoms = trajectory.number_of_atoms();

        using histogram_t = boost::histogram::histogram<std::tuple<boost::histogram::axis::regular<double>>>;
        auto make_pair_histogram = [&pair_distribution_histogram]() {
            return boost::histogram::make_histogram(
                    boost::histogram::axis::regular<>(pair_distribution_histogram.size,
                                                      pair_distribution_histogram.start,
                                                      pair_distribution_histogram.stop, "r"));
        };

        // Each thread fills private histograms (keyed by the type pair), merged at the end. Bin counts
        // are integers, so the merged result does not depend on thread scheduling.
        std::map<std::string, histogram_t> histograms{};
        const auto n_atoms = static_cast<long>(number_of_atoms);

#pragma omp parallel
        {
            std::map<std::pair<int, int>, histogram_t> local{};

#pragma omp for schedule(dynamic, 64)
            for (long i = 0; i < n_atoms - 1; ++i) {
                const int type_i = trajectory.atom_type[i];
                const double xi = trajectory.mean_position(X, i);
                const double yi = trajectory.mean_position(Y, i);
                const double zi = trajectory.mean_position(Z, i);
                for (long j = i + 1; j < n_atoms; ++j) {
                    const int type_j = trajectory.atom_type[j];

                    // A histogram (and output file) exists for every type pair found, but only
                    // same-type pairs are counted.
                    auto histogram_iter = local.find({type_i, type_j});
                    if (histogram_iter == local.end()) {
                        histogram_iter = local.emplace(std::make_pair(type_i, type_j), make_pair_histogram()).first;
                    }

                    if (type_i != type_j) { continue; }

                    double x = xi - trajectory.mean_position(X, j);
                    double y = yi - trajectory.mean_position(Y, j);
                    double z = zi - trajectory.mean_position(Z, j);
                    histogram_iter->second(sqrt(x * x + y * y + z * z));
                }
            }

#pragma omp critical
            for (auto &item: local) {
                const std::string key = std::to_string(item.first.first) + "_" + std::to_string(item.first.second);
                auto merged = histograms.find(key);
                if (merged == histograms.end()) {
                    histograms.emplace(key, std::move(item.second));
                } else {
                    merged->second += item.second;
                }
            }
        }

        for (auto item: histograms) {
            std::ofstream file;
            file.open(io_options.output_path + "/hist_" + item.first + ".csv", std::ios_base::out);
            for (auto &&x: indexed(item.second, boost::histogram::coverage::all)) {
                file << 0.5 * (x.bin().lower() + x.bin().upper()) << "," << *x << std::endl;
            }
            file.close();
        }
    }

} // mdtools