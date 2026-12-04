// MDTools
//     Copyright (C)  2025  Pablo Galaviz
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
// Created by galavizp on 5/06/2025.
//

#include "mainRadialDistributionHistogram.h"
#include "trajectoryReader.h"
#include "logger.h"
#include <boost/histogram.hpp>

namespace mdtools {

    void mainRadialDistributionHistogram(const radial_distribution_histogram_options_t &radial_distribution_histogram,
                                         const io_options_t &io_options, simulation_options_t simulation_options) {

        auto trajectory = trajectoryReader(io_options.trajectory_input_file, io_options.coordinates_input_file).get(
                simulation_options.time_step, simulation_options.start_iteration, simulation_options.delta_iteration,
                simulation_options.end_iteration);

        if (trajectory.empty()) {
            LOGGER.error << "RadialDistributionHistogram failed" << std::endl;
            return;
        }

        auto number_of_frames = trajectory.number_of_frames();
        const auto number_of_atoms = trajectory.number_of_atoms();
        LOGGER.info << "Reading done. Number of frames: " << number_of_frames << std::endl;

        std::map<int, boost::histogram::histogram<std::tuple<boost::histogram::axis::regular<double>>>> histograms{};

        auto center = str2center[radial_distribution_histogram.center];
        double total_mass = 0.0;
        for (const int atom_type: trajectory.atom_type) {
            if (histograms.find(atom_type) == histograms.end()) {
                histograms[atom_type] = boost::histogram::make_histogram(
                        boost::histogram::axis::regular<>(radial_distribution_histogram.size,
                                                          radial_distribution_histogram.start,
                                                          radial_distribution_histogram.stop, "r"));
            }
            if (simulation_options.mass_map.find(atom_type) == simulation_options.mass_map.end()) {
                LOGGER.error << "Unknown atom type:" << atom_type << ". Define mass in simulation.atom_mass"
                             << std::endl;
                std::throw_with_nested(std::runtime_error("Fatal error"));
            }

            total_mass += simulation_options.mass_map[atom_type];
        }

        double cx, cy, cz;
        for (int iteration = 0; iteration < number_of_frames; iteration++) {

            if (center == center_t::ORIGIN) {
                const box_t &box = trajectory.box[iteration];
                cx = box.center(X);
                cy = box.center(Y);
                cz = box.center(Z);
            } else {
                cx = 0;
                cy = 0;
                cz = 0;
                for (std::size_t atom = 0; atom < number_of_atoms; atom++) {
                    auto mass = simulation_options.mass_map[trajectory.atom_type[atom]];
                    cx += mass * trajectory.position(X, atom, iteration);
                    cy += mass * trajectory.position(Y, atom, iteration);
                    cz += mass * trajectory.position(Z, atom, iteration);
                }
                cx /= total_mass;
                cy /= total_mass;
                cz /= total_mass;
            }

            for (std::size_t atom = 0; atom < number_of_atoms; atom++) {
                auto x = trajectory.position(X, atom, iteration) - cx;
                auto y = trajectory.position(Y, atom, iteration) - cy;
                auto z = trajectory.position(Z, atom, iteration) - cz;
                auto r = sqrt(x * x + y * y + z * z);
                histograms[trajectory.atom_type[atom]](r);
            }
        }

        for (auto item: histograms) {
            std::ofstream file;
            file.open(io_options.output_path + "/hist_" + std::to_string(item.first) + ".csv", std::ios_base::out);
            for (auto &&x: indexed(item.second, boost::histogram::coverage::all)) {
                file << 0.5 * (x.bin().lower() + x.bin().upper()) << "," << *x << std::endl;
            }
            file.close();
        }
    }

} // mdtools