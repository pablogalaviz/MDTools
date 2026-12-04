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

#include "mainAxialDistributionHistogram.h"
#include "trajectoryReader.h"
#include "logger.h"
#include <boost/histogram.hpp>

namespace mdtools {

    void mainAxialDistributionHistogram(const axial_distribution_histogram_options_t &axial_distribution_histogram,
                                        const io_options_t &io_options, simulation_options_t simulation_options) {

        auto trajectory = trajectoryReader(io_options.trajectory_input_file, io_options.coordinates_input_file).get(
                simulation_options.time_step, simulation_options.start_iteration, simulation_options.delta_iteration,
                simulation_options.end_iteration);

        if (trajectory.empty()) {
            LOGGER.error << "AxialDistributionHistogram failed: empty trajectory" << std::endl;
            return;
        }

        const auto n = trajectory.number_of_frames();
        LOGGER.info << "Reading done. Number of frames: " << n << std::endl;

        std::map<int, boost::histogram::histogram<std::tuple<boost::histogram::axis::regular<double>>>> histograms{};

        auto axis = str2axis[axial_distribution_histogram.axis];
        for (std::size_t atom = 0; atom < trajectory.number_of_atoms(); atom++) {
            const int atom_type = trajectory.atom_type[atom];
            if (histograms.find(atom_type) == histograms.end()) {
                histograms[atom_type] = boost::histogram::make_histogram(
                        boost::histogram::axis::regular<>(axial_distribution_histogram.size,
                                                          axial_distribution_histogram.start,
                                                          axial_distribution_histogram.stop, "r"));
            }
            for (std::size_t i = 0; i < n; i++) {
                const box_t &box = trajectory.box[i];
                auto cx = box.center(X);
                auto cy = box.center(Y);
                auto cz = box.center(Z);
                auto x = axis == axis_t::X ? 0 : trajectory.position(X, atom, i) - cx;
                auto y = axis == axis_t::Y ? 0 : trajectory.position(Y, atom, i) - cy;
                auto z = axis == axis_t::Z ? 0 : trajectory.position(Z, atom, i) - cz;
                auto r = sqrt(x * x + y * y + z * z);
                if (atom_type == 1 && r < 1.95) {
                    LOGGER.debug << r << "," << x << "," << y << "," << z << std::endl;
                }

                histograms[atom_type](r);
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