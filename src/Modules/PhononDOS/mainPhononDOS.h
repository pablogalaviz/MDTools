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
// Created by Pablo Galaviz on 8/4/2024.
//

#ifndef MDTOOLS_MAINPHONONDOS_H
#define MDTOOLS_MAINPHONONDOS_H

#include "parameters.h"
#include "trajectoryReader.h"
#include <limits>
#include <string>
#include <vector>

namespace mdtools {

    inline void save_csv(std::pair<std::vector<double>,std::vector<double>> data,const std::string& file_name,const io_options_t& io_options,std::string x_label="x",std::string y_label="y" ) {

        size_t n_rows=std::min(data.first.size(),data.second.size());

        std::ofstream file;
        file.open(io_options.output_path + "/"+file_name+".csv", std::ios::out);
        file << x_label <<"," << y_label <<std::endl;
        for (int i = 0; i < n_rows; i++) {
            file << data.first[i] << "," << data.second[i] << std::endl;
        }
        file.close();

    }



    // Writes columns of equal length as CSV with full double precision.
    inline void save_table(const std::vector<std::string> &header, const std::vector<std::vector<double>> &columns,
                           const std::string &file_name, const io_options_t &io_options) {
        std::ofstream file(io_options.output_path + "/" + file_name + ".csv", std::ios::out);
        file.precision(std::numeric_limits<double>::max_digits10);
        for (std::size_t c = 0; c < header.size(); ++c) { file << (c ? "," : "") << header[c]; }
        file << '\n';
        const std::size_t n_rows = columns.empty() ? 0 : columns[0].size();
        for (std::size_t r = 0; r < n_rows; ++r) {
            for (std::size_t c = 0; c < columns.size(); ++c) { file << (c ? "," : "") << columns[c][r]; }
            file << '\n';
        }
    }

    // Result of the per-atom VDOS analysis. All spectra share the frequency grid `omega`.
    struct atomic_vdos_t {
        std::vector<double> omega;                      // angular frequency (rad / time unit of dt)
        std::valarray<double> vacf;                     // VACF averaged over all atoms (same as calculate_vacf)
        std::vector<int> species;                       // atom type of each partial VDOS
        std::vector<std::size_t> species_count;         // atoms contributing to each partial VDOS
        std::vector<std::vector<double>> species_vdos;  // [species][omega], unit area
        std::vector<double> sum_vdos;                   // sum_i g_i(omega) over contributing atoms
        std::vector<double> sum_vdos_squared;           // sum_i g_i(omega)^2 over contributing atoms
        std::size_t n_atoms = 0;                        // contributing atoms
        std::size_t n_skipped = 0;                      // included atoms skipped because their VACF(0) is zero
    };

    // Per-atom VDOS g_i(omega), each normalised to unit area, computed in parallel and reduced on the fly.
    // Atoms with include[i] == false only contribute to `vacf`.
    atomic_vdos_t calculate_atomic_vdos(const trajectory_t &trajectory, const std::vector<bool> &include,
                                        std::size_t n_max, std::size_t pad = 4);

    // Phonon participation ratio PPR(omega) = (sum_i g_i)^2 / (N sum_i g_i^2).
    std::vector<double> calculate_ppr(const atomic_vdos_t &atomic_vdos);

    // Total VDOS = sum_s c_s w_s g_s / sum_s c_s w_s, with c_s the concentration of species s.
    std::vector<double> calculate_total_vdos(const atomic_vdos_t &atomic_vdos, const std::vector<double> &species_weight);

    std::valarray<double> calculate_vacf(const trajectory_t &trajectory);

    std::valarray<double> calculate_vacf_direct(const trajectory_t &trajectory);

    std::pair<std::vector<double>,std::vector<double>> calculate_vdos(const std::valarray<double> &vacf, double dt,
                   std::size_t n_max, std::size_t pad,
                   bool normalize);

    void mainPhononDOS(phonon_dos_options_t phonon_dos_options,
                       const io_options_t& io_options,
                       const simulation_options_t& simulation_options
                       );
}


#endif //MDTOOLS_MAINPHONONDOS_H
