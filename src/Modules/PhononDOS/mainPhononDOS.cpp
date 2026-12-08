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


#include <fftw3.h>
#include <omp.h>
#include <cmath>
#include <map>
#include <stdexcept>
#include "mainPhononDOS.h"
#include "logger.h"
#include "io.h"

namespace mdtools {
    std::valarray<double> calculate_vacf(const trajectory_t &trajectory) {
        const std::size_t n_particles = trajectory.number_of_atoms();
        const std::size_t n_frames = trajectory.number_of_frames();
        const std::size_t fft_in_size = 2 * n_frames; // padded length (>= 2n-1)
        const std::size_t fft_out_size = fft_in_size / 2 + 1; // r2c output length

        double *in = fftw_alloc_real(fft_in_size);
        fftw_complex *out = fftw_alloc_complex(fft_out_size);
        if (!in || !out) throw std::bad_alloc();

        // Create plans BEFORE filling the data (FFTW_MEASURE overwrites the arrays).
        fftw_plan fwd = fftw_plan_dft_r2c_1d(static_cast<int>(fft_in_size), in, out, FFTW_MEASURE);
        fftw_plan bwd = fftw_plan_dft_c2r_1d(static_cast<int>(fft_in_size), out, in, FFTW_MEASURE);

        std::vector<double> power(fft_out_size, 0.0); // accumulated |X(k)|^2

        for (std::size_t p = 0; p < n_particles; ++p) {
            for (int dim = 0; dim < 3; ++dim) {
                const double *v = trajectory.velocity_series(dim, p);
                std::copy(v, v + n_frames, in);
                for (std::size_t t = n_frames; t < fft_in_size; ++t) in[t] = 0.0; // zero padding
                fftw_execute(fwd);
                for (std::size_t k = 0; k < fft_out_size; ++k)
                    power[k] += out[k][0] * out[k][0] + out[k][1] * out[k][1];
            }
        }

        // One inverse transform for everything
        for (std::size_t k = 0; k < fft_out_size; ++k) {
            out[k][0] = power[k];
            out[k][1] = 0.0;
        }
        fftw_execute(bwd); // note: c2r destroys its input; fine here

        std::valarray<double> vaf(0.0, n_frames);
        const double scale = 1.0 / (static_cast<double>(fft_in_size) * n_particles);
        for (std::size_t lag = 0; lag < n_frames; ++lag)
            vaf[lag] = in[lag] * scale / static_cast<double>(n_frames - lag);

        fftw_destroy_plan(fwd);
        fftw_destroy_plan(bwd);
        fftw_free(in);
        fftw_free(out);

        return vaf;
    }

    std::valarray<double> calculate_vacf_direct(const trajectory_t &trajectory) {
        const std::size_t n_particles = trajectory.number_of_atoms();
        const std::size_t n_frames = trajectory.number_of_frames();

        const double inorm = 1.0 / static_cast<double>(n_particles);

        std::valarray<double> vaf(0.0, n_frames);

        for (std::size_t p = 0; p < n_particles; ++p) {
            const double *vx = trajectory.velocity_series(X, p);
            const double *vy = trajectory.velocity_series(Y, p);
            const double *vz = trajectory.velocity_series(Z, p);
            for (std::size_t i = 0; i < n_frames; ++i) {
                // time origin
                const double vxi = vx[i];
                const double vyi = vy[i];
                const double vzi = vz[i];
                for (std::size_t j = i; j < n_frames; ++j) {
                    // later time
                    vaf[j - i] += vxi * vx[j]
                            + vyi * vy[j]
                            + vzi * vz[j];
                }
            }
        }

        for (std::size_t lag = 0; lag < n_frames; ++lag)
            vaf[lag] *= inorm / static_cast<double>(n_frames - lag);

        // Optional: normalized VACF so that C(0) = 1
        //vaf /= vaf[0];

        return vaf;
    }


    namespace {
        // hbar in meV fs: E [meV] = hbar * omega [rad/fs]
        constexpr double hbar_meV_fs = 658.2119569;

        // Windowed DCT-I that turns a VACF into a VDOS. One plan is shared by all threads; apply() uses
        // FFTW's new-array execute, which is thread safe, on caller-owned buffers from fftw_alloc_real.
        class vdos_transform_t {
        public:
            vdos_transform_t(std::size_t n_max, std::size_t pad, double dt)
                    : n_max_(n_max), size_(pad * (n_max - 1) + 1), dt_(dt), window_(n_max) {
                if (n_max < 2) { throw std::invalid_argument("VDOS needs at least two VACF points"); }
                // Hann half-window: smooth truncation, removes sinc ringing
                for (std::size_t j = 0; j < n_max_; ++j) {
                    const double x = static_cast<double>(j) / (n_max_ - 1);
                    window_[j] = std::cos(0.5 * M_PI * x);
                }
                double *in = fftw_alloc_real(size_);
                double *out = fftw_alloc_real(size_);
                if (!in || !out) { throw std::bad_alloc(); }
                plan_ = fftw_plan_r2r_1d(static_cast<int>(size_), in, out, FFTW_REDFT00, FFTW_ESTIMATE);
                fftw_free(in);
                fftw_free(out);
            }

            ~vdos_transform_t() { fftw_destroy_plan(plan_); }
            vdos_transform_t(const vdos_transform_t &) = delete;
            vdos_transform_t &operator=(const vdos_transform_t &) = delete;

            std::size_t size() const { return size_; }

            double omega(std::size_t k) const { return M_PI * k / ((size_ - 1) * dt_); } // rad / time unit

            // vdos[k] = (2/pi) * dt/2 * DCT[vacf * window^2][k] / c0, so that its integral over omega is
            // vacf[0] / c0. `in` and `vdos` must hold size() values.
            void apply(const double *vacf, double c0, double *in, double *vdos) const {
                for (std::size_t j = 0; j < size_; ++j) in[j] = 0.0;
                for (std::size_t j = 0; j < n_max_; ++j) in[j] = vacf[j] * window_[j] * window_[j];
                fftw_execute_r2r(plan_, in, vdos);
                for (std::size_t k = 0; k < size_; ++k) vdos[k] = (2.0 / M_PI) * (0.5 * dt_ * vdos[k]) / c0;
            }

        private:
            std::size_t n_max_;
            std::size_t size_;
            double dt_;
            std::vector<double> window_;
            fftw_plan plan_ = nullptr;
        };
    }


    std::pair<std::vector<double>,std::vector<double>> calculate_vdos(const std::valarray<double> &vacf, double dt,
                       std::size_t n_max, std::size_t pad = 4,
                       bool normalize = true)
    {
        n_max = std::min(n_max, vacf.size());
        const vdos_transform_t transform(n_max, pad, dt);
        const std::size_t N = transform.size();

        double *in  = fftw_alloc_real(N);
        double *out = fftw_alloc_real(N);
        transform.apply(&vacf[0], normalize ? vacf[0] : 1.0, in, out);

        std::pair<std::vector<double>,std::vector<double>> result;
        result.first.resize(N);
        result.second.assign(out, out + N);
        for (std::size_t k = 0; k < N; ++k) result.first[k] = transform.omega(k);

        fftw_free(in);
        fftw_free(out);
        return result;
    }


    atomic_vdos_t calculate_atomic_vdos(const trajectory_t &trajectory, const std::vector<bool> &include,
                                        std::size_t n_max, std::size_t pad) {
        const std::size_t n_atoms = trajectory.number_of_atoms();
        const std::size_t n_frames = trajectory.number_of_frames();
        const std::size_t fft_in_size = 2 * n_frames;          // zero padded length (>= 2n-1)
        const std::size_t fft_out_size = fft_in_size / 2 + 1;  // r2c output length
        const double fft_scale = 1.0 / static_cast<double>(fft_in_size);

        const vdos_transform_t transform(std::min(n_max, n_frames), pad, trajectory.dt);
        const std::size_t n_omega = transform.size();

        atomic_vdos_t result;

        // Species of the included atoms, in increasing atom type order.
        std::map<int, std::size_t> species_index;
        for (std::size_t a = 0; a < n_atoms; ++a) {
            if (include[a]) { species_index.emplace(trajectory.atom_type[a], 0); }
        }
        for (auto &item: species_index) {
            item.second = result.species.size();
            result.species.push_back(item.first);
        }
        const std::size_t n_species = result.species.size();
        std::vector<long> atom_species(n_atoms, -1);
        for (std::size_t a = 0; a < n_atoms; ++a) {
            if (include[a]) { atom_species[a] = static_cast<long>(species_index[trajectory.atom_type[a]]); }
        }

        // Plans are created once (FFTW planning is not thread safe) and executed by every thread on its own
        // buffers. fftw_alloc guarantees the same alignment for all buffers, as new-array execution requires.
        fftw_plan forward, backward;
        {
            double *in = fftw_alloc_real(fft_in_size);
            fftw_complex *out = fftw_alloc_complex(fft_out_size);
            if (!in || !out) { throw std::bad_alloc(); }
            forward = fftw_plan_dft_r2c_1d(static_cast<int>(fft_in_size), in, out, FFTW_MEASURE);
            backward = fftw_plan_dft_c2r_1d(static_cast<int>(fft_in_size), out, in, FFTW_MEASURE);
            fftw_free(in);
            fftw_free(out);
        }

        // Per-thread accumulators, reduced in thread order after the parallel region so that the result
        // is reproducible for a given number of threads.
        struct accumulator_t {
            std::vector<double> vacf, species_vdos, sum_squared;
            std::vector<std::size_t> species_count;
            std::size_t skipped = 0;
        };
        std::vector<accumulator_t> accumulators(static_cast<std::size_t>(omp_get_max_threads()));

#pragma omp parallel
        {
            accumulator_t &acc = accumulators[static_cast<std::size_t>(omp_get_thread_num())];
            acc.vacf.assign(n_frames, 0.0);
            acc.species_vdos.assign(n_species * n_omega, 0.0);
            acc.sum_squared.assign(n_omega, 0.0);
            acc.species_count.assign(n_species, 0);

            double *in = fftw_alloc_real(fft_in_size);
            fftw_complex *out = fftw_alloc_complex(fft_out_size);
            double *dct_in = fftw_alloc_real(n_omega);
            double *vdos = fftw_alloc_real(n_omega);
            std::vector<double> power(fft_out_size);
            std::vector<double> vacf(n_frames);

#pragma omp for schedule(static)
            for (long atom = 0; atom < static_cast<long>(n_atoms); ++atom) {
                // Power spectrum of the velocity, summed over x, y, z.
                std::fill(power.begin(), power.end(), 0.0);
                for (int dim = 0; dim < 3; ++dim) {
                    const double *v = trajectory.velocity_series(dim, atom);
                    std::copy(v, v + n_frames, in);
                    std::fill(in + n_frames, in + fft_in_size, 0.0);
                    fftw_execute_dft_r2c(forward, in, out);
                    for (std::size_t k = 0; k < fft_out_size; ++k)
                        power[k] += out[k][0] * out[k][0] + out[k][1] * out[k][1];
                }

                // Wiener-Khinchin: inverse transform gives the (unbiased) autocorrelation of this atom.
                for (std::size_t k = 0; k < fft_out_size; ++k) {
                    out[k][0] = power[k];
                    out[k][1] = 0.0;
                }
                fftw_execute_dft_c2r(backward, out, in);
                for (std::size_t lag = 0; lag < n_frames; ++lag) {
                    vacf[lag] = in[lag] * fft_scale / static_cast<double>(n_frames - lag);
                    acc.vacf[lag] += vacf[lag];
                }

                if (!include[atom]) { continue; }
                if (!(vacf[0] > 0.0)) {   // atom at rest: no spectrum to normalise
                    acc.skipped++;
                    continue;
                }

                // Per-atom VDOS normalised to unit area.
                transform.apply(vacf.data(), vacf[0], dct_in, vdos);
                const auto species = static_cast<std::size_t>(atom_species[atom]);
                double *species_vdos = &acc.species_vdos[species * n_omega];
                for (std::size_t k = 0; k < n_omega; ++k) {
                    species_vdos[k] += vdos[k];
                    acc.sum_squared[k] += vdos[k] * vdos[k];
                }
                acc.species_count[species]++;
            }

            fftw_free(in);
            fftw_free(out);
            fftw_free(dct_in);
            fftw_free(vdos);
        }

        fftw_destroy_plan(forward);
        fftw_destroy_plan(backward);

        // Reduction (thread order).
        result.omega.resize(n_omega);
        for (std::size_t k = 0; k < n_omega; ++k) result.omega[k] = transform.omega(k);
        result.vacf.resize(n_frames, 0.0);
        result.species_vdos.assign(n_species, std::vector<double>(n_omega, 0.0));
        result.species_count.assign(n_species, 0);
        result.sum_vdos.assign(n_omega, 0.0);
        result.sum_vdos_squared.assign(n_omega, 0.0);
        for (const auto &acc: accumulators) {
            if (acc.vacf.empty()) { continue; }   // thread that never started
            for (std::size_t lag = 0; lag < n_frames; ++lag) result.vacf[lag] += acc.vacf[lag];
            for (std::size_t s = 0; s < n_species; ++s) {
                result.species_count[s] += acc.species_count[s];
                for (std::size_t k = 0; k < n_omega; ++k)
                    result.species_vdos[s][k] += acc.species_vdos[s * n_omega + k];
            }
            for (std::size_t k = 0; k < n_omega; ++k) result.sum_vdos_squared[k] += acc.sum_squared[k];
            result.n_skipped += acc.skipped;
        }
        result.vacf /= static_cast<double>(n_atoms);

        for (std::size_t s = 0; s < n_species; ++s) {
            result.n_atoms += result.species_count[s];
            for (std::size_t k = 0; k < n_omega; ++k) result.sum_vdos[k] += result.species_vdos[s][k];
            if (result.species_count[s] > 0) {
                for (auto &value: result.species_vdos[s]) value /= static_cast<double>(result.species_count[s]);
            }
        }
        return result;
    }


    std::vector<double> calculate_ppr(const atomic_vdos_t &atomic_vdos) {
        const auto n = static_cast<double>(atomic_vdos.n_atoms);
        std::vector<double> ppr(atomic_vdos.omega.size(), 0.0);
        for (std::size_t k = 0; k < ppr.size(); ++k) {
            const double sum = atomic_vdos.sum_vdos[k];
            const double sum_squared = atomic_vdos.sum_vdos_squared[k];
            ppr[k] = sum_squared > 0.0 ? sum * sum / (n * sum_squared) : 0.0;
        }
        return ppr;
    }


    std::vector<double> calculate_total_vdos(const atomic_vdos_t &atomic_vdos, const std::vector<double> &species_weight) {
        std::vector<double> total(atomic_vdos.omega.size(), 0.0);
        double normalisation = 0.0;
        for (std::size_t s = 0; s < atomic_vdos.species.size(); ++s) {
            const double factor = static_cast<double>(atomic_vdos.species_count[s]) /
                                  static_cast<double>(atomic_vdos.n_atoms) * species_weight[s];
            normalisation += factor;
            for (std::size_t k = 0; k < total.size(); ++k) total[k] += factor * atomic_vdos.species_vdos[s][k];
        }
        if (normalisation > 0.0) {
            for (auto &value: total) value /= normalisation;
        }
        return total;
    }


    // Weight of one species in the total VDOS.
    // TODO: incoherent / coherent neutron scattering weights.
    static double species_weight(const std::string &weighting, int /*atom_type*/) {
        if (weighting == "equal") { return 1.0; }
        throw std::runtime_error("Unknown phonon_dos.weighting '" + weighting + "'");
    }


    void mainPhononDOS(phonon_dos_options_t phonon_dos, const io_options_t &io_options,
                       const simulation_options_t &simulation_options) {
        LOGGER.info << "main Phonon DOS. Reading trajectory ..." << std::endl;

        trajectory_t trajectory = trajectoryReader(io_options.trajectory_input_file,
                                                          io_options.coordinates_input_file).get(
            simulation_options.time_step,
            simulation_options.start_iteration,
            simulation_options.delta_iteration,
            simulation_options.end_iteration);


        if (trajectory.empty()) {
            LOGGER.error << "Empty trajectory" << std::endl;
            exit(-1);
        }

        // Time between stored frames (MD step * dump interval * delta_iteration), set by the reader.
        const double frame_dt = trajectory.dt;
        const std::size_t n_frames = trajectory.number_of_frames();
        LOGGER.info << "Particles: " << trajectory.number_of_atoms() << ", frames: " << n_frames
                    << ", frame spacing: " << frame_dt << " fs" << std::endl;

        // Massless sites (e.g. TIP4P virtual sites) are not atoms: they enter the VACF/vdos output
        // (as before) but not the per-atom analysis.
        std::vector<bool> include(trajectory.number_of_atoms());
        std::map<int, std::size_t> excluded_types;
        for (std::size_t a = 0; a < include.size(); ++a) {
            const int type = trajectory.atom_type[a];
            const auto mass = simulation_options.mass_map.find(type);
            if (mass == simulation_options.mass_map.end()) {
                LOGGER.error << "Unknown atom type:" << type << ". Define mass in simulation.atom_mass" << std::endl;
                std::throw_with_nested(std::runtime_error("Fatal error"));
            }
            include[a] = mass->second > 0.0;
            if (!include[a]) { excluded_types[type]++; }
        }
        for (const auto &item: excluded_types) {
            LOGGER.info << "Atom type " << item.first << " has zero mass: " << item.second
                        << " sites excluded from per-atom VDOS, PPR and total VDOS" << std::endl;
        }

        LOGGER.info << "Computing per-atom VDOS on " << omp_get_max_threads() << " threads ..." << std::endl;
        const atomic_vdos_t atomic_vdos = calculate_atomic_vdos(trajectory, include, n_frames / 2);
        if (atomic_vdos.n_skipped > 0) {
            LOGGER.warning << atomic_vdos.n_skipped << " atoms have zero velocity and were skipped" << std::endl;
        }
        if (atomic_vdos.n_atoms == 0) {
            LOGGER.error << "No atoms left for the per-atom VDOS" << std::endl;
            exit(-1);
        }

        std::vector<double> energy(atomic_vdos.omega.size());
        for (std::size_t k = 0; k < energy.size(); ++k) energy[k] = hbar_meV_fs * atomic_vdos.omega[k];

        // VACF (all sites) and the VDOS of the averaged VACF, as before.
        std::valarray<double> vacf = atomic_vdos.vacf;
        auto vdos = calculate_vdos(vacf, frame_dt, n_frames / 2);
        save_csv(vdos,"vdos",io_options,"Omega (1/fs)","GDOS (au)");

        vacf /= vacf[0];
        std::pair<std::vector<double>,std::vector<double>> vacf_pair;
        vacf_pair.first.resize(vacf.size());
        vacf_pair.second.resize(vacf.size());
        for (std::size_t i = 0; i < vacf.size(); i++) {
            vacf_pair.first[i]=i * frame_dt;
            vacf_pair.second[i]=vacf[i];
        }
        save_csv(vacf_pair,"vacf",io_options,"Time (fs)","VACF (au)");

        // Partial VDOS per species.
        std::vector<std::string> header = {"Omega (1/fs)", "Energy (meV)"};
        std::vector<std::vector<double>> columns = {atomic_vdos.omega, energy};
        std::vector<double> weights;
        for (std::size_t s = 0; s < atomic_vdos.species.size(); ++s) {
            header.push_back("type " + std::to_string(atomic_vdos.species[s]));
            columns.push_back(atomic_vdos.species_vdos[s]);
            weights.push_back(species_weight(phonon_dos.weighting, atomic_vdos.species[s]));
            LOGGER.info << "Species type " << atomic_vdos.species[s] << ": " << atomic_vdos.species_count[s]
                        << " atoms, weight " << weights.back() << std::endl;
        }
        save_table(header, columns, "vdos_species", io_options);

        // Weighted total VDOS.
        save_table({"Omega (1/fs)", "Energy (meV)", "VDOS (" + phonon_dos.weighting + " weights)"},
                   {atomic_vdos.omega, energy, calculate_total_vdos(atomic_vdos, weights)},
                   "vdos_total", io_options);

        // Phonon participation ratio.
        save_table({"Omega (1/fs)", "Energy (meV)", "PPR"},
                   {atomic_vdos.omega, energy, calculate_ppr(atomic_vdos)},
                   "ppr", io_options);

        LOGGER.info << "Per-atom VDOS of " << atomic_vdos.n_atoms << " atoms written to vdos_species.csv, "
                    << "vdos_total.csv and ppr.csv" << std::endl;
    }
}
