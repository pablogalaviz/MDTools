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


    std::pair<std::vector<double>,std::vector<double>> calculate_vdos(const std::valarray<double> &vacf, double dt,
                       std::size_t n_max, std::size_t pad = 4,
                       bool normalize = true)
    {
        n_max = std::min(n_max, vacf.size());
        const std::size_t N = pad * (n_max - 1) + 1;          // DCT-I length

        double *in  = fftw_alloc_real(N);
        double *out = fftw_alloc_real(N);
        fftw_plan plan = fftw_plan_r2r_1d(static_cast<int>(N), in, out,
                                          FFTW_REDFT00, FFTW_ESTIMATE);

        // Hann half-window: smooth truncation, removes sinc ringing
        for (std::size_t j = 0; j < N; ++j) in[j] = 0.0;
        for (std::size_t j = 0; j < n_max; ++j) {
            const double x = static_cast<double>(j) / (n_max - 1);
            const double w = std::cos(0.5 * M_PI * x);
            in[j] = vacf[j] * w * w;
        }

        fftw_execute(plan);

        std::pair<std::vector<double>,std::vector<double>> result;
        result.first.resize(N);
        result.second.resize(N);
        const double c0 = normalize ? vacf[0] : 1.0;
        for (std::size_t k = 0; k < N; ++k) {
            result.first[k] = M_PI * k / ((N - 1) * dt);          // rad / time unit
            result.second[k]     = (2.0 / M_PI) * (0.5 * dt * out[k]) / c0;
        }

        fftw_destroy_plan(plan);
        fftw_free(in);
        fftw_free(out);
        return result;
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
        LOGGER.info << "Particles: " << trajectory.number_of_atoms() << ", frames: " << trajectory.number_of_frames()
                    << ", frame spacing: " << frame_dt << " fs" << std::endl;

        auto vacf_fft = calculate_vacf(trajectory);

        auto vdos = calculate_vdos(vacf_fft,frame_dt,vacf_fft.size()/2);

        save_csv(vdos,"vdos",io_options,"Omega (1/fs)","GDOS (au)");


        vacf_fft /= vacf_fft[0];

        std::pair<std::vector<double>,std::vector<double>> vacf_pair;
        vacf_pair.first.resize(vacf_fft.size());
        vacf_pair.second.resize(vacf_fft.size());
        for (int i = 0; i < vacf_fft.size(); i++) {
            vacf_pair.first[i]=i * frame_dt;
            vacf_pair.second[i]=vacf_fft[i];
        }

        save_csv(vacf_pair,"vacf",io_options,"Time (fs)","VACF (au)");

    }
}
