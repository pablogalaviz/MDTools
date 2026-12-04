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

#ifndef MDTOOLS_TRAJECTORY_H
#define MDTOOLS_TRAJECTORY_H

#include <algorithm>
#include <array>
#include <cstddef>
#include <vector>

namespace mdtools {

    // Orthorhombic simulation box of one frame.
    struct box_t {
        std::array<double, 3> origin{0, 0, 0};
        std::array<double, 3> length{0, 0, 0};

        double center(int dim) const { return origin[dim] + 0.5 * length[dim]; }
    };

    // Whole trajectory in structure-of-arrays form.
    //
    // Per-atom per-frame data (positions, velocities) live in one contiguous buffer each,
    // laid out as [dim][atom][frame]: the time series of one atom component is contiguous,
    // which is what time-correlation analyses (VACF, FFTs) want. Per-frame data shared by
    // all atoms (time, box) is stored once.
    //
    // Access data through the accessors so the layout can change without touching callers.
    class trajectory_t {
    public:
        trajectory_t() = default;

        trajectory_t(std::size_t n_atoms, std::size_t n_frames) { resize(n_atoms, n_frames); }

        // Allocates (zero filled) storage for n_atoms x n_frames.
        void resize(std::size_t n_atoms, std::size_t n_frames) {
            n_atoms_ = n_atoms;
            n_frames_ = n_frames;
            position_.assign(3 * n_atoms * n_frames, 0.0);
            velocity_.assign(3 * n_atoms * n_frames, 0.0);
            mean_position_.assign(3 * n_atoms, 0.0);
            mean_velocity_.assign(3 * n_atoms, 0.0);
            atom_type.assign(n_atoms, 0);
            time.assign(n_frames, 0.0);
            box.assign(n_frames, box_t{});
        }

        // Keeps only the first n frames, compacting the buffers in place.
        void truncate_frames(std::size_t n) {
            if (n >= n_frames_) { return; }
            for (auto *buffer: {&position_, &velocity_}) {
                // Row r moves from r*n_frames_ to r*n; the destination never lies ahead of the
                // source, so a forward copy is safe. Row 0 is already in place.
                for (std::size_t row = 1; row < 3 * n_atoms_; ++row) {
                    const auto first = buffer->begin() + static_cast<std::ptrdiff_t>(row * n_frames_);
                    std::copy(first, first + static_cast<std::ptrdiff_t>(n),
                              buffer->begin() + static_cast<std::ptrdiff_t>(row * n));
                }
                buffer->resize(3 * n_atoms_ * n);
            }
            n_frames_ = n;
            time.resize(n);
            box.resize(n);
        }

        bool empty() const { return n_atoms_ == 0 || n_frames_ == 0; }
        std::size_t number_of_atoms() const { return n_atoms_; }
        std::size_t number_of_frames() const { return n_frames_; }

        double &position(int dim, std::size_t atom, std::size_t frame) { return position_[index(dim, atom, frame)]; }
        double position(int dim, std::size_t atom, std::size_t frame) const { return position_[index(dim, atom, frame)]; }
        double &velocity(int dim, std::size_t atom, std::size_t frame) { return velocity_[index(dim, atom, frame)]; }
        double velocity(int dim, std::size_t atom, std::size_t frame) const { return velocity_[index(dim, atom, frame)]; }

        // Contiguous time series of length number_of_frames().
        double *position_series(int dim, std::size_t atom) { return &position_[index(dim, atom, 0)]; }
        const double *position_series(int dim, std::size_t atom) const { return &position_[index(dim, atom, 0)]; }
        double *velocity_series(int dim, std::size_t atom) { return &velocity_[index(dim, atom, 0)]; }
        const double *velocity_series(int dim, std::size_t atom) const { return &velocity_[index(dim, atom, 0)]; }

        double mean_position(int dim, std::size_t atom) const { return mean_position_[dim * n_atoms_ + atom]; }
        double mean_velocity(int dim, std::size_t atom) const { return mean_velocity_[dim * n_atoms_ + atom]; }

        // Time averages of position and velocity per atom and component.
        void calculate_means() {
            const auto frames = static_cast<double>(n_frames_);
            for (int dim = 0; dim < 3; ++dim) {
                for (std::size_t atom = 0; atom < n_atoms_; ++atom) {
                    const double *x = position_series(dim, atom);
                    const double *v = velocity_series(dim, atom);
                    double sum_x = 0.0, sum_v = 0.0;
                    for (std::size_t f = 0; f < n_frames_; ++f) {
                        sum_x += x[f];
                        sum_v += v[f];
                    }
                    mean_position_[dim * n_atoms_ + atom] = sum_x / frames;
                    mean_velocity_[dim * n_atoms_ + atom] = sum_v / frames;
                }
            }
        }

        double dt = 0;                 // time between stored frames
        std::vector<int> atom_type;    // [atom]
        std::vector<double> time;      // [frame]
        std::vector<box_t> box;        // [frame]

    private:
        std::size_t index(int dim, std::size_t atom, std::size_t frame) const {
            return (static_cast<std::size_t>(dim) * n_atoms_ + atom) * n_frames_ + frame;
        }

        std::size_t n_atoms_ = 0;
        std::size_t n_frames_ = 0;
        std::vector<double> position_;      // [dim][atom][frame]
        std::vector<double> velocity_;      // [dim][atom][frame]
        std::vector<double> mean_position_; // [dim][atom]
        std::vector<double> mean_velocity_; // [dim][atom]
    };

} // mdtools

#endif //MDTOOLS_TRAJECTORY_H
