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
// Created by Pablo Galaviz on 11/4/2024.
//

#include "trajectoryReader.h"
#include "xdrfile/xdrfile.h"
#include "xdrfile/xdrfile_trr.h"
#include "xdrfile/xdrfile_xtc.h"
#include <iostream>
#include <cmath>

namespace mdtools {

    namespace {
        // Number of frames selected from [start, last) with stride delta, where
        // last = min(end, available) if end > 0, otherwise available.
        std::size_t selected_frame_count(unsigned long available, int start, int delta, int end) {
            const unsigned long last = end > 0 ? std::min(available, static_cast<unsigned long>(end)) : available;
            const auto first = static_cast<unsigned long>(start);
            if (last <= first) { return 0; }
            return (last - first + delta - 1) / delta;
        }

        bool is_selected(unsigned long frame_id, int start, int delta) {
            return frame_id >= static_cast<unsigned long>(start) &&
                   (frame_id - static_cast<unsigned long>(start)) % delta == 0;
        }

        // Time between consecutive stored frames, taken from the stored time stamps so it
        // accounts for the dump frequency of the MD code and for delta_iteration.
        double stored_frame_spacing(const std::vector<double> &time) {
            const std::size_t n = time.size();
            if (n < 2) {
                LOGGER.error << "At least two frames are required, found " << n << std::endl;
                exit(-1);
            }
            const double dt = (time[n - 1] - time[0]) / static_cast<double>(n - 1);
            if (dt <= 0) {
                LOGGER.error << "Non increasing frame times in trajectory" << std::endl;
                exit(-1);
            }
            for (std::size_t i = 1; i < n; ++i) {
                if (std::abs((time[i] - time[i - 1]) - dt) > 1e-6 * dt) {
                    LOGGER.warning << "Frames are not evenly spaced in time (frame " << i
                                   << "); using mean spacing " << dt << std::endl;
                    break;
                }
            }
            return dt;
        }

        // Velocities are backward differences using the minimum-image convention: each frame-to-frame
        // displacement is wrapped into [-period/2, period/2], so an atom crossing a periodic boundary
        // does not produce a spurious jump of one box length. This is valid as long as no atom moves
        // more than half a box length between stored frames, and works for both wrapped and unwrapped
        // input coordinates. Stored positions are not modified (apart from unit conversion).

        // LAMMPS: positions are fractional (scaled) coordinates with period 1. Computes velocities,
        // then converts positions and velocities to box units.
        void velocity_from_scaled_positions(trajectory_t &trajectory) {
            const std::size_t n = trajectory.number_of_frames();
            const double idt = 1.0 / trajectory.dt;
            for (int dim = 0; dim < 3; ++dim) {
                for (std::size_t atom = 0; atom < trajectory.number_of_atoms(); ++atom) {
                    double *s = trajectory.position_series(dim, atom);
                    double *v = trajectory.velocity_series(dim, atom);
                    for (std::size_t f = 1; f < n; ++f) {
                        double ds = s[f] - s[f - 1];
                        ds -= std::round(ds);
                        v[f] = idt * ds * trajectory.box[f].length[dim];
                    }
                    v[0] = v[1];

                    for (std::size_t f = 0; f < n; ++f) {
                        const box_t &box = trajectory.box[f];
                        s[f] = box.origin[dim] + box.length[dim] * s[f];
                    }
                }
            }
        }

        // XTC: positions are in box units; the period is the box length of the current frame.
        void velocity_from_box_positions(trajectory_t &trajectory) {
            const std::size_t n = trajectory.number_of_frames();
            const double idt = 1.0 / trajectory.dt;
            for (int dim = 0; dim < 3; ++dim) {
                for (std::size_t atom = 0; atom < trajectory.number_of_atoms(); ++atom) {
                    const double *x = trajectory.position_series(dim, atom);
                    double *v = trajectory.velocity_series(dim, atom);
                    for (std::size_t f = 1; f < n; ++f) {
                        const double period = trajectory.box[f].length[dim];
                        double dx = x[f] - x[f - 1];
                        if (period > 0) { dx -= period * std::round(dx / period); }
                        v[f] = idt * dx;
                    }
                    v[0] = v[1];
                }
            }
        }

        // Reads the selected frames of an XDR file (XTC/TRR) into a trajectory.
        // read_frame(xdr, &step, box, x, v) reads the next frame and returns an xdrfile status.
        template<typename ReadFrame>
        trajectory_t read_xdr_trajectory(const std::string &file_name, const std::vector<int> &atom_type,
                                         int number_of_atoms, unsigned long number_of_frames, double time_step,
                                         int start_iteration, int delta_iteration, int end_iteration,
                                         bool has_velocities, ReadFrame read_frame) {
            if (number_of_frames < static_cast<unsigned long>(start_iteration)) {
                LOGGER.error << "Number of frames is smaller than simulation.start_iteration" << std::endl;
                exit(-1);
            }
            if (end_iteration > 0 && number_of_frames < static_cast<unsigned long>(end_iteration)) {
                LOGGER.warning << "Number of frames is smaller than simulation.end_iteration" << std::endl;
            }
            if (atom_type.size() != static_cast<std::size_t>(number_of_atoms)) {
                LOGGER.error << "Coordinates file has " << atom_type.size() << " atoms, trajectory has "
                             << number_of_atoms << std::endl;
                exit(-1);
            }

            const std::size_t n_store = selected_frame_count(number_of_frames, start_iteration, delta_iteration, end_iteration);
            if (n_store < 2) {
                LOGGER.error << "At least two frames are required, selection gives " << n_store << std::endl;
                exit(-1);
            }

            XDRFILE *xdr = xdrfile_open(file_name.c_str(), "r");
            if (!xdr) {
                LOGGER.error << "Cannot open " << file_name << std::endl;
                return {};
            }

            trajectory_t trajectory(number_of_atoms, n_store);
            std::copy(atom_type.begin(), atom_type.end(), trajectory.atom_type.begin());

            std::vector<float> coordinates(3 * number_of_atoms), velocity(3 * number_of_atoms);
            matrix box;
            int step = 0;
            unsigned long frame_id = 0;
            std::size_t stored = 0;
            int status = exdrOK;
            while (stored < n_store &&
                   (status = read_frame(xdr, &step, box, coordinates.data(), velocity.data())) == exdrOK) {
                if (is_selected(frame_id, start_iteration, delta_iteration)) {
                    trajectory.time[stored] = step * time_step;
                    trajectory.box[stored].length = {box[0][0], box[1][1], box[2][2]};
                    for (int dim = 0; dim < 3; ++dim) {
                        for (int atom = 0; atom < number_of_atoms; ++atom) {
                            trajectory.position(dim, atom, stored) = coordinates[3 * atom + dim];
                            if (has_velocities) {
                                trajectory.velocity(dim, atom, stored) = velocity[3 * atom + dim];
                            }
                        }
                    }
                    stored++;
                }
                frame_id++;
            }
            xdrfile_close(xdr);

            if (stored < n_store) {
                LOGGER.warning << "Read " << stored << " frames, expected " << n_store
                               << " (status " << status << "); discarding unread frames" << std::endl;
                trajectory.truncate_frames(stored);
            }

            trajectory.dt = stored_frame_spacing(trajectory.time);
            return trajectory;
        }
    }

    void  trajectoryReader::read_gro_file(const std::string &coordinates_file_name) {
        auto format_flag = file_format(coordinates_file_name);
        auto format = static_cast<format_t>(format_flag & format_t::FILE_TYPE);
        if(format != format_t::GRO){
            LOGGER.error << "Required gro coordinates file" << std::endl;
            exit(EINVAL);
        }

        file.open(coordinates_file_name, std::ios_base::in);
        if (!file) {
            LOGGER.error << "No such file or directory: " << coordinates_file_name << std::endl;
            exit(ENOENT);
        }

        input_buffer.push(file);
        //Convert stream buffer to istream
        input_stream = new std::istream(&input_buffer);
        input_buffer.set_auto_close(false);
    }

        trajectoryReader::trajectoryReader(const std::string& fn,const std::string& coordinates_file_name) {

        file_name=fn;
        auto format_flag = file_format(file_name);
        auto format = static_cast<format_t>(format_flag & format_t::FILE_TYPE);

        switch (format) {

            case format_t::LAMMPS:
            {
                file.open(file_name, std::ios_base::in | std::ios_base::binary);
                if (format_flag & GZIP) { input_buffer.push(boost::iostreams::gzip_decompressor()); }
                input_buffer.push(file);
                //Convert stream buffer to istream
                input_stream = new std::istream(&input_buffer);
                input_buffer.set_auto_close(false);
                getTrajectory = &trajectoryReader::getLammpsTrajectory;
            }
                break;
            case format_t::XDATCAR:
            {getTrajectory = &trajectoryReader::getXDATCARTrajectory;}
                break;
            case format_t::XTC:
            {
                read_gro_file(coordinates_file_name);
                getTrajectory = &trajectoryReader::getXTCTrajectory;}
                break;
            case format_t::TRR:
            {
                read_gro_file(coordinates_file_name);
                getTrajectory = &trajectoryReader::getTRRTrajectory;
            }
                break;

            case format_t::UNKNOWN:
            default:
                LOGGER.error << "Unknown input file format " << std::endl;
                exit(EINVAL);
        }

    }

    trajectory_t trajectoryReader::getLammpsTrajectory(double time_step, int start_iteration,int delta_iteration ,int end_iteration) {

        std::string line;

        int number_of_atoms = 0;
        unsigned long frame_count = 0;
        size_t box_coordinate = 0;
        state_t current_state = READING_NONE;
        std::vector<frame> trajectory;
        frame new_frame;
        while (std::getline(*input_stream, line)) {

            std::size_t item_found = line.find("ITEM");
            if (item_found != std::string::npos) {
                std::vector<std::string> fields;
                boost::algorithm::split(fields, line, boost::is_any_of(":"));
                if (fields[1].find("TIMESTEP") != std::string::npos) {
                    const unsigned long frame_id = frame_count++; // zero based, same convention as XTC/TRR
                    if (end_iteration > 0 && frame_id >= static_cast<unsigned long>(end_iteration)) {
                        break;
                    }
                    if (!is_selected(frame_id, start_iteration, delta_iteration)) {
                        current_state = SKIP_FRAME;
                    }
                    else
                    {
                        current_state = READING_STEP;
                        if (new_frame.time_step_id >= 0) {
                            trajectory.push_back(new_frame);
                            new_frame.reset();
                        }
                    }
                    continue;
                }
                if (current_state == SKIP_FRAME){
                    continue;
                }
                if (fields[1].find("NUMBER OF ATOMS") != std::string::npos) {
                    current_state = READING_N_ATOMS;
                    continue;
                }
                if (fields[1].find("BOX BOUNDS") != std::string::npos) {
                    current_state = READING_BOX;
                    continue;
                }
                if (fields[1].find("ATOMS") != std::string::npos) {
                    current_state = READING_POSITION;
                    continue;
                }
                LOGGER.info << fields[1] << std::endl;
            } else {
                if (current_state == SKIP_FRAME){
                    continue;
                }
                if (current_state == READING_STEP) {
                    new_frame.time_step_id = stoi(line);
                    current_state = READING_NONE;
                    continue;
                }
                if (current_state == READING_N_ATOMS) {
                    size_t noa = stoi(line);
                    if (number_of_atoms == 0) {
                        number_of_atoms = noa;
                    } else {
                        if (number_of_atoms != noa) {
                            LOGGER.warning << "Inconsistent number of atoms at frame:" << new_frame.time_step_id
                                           << std::endl;
                            LOGGER.warning << "Found:" << noa << " expecting:" << number_of_atoms << std::endl;
                            exit(-1);
                        }
                    }
                    new_frame.number_of_atoms = number_of_atoms;
                    new_frame.position_x.resize(number_of_atoms);
                    new_frame.position_y.resize(number_of_atoms);
                    new_frame.position_z.resize(number_of_atoms);
                    new_frame.atom_type.resize(number_of_atoms);
                    current_state = READING_NONE;
                    continue;
                }
                if (current_state == READING_BOX) {
                    char *pEnd;
                    new_frame.lattice[box_coordinate].minimum = strtod(line.c_str(), &pEnd)/10;
                    new_frame.lattice[box_coordinate].maximum = strtod(pEnd, NULL)/10;
                    box_coordinate = (box_coordinate + 1) % 3;
                    continue;
                }

                if (current_state == READING_POSITION) {
                    char *pEnd;
                    auto id = strtol(line.c_str(), &pEnd, 10) - 1;
                    if (id < 0 || id >= new_frame.number_of_atoms) {
                        LOGGER.warning << line << std::endl;
                        continue;
                    }
                    new_frame.atom_type[id] = static_cast<int>(strtol(pEnd, &pEnd, 10));
                    new_frame.position_x[id] = strtod(pEnd, &pEnd);
                    new_frame.position_y[id] = strtod(pEnd, &pEnd);
                    new_frame.position_z[id] = strtod(pEnd, &pEnd);
                    continue;
                }

                LOGGER.debug << line << std::endl;
            }

        }

        // The last selected frame is only complete once the stream ends (or end_iteration is hit).
        if (new_frame.time_step_id >= 0) {
            trajectory.push_back(new_frame);
        }

        if (trajectory.size() < 2) {
            LOGGER.error << "At least two frames are required, found " << trajectory.size() << std::endl;
            exit(-1);
        }

        trajectory_t result(trajectory[0].number_of_atoms, trajectory.size());
        for (std::size_t atom = 0; atom < result.number_of_atoms(); atom++) {
            result.atom_type[atom] = trajectory[0].atom_type[atom];
        }
        for (std::size_t f = 0; f < trajectory.size(); f++) {
            const frame &current = trajectory[f];
            result.time[f] = current.time_step_id * time_step;
            for (int dim = 0; dim < 3; ++dim) {
                result.box[f].origin[dim] = current.lattice[dim].minimum;
                result.box[f].length[dim] = current.lattice[dim].maximum - current.lattice[dim].minimum;
            }
            for (std::size_t atom = 0; atom < result.number_of_atoms(); atom++) {
                result.position(X, atom, f) = current.position_x[atom];
                result.position(Y, atom, f) = current.position_y[atom];
                result.position(Z, atom, f) = current.position_z[atom];
            }
        }
        trajectory.clear();
        trajectory.shrink_to_fit();

        result.dt = stored_frame_spacing(result.time);
        velocity_from_scaled_positions(result);
        result.calculate_means();
        return result;
    }

    trajectory_t trajectoryReader::getXDATCARTrajectory(double time_step, int start_iteration, int delta_iteration, int end_iteration) {
        LOGGER.error << "getXDATCARTrajectory not implemented" << std::endl;
        return {};
    }

    trajectory_t trajectoryReader::getXTCTrajectory(double time_step, int start_iteration, int delta_iteration, int end_iteration) {

        std::vector<int> atom_type = getAtomTypeFromGro();

        int number_of_atoms;
        unsigned long number_of_frames;
        int64_t* offsets = nullptr;
        if (read_xtc_header(file_name.c_str(), &number_of_atoms,&number_of_frames,&offsets) != exdrOK) {
            LOGGER.error << "Failed to read number of atoms from"<< file_name.c_str() << std::endl;
            exit(-1);
        }
        free(offsets);

        trajectory_t trajectory = read_xdr_trajectory(
                file_name, atom_type, number_of_atoms, number_of_frames, time_step,
                start_iteration, delta_iteration, end_iteration, false,
                [number_of_atoms](XDRFILE *xdr, int *step, matrix box, float *x, float *) {
                    float time, precision = 1000;
                    return read_xtc(xdr, number_of_atoms, step, &time, box, reinterpret_cast<rvec *>(x), &precision);
                });
        if (trajectory.empty()) { return trajectory; }

        velocity_from_box_positions(trajectory);
        trajectory.calculate_means();
        return trajectory;
    }


    std::string trajectoryReader::removeNumbers(const std::string& input) {
        std::string result = input;
        result.erase(std::remove_if(result.begin(), result.end(), [](char c) { return !std::isalpha(c); }), result.end());
        return result;
    }

    std::vector<int> trajectoryReader::getAtomTypeFromGro(){
        std::vector<int> result;
        std::string line;
        int count=0;
        int atom_id=1;
        unsigned long number_of_atoms=0;
        std::map<std::string , int> map_atom_id;
        while (std::getline(*input_stream, line)) {
            if(count ==0){ count++; continue;}
            if(count ==1){ number_of_atoms=stoi(line) ;count++; continue;}
            std::vector<std::string> fields;
            boost::algorithm::split(fields, boost::trim_copy(line), boost::is_space(), boost::token_compress_on);
            if(fields.size() == 3){
                continue;
            }

            std::string atom_key=line.substr(9, 6);
            if(map_atom_id.find(atom_key) == map_atom_id.end()){
                map_atom_id[atom_key]=atom_id;
                atom_id++;
            }
            result.push_back(map_atom_id[atom_key]);
            count++;
        }

        if(result.size()!=number_of_atoms){
            LOGGER.warning << "Inconsistent number of atoms " << std::endl;
            LOGGER.warning << "Found:" << result.size() << " expecting:" << number_of_atoms << std::endl;
            exit(-1);
        }

        return result;
        }


    trajectory_t trajectoryReader::getTRRTrajectory(double time_step, int start_iteration, int delta_iteration, int end_iteration) {

        std::vector<int> atom_type = getAtomTypeFromGro();

        int number_of_atoms;
        unsigned long number_of_frames;
        int64_t* offsets = nullptr;
        if (read_trr_header(file_name.c_str(), &number_of_atoms,&number_of_frames,&offsets) != exdrOK) {
            LOGGER.error << "Failed to read number of atoms from"<< file_name.c_str() << std::endl;
            exit(-1);
        }
        free(offsets);

        trajectory_t trajectory = read_xdr_trajectory(
                file_name, atom_type, number_of_atoms, number_of_frames, time_step,
                start_iteration, delta_iteration, end_iteration, true,
                [number_of_atoms](XDRFILE *xdr, int *step, matrix box, float *x, float *v) {
                    float time, lambda;
                    uint8_t flag = 0;
                    return read_trr(xdr, number_of_atoms, step, &time, &lambda, box,
                                    reinterpret_cast<rvec *>(x), reinterpret_cast<rvec *>(v), nullptr, &flag);
                });
        if (trajectory.empty()) { return trajectory; }

        trajectory.calculate_means();
        return trajectory;
    }

    trajectoryReader::~trajectoryReader() = default;
} // mdtools