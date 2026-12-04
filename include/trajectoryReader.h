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

#ifndef MDTOOLS_TRAJECTORYREADER_H
#define MDTOOLS_TRAJECTORYREADER_H

#include <string>
#include <valarray>

#include <boost/algorithm/string.hpp>
#include <boost/algorithm/string/split.hpp>
#include <boost/algorithm/string/regex.hpp>
#include <boost/iostreams/filter/gzip.hpp>
#include <boost/iostreams/filtering_streambuf.hpp>
#include "logger.h"
#include "trajectory.h"

namespace mdtools {

    // First 4 bits is file ID, the fifth bit is compression flag.
    enum format_t : int {
        UNKNOWN = 0b0000'0000, LAMMPS = 0b0000'0001, XDATCAR = 0b0000'0010, TRR = 0b0000'0100, XTC = 0b0000'1000, GRO = 0b0001'0000, LAMMPS_GZ = 0b1000'0001,
        GZIP = 0b1000'0000 , FILE_TYPE = 0b0111'1111,
    };

    enum coordinates_t : int {X = 0, Y = 1, Z = 2};

    inline format_t file_format(std::string name) {

        std::vector<std::string> name_vec;
        boost::algorithm::split(name_vec, name, boost::is_any_of("."));
        size_t name_size = name_vec.size();
        if (name_size > 1) {
            std::string ext1 = name_vec[name_size - 1];
            bool compressed = false;
            if (ext1 == "gzip" || ext1 == "gz") {
                if (name_size == 2) { return format_t::UNKNOWN; }
                ext1 = name_vec[name_size - 2];
                compressed = true;
            }

            if (ext1 == "lammpstrj") {
                if (compressed) { return format_t::LAMMPS_GZ; }
                return format_t::LAMMPS;
            }
            if (ext1 == "trr") {
                return format_t::TRR;
            }
            if (ext1 == "xtc") {
                return format_t::XTC;
            }
            if (ext1 == "gro") {
                return format_t::GRO;
            }
        }
        else{
            if(name_size ==1){
                if (name == "XDATCAR") {
                    return format_t::XDATCAR;
                }

            }
        }

        return format_t::UNKNOWN;
    }

    enum state_t : int {
        READING_NONE = 0, READING_STEP, READING_N_ATOMS, READING_BOX, READING_POSITION, SKIP_FRAME, END_READING
    };


    struct box {
        double minimum = 0;
        double maximum = 1;
    };

    struct frame {
        int time_step_id = -1;
        size_t number_of_atoms = 0;
        std::vector<box> lattice = std::vector<box>(3);
        std::valarray<double> position_x;
        std::valarray<double> position_y;
        std::valarray<double> position_z;
        std::valarray<int> atom_type;

        void reset() {
            time_step_id = -1;
            number_of_atoms = 0;
            lattice = std::vector<box>(3);
            position_x.apply([](double x) -> double { return 0.0; });
            position_y.apply([](double x) -> double { return 0.0; });
            position_z.apply([](double x) -> double { return 0.0; });
            atom_type.apply([](int x) -> int { return 0; });
        }
    };


    class trajectoryReader {

        std::istream *input_stream;
        std::ifstream file;
        boost::iostreams::filtering_streambuf<boost::iostreams::input> input_buffer;
        std::string file_name;

        static std::string removeNumbers(const std::string& input);
        std::vector<int> getAtomTypeFromGro();

        trajectory_t (trajectoryReader::*getTrajectory)(double time_step, int start_iteration, int delta_iteration ,int end_iteration);
        trajectory_t getLammpsTrajectory(double time_step, int start_iteration, int delta_iteration, int end_iteration);
        trajectory_t getXDATCARTrajectory(double time_step, int start_iteration, int delta_iteration, int end_iteration);
        trajectory_t getXTCTrajectory(double time_step, int start_iteration, int delta_iteration, int end_iteration);
        trajectory_t getTRRTrajectory(double time_step, int start_iteration, int delta_iteration, int end_iteration);

    public:
        void read_gro_file(const std::string &coordinates_file_name);

        explicit trajectoryReader(const std::string& file_name,const std::string& coordinates_file_name);

        virtual ~trajectoryReader();

        inline trajectory_t get(double time_step, int start_iteration, int delta_iteration, int end_iteration) {return (this->*getTrajectory)(time_step,start_iteration,delta_iteration,end_iteration);}

    };

} // mdtools

#endif //MDTOOLS_TRAJECTORYREADER_H
