// kobayashi: the constants, fields and equations of this solver.
#pragma once

#include <filesystem>

#include "boundary.hpp"
#include "code.hpp"
#include "constants.hpp"
#include "grid.hpp"
#include "hpcbackend.hpp"
#include "ndfield.hpp"
#include "solver.hpp"

using namespace ogk;        // the library

// The folder with code.code, kernel.cl and kernel.exe. A relative path begins where the program starts.
inline const std::filesystem::path cache_path = "examples/kobayashi";

struct constants_t
{
    real_t Epsilon;
    real_t TwoFold;
    real_t Cubic;
    real_t Hexagonal;
    real_t Tau;
    real_t Alpha;
    real_t Gamma;
    real_t Melting;
    real_t LatentHeat;
    real_t SmallGradient;
    real_t Rotation[3][3];
};

constants_t read_constants(const settings_t& assigned);        // from the ASSIGN statements
values_t    values_of(const constants_t& constants);           // the same values by name, for the kernels

class kobayashi_t : public solver_t
{
public:
    ndfield_t phi;            // [1], evolves
    ndfield_t T;              // [1], evolves
    ndfield_t ddt_phi;        // [1], rate of phi
    ndfield_t ddt_T;          // [1], rate of T

    kobayashi_t(const constants_t& constants, const mesh_t& mesh, backend_t& backend, const boundaries_t& boundaries);

    // The right-hand sides of all DDT equations. The kernels are in kernel.cl.
    void compute_rates() override;
};

#include "main.tpp"
