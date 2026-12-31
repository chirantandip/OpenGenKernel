// cahn_hilliard_aniso: the constants, fields and equations of this solver.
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
inline const std::filesystem::path cache_path = "examples/chaniso";

struct constants_t
{
    int    NumComps;
    real_t WellHeight;
    real_t SmallGradient;
    real_t Excess[4][4];
    real_t Kappa[4][4];
    real_t TwoFold[4][4];
    real_t Cubic[4][4];
    real_t Hexagonal[4][4];
    real_t Rotation[4][4][3][3];
    real_t Mobility[4][4];
    real_t Reaction[4][4];
};

constants_t read_constants(const settings_t& assigned);        // from the ASSIGN statements
values_t    values_of(const constants_t& constants);           // the same values by name, for the kernels

class cahn_hilliard_aniso_t : public solver_t
{
public:
    ndfield_t c;            // [4], evolves, components sum to 1
    ndfield_t mu;           // [4], stored
    ndfield_t ddt_c;        // [4], rate of c

    cahn_hilliard_aniso_t(const constants_t& constants, const mesh_t& mesh, backend_t& backend, const boundaries_t& boundaries);

    // The right-hand sides of all DDT equations. The kernels are in kernel.cl.
    void compute_rates() override;
};

#include "main.tpp"
