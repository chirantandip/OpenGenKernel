// allen_cahn_aniso: the constants, fields and equations of this solver.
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
inline const std::filesystem::path cache_path = "examples/acaniso";

struct constants_t
{
    int    NumPhases;
    int    NumSolutes;
    real_t WellHeight;
    real_t Drive;
    real_t Mobility;
    real_t SmallGradient;
    real_t Solute[7][1];
    real_t Diffusivity[7][1];
    real_t BulkEnergy[7];
    real_t Excess[7][7];
    real_t Kappa[7];
    real_t TwoFold[7];
    real_t Cubic[7];
    real_t Hexagonal[7];
    real_t Rotation[7][3][3];
};

constants_t read_constants(const settings_t& assigned);        // from the ASSIGN statements
values_t    values_of(const constants_t& constants);           // the same values by name, for the kernels

class allen_cahn_aniso_t : public solver_t
{
public:
    ndfield_t phi;            // [7], evolves, components sum to 1
    ndfield_t mu;             // [7], stored
    ndfield_t u;              // [1], evolves
    ndfield_t ddt_phi;        // [7], rate of phi
    ndfield_t ddt_u;          // [1], rate of u

    allen_cahn_aniso_t(const constants_t& constants, const mesh_t& mesh, backend_t& backend, const boundaries_t& boundaries);

    // The right-hand sides of all DDT equations. The kernels are in kernel.cl.
    void compute_rates() override;
};

#include "main.tpp"
