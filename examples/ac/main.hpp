// allen_cahn_multiphase: the constants, fields and equations of this solver.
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
inline const std::filesystem::path cache_path = "examples/ac";

struct constants_t
{
    int    NumPhases;
    real_t Kappa[3][3];
    real_t WellHeight[3][3];
    real_t BulkEnergy[3];
    real_t Mobility[3][3];
};

constants_t read_constants(const settings_t& assigned);        // from the ASSIGN statements
values_t    values_of(const constants_t& constants);           // the same values by name, for the kernels

class allen_cahn_multiphase_t : public solver_t
{
public:
    ndfield_t phi;            // [3], evolves, components sum to 1
    ndfield_t ddt_phi;        // [3], rate of phi

    allen_cahn_multiphase_t(const constants_t& constants, const mesh_t& mesh, backend_t& backend, const boundaries_t& boundaries);

    // The right-hand sides of all DDT equations. The kernels are in kernel.cl.
    void compute_rates() override;
};

#include "main.tpp"
