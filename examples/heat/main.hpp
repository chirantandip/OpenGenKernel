// heat_in_alloy: the constants, fields and equations of this solver.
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
inline const std::filesystem::path cache_path = "examples/heat";

struct constants_t
{
    real_t WellHeight;
    real_t Kappa;
    real_t Mobility;
    real_t LogRatio;
    real_t MeanGradient[3];
};

constants_t read_constants(const settings_t& assigned);        // from the ASSIGN statements
values_t    values_of(const constants_t& constants);           // the same values by name, for the kernels

class heat_in_alloy_t : public solver_t
{
public:
    ndfield_t c;            // [1], evolves
    ndfield_t mu;           // [1], stored
    ndfield_t T;            // [1], evolves
    ndfield_t ddt_c;        // [1], rate of c
    ndfield_t ddt_T;        // [1], rate of T

    heat_in_alloy_t(const constants_t& constants, const mesh_t& mesh, backend_t& backend, const boundaries_t& boundaries);

    // The right-hand sides of all DDT equations. The kernels are in kernel.cl.
    void compute_rates() override;
};

#include "main.tpp"
