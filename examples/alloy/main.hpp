// alloy: the constants, fields and equations of this solver.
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
inline const std::filesystem::path cache_path = "examples/alloy";

struct constants_t
{
    real_t Partition;
    real_t Cubic;
    real_t Epsilon;
    real_t TimeStep;
    real_t SmallGradient;
};

constants_t read_constants(const settings_t& assigned);        // from the ASSIGN statements
values_t    values_of(const constants_t& constants);           // the same values by name, for the kernels

class alloy_t : public solver_t
{
public:
    ndfield_t phi;             // [1], evolves, as i32
    ndfield_t U;               // [1], evolves, as i32
    ndfield_t rate;            // [1], stored
    ndfield_t trapping;        // [1], stored
    ndfield_t ddt_phi;         // [1], rate of phi
    ndfield_t ddt_U;           // [1], rate of U

    alloy_t(const constants_t& constants, const mesh_t& mesh, backend_t& backend, const boundaries_t& boundaries);

    // The right-hand sides of all DDT equations. The kernels are in kernel.cl.
    void compute_rates() override;
};

#include "main.tpp"
