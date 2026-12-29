// schnakenberg: the constants, fields and equations of this solver.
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
inline const std::filesystem::path cache_path = "examples/turing";

struct constants_t
{
    real_t A;
    real_t B;
    real_t Rate;
    real_t DiffusionU;
    real_t DiffusionV;
};

constants_t read_constants(const settings_t& assigned);        // from the ASSIGN statements
values_t    values_of(const constants_t& constants);           // the same values by name, for the kernels

class schnakenberg_t : public solver_t
{
public:
    ndfield_t u;            // [1], evolves
    ndfield_t v;            // [1], evolves
    ndfield_t ddt_u;        // [1], rate of u
    ndfield_t ddt_v;        // [1], rate of v

    schnakenberg_t(const constants_t& constants, const mesh_t& mesh, backend_t& backend, const boundaries_t& boundaries);

    // The right-hand sides of all DDT equations. The kernels are in kernel.cl.
    void compute_rates() override;
};

#include "main.tpp"
