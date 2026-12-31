// generic_solver.hpp: a solver for any kernel.cl, from the description at its top.
//
// pyOGK writes the description; a handwritten kernel.cl needs it too:
//   //@ option NAME VALUE                a KERNEL_ option that the kernels were generated with
//   //@ halo N                           the largest distance at which a kernel reads
//   //@ axes xy                          axes with derivatives; without this line: xyz
//   //@ zero NAME...                     entries of constants that the kernels leave out
//   //@ pattern NAME NUMBER...           equal entries of a constant with indices (pattern_of in constants.hpp)
//   //@ field NAME COMPONENTS [SUM_TO_ONE] [i32 or ui32]
//   //@ reflect FIELD AXES...            for each component, the axes along which a reflection
//                                        changes its sign, or -; without this line: none
// what the fields are, as in solver.hpp,
//   //@ evolves FIELD RATE
//   //@ stores FIELD
//   //@ given FIELD
// and what computes the rates, in execution order:
//   //@ fill_halo FIELD
//   //@ launch KERNEL OUTPUT,... INPUT...
// If every kernel that writes a rate has a second version KERNEL_step, which writes value + dt * rate instead, explicit
// Euler uses it. It has dt as its second argument, and is otherwise launched like the first version.
#pragma once

#include <map>
#include <optional>
#include <string>
#include <vector>

#include "code.hpp"
#include "solver.hpp"

namespace ogk {

struct field_info_t
{
    std::string name;
    int         components;
    bool        sum_to_one = false;
    storage_t   storage    = storage_t::real;
};

struct evolution_t
{
    std::string value;
    std::string rate;
};

struct step_t
{
    std::string              kernel;         // empty: fill the halo of the output
    std::vector<std::string> outputs;
    std::vector<std::string> inputs;
};

struct program_t
{
    settings_t                     options;
    long                           halo = 0;
    std::string                    axes = "xyz";
    std::vector<std::string>       zeros;
    std::map<std::string, std::vector<int>> patterns;
    std::vector<field_info_t>      fields;
    std::map<std::string, flips_t> flips;
    std::vector<evolution_t>       evolved;
    std::vector<std::string>       stored;
    std::vector<std::string>       given;
    std::vector<step_t>            steps;
};

program_t read_program(const std::string& kernel_source);

class generic_solver_t : public solver_t
{
public:
    generic_solver_t(const program_t& program, kernels_t kernels, const mesh_t& mesh, backend_t& backend,
                     const boundaries_t& boundaries);

    void compute_rates() override { run({}); }
    bool make_step(real_t dt) override;

private:
    void run(std::optional<real_t> dt);        // the rates, or with dt the new values in their place

    const std::vector<step_t>        steps_;
    std::map<std::string, ndfield_t> fields_;
};

}  // namespace ogk
