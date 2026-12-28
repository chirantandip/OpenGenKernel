// generic_solver.hpp: a solver for any kernel.cl, from the description at its top.
//
// pyOGK writes the description; a handwritten kernel.cl needs it too:
//   //@ option NAME VALUE                a KERNEL_ option that the kernels were generated with
//   //@ halo N
//   //@ axes xy                          axes with derivatives; without this line: xyz
//   //@ zero NAME...                      entries of constants that the kernels leave out
//   //@ field NAME COMPONENTS [SUM_TO_ONE]
//   //@ reflect FIELD AXES...            for each component, the axes along which a reflection
//                                        changes its sign, or -; without this line: none
//   //@ evolve FIELD RATE
//   //@ kernel NAME OUTPUT INPUT...       in execution order
#pragma once

#include <map>
#include <set>
#include <string>
#include <vector>

#include "code.hpp"
#include "solver.hpp"

namespace ogk {

struct field_info_t
{
    std::string name;
    int         components;
    bool        sum_to_one;
};

// rate is the right-hand side of DDT(value).
struct evolution_t
{
    std::string value;
    std::string rate;
};

// One kernel launch.
struct stage_t
{
    std::string              kernel;
    std::string              output;
    std::vector<std::string> inputs;
};

struct program_t
{
    settings_t                options;         // KERNEL_ options that the kernels were generated with
    long                      halo = 0;        // points a kernel reads beyond its own
    std::string               axes = "xyz";
    std::vector<std::string>  zeros;
    std::vector<field_info_t> fields;
    std::map<std::string, flips_t> flips;      // of the fields that have some
    std::vector<evolution_t>  evolutions;
    std::vector<stage_t>      stages;          // in execution order
};

program_t read_program(const std::string& kernel_source);

class generic_solver_t : public solver_t
{
public:
    generic_solver_t(const program_t& program, kernels_t kernels, const mesh_t& mesh, backend_t& backend,
                     const boundaries_t& boundaries);

    void compute_rates() override;

private:
    const program_t                  program_;
    std::map<std::string, ndfield_t> fields_;
    std::set<std::string>            rates_;
    std::vector<ndfield_t*>          uncomputed_;        // fields that no kernel computes

    void make_fields();
    void name_roles();
    void run(const stage_t& stage);
};

}  // namespace ogk
