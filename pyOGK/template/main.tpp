// $solver: how main.hpp is done.

#include "cache.hpp"

inline constants_t read_constants(const settings_t& assigned)
{
    constants_t constants;
$constant_reads
    return constants;
}

inline values_t values_of(const constants_t& constants)
{
    return {
$constant_values
    };
}

inline ${solver}_t::${solver}_t(const constants_t& constants, const mesh_t& mesh, backend_t& backend,
$constructor_indent const boundaries_t& boundaries)
:   solver_t(load_kernels(cache_path, values_of(constants), mesh, backend), halo_of(cache_path), mesh, backend,
             boundaries),
$field_makes
{
$field_roles
}

inline void ${solver}_t::compute_rates()
{
$launches
}
