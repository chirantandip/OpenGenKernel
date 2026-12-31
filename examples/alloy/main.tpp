// alloy: how main.hpp is done.

#include "cache.hpp"

inline constants_t read_constants(const settings_t& assigned)
{
    constants_t constants;
    read_constant(assigned, "Partition", constants.Partition);
    read_constant(assigned, "Cubic", constants.Cubic);
    read_constant(assigned, "Epsilon", constants.Epsilon);
    read_constant(assigned, "TimeStep", constants.TimeStep);
    read_constant(assigned, "SmallGradient", constants.SmallGradient);
    return constants;
}

inline values_t values_of(const constants_t& constants)
{
    return {
        {"Partition", to_tensor(constants.Partition)},
        {"Cubic", to_tensor(constants.Cubic)},
        {"Epsilon", to_tensor(constants.Epsilon)},
        {"TimeStep", to_tensor(constants.TimeStep)},
        {"SmallGradient", to_tensor(constants.SmallGradient)}
    };
}

inline alloy_t::alloy_t(const constants_t& constants, const mesh_t& mesh, backend_t& backend,
                        const boundaries_t& boundaries)
:   solver_t(load_kernels(cache_path, values_of(constants), mesh, backend), halo_of(cache_path), mesh, backend,
             boundaries),
    phi(make_field("phi", 1, false, {}, storage_t::i32)),
    U(make_field("U", 1, false, {}, storage_t::i32)),
    rate(make_field("rate", 1)),
    trapping(make_field("trapping", 1)),
    ddt_phi(make_field("ddt_phi", 1)),
    ddt_U(make_field("ddt_U", 1))
{
    evolves(phi, ddt_phi);
    evolves(U, ddt_U);
    stores(rate);
    stores(trapping);
}

inline void alloy_t::compute_rates()
{
    fill_halo(phi);
    fill_halo(U);
    launch("alloy_rate", {&rate}, {&phi, &U});
    fill_halo(rate);
    launch("alloy_trapping", {&trapping}, {&phi, &U, &rate});
    fill_halo(trapping);
    launch("alloy_ddt_phi_ddt_U", {&ddt_phi, &ddt_U}, {&rate, &phi, &U, &trapping});
}
