// schnakenberg: how main.hpp is done.

#include "cache.hpp"

inline constants_t read_constants(const settings_t& assigned)
{
    constants_t constants;
    read_constant(assigned, "A", constants.A);
    read_constant(assigned, "B", constants.B);
    read_constant(assigned, "Rate", constants.Rate);
    read_constant(assigned, "DiffusionU", constants.DiffusionU);
    read_constant(assigned, "DiffusionV", constants.DiffusionV);
    return constants;
}

inline values_t values_of(const constants_t& constants)
{
    return {
        {"A", to_tensor(constants.A)},
        {"B", to_tensor(constants.B)},
        {"Rate", to_tensor(constants.Rate)},
        {"DiffusionU", to_tensor(constants.DiffusionU)},
        {"DiffusionV", to_tensor(constants.DiffusionV)}
    };
}

inline schnakenberg_t::schnakenberg_t(const constants_t& constants, const mesh_t& mesh, backend_t& backend,
                                      const boundaries_t& boundaries)
:   solver_t(load_kernels(cache_path, values_of(constants), mesh, backend), halo_of(cache_path), mesh, backend,
             boundaries),
    u(make_field("u", 1)),
    v(make_field("v", 1)),
    ddt_u(make_field("ddt_u", 1)),
    ddt_v(make_field("ddt_v", 1))
{
    evolves(u, ddt_u);
    evolves(v, ddt_v);
}

inline void schnakenberg_t::compute_rates()
{
    fill_halo(u);
    fill_halo(v);
    launch("schnakenberg_ddt_u_ddt_v", {&ddt_u, &ddt_v}, {&u, &v});
}
