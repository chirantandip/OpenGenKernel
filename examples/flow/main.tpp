// navier_stokes: how main.hpp is done.

#include "cache.hpp"

inline constants_t read_constants(const settings_t& assigned)
{
    constants_t constants;
    read_constant(assigned, "Viscosity", constants.Viscosity);
    read_constant(assigned, "SoundSpeed", constants.SoundSpeed);
    return constants;
}

inline values_t values_of(const constants_t& constants)
{
    return {
        {"Viscosity", to_tensor(constants.Viscosity)},
        {"SoundSpeed", to_tensor(constants.SoundSpeed)}
    };
}

inline navier_stokes_t::navier_stokes_t(const constants_t& constants, const mesh_t& mesh, backend_t& backend,
                                        const boundaries_t& boundaries)
:   solver_t(load_kernels(cache_path, values_of(constants), mesh, backend), halo_of(cache_path), mesh, backend,
             boundaries),
    v(make_field("v", 3, false, {"x", "y", "z"})),
    p(make_field("p", 1)),
    ddt_v(make_field("ddt_v", 3)),
    ddt_p(make_field("ddt_p", 1))
{
    evolves(v, ddt_v);
    evolves(p, ddt_p);
}

inline void navier_stokes_t::compute_rates()
{
    fill_halo(v);
    fill_halo(p);
    launch("navier_stokes_ddt_v_ddt_p", {&ddt_v, &ddt_p}, {&v, &p});
}
