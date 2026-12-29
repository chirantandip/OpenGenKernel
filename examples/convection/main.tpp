// convection: how main.hpp is done.

#include "cache.hpp"

inline constants_t read_constants(const settings_t& assigned)
{
    constants_t constants;
    read_constant(assigned, "Viscosity", constants.Viscosity);
    read_constant(assigned, "Diffusivity", constants.Diffusivity);
    read_constant(assigned, "SoundSpeed", constants.SoundSpeed);
    read_constant(assigned, "Buoyancy", constants.Buoyancy);
    read_constant(assigned, "MeanGradient", constants.MeanGradient);
    return constants;
}

inline values_t values_of(const constants_t& constants)
{
    return {
        {"Viscosity", to_tensor(constants.Viscosity)},
        {"Diffusivity", to_tensor(constants.Diffusivity)},
        {"SoundSpeed", to_tensor(constants.SoundSpeed)},
        {"Buoyancy", to_tensor(constants.Buoyancy)},
        {"MeanGradient", to_tensor(constants.MeanGradient)}
    };
}

inline convection_t::convection_t(const constants_t& constants, const mesh_t& mesh, backend_t& backend,
                                  const boundaries_t& boundaries)
:   solver_t(load_kernels(cache_path, values_of(constants), mesh, backend), halo_of(cache_path), mesh, backend,
             boundaries),
    v(make_field("v", 3, false, {"x", "y", "z"})),
    p(make_field("p", 1)),
    T(make_field("T", 1)),
    ddt_v(make_field("ddt_v", 3)),
    ddt_p(make_field("ddt_p", 1)),
    ddt_T(make_field("ddt_T", 1))
{
    evolves(v, ddt_v);
    evolves(p, ddt_p);
    evolves(T, ddt_T);
}

inline void convection_t::compute_rates()
{
    fill_halo(v);
    fill_halo(p);
    fill_halo(T);
    launch("convection_ddt_v_ddt_p_ddt_T", {&ddt_v, &ddt_p, &ddt_T}, {&v, &p, &T});
}
