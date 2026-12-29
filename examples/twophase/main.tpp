// two_phase_flow: how main.hpp is done.

#include "cache.hpp"

inline constants_t read_constants(const settings_t& assigned)
{
    constants_t constants;
    read_constant(assigned, "WellHeight", constants.WellHeight);
    read_constant(assigned, "Kappa", constants.Kappa);
    read_constant(assigned, "Mobility", constants.Mobility);
    read_constant(assigned, "Viscosity", constants.Viscosity);
    read_constant(assigned, "SoundSpeed", constants.SoundSpeed);
    return constants;
}

inline values_t values_of(const constants_t& constants)
{
    return {
        {"WellHeight", to_tensor(constants.WellHeight)},
        {"Kappa", to_tensor(constants.Kappa)},
        {"Mobility", to_tensor(constants.Mobility)},
        {"Viscosity", to_tensor(constants.Viscosity)},
        {"SoundSpeed", to_tensor(constants.SoundSpeed)}
    };
}

inline two_phase_flow_t::two_phase_flow_t(const constants_t& constants, const mesh_t& mesh, backend_t& backend,
                                          const boundaries_t& boundaries)
:   solver_t(load_kernels(cache_path, values_of(constants), mesh, backend), halo_of(cache_path), mesh, backend,
             boundaries),
    c(make_field("c", 1)),
    mu(make_field("mu", 1)),
    v(make_field("v", 3, false, {"x", "y", "z"})),
    p(make_field("p", 1)),
    ddt_c(make_field("ddt_c", 1)),
    ddt_v(make_field("ddt_v", 3)),
    ddt_p(make_field("ddt_p", 1))
{
    evolves(c, ddt_c);
    stores(mu);
    evolves(v, ddt_v);
    evolves(p, ddt_p);
}

inline void two_phase_flow_t::compute_rates()
{
    fill_halo(c);
    fill_halo(v);
    fill_halo(p);
    launch("two_phase_flow_mu", {&mu}, {&c});
    fill_halo(mu);
    launch("two_phase_flow_ddt_c_ddt_v_ddt_p", {&ddt_c, &ddt_v, &ddt_p}, {&v, &c, &mu, &p});
}
