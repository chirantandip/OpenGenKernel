// heat_in_alloy: how main.hpp is done.

#include "cache.hpp"

inline constants_t read_constants(const settings_t& assigned)
{
    constants_t constants;
    read_constant(assigned, "WellHeight", constants.WellHeight);
    read_constant(assigned, "Kappa", constants.Kappa);
    read_constant(assigned, "Mobility", constants.Mobility);
    read_constant(assigned, "LogRatio", constants.LogRatio);
    read_constant(assigned, "MeanGradient", constants.MeanGradient);
    return constants;
}

inline values_t values_of(const constants_t& constants)
{
    return {
        {"WellHeight", to_tensor(constants.WellHeight)},
        {"Kappa", to_tensor(constants.Kappa)},
        {"Mobility", to_tensor(constants.Mobility)},
        {"LogRatio", to_tensor(constants.LogRatio)},
        {"MeanGradient", to_tensor(constants.MeanGradient)}
    };
}

inline heat_in_alloy_t::heat_in_alloy_t(const constants_t& constants, const mesh_t& mesh, backend_t& backend,
                                        const boundaries_t& boundaries)
:   solver_t(load_kernels(cache_path, values_of(constants), mesh, backend), halo_of(cache_path), mesh, backend,
             boundaries),
    c(make_field("c", 1)),
    mu(make_field("mu", 1)),
    T(make_field("T", 1)),
    ddt_c(make_field("ddt_c", 1)),
    ddt_T(make_field("ddt_T", 1))
{
    evolves(c, ddt_c);
    stores(mu);
    evolves(T, ddt_T);
}

inline void heat_in_alloy_t::compute_rates()
{
    fill_halo(c);
    fill_halo(T);
    launch("heat_in_alloy_mu", {&mu}, {&c});
    fill_halo(mu);
    launch("heat_in_alloy_ddt_c_ddt_T", {&ddt_c, &ddt_T}, {&mu, &c, &T});
}
