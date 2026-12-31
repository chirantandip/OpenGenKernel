// cahn_hilliard_aniso: how main.hpp is done.

#include "cache.hpp"

inline constants_t read_constants(const settings_t& assigned)
{
    constants_t constants;
    read_size(assigned, "NumComps", constants.NumComps, 4);        // the kernels are made for this size
    read_constant(assigned, "WellHeight", constants.WellHeight);
    read_constant(assigned, "SmallGradient", constants.SmallGradient);
    read_constant(assigned, "Excess", constants.Excess);
    read_constant(assigned, "Kappa", constants.Kappa);
    read_constant(assigned, "TwoFold", constants.TwoFold);
    read_constant(assigned, "Cubic", constants.Cubic);
    read_constant(assigned, "Hexagonal", constants.Hexagonal);
    read_constant(assigned, "Rotation", constants.Rotation);
    read_constant(assigned, "Mobility", constants.Mobility);
    read_constant(assigned, "Reaction", constants.Reaction);
    return constants;
}

inline values_t values_of(const constants_t& constants)
{
    return {
        {"NumComps", to_tensor(constants.NumComps)},
        {"WellHeight", to_tensor(constants.WellHeight)},
        {"SmallGradient", to_tensor(constants.SmallGradient)},
        {"Excess", to_tensor(constants.Excess)},
        {"Kappa", to_tensor(constants.Kappa)},
        {"TwoFold", to_tensor(constants.TwoFold)},
        {"Cubic", to_tensor(constants.Cubic)},
        {"Hexagonal", to_tensor(constants.Hexagonal)},
        {"Rotation", to_tensor(constants.Rotation)},
        {"Mobility", to_tensor(constants.Mobility)},
        {"Reaction", to_tensor(constants.Reaction)}
    };
}

inline cahn_hilliard_aniso_t::cahn_hilliard_aniso_t(const constants_t& constants, const mesh_t& mesh, backend_t& backend,
                                                    const boundaries_t& boundaries)
:   solver_t(load_kernels(cache_path, values_of(constants), mesh, backend), halo_of(cache_path), mesh, backend,
             boundaries),
    c(make_field("c", 4, true)),
    mu(make_field("mu", 4)),
    ddt_c(make_field("ddt_c", 4))
{
    evolves(c, ddt_c);
    stores(mu);
}

inline void cahn_hilliard_aniso_t::compute_rates()
{
    fill_halo(c);
    launch("cahn_hilliard_aniso_mu", {&mu}, {&c});
    fill_halo(mu);
    launch("cahn_hilliard_aniso_ddt_c", {&ddt_c}, {&mu, &c});
}
