// allen_cahn_aniso: how main.hpp is done.

#include "cache.hpp"

inline constants_t read_constants(const settings_t& assigned)
{
    constants_t constants;
    read_size(assigned, "NumPhases", constants.NumPhases, 7);        // the kernels are made for this size
    read_size(assigned, "NumSolutes", constants.NumSolutes, 1);        // the kernels are made for this size
    read_constant(assigned, "WellHeight", constants.WellHeight);
    read_constant(assigned, "Drive", constants.Drive);
    read_constant(assigned, "Mobility", constants.Mobility);
    read_constant(assigned, "SmallGradient", constants.SmallGradient);
    read_constant(assigned, "Solute", constants.Solute);
    read_constant(assigned, "Diffusivity", constants.Diffusivity);
    read_constant(assigned, "BulkEnergy", constants.BulkEnergy);
    read_constant(assigned, "Excess", constants.Excess);
    read_constant(assigned, "Kappa", constants.Kappa);
    read_constant(assigned, "TwoFold", constants.TwoFold);
    read_constant(assigned, "Cubic", constants.Cubic);
    read_constant(assigned, "Hexagonal", constants.Hexagonal);
    read_constant(assigned, "Rotation", constants.Rotation);
    return constants;
}

inline values_t values_of(const constants_t& constants)
{
    return {
        {"NumPhases", to_tensor(constants.NumPhases)},
        {"NumSolutes", to_tensor(constants.NumSolutes)},
        {"WellHeight", to_tensor(constants.WellHeight)},
        {"Drive", to_tensor(constants.Drive)},
        {"Mobility", to_tensor(constants.Mobility)},
        {"SmallGradient", to_tensor(constants.SmallGradient)},
        {"Solute", to_tensor(constants.Solute)},
        {"Diffusivity", to_tensor(constants.Diffusivity)},
        {"BulkEnergy", to_tensor(constants.BulkEnergy)},
        {"Excess", to_tensor(constants.Excess)},
        {"Kappa", to_tensor(constants.Kappa)},
        {"TwoFold", to_tensor(constants.TwoFold)},
        {"Cubic", to_tensor(constants.Cubic)},
        {"Hexagonal", to_tensor(constants.Hexagonal)},
        {"Rotation", to_tensor(constants.Rotation)}
    };
}

inline allen_cahn_aniso_t::allen_cahn_aniso_t(const constants_t& constants, const mesh_t& mesh, backend_t& backend,
                                              const boundaries_t& boundaries)
:   solver_t(load_kernels(cache_path, values_of(constants), mesh, backend), halo_of(cache_path), mesh, backend,
             boundaries),
    phi(make_field("phi", 7, true)),
    mu(make_field("mu", 7)),
    u(make_field("u", 1)),
    ddt_phi(make_field("ddt_phi", 7)),
    ddt_u(make_field("ddt_u", 1))
{
    evolves(phi, ddt_phi);
    stores(mu);
    evolves(u, ddt_u);
}

inline void allen_cahn_aniso_t::compute_rates()
{
    fill_halo(phi);
    fill_halo(u);
    launch("allen_cahn_aniso_mu", {&mu}, {&phi, &u});
    fill_halo(mu);
    launch("allen_cahn_aniso_ddt_phi_ddt_u", {&ddt_phi, &ddt_u}, {&mu, &phi, &u});
}
