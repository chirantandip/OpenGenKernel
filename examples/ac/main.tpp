// allen_cahn_multiphase: how main.hpp is done.

#include "cache.hpp"

inline constants_t read_constants(const settings_t& assigned)
{
    constants_t constants;
    read_size(assigned, "NumPhases", constants.NumPhases, 3);        // the kernels are made for this size
    read_constant(assigned, "Kappa", constants.Kappa);
    read_constant(assigned, "WellHeight", constants.WellHeight);
    read_constant(assigned, "BulkEnergy", constants.BulkEnergy);
    read_constant(assigned, "Mobility", constants.Mobility);
    return constants;
}

inline values_t values_of(const constants_t& constants)
{
    return {
        {"NumPhases", to_tensor(constants.NumPhases)},
        {"Kappa", to_tensor(constants.Kappa)},
        {"WellHeight", to_tensor(constants.WellHeight)},
        {"BulkEnergy", to_tensor(constants.BulkEnergy)},
        {"Mobility", to_tensor(constants.Mobility)}
    };
}

inline allen_cahn_multiphase_t::allen_cahn_multiphase_t(const constants_t& constants, const mesh_t& mesh, backend_t& backend,
                                                        const boundaries_t& boundaries)
:   solver_t(load_kernels(cache_path, values_of(constants), mesh, backend), halo_of(cache_path), mesh, backend,
             boundaries),
    phi(make_field("phi", 3, true)),
    ddt_phi(make_field("ddt_phi", 3))
{
    evolves(phi, ddt_phi);
}

inline void allen_cahn_multiphase_t::compute_rates()
{
    fill_halo(phi);
    launch("allen_cahn_multiphase_ddt_phi", {&ddt_phi}, {&phi});
}
