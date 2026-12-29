// kobayashi: how main.hpp is done.

#include "cache.hpp"

inline constants_t read_constants(const settings_t& assigned)
{
    constants_t constants;
    read_constant(assigned, "Epsilon", constants.Epsilon);
    read_constant(assigned, "TwoFold", constants.TwoFold);
    read_constant(assigned, "Cubic", constants.Cubic);
    read_constant(assigned, "Hexagonal", constants.Hexagonal);
    read_constant(assigned, "Tau", constants.Tau);
    read_constant(assigned, "Alpha", constants.Alpha);
    read_constant(assigned, "Gamma", constants.Gamma);
    read_constant(assigned, "Melting", constants.Melting);
    read_constant(assigned, "LatentHeat", constants.LatentHeat);
    read_constant(assigned, "SmallGradient", constants.SmallGradient);
    read_constant(assigned, "Rotation", constants.Rotation);
    return constants;
}

inline values_t values_of(const constants_t& constants)
{
    return {
        {"Epsilon", to_tensor(constants.Epsilon)},
        {"TwoFold", to_tensor(constants.TwoFold)},
        {"Cubic", to_tensor(constants.Cubic)},
        {"Hexagonal", to_tensor(constants.Hexagonal)},
        {"Tau", to_tensor(constants.Tau)},
        {"Alpha", to_tensor(constants.Alpha)},
        {"Gamma", to_tensor(constants.Gamma)},
        {"Melting", to_tensor(constants.Melting)},
        {"LatentHeat", to_tensor(constants.LatentHeat)},
        {"SmallGradient", to_tensor(constants.SmallGradient)},
        {"Rotation", to_tensor(constants.Rotation)}
    };
}

inline kobayashi_t::kobayashi_t(const constants_t& constants, const mesh_t& mesh, backend_t& backend,
                                const boundaries_t& boundaries)
:   solver_t(load_kernels(cache_path, values_of(constants), mesh, backend), halo_of(cache_path), mesh, backend,
             boundaries),
    phi(make_field("phi", 1)),
    T(make_field("T", 1)),
    ddt_phi(make_field("ddt_phi", 1)),
    ddt_T(make_field("ddt_T", 1))
{
    evolves(phi, ddt_phi);
    evolves(T, ddt_T);
}

inline void kobayashi_t::compute_rates()
{
    fill_halo(phi);
    fill_halo(T);
    launch("kobayashi_ddt_phi_ddt_T", {&ddt_phi, &ddt_T}, {&phi, &T});
}
