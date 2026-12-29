//@ option KERNEL_OPTIMIZE auto
//@ option KERNEL_ORDER 2
//@ halo 1
//@ axes xy
//@ zero Kappa_0_0 Kappa_1_1 Kappa_2_2 WellHeight_0_0 WellHeight_1_1 WellHeight_2_2 BulkEnergy_0 Mobility_0_1 Mobility_0_2 Mobility_1_0 Mobility_1_2 Mobility_2_0 Mobility_2_1
//@ pattern Kappa 0 1 1 1 0 1 1 1 0
//@ pattern WellHeight 0 1 1 1 0 1 1 1 0
//@ pattern BulkEnergy 0 2 -2
//@ pattern Mobility 1 0 0 0 1 0 0 0 1
//@ field phi 3 SUM_TO_ONE
//@ field ddt_phi 3
//@ evolves phi ddt_phi
//@ fill_halo phi
//@ launch allen_cahn_multiphase_ddt_phi ddt_phi phi

// auto: 60 operations, 15 loads, 3 stores, at most 16 live values
static inline void allen_cahn_multiphase_ddt_phi_point(
    real_t* ans,
    const stencil_t phi)
{
    const long3 str_phi = phi.stride;
    const real_t idx2_0 = phi.inv_dxyz.x*phi.inv_dxyz.x;
    const real_t idx2_1 = phi.inv_dxyz.y*phi.inv_dxyz.y;
    const real_t phi0_m1_0_0 = phi.data[-str_phi.x];
    const real_t phi0_0_m1_0 = phi.data[-str_phi.y];
    const real_t phi0_0_0_0 = phi.data[0];
    const real_t phi0_0_1_0 = phi.data[str_phi.y];
    const real_t phi0_1_0_0 = phi.data[str_phi.x];
    const real_t phi1_m1_0_0 = phi.data[COMPONENT - str_phi.x];
    const real_t phi1_0_m1_0 = phi.data[COMPONENT - str_phi.y];
    const real_t phi1_0_0_0 = phi.data[COMPONENT];
    const real_t phi1_0_1_0 = phi.data[COMPONENT + str_phi.y];
    const real_t phi1_1_0_0 = phi.data[COMPONENT + str_phi.x];
    const real_t phi2_m1_0_0 = phi.data[2*COMPONENT - str_phi.x];
    const real_t phi2_0_m1_0 = phi.data[2*COMPONENT - str_phi.y];
    const real_t phi2_0_0_0 = phi.data[2*COMPONENT];
    const real_t phi2_0_1_0 = phi.data[2*COMPONENT + str_phi.y];
    const real_t phi2_1_0_0 = phi.data[2*COMPONENT + str_phi.x];
    const real_t xi_1 = (phi2_0_0_0*phi2_0_0_0);
    const real_t xi_2 = (phi0_0_0_0*phi0_0_0_0);
    const real_t xi_3 = 3*BulkEnergy_1;
    const real_t xi_5 = 2*phi2_0_0_0;
    const real_t xi_6 = -xi_5;
    const real_t xi_7 = phi2_1_0_0 + phi2_m1_0_0 + xi_6;
    const real_t xi_8 = 2*phi0_0_0_0;
    const real_t xi_9 = -xi_8;
    const real_t xi_10 = phi0_1_0_0 + phi0_m1_0_0 + xi_9;
    const real_t xi_12 = phi2_0_1_0 + phi2_0_m1_0 + xi_6;
    const real_t xi_13 = phi0_0_1_0 + phi0_0_m1_0 + xi_9;
    const real_t xi_15 = 2*phi1_0_0_0;
    const real_t xi_16 = idx2_0*(xi_10 + xi_7) + idx2_1*(xi_12 + xi_13) + xi_15*(-(phi1_0_0_0 - 1)*xi_3 + xi_1 + xi_2);
    const real_t xi_18 = (phi1_0_0_0*phi1_0_0_0);
    const real_t xi_20 = -xi_15;
    const real_t xi_21 = phi1_1_0_0 + phi1_m1_0_0 + xi_20;
    const real_t xi_23 = phi1_0_1_0 + phi1_0_m1_0 + xi_20;
    const real_t xi_25 = idx2_0*(xi_10 + xi_21) + idx2_1*(xi_13 + xi_23) + ((phi2_0_0_0 - 1)*xi_3 + xi_18 + xi_2)*xi_5;
    const real_t xi_29 = idx2_0*(xi_21 + xi_7) + idx2_1*(xi_12 + xi_23) + (xi_1 + xi_18)*xi_8;
    const real_t xi_31 = -(xi_16 + xi_25 + xi_29);
    ans[0] = -1.0/3.0*(3*xi_29 + xi_31);
    ans[1] = -1.0/3.0*(3*xi_16 + xi_31);
    ans[2] = -1.0/3.0*(3*xi_25 + xi_31);
}

__kernel void allen_cahn_multiphase_ddt_phi(
    const real3 inv_dxyz_,
    __global real_t* restrict ddt_phi,
    const long4 ddt_phi_frame_,
    __global const real_t* restrict phi,
    const long4 phi_frame_)
{
    real_t ans[3];
    allen_cahn_multiphase_ddt_phi_point(
        ans,
        stencil_at(phi, phi_frame_, this_point(), inv_dxyz_));
    const long to_ddt_phi = offset_of(ddt_phi_frame_, this_point());
    ddt_phi[to_ddt_phi + 0*COMPONENT] = ans[0];
    ddt_phi[to_ddt_phi + 1*COMPONENT] = ans[1];
    ddt_phi[to_ddt_phi + 2*COMPONENT] = ans[2];
}

__kernel void allen_cahn_multiphase_ddt_phi_step(
    const real3 inv_dxyz_,
    const real_t dt_,
    __global real_t* restrict ddt_phi,
    const long4 ddt_phi_frame_,
    __global const real_t* restrict phi,
    const long4 phi_frame_)
{
    real_t ans[3];
    allen_cahn_multiphase_ddt_phi_point(
        ans,
        stencil_at(phi, phi_frame_, this_point(), inv_dxyz_));
    const long to_ddt_phi = offset_of(ddt_phi_frame_, this_point());
    const long at_phi = offset_of(phi_frame_, this_point());
    ddt_phi[to_ddt_phi + 0*COMPONENT] = phi[at_phi + 0*COMPONENT] + dt_*ans[0];
    ddt_phi[to_ddt_phi + 1*COMPONENT] = phi[at_phi + 1*COMPONENT] + dt_*ans[1];
    ddt_phi[to_ddt_phi + 2*COMPONENT] = phi[at_phi + 2*COMPONENT] + dt_*ans[2];
}
