//@ option KERNEL_ORDER 2
//@ halo 1
//@ axes xy
//@ zero Kappa_0_0 Kappa_1_1 Kappa_2_2 WellHeight_0_0 WellHeight_1_1 WellHeight_2_2 BulkEnergy_0 Mobility_0_1 Mobility_0_2 Mobility_1_0 Mobility_1_2 Mobility_2_0 Mobility_2_1
//@ field phi 3 SUM_TO_ONE
//@ field ddt_phi 3
//@ evolves phi ddt_phi
//@ fill_halo phi
//@ launch allen_cahn_multiphase_ddt_phi ddt_phi phi

static inline void allen_cahn_multiphase_ddt_phi_point(
    __global real_t* restrict ans,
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
    const real_t phi1_m1_0_0 = phi.data[1 - str_phi.x];
    const real_t phi1_0_m1_0 = phi.data[1 - str_phi.y];
    const real_t phi1_0_0_0 = phi.data[1];
    const real_t phi1_0_1_0 = phi.data[str_phi.y + 1];
    const real_t phi1_1_0_0 = phi.data[str_phi.x + 1];
    const real_t phi2_m1_0_0 = phi.data[2 - str_phi.x];
    const real_t phi2_0_m1_0 = phi.data[2 - str_phi.y];
    const real_t phi2_0_0_0 = phi.data[2];
    const real_t phi2_0_1_0 = phi.data[str_phi.y + 2];
    const real_t phi2_1_0_0 = phi.data[str_phi.x + 2];
    const real_t xi_0 = (phi1_0_0_0*phi1_0_0_0);
    const real_t xi_1 = 2*phi0_0_0_0;
    const real_t xi_2 = (phi2_0_0_0*phi2_0_0_0);
    const real_t xi_3 = 2*phi1_0_0_0;
    const real_t xi_4 = -xi_3;
    const real_t xi_5 = idx2_0*(phi1_1_0_0 + phi1_m1_0_0 + xi_4) + idx2_1*(phi1_0_1_0 + phi1_0_m1_0 + xi_4);
    const real_t xi_6 = 2*phi2_0_0_0;
    const real_t xi_7 = -xi_6;
    const real_t xi_8 = idx2_0*(phi2_1_0_0 + phi2_m1_0_0 + xi_7) + idx2_1*(phi2_0_1_0 + phi2_0_m1_0 + xi_7);
    const real_t xi_9 = Mobility_0_0*(Kappa_0_1*xi_5 + Kappa_0_2*xi_8 + WellHeight_0_1*xi_0*xi_1 + WellHeight_0_2*xi_1*xi_2);
    const real_t xi_10 = (phi0_0_0_0*phi0_0_0_0);
    const real_t xi_11 = -xi_1;
    const real_t xi_12 = idx2_0*(phi0_1_0_0 + phi0_m1_0_0 + xi_11) + idx2_1*(phi0_0_1_0 + phi0_0_m1_0 + xi_11);
    const real_t xi_13 = Mobility_1_1*(6*phi1_0_0_0*BulkEnergy_1*(1 - phi1_0_0_0) + Kappa_1_0*xi_12 + Kappa_1_2*xi_8 + WellHeight_1_0*xi_10*xi_3 + WellHeight_1_2*xi_2*xi_3);
    const real_t xi_14 = Mobility_2_2*(6*phi2_0_0_0*BulkEnergy_2*(1 - phi2_0_0_0) + Kappa_2_0*xi_12 + Kappa_2_1*xi_5 + WellHeight_2_0*xi_10*xi_6 + WellHeight_2_1*xi_0*xi_6);
    const real_t phi_mean = -1.0/3.0*xi_13 - 1.0/3.0*xi_14 - 1.0/3.0*xi_9;
    ans[0] = -phi_mean - xi_9;
    ans[1] = -phi_mean - xi_13;
    ans[2] = -phi_mean - xi_14;
}

__kernel void allen_cahn_multiphase_ddt_phi(
    const real3 inv_dxyz_,
    __global real_t* restrict ddt_phi,
    const long4 ddt_phi_frame_,
    __global const real_t* restrict phi,
    const long4 phi_frame_)
{
    allen_cahn_multiphase_ddt_phi_point(
        ddt_phi + offset_of(ddt_phi_frame_, this_point()),
        stencil_at(phi, phi_frame_, this_point(), inv_dxyz_));
}
