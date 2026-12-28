//@ option KERNEL_ORDER 2
//@ halo 1
//@ axes xy
//@ zero Mobility_0_1 Mobility_0_2 Mobility_0_3 Mobility_1_0 Mobility_1_2 Mobility_1_3 Mobility_2_0 Mobility_2_1 Mobility_2_3 Mobility_3_0 Mobility_3_1 Mobility_3_2
//@ field c 4 SUM_TO_ONE
//@ field mu 4
//@ field ddt_c 4
//@ evolves c ddt_c
//@ stores mu
//@ fill_halo c
//@ launch cahn_hilliard_mu mu c
//@ fill_halo mu
//@ launch cahn_hilliard_ddt_c ddt_c mu

static inline void cahn_hilliard_mu_point(
    __global real_t* restrict ans,
    const stencil_t c)
{
    const long3 str_c = c.stride;
    const real_t idx2_0 = c.inv_dxyz.x*c.inv_dxyz.x;
    const real_t idx2_1 = c.inv_dxyz.y*c.inv_dxyz.y;
    const real_t c0_m1_0_0 = c.data[-str_c.x];
    const real_t c0_0_m1_0 = c.data[-str_c.y];
    const real_t c0_0_0_0 = c.data[0];
    const real_t c0_0_1_0 = c.data[str_c.y];
    const real_t c0_1_0_0 = c.data[str_c.x];
    const real_t c1_m1_0_0 = c.data[1 - str_c.x];
    const real_t c1_0_m1_0 = c.data[1 - str_c.y];
    const real_t c1_0_0_0 = c.data[1];
    const real_t c1_0_1_0 = c.data[str_c.y + 1];
    const real_t c1_1_0_0 = c.data[str_c.x + 1];
    const real_t c2_m1_0_0 = c.data[2 - str_c.x];
    const real_t c2_0_m1_0 = c.data[2 - str_c.y];
    const real_t c2_0_0_0 = c.data[2];
    const real_t c2_0_1_0 = c.data[str_c.y + 2];
    const real_t c2_1_0_0 = c.data[str_c.x + 2];
    const real_t c3_m1_0_0 = c.data[3 - str_c.x];
    const real_t c3_0_m1_0 = c.data[3 - str_c.y];
    const real_t c3_0_0_0 = c.data[3];
    const real_t c3_0_1_0 = c.data[str_c.y + 3];
    const real_t c3_1_0_0 = c.data[str_c.x + 3];
    const real_t xi_0 = 2*c0_0_0_0;
    const real_t xi_1 = -xi_0;
    const real_t xi_2 = idx2_0*(c0_1_0_0 + c0_m1_0_0 + xi_1) + idx2_1*(c0_0_1_0 + c0_0_m1_0 + xi_1);
    const real_t xi_3 = 2*c1_0_0_0;
    const real_t xi_4 = -xi_3;
    const real_t xi_5 = idx2_0*(c1_1_0_0 + c1_m1_0_0 + xi_4) + idx2_1*(c1_0_1_0 + c1_0_m1_0 + xi_4);
    const real_t xi_6 = 2*c2_0_0_0;
    const real_t xi_7 = -xi_6;
    const real_t xi_8 = idx2_0*(c2_1_0_0 + c2_m1_0_0 + xi_7) + idx2_1*(c2_0_1_0 + c2_0_m1_0 + xi_7);
    const real_t xi_9 = 2*c3_0_0_0;
    const real_t xi_10 = -xi_9;
    const real_t xi_11 = idx2_0*(c3_1_0_0 + c3_m1_0_0 + xi_10) + idx2_1*(c3_0_1_0 + c3_0_m1_0 + xi_10);
    ans[0] = 2*c0_0_0_0*WellHeight*(1 - c0_0_0_0)*(1 - xi_0) - Kappa_0_0*xi_2 - Kappa_0_1*xi_5 - Kappa_0_2*xi_8 - Kappa_0_3*xi_11;
    ans[1] = 2*c1_0_0_0*WellHeight*(1 - c1_0_0_0)*(1 - xi_3) - Kappa_1_0*xi_2 - Kappa_1_1*xi_5 - Kappa_1_2*xi_8 - Kappa_1_3*xi_11;
    ans[2] = 2*c2_0_0_0*WellHeight*(1 - c2_0_0_0)*(1 - xi_6) - Kappa_2_0*xi_2 - Kappa_2_1*xi_5 - Kappa_2_2*xi_8 - Kappa_2_3*xi_11;
    ans[3] = 2*c3_0_0_0*WellHeight*(1 - c3_0_0_0)*(1 - xi_9) - Kappa_3_0*xi_2 - Kappa_3_1*xi_5 - Kappa_3_2*xi_8 - Kappa_3_3*xi_11;
}

__kernel void cahn_hilliard_mu(
    const real3 inv_dxyz_,
    __global real_t* restrict mu,
    const long4 mu_frame_,
    __global const real_t* restrict c,
    const long4 c_frame_)
{
    cahn_hilliard_mu_point(
        mu + offset_of(mu_frame_, this_point()),
        stencil_at(c, c_frame_, this_point(), inv_dxyz_));
}

static inline void cahn_hilliard_ddt_c_point(
    __global real_t* restrict ans,
    const stencil_t mu)
{
    const long3 str_mu = mu.stride;
    const real_t idx2_0 = mu.inv_dxyz.x*mu.inv_dxyz.x;
    const real_t idx2_1 = mu.inv_dxyz.y*mu.inv_dxyz.y;
    const real_t mu0_m1_0_0 = mu.data[-str_mu.x];
    const real_t mu0_0_m1_0 = mu.data[-str_mu.y];
    const real_t mu0_0_0_0 = mu.data[0];
    const real_t mu0_0_1_0 = mu.data[str_mu.y];
    const real_t mu0_1_0_0 = mu.data[str_mu.x];
    const real_t mu1_m1_0_0 = mu.data[1 - str_mu.x];
    const real_t mu1_0_m1_0 = mu.data[1 - str_mu.y];
    const real_t mu1_0_0_0 = mu.data[1];
    const real_t mu1_0_1_0 = mu.data[str_mu.y + 1];
    const real_t mu1_1_0_0 = mu.data[str_mu.x + 1];
    const real_t mu2_m1_0_0 = mu.data[2 - str_mu.x];
    const real_t mu2_0_m1_0 = mu.data[2 - str_mu.y];
    const real_t mu2_0_0_0 = mu.data[2];
    const real_t mu2_0_1_0 = mu.data[str_mu.y + 2];
    const real_t mu2_1_0_0 = mu.data[str_mu.x + 2];
    const real_t mu3_m1_0_0 = mu.data[3 - str_mu.x];
    const real_t mu3_0_m1_0 = mu.data[3 - str_mu.y];
    const real_t mu3_0_0_0 = mu.data[3];
    const real_t mu3_0_1_0 = mu.data[str_mu.y + 3];
    const real_t mu3_1_0_0 = mu.data[str_mu.x + 3];
    const real_t xi_0 = -2*mu0_0_0_0;
    const real_t xi_1 = Mobility_0_0*idx2_0*(mu0_1_0_0 + mu0_m1_0_0 + xi_0);
    const real_t xi_2 = Mobility_0_0*idx2_1*(mu0_0_1_0 + mu0_0_m1_0 + xi_0);
    const real_t xi_3 = -2*mu1_0_0_0;
    const real_t xi_4 = Mobility_1_1*idx2_0*(mu1_1_0_0 + mu1_m1_0_0 + xi_3);
    const real_t xi_5 = Mobility_1_1*idx2_1*(mu1_0_1_0 + mu1_0_m1_0 + xi_3);
    const real_t xi_6 = -2*mu2_0_0_0;
    const real_t xi_7 = Mobility_2_2*idx2_0*(mu2_1_0_0 + mu2_m1_0_0 + xi_6);
    const real_t xi_8 = Mobility_2_2*idx2_1*(mu2_0_1_0 + mu2_0_m1_0 + xi_6);
    const real_t xi_9 = -2*mu3_0_0_0;
    const real_t xi_10 = Mobility_3_3*idx2_0*(mu3_1_0_0 + mu3_m1_0_0 + xi_9);
    const real_t xi_11 = Mobility_3_3*idx2_1*(mu3_0_1_0 + mu3_0_m1_0 + xi_9);
    const real_t c_mean = (1.0/4.0)*xi_1 + (1.0/4.0)*xi_10 + (1.0/4.0)*xi_11 + (1.0/4.0)*xi_2 + (1.0/4.0)*xi_4 + (1.0/4.0)*xi_5 + (1.0/4.0)*xi_7 + (1.0/4.0)*xi_8;
    const real_t xi_12 = -c_mean;
    ans[0] = xi_1 + xi_12 + xi_2;
    ans[1] = xi_12 + xi_4 + xi_5;
    ans[2] = xi_12 + xi_7 + xi_8;
    ans[3] = xi_10 + xi_11 + xi_12;
}

__kernel void cahn_hilliard_ddt_c(
    const real3 inv_dxyz_,
    __global real_t* restrict ddt_c,
    const long4 ddt_c_frame_,
    __global const real_t* restrict mu,
    const long4 mu_frame_)
{
    cahn_hilliard_ddt_c_point(
        ddt_c + offset_of(ddt_c_frame_, this_point()),
        stencil_at(mu, mu_frame_, this_point(), inv_dxyz_));
}
