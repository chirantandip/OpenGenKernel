//@ option KERNEL_OPTIMIZE auto
//@ option KERNEL_ORDER 2
//@ halo 1
//@ axes xy
//@ zero Mobility_0_1 Mobility_0_2 Mobility_0_3 Mobility_1_0 Mobility_1_2 Mobility_1_3 Mobility_2_0 Mobility_2_1 Mobility_2_3 Mobility_3_0 Mobility_3_1 Mobility_3_2
//@ pattern Kappa 1 2 2 2 2 1 2 2 2 2 1 2 2 2 2 1
//@ pattern Mobility 1 0 0 0 0 1 0 0 0 0 1 0 0 0 0 1
//@ field c 4 SUM_TO_ONE
//@ field mu 4
//@ field ddt_c 4
//@ evolves c ddt_c
//@ stores mu
//@ fill_halo c
//@ launch cahn_hilliard_mu mu c
//@ fill_halo mu
//@ launch cahn_hilliard_ddt_c ddt_c mu c

// auto: 70 operations, 20 loads, 4 stores, at most 20 live values
static inline void cahn_hilliard_mu_point(
    real_t* ans,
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
    const real_t c1_m1_0_0 = c.data[COMPONENT - str_c.x];
    const real_t c1_0_m1_0 = c.data[COMPONENT - str_c.y];
    const real_t c1_0_0_0 = c.data[COMPONENT];
    const real_t c1_0_1_0 = c.data[COMPONENT + str_c.y];
    const real_t c1_1_0_0 = c.data[COMPONENT + str_c.x];
    const real_t c2_m1_0_0 = c.data[2*COMPONENT - str_c.x];
    const real_t c2_0_m1_0 = c.data[2*COMPONENT - str_c.y];
    const real_t c2_0_0_0 = c.data[2*COMPONENT];
    const real_t c2_0_1_0 = c.data[2*COMPONENT + str_c.y];
    const real_t c2_1_0_0 = c.data[2*COMPONENT + str_c.x];
    const real_t c3_m1_0_0 = c.data[3*COMPONENT - str_c.x];
    const real_t c3_0_m1_0 = c.data[3*COMPONENT - str_c.y];
    const real_t c3_0_0_0 = c.data[3*COMPONENT];
    const real_t c3_0_1_0 = c.data[3*COMPONENT + str_c.y];
    const real_t c3_1_0_0 = c.data[3*COMPONENT + str_c.x];
    const real_t xi_0 = 2*c2_0_0_0;
    const real_t xi_1 = -xi_0;
    const real_t xi_4 = idx2_0*(c2_1_0_0 + c2_m1_0_0 + xi_1) + idx2_1*(c2_0_1_0 + c2_0_m1_0 + xi_1);
    const real_t xi_6 = Kappa_0_1*(xi_4);
    const real_t xi_7 = 2*c3_0_0_0;
    const real_t xi_8 = -xi_7;
    const real_t xi_11 = idx2_0*(c3_1_0_0 + c3_m1_0_0 + xi_8) + idx2_1*(c3_0_1_0 + c3_0_m1_0 + xi_8);
    const real_t xi_13 = Kappa_0_1*(xi_11);
    const real_t xi_14 = xi_13 + xi_6;
    const real_t xi_15 = 2*c1_0_0_0;
    const real_t xi_16 = -xi_15;
    const real_t xi_19 = idx2_0*(c1_1_0_0 + c1_m1_0_0 + xi_16) + idx2_1*(c1_0_1_0 + c1_0_m1_0 + xi_16);
    const real_t xi_21 = Kappa_0_1*(xi_19);
    const real_t xi_22 = 2*c0_0_0_0;
    const real_t xi_23 = -xi_22;
    const real_t xi_26 = idx2_0*(c0_1_0_0 + c0_m1_0_0 + xi_23) + idx2_1*(c0_0_1_0 + c0_0_m1_0 + xi_23);
    const real_t xi_31 = Kappa_0_1*(xi_26);
    const real_t xi_35 = xi_21 + xi_31;
    ans[0] = -(-WellHeight*xi_22*(c0_0_0_0 - 1)*(xi_22 - 1) + xi_14 + xi_21 + xi_26);
    ans[1] = -(-WellHeight*xi_15*(c1_0_0_0 - 1)*(xi_15 - 1) + xi_14 + xi_19 + xi_31);
    ans[2] = -(-WellHeight*xi_0*(c2_0_0_0 - 1)*(xi_0 - 1) + xi_13 + xi_35 + xi_4);
    ans[3] = -(-WellHeight*(c3_0_0_0 - 1)*(xi_7 - 1)*xi_7 + xi_11 + xi_35 + xi_6);
}

__kernel void cahn_hilliard_mu(
    const real3 inv_dxyz_,
    __global real_t* restrict mu,
    const long4 mu_frame_,
    __global const real_t* restrict c,
    const long4 c_frame_)
{
    real_t ans[4];
    cahn_hilliard_mu_point(
        ans,
        stencil_at(c, c_frame_, this_point(), inv_dxyz_));
    const long to_mu = offset_of(mu_frame_, this_point());
    mu[to_mu + 0*COMPONENT] = ans[0];
    mu[to_mu + 1*COMPONENT] = ans[1];
    mu[to_mu + 2*COMPONENT] = ans[2];
    mu[to_mu + 3*COMPONENT] = ans[3];
}

// auto: 47 operations, 20 loads, 4 stores, at most 8 live values
static inline void cahn_hilliard_ddt_c_point(
    real_t* ans,
    const stencil_t mu,
    const stencil_t c)
{
    const long3 str_mu = mu.stride;
    const real_t idx2_0 = mu.inv_dxyz.x*mu.inv_dxyz.x;
    const real_t idx2_1 = mu.inv_dxyz.y*mu.inv_dxyz.y;
    const real_t mu0_m1_0_0 = mu.data[-str_mu.x];
    const real_t mu0_0_m1_0 = mu.data[-str_mu.y];
    const real_t mu0_0_0_0 = mu.data[0];
    const real_t mu0_0_1_0 = mu.data[str_mu.y];
    const real_t mu0_1_0_0 = mu.data[str_mu.x];
    const real_t mu1_m1_0_0 = mu.data[COMPONENT - str_mu.x];
    const real_t mu1_0_m1_0 = mu.data[COMPONENT - str_mu.y];
    const real_t mu1_0_0_0 = mu.data[COMPONENT];
    const real_t mu1_0_1_0 = mu.data[COMPONENT + str_mu.y];
    const real_t mu1_1_0_0 = mu.data[COMPONENT + str_mu.x];
    const real_t mu2_m1_0_0 = mu.data[2*COMPONENT - str_mu.x];
    const real_t mu2_0_m1_0 = mu.data[2*COMPONENT - str_mu.y];
    const real_t mu2_0_0_0 = mu.data[2*COMPONENT];
    const real_t mu2_0_1_0 = mu.data[2*COMPONENT + str_mu.y];
    const real_t mu2_1_0_0 = mu.data[2*COMPONENT + str_mu.x];
    const real_t mu3_m1_0_0 = mu.data[3*COMPONENT - str_mu.x];
    const real_t mu3_0_m1_0 = mu.data[3*COMPONENT - str_mu.y];
    const real_t mu3_0_0_0 = mu.data[3*COMPONENT];
    const real_t mu3_0_1_0 = mu.data[3*COMPONENT + str_mu.y];
    const real_t mu3_1_0_0 = mu.data[3*COMPONENT + str_mu.x];
    const real_t xi_0 = -2*mu0_0_0_0;
    const real_t xi_3 = idx2_0*(mu0_1_0_0 + mu0_m1_0_0 + xi_0) + idx2_1*(mu0_0_1_0 + mu0_0_m1_0 + xi_0);
    const real_t xi_4 = -2*mu1_0_0_0;
    const real_t xi_7 = idx2_0*(mu1_1_0_0 + mu1_m1_0_0 + xi_4) + idx2_1*(mu1_0_1_0 + mu1_0_m1_0 + xi_4);
    const real_t xi_8 = -2*mu2_0_0_0;
    const real_t xi_11 = idx2_0*(mu2_1_0_0 + mu2_m1_0_0 + xi_8) + idx2_1*(mu2_0_1_0 + mu2_0_m1_0 + xi_8);
    const real_t xi_12 = -2*mu3_0_0_0;
    const real_t xi_15 = idx2_0*(mu3_1_0_0 + mu3_m1_0_0 + xi_12) + idx2_1*(mu3_0_1_0 + mu3_0_m1_0 + xi_12);
    const real_t xi_17 = -(xi_11 + xi_15 + xi_3 + xi_7);
    ans[0] = (1.0/4.0)*(xi_17 + 4*xi_3);
    ans[1] = (1.0/4.0)*(xi_17 + 4*xi_7);
    ans[2] = (1.0/4.0)*(4*xi_11 + xi_17);
    ans[3] = (1.0/4.0)*(4*xi_15 + xi_17);
}

__kernel void cahn_hilliard_ddt_c(
    const real3 inv_dxyz_,
    __global real_t* restrict ddt_c,
    const long4 ddt_c_frame_,
    __global const real_t* restrict mu,
    const long4 mu_frame_,
    __global const real_t* restrict c,
    const long4 c_frame_)
{
    real_t ans[4];
    cahn_hilliard_ddt_c_point(
        ans,
        stencil_at(mu, mu_frame_, this_point(), inv_dxyz_),
        stencil_at(c, c_frame_, this_point(), inv_dxyz_));
    const long to_ddt_c = offset_of(ddt_c_frame_, this_point());
    ddt_c[to_ddt_c + 0*COMPONENT] = ans[0];
    ddt_c[to_ddt_c + 1*COMPONENT] = ans[1];
    ddt_c[to_ddt_c + 2*COMPONENT] = ans[2];
    ddt_c[to_ddt_c + 3*COMPONENT] = ans[3];
}

__kernel void cahn_hilliard_ddt_c_step(
    const real3 inv_dxyz_,
    const real_t dt_,
    __global real_t* restrict ddt_c,
    const long4 ddt_c_frame_,
    __global const real_t* restrict mu,
    const long4 mu_frame_,
    __global const real_t* restrict c,
    const long4 c_frame_)
{
    real_t ans[4];
    cahn_hilliard_ddt_c_point(
        ans,
        stencil_at(mu, mu_frame_, this_point(), inv_dxyz_),
        stencil_at(c, c_frame_, this_point(), inv_dxyz_));
    const long to_ddt_c = offset_of(ddt_c_frame_, this_point());
    const long at_c = offset_of(c_frame_, this_point());
    ddt_c[to_ddt_c + 0*COMPONENT] = c[at_c + 0*COMPONENT] + dt_*ans[0];
    ddt_c[to_ddt_c + 1*COMPONENT] = c[at_c + 1*COMPONENT] + dt_*ans[1];
    ddt_c[to_ddt_c + 2*COMPONENT] = c[at_c + 2*COMPONENT] + dt_*ans[2];
    ddt_c[to_ddt_c + 3*COMPONENT] = c[at_c + 3*COMPONENT] + dt_*ans[3];
}
