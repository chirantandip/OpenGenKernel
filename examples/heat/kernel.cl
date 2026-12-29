//@ option KERNEL_OPTIMIZE auto
//@ option KERNEL_ORDER 2
//@ halo 1
//@ axes xy
//@ zero MeanGradient_1 MeanGradient_2
//@ pattern MeanGradient 1 0 0
//@ field c 1
//@ field mu 1
//@ field T 1
//@ field ddt_c 1
//@ field ddt_T 1
//@ evolves c ddt_c
//@ stores mu
//@ evolves T ddt_T
//@ fill_halo c
//@ fill_halo T
//@ launch heat_in_alloy_mu mu c
//@ fill_halo mu
//@ launch heat_in_alloy_ddt_c_ddt_T ddt_c,ddt_T mu c T

// auto: 15 operations, 5 loads, 1 stores, at most 7 live values
static inline void heat_in_alloy_mu_point(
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
    const real_t xi_0 = 2*c0_0_0_0;
    const real_t xi_1 = -xi_0;
    const real_t xi_7 = -Kappa*(idx2_0*(c0_1_0_0 + c0_m1_0_0 + xi_1) + idx2_1*(c0_0_1_0 + c0_0_m1_0 + xi_1)) + WellHeight*xi_0*(c0_0_0_0 - 1)*(xi_0 - 1);
    ans[0] = xi_7;
}

__kernel void heat_in_alloy_mu(
    const real3 inv_dxyz_,
    __global real_t* restrict mu,
    const long4 mu_frame_,
    __global const real_t* restrict c,
    const long4 c_frame_)
{
    real_t ans[1];
    heat_in_alloy_mu_point(
        ans,
        stencil_at(c, c_frame_, this_point(), inv_dxyz_));
    const long to_mu = offset_of(mu_frame_, this_point());
    mu[to_mu + 0*COMPONENT] = ans[0];
}

// auto: 120 operations, 15 loads, 2 stores, at most 10 live values
static inline void heat_in_alloy_ddt_c_ddt_T_point(
    real_t* ans_ddt_c,
    real_t* ans_ddt_T,
    const stencil_t mu,
    const stencil_t c,
    const stencil_t T)
{
    const long3 str_T = T.stride;
    const long3 str_c = c.stride;
    const long3 str_mu = mu.stride;
    const real_t idx_0 = mu.inv_dxyz.x;
    const real_t idx2_0 = mu.inv_dxyz.x*mu.inv_dxyz.x;
    const real_t idx2_1 = mu.inv_dxyz.y*mu.inv_dxyz.y;
    const real_t T0_m1_0_0 = T.data[-str_T.x];
    const real_t T0_0_m1_0 = T.data[-str_T.y];
    const real_t T0_0_0_0 = T.data[0];
    const real_t T0_0_1_0 = T.data[str_T.y];
    const real_t T0_1_0_0 = T.data[str_T.x];
    const real_t c0_m1_0_0 = c.data[-str_c.x];
    const real_t c0_0_m1_0 = c.data[-str_c.y];
    const real_t c0_0_0_0 = c.data[0];
    const real_t c0_0_1_0 = c.data[str_c.y];
    const real_t c0_1_0_0 = c.data[str_c.x];
    const real_t mu0_m1_0_0 = mu.data[-str_mu.x];
    const real_t mu0_0_m1_0 = mu.data[-str_mu.y];
    const real_t mu0_0_0_0 = mu.data[0];
    const real_t mu0_0_1_0 = mu.data[str_mu.y];
    const real_t mu0_1_0_0 = mu.data[str_mu.x];
    const real_t xi_0 = -2*mu0_0_0_0;
    const real_t xi_5 = exp(LogRatio*(c0_0_0_0 - 0.5));
    const real_t xi_7 = exp(LogRatio*(c0_1_0_0 - 0.5));
    const real_t xi_11 = exp(LogRatio*(c0_m1_0_0 - 0.5));
    const real_t xi_21 = (xi_5 + exp(LogRatio*(c0_0_1_0 - 0.5)))*(T0_0_0_0 - T0_0_1_0) + (xi_5 + exp(LogRatio*(c0_0_m1_0 - 0.5)))*(T0_0_0_0 - T0_0_m1_0);
    const real_t xi_23 = idx2_0*((xi_11 + xi_5)*(T0_0_0_0 - T0_m1_0_0) + (xi_5 + xi_7)*(T0_0_0_0 - T0_1_0_0)) + idx2_1*xi_21 - idx_0*(-xi_11 + xi_7);
    ans_ddt_c[0] = Mobility*(idx2_0*(mu0_1_0_0 + mu0_m1_0_0 + xi_0) + idx2_1*(mu0_0_1_0 + mu0_0_m1_0 + xi_0));
    ans_ddt_T[0] = -1.0/2.0*xi_23;
}

__kernel void heat_in_alloy_ddt_c_ddt_T(
    const real3 inv_dxyz_,
    __global real_t* restrict ddt_c,
    const long4 ddt_c_frame_,
    __global real_t* restrict ddt_T,
    const long4 ddt_T_frame_,
    __global const real_t* restrict mu,
    const long4 mu_frame_,
    __global const real_t* restrict c,
    const long4 c_frame_,
    __global const real_t* restrict T,
    const long4 T_frame_)
{
    real_t ans_ddt_c[1];
    real_t ans_ddt_T[1];
    heat_in_alloy_ddt_c_ddt_T_point(
        ans_ddt_c,
        ans_ddt_T,
        stencil_at(mu, mu_frame_, this_point(), inv_dxyz_),
        stencil_at(c, c_frame_, this_point(), inv_dxyz_),
        stencil_at(T, T_frame_, this_point(), inv_dxyz_));
    const long to_ddt_c = offset_of(ddt_c_frame_, this_point());
    ddt_c[to_ddt_c + 0*COMPONENT] = ans_ddt_c[0];
    const long to_ddt_T = offset_of(ddt_T_frame_, this_point());
    ddt_T[to_ddt_T + 0*COMPONENT] = ans_ddt_T[0];
}

__kernel void heat_in_alloy_ddt_c_ddt_T_step(
    const real3 inv_dxyz_,
    const real_t dt_,
    __global real_t* restrict ddt_c,
    const long4 ddt_c_frame_,
    __global real_t* restrict ddt_T,
    const long4 ddt_T_frame_,
    __global const real_t* restrict mu,
    const long4 mu_frame_,
    __global const real_t* restrict c,
    const long4 c_frame_,
    __global const real_t* restrict T,
    const long4 T_frame_)
{
    real_t ans_ddt_c[1];
    real_t ans_ddt_T[1];
    heat_in_alloy_ddt_c_ddt_T_point(
        ans_ddt_c,
        ans_ddt_T,
        stencil_at(mu, mu_frame_, this_point(), inv_dxyz_),
        stencil_at(c, c_frame_, this_point(), inv_dxyz_),
        stencil_at(T, T_frame_, this_point(), inv_dxyz_));
    const long to_ddt_c = offset_of(ddt_c_frame_, this_point());
    const long at_c = offset_of(c_frame_, this_point());
    ddt_c[to_ddt_c + 0*COMPONENT] = c[at_c + 0*COMPONENT] + dt_*ans_ddt_c[0];
    const long to_ddt_T = offset_of(ddt_T_frame_, this_point());
    const long at_T = offset_of(T_frame_, this_point());
    ddt_T[to_ddt_T + 0*COMPONENT] = T[at_T + 0*COMPONENT] + dt_*ans_ddt_T[0];
}
