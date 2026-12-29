//@ option KERNEL_OPTIMIZE auto
//@ option KERNEL_ORDER 2
//@ halo 1
//@ axes xy
//@ zero
//@ field c 1
//@ field mu 1
//@ field v 3
//@ field p 1
//@ field ddt_c 1
//@ field ddt_v 3
//@ field ddt_p 1
//@ reflect v x y z
//@ evolves c ddt_c
//@ stores mu
//@ evolves v ddt_v
//@ evolves p ddt_p
//@ fill_halo c
//@ fill_halo v
//@ fill_halo p
//@ launch two_phase_flow_mu mu c
//@ fill_halo mu
//@ launch two_phase_flow_ddt_c_ddt_v_ddt_p ddt_c,ddt_v,ddt_p v c mu p

// auto: 15 operations, 5 loads, 1 stores, at most 7 live values
static inline void two_phase_flow_mu_point(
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

__kernel void two_phase_flow_mu(
    const real3 inv_dxyz_,
    __global real_t* restrict mu,
    const long4 mu_frame_,
    __global const real_t* restrict c,
    const long4 c_frame_)
{
    real_t ans[1];
    two_phase_flow_mu_point(
        ans,
        stencil_at(c, c_frame_, this_point(), inv_dxyz_));
    const long to_mu = offset_of(mu_frame_, this_point());
    mu[to_mu + 0*COMPONENT] = ans[0];
}

// auto: 141 operations, 30 loads, 5 stores, at most 24 live values
static inline void two_phase_flow_ddt_c_ddt_v_ddt_p_point(
    real_t* ans_ddt_c,
    real_t* ans_ddt_v,
    real_t* ans_ddt_p,
    const stencil_t v,
    const stencil_t c,
    const stencil_t mu,
    const stencil_t p)
{
    const long3 str_c = c.stride;
    const long3 str_mu = mu.stride;
    const long3 str_p = p.stride;
    const long3 str_v = v.stride;
    const real_t idx_0 = v.inv_dxyz.x;
    const real_t idx_1 = v.inv_dxyz.y;
    const real_t idx2_0 = v.inv_dxyz.x*v.inv_dxyz.x;
    const real_t idx2_1 = v.inv_dxyz.y*v.inv_dxyz.y;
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
    const real_t p0_m1_0_0 = p.data[-str_p.x];
    const real_t p0_0_m1_0 = p.data[-str_p.y];
    const real_t p0_0_0_0 = p.data[0];
    const real_t p0_0_1_0 = p.data[str_p.y];
    const real_t p0_1_0_0 = p.data[str_p.x];
    const real_t v0_m1_0_0 = v.data[-str_v.x];
    const real_t v0_0_m1_0 = v.data[-str_v.y];
    const real_t v0_0_0_0 = v.data[0];
    const real_t v0_0_1_0 = v.data[str_v.y];
    const real_t v0_1_0_0 = v.data[str_v.x];
    const real_t v1_m1_0_0 = v.data[COMPONENT - str_v.x];
    const real_t v1_0_m1_0 = v.data[COMPONENT - str_v.y];
    const real_t v1_0_0_0 = v.data[COMPONENT];
    const real_t v1_0_1_0 = v.data[COMPONENT + str_v.y];
    const real_t v1_1_0_0 = v.data[COMPONENT + str_v.x];
    const real_t v2_m1_0_0 = v.data[2*COMPONENT - str_v.x];
    const real_t v2_0_m1_0 = v.data[2*COMPONENT - str_v.y];
    const real_t v2_0_0_0 = v.data[2*COMPONENT];
    const real_t v2_0_1_0 = v.data[2*COMPONENT + str_v.y];
    const real_t v2_1_0_0 = v.data[2*COMPONENT + str_v.x];
    const real_t xi_2 = -2*mu0_0_0_0;
    const real_t xi_6 = -2*Mobility*(idx2_0*(mu0_1_0_0 + mu0_m1_0_0 + xi_2) + idx2_1*(mu0_0_1_0 + mu0_0_m1_0 + xi_2)) + idx_0*(c0_1_0_0*v0_1_0_0 - c0_m1_0_0*v0_m1_0_0) + idx_1*(c0_0_1_0*v1_0_1_0 - c0_0_m1_0*v1_0_m1_0);
    const real_t xi_7 = p0_1_0_0 - p0_m1_0_0;
    const real_t xi_10 = v0_1_0_0 - v0_m1_0_0;
    const real_t xi_11 = 0.5*v0_0_0_0;
    const real_t xi_12 = c0_0_0_0*(mu0_1_0_0 - mu0_m1_0_0) + xi_10*xi_11 + xi_7 + 0.5*((v0_1_0_0*v0_1_0_0) - (v0_m1_0_0*v0_m1_0_0));
    const real_t xi_15 = 0.5*v1_0_0_0;
    const real_t xi_17 = -2*v0_0_0_0;
    const real_t xi_21 = 2*Viscosity;
    const real_t xi_22 = idx_0*xi_12 + idx_1*(0.5*(v0_0_1_0*v1_0_1_0 - v0_0_m1_0*v1_0_m1_0) + (v0_0_1_0 - v0_0_m1_0)*xi_15) - (idx2_0*(v0_1_0_0 + v0_m1_0_0 + xi_17) + idx2_1*(v0_0_1_0 + v0_0_m1_0 + xi_17))*xi_21;
    const real_t xi_23 = p0_0_1_0 - p0_0_m1_0;
    const real_t xi_26 = v1_0_1_0 - v1_0_m1_0;
    const real_t xi_27 = c0_0_0_0*(mu0_0_1_0 - mu0_0_m1_0) + xi_15*xi_26 + xi_23 + 0.5*((v1_0_1_0*v1_0_1_0) - (v1_0_m1_0*v1_0_m1_0));
    const real_t xi_31 = -2*v1_0_0_0;
    const real_t xi_35 = idx_0*(xi_11*(v1_1_0_0 - v1_m1_0_0) + 0.5*(v0_1_0_0*v1_1_0_0 - v0_m1_0_0*v1_m1_0_0)) + idx_1*xi_27 - xi_21*(idx2_0*(v1_1_0_0 + v1_m1_0_0 + xi_31) + idx2_1*(v1_0_1_0 + v1_0_m1_0 + xi_31));
    const real_t xi_42 = -2*v2_0_0_0;
    const real_t xi_46 = -Viscosity*(idx2_0*(v2_1_0_0 + v2_m1_0_0 + xi_42) + idx2_1*(v2_0_1_0 + v2_0_m1_0 + xi_42)) + idx_0*(0.25*v0_0_0_0*(v2_1_0_0 - v2_m1_0_0) + 0.25*(v0_1_0_0*v2_1_0_0 - v0_m1_0_0*v2_m1_0_0)) + idx_1*(0.25*v1_0_0_0*(v2_0_1_0 - v2_0_m1_0) + 0.25*(v1_0_1_0*v2_0_1_0 - v1_0_m1_0*v2_0_m1_0));
    const real_t xi_47 = -2*p0_0_0_0;
    const real_t xi_52 = v0_0_0_0*idx_0*xi_7 + v1_0_0_0*idx_1*xi_23 + (SoundSpeed*SoundSpeed)*(idx_0*xi_10 + idx_1*xi_26) - xi_21*(idx2_0*(p0_1_0_0 + p0_m1_0_0 + xi_47) + idx2_1*(p0_0_1_0 + p0_0_m1_0 + xi_47));
    ans_ddt_c[0] = -1.0/2.0*xi_6;
    ans_ddt_v[0] = -1.0/2.0*xi_22;
    ans_ddt_v[1] = -1.0/2.0*xi_35;
    ans_ddt_v[2] = -xi_46;
    ans_ddt_p[0] = -1.0/2.0*xi_52;
}

__kernel void two_phase_flow_ddt_c_ddt_v_ddt_p(
    const real3 inv_dxyz_,
    __global real_t* restrict ddt_c,
    const long4 ddt_c_frame_,
    __global real_t* restrict ddt_v,
    const long4 ddt_v_frame_,
    __global real_t* restrict ddt_p,
    const long4 ddt_p_frame_,
    __global const real_t* restrict v,
    const long4 v_frame_,
    __global const real_t* restrict c,
    const long4 c_frame_,
    __global const real_t* restrict mu,
    const long4 mu_frame_,
    __global const real_t* restrict p,
    const long4 p_frame_)
{
    real_t ans_ddt_c[1];
    real_t ans_ddt_v[3];
    real_t ans_ddt_p[1];
    two_phase_flow_ddt_c_ddt_v_ddt_p_point(
        ans_ddt_c,
        ans_ddt_v,
        ans_ddt_p,
        stencil_at(v, v_frame_, this_point(), inv_dxyz_),
        stencil_at(c, c_frame_, this_point(), inv_dxyz_),
        stencil_at(mu, mu_frame_, this_point(), inv_dxyz_),
        stencil_at(p, p_frame_, this_point(), inv_dxyz_));
    const long to_ddt_c = offset_of(ddt_c_frame_, this_point());
    ddt_c[to_ddt_c + 0*COMPONENT] = ans_ddt_c[0];
    const long to_ddt_v = offset_of(ddt_v_frame_, this_point());
    ddt_v[to_ddt_v + 0*COMPONENT] = ans_ddt_v[0];
    ddt_v[to_ddt_v + 1*COMPONENT] = ans_ddt_v[1];
    ddt_v[to_ddt_v + 2*COMPONENT] = ans_ddt_v[2];
    const long to_ddt_p = offset_of(ddt_p_frame_, this_point());
    ddt_p[to_ddt_p + 0*COMPONENT] = ans_ddt_p[0];
}

__kernel void two_phase_flow_ddt_c_ddt_v_ddt_p_step(
    const real3 inv_dxyz_,
    const real_t dt_,
    __global real_t* restrict ddt_c,
    const long4 ddt_c_frame_,
    __global real_t* restrict ddt_v,
    const long4 ddt_v_frame_,
    __global real_t* restrict ddt_p,
    const long4 ddt_p_frame_,
    __global const real_t* restrict v,
    const long4 v_frame_,
    __global const real_t* restrict c,
    const long4 c_frame_,
    __global const real_t* restrict mu,
    const long4 mu_frame_,
    __global const real_t* restrict p,
    const long4 p_frame_)
{
    real_t ans_ddt_c[1];
    real_t ans_ddt_v[3];
    real_t ans_ddt_p[1];
    two_phase_flow_ddt_c_ddt_v_ddt_p_point(
        ans_ddt_c,
        ans_ddt_v,
        ans_ddt_p,
        stencil_at(v, v_frame_, this_point(), inv_dxyz_),
        stencil_at(c, c_frame_, this_point(), inv_dxyz_),
        stencil_at(mu, mu_frame_, this_point(), inv_dxyz_),
        stencil_at(p, p_frame_, this_point(), inv_dxyz_));
    const long to_ddt_c = offset_of(ddt_c_frame_, this_point());
    const long at_c = offset_of(c_frame_, this_point());
    ddt_c[to_ddt_c + 0*COMPONENT] = c[at_c + 0*COMPONENT] + dt_*ans_ddt_c[0];
    const long to_ddt_v = offset_of(ddt_v_frame_, this_point());
    const long at_v = offset_of(v_frame_, this_point());
    ddt_v[to_ddt_v + 0*COMPONENT] = v[at_v + 0*COMPONENT] + dt_*ans_ddt_v[0];
    ddt_v[to_ddt_v + 1*COMPONENT] = v[at_v + 1*COMPONENT] + dt_*ans_ddt_v[1];
    ddt_v[to_ddt_v + 2*COMPONENT] = v[at_v + 2*COMPONENT] + dt_*ans_ddt_v[2];
    const long to_ddt_p = offset_of(ddt_p_frame_, this_point());
    const long at_p = offset_of(p_frame_, this_point());
    ddt_p[to_ddt_p + 0*COMPONENT] = p[at_p + 0*COMPONENT] + dt_*ans_ddt_p[0];
}
