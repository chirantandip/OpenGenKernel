//@ option KERNEL_OPTIMIZE auto
//@ option KERNEL_ORDER 2
//@ halo 1
//@ axes xy
//@ zero
//@ field v 3
//@ field p 1
//@ field ddt_v 3
//@ field ddt_p 1
//@ reflect v x y z
//@ evolves v ddt_v
//@ evolves p ddt_p
//@ fill_halo v
//@ fill_halo p
//@ launch navier_stokes_ddt_v_ddt_p ddt_v,ddt_p v p

// auto: 114 operations, 20 loads, 4 stores, at most 23 live values
static inline void navier_stokes_ddt_v_ddt_p_point(
    real_t* ans_ddt_v,
    real_t* ans_ddt_p,
    const stencil_t v,
    const stencil_t p)
{
    const long3 str_p = p.stride;
    const long3 str_v = v.stride;
    const real_t idx_0 = v.inv_dxyz.x;
    const real_t idx_1 = v.inv_dxyz.y;
    const real_t idx2_0 = v.inv_dxyz.x*v.inv_dxyz.x;
    const real_t idx2_1 = v.inv_dxyz.y*v.inv_dxyz.y;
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
    const real_t xi_1 = -2*v0_0_0_0;
    const real_t xi_8 = idx_0*(p0_1_0_0 - p0_m1_0_0);
    const real_t xi_10 = idx_0*(v0_1_0_0 - v0_m1_0_0);
    const real_t xi_11 = 0.5*idx_0;
    const real_t xi_12 = 0.5*idx_1;
    const real_t xi_13 = 2*Viscosity;
    const real_t xi_14 = 0.5*v0_0_0_0*xi_10 + v1_0_0_0*xi_12*(v0_0_1_0 - v0_0_m1_0) + (v0_0_1_0*v1_0_1_0 - v0_0_m1_0*v1_0_m1_0)*xi_12 + xi_11*((v0_1_0_0*v0_1_0_0) - (v0_m1_0_0*v0_m1_0_0)) - xi_13*(idx2_0*(v0_1_0_0 + v0_m1_0_0 + xi_1) + idx2_1*(v0_0_1_0 + v0_0_m1_0 + xi_1)) + xi_8;
    const real_t xi_16 = -2*v1_0_0_0;
    const real_t xi_23 = idx_1*(p0_0_1_0 - p0_0_m1_0);
    const real_t xi_25 = idx_1*(v1_0_1_0 - v1_0_m1_0);
    const real_t xi_26 = v0_0_0_0*xi_11*(v1_1_0_0 - v1_m1_0_0) + 0.5*v1_0_0_0*xi_25 + xi_11*(v0_1_0_0*v1_1_0_0 - v0_m1_0_0*v1_m1_0_0) + xi_12*((v1_0_1_0*v1_0_1_0) - (v1_0_m1_0*v1_0_m1_0)) - xi_13*(idx2_0*(v1_1_0_0 + v1_m1_0_0 + xi_16) + idx2_1*(v1_0_1_0 + v1_0_m1_0 + xi_16)) + xi_23;
    const real_t xi_29 = -2*v2_0_0_0;
    const real_t xi_35 = 0.25*idx_0;
    const real_t xi_36 = 0.25*idx_1;
    const real_t xi_37 = v0_0_0_0*(v2_1_0_0 - v2_m1_0_0)*xi_35 + v1_0_0_0*(v2_0_1_0 - v2_0_m1_0)*xi_36 - Viscosity*(idx2_0*(v2_1_0_0 + v2_m1_0_0 + xi_29) + idx2_1*(v2_0_1_0 + v2_0_m1_0 + xi_29)) + (v0_1_0_0*v2_1_0_0 - v0_m1_0_0*v2_m1_0_0)*xi_35 + (v1_0_1_0*v2_0_1_0 - v1_0_m1_0*v2_0_m1_0)*xi_36;
    const real_t xi_38 = -2*p0_0_0_0;
    const real_t xi_43 = v0_0_0_0*xi_8 + v1_0_0_0*xi_23 + (SoundSpeed*SoundSpeed)*(xi_10 + xi_25) - xi_13*(idx2_0*(p0_1_0_0 + p0_m1_0_0 + xi_38) + idx2_1*(p0_0_1_0 + p0_0_m1_0 + xi_38));
    ans_ddt_v[0] = -1.0/2.0*xi_14;
    ans_ddt_v[1] = -1.0/2.0*xi_26;
    ans_ddt_v[2] = -xi_37;
    ans_ddt_p[0] = -1.0/2.0*xi_43;
}

__kernel void navier_stokes_ddt_v_ddt_p(
    const real3 inv_dxyz_,
    __global real_t* restrict ddt_v,
    const long4 ddt_v_frame_,
    __global real_t* restrict ddt_p,
    const long4 ddt_p_frame_,
    __global const real_t* restrict v,
    const long4 v_frame_,
    __global const real_t* restrict p,
    const long4 p_frame_)
{
    real_t ans_ddt_v[3];
    real_t ans_ddt_p[1];
    navier_stokes_ddt_v_ddt_p_point(
        ans_ddt_v,
        ans_ddt_p,
        stencil_at(v, v_frame_, this_point(), inv_dxyz_),
        stencil_at(p, p_frame_, this_point(), inv_dxyz_));
    const long to_ddt_v = offset_of(ddt_v_frame_, this_point());
    ddt_v[to_ddt_v + 0*COMPONENT] = ans_ddt_v[0];
    ddt_v[to_ddt_v + 1*COMPONENT] = ans_ddt_v[1];
    ddt_v[to_ddt_v + 2*COMPONENT] = ans_ddt_v[2];
    const long to_ddt_p = offset_of(ddt_p_frame_, this_point());
    ddt_p[to_ddt_p + 0*COMPONENT] = ans_ddt_p[0];
}

__kernel void navier_stokes_ddt_v_ddt_p_step(
    const real3 inv_dxyz_,
    const real_t dt_,
    __global real_t* restrict ddt_v,
    const long4 ddt_v_frame_,
    __global real_t* restrict ddt_p,
    const long4 ddt_p_frame_,
    __global const real_t* restrict v,
    const long4 v_frame_,
    __global const real_t* restrict p,
    const long4 p_frame_)
{
    real_t ans_ddt_v[3];
    real_t ans_ddt_p[1];
    navier_stokes_ddt_v_ddt_p_point(
        ans_ddt_v,
        ans_ddt_p,
        stencil_at(v, v_frame_, this_point(), inv_dxyz_),
        stencil_at(p, p_frame_, this_point(), inv_dxyz_));
    const long to_ddt_v = offset_of(ddt_v_frame_, this_point());
    const long at_v = offset_of(v_frame_, this_point());
    ddt_v[to_ddt_v + 0*COMPONENT] = v[at_v + 0*COMPONENT] + dt_*ans_ddt_v[0];
    ddt_v[to_ddt_v + 1*COMPONENT] = v[at_v + 1*COMPONENT] + dt_*ans_ddt_v[1];
    ddt_v[to_ddt_v + 2*COMPONENT] = v[at_v + 2*COMPONENT] + dt_*ans_ddt_v[2];
    const long to_ddt_p = offset_of(ddt_p_frame_, this_point());
    const long at_p = offset_of(p_frame_, this_point());
    ddt_p[to_ddt_p + 0*COMPONENT] = p[at_p + 0*COMPONENT] + dt_*ans_ddt_p[0];
}
