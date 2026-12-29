//@ option KERNEL_OPTIMIZE auto
//@ option KERNEL_ORDER 2
//@ halo 1
//@ axes xy
//@ zero Buoyancy_0 Buoyancy_2 MeanGradient_0 MeanGradient_2
//@ pattern Buoyancy 0 2 0
//@ pattern MeanGradient 0 2 0
//@ field v 3
//@ field p 1
//@ field T 1
//@ field ddt_v 3
//@ field ddt_p 1
//@ field ddt_T 1
//@ reflect v x y z
//@ evolves v ddt_v
//@ evolves p ddt_p
//@ evolves T ddt_T
//@ fill_halo v
//@ fill_halo p
//@ fill_halo T
//@ launch convection_ddt_v_ddt_p_ddt_T ddt_v,ddt_p,ddt_T v p T

// auto: 139 operations, 25 loads, 5 stores, at most 28 live values
static inline void convection_ddt_v_ddt_p_ddt_T_point(
    real_t* ans_ddt_v,
    real_t* ans_ddt_p,
    real_t* ans_ddt_T,
    const stencil_t v,
    const stencil_t p,
    const stencil_t T)
{
    const long3 str_T = T.stride;
    const long3 str_p = p.stride;
    const long3 str_v = v.stride;
    const real_t idx_0 = v.inv_dxyz.x;
    const real_t idx_1 = v.inv_dxyz.y;
    const real_t idx2_0 = v.inv_dxyz.x*v.inv_dxyz.x;
    const real_t idx2_1 = v.inv_dxyz.y*v.inv_dxyz.y;
    const real_t T0_m1_0_0 = T.data[-str_T.x];
    const real_t T0_0_m1_0 = T.data[-str_T.y];
    const real_t T0_0_0_0 = T.data[0];
    const real_t T0_0_1_0 = T.data[str_T.y];
    const real_t T0_1_0_0 = T.data[str_T.x];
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
    const real_t xi_16 = 2*v1_0_0_0;
    const real_t xi_17 = -xi_16;
    const real_t xi_24 = idx_1*(v1_0_1_0 - v1_0_m1_0);
    const real_t xi_26 = idx_1*(p0_0_1_0 - p0_0_m1_0);
    const real_t xi_27 = 2*T0_0_0_0;
    const real_t xi_28 = v0_0_0_0*xi_11*(v1_1_0_0 - v1_m1_0_0) + 0.5*v1_0_0_0*xi_24 - Buoyancy_1*xi_27 + xi_11*(v0_1_0_0*v1_1_0_0 - v0_m1_0_0*v1_m1_0_0) + xi_12*((v1_0_1_0*v1_0_1_0) - (v1_0_m1_0*v1_0_m1_0)) - xi_13*(idx2_0*(v1_1_0_0 + v1_m1_0_0 + xi_17) + idx2_1*(v1_0_1_0 + v1_0_m1_0 + xi_17)) + xi_26;
    const real_t xi_31 = -2*v2_0_0_0;
    const real_t xi_37 = 0.25*idx_0;
    const real_t xi_38 = 0.25*idx_1;
    const real_t xi_39 = v0_0_0_0*(v2_1_0_0 - v2_m1_0_0)*xi_37 + v1_0_0_0*(v2_0_1_0 - v2_0_m1_0)*xi_38 - Viscosity*(idx2_0*(v2_1_0_0 + v2_m1_0_0 + xi_31) + idx2_1*(v2_0_1_0 + v2_0_m1_0 + xi_31)) + (v0_1_0_0*v2_1_0_0 - v0_m1_0_0*v2_m1_0_0)*xi_37 + (v1_0_1_0*v2_0_1_0 - v1_0_m1_0*v2_0_m1_0)*xi_38;
    const real_t xi_40 = -2*p0_0_0_0;
    const real_t xi_45 = v0_0_0_0*xi_8 + v1_0_0_0*xi_26 + (SoundSpeed*SoundSpeed)*(xi_10 + xi_24) - xi_13*(idx2_0*(p0_1_0_0 + p0_m1_0_0 + xi_40) + idx2_1*(p0_0_1_0 + p0_0_m1_0 + xi_40));
    const real_t xi_48 = -xi_27;
    const real_t xi_52 = 2*Diffusivity*(idx2_0*(T0_1_0_0 + T0_m1_0_0 + xi_48) + idx2_1*(T0_0_1_0 + T0_0_m1_0 + xi_48)) + MeanGradient_1*xi_16 - idx_0*(T0_1_0_0*v0_1_0_0 - T0_m1_0_0*v0_m1_0_0) - idx_1*(T0_0_1_0*v1_0_1_0 - T0_0_m1_0*v1_0_m1_0);
    ans_ddt_v[0] = -1.0/2.0*xi_14;
    ans_ddt_v[1] = -1.0/2.0*xi_28;
    ans_ddt_v[2] = -xi_39;
    ans_ddt_p[0] = -1.0/2.0*xi_45;
    ans_ddt_T[0] = (1.0/2.0)*xi_52;
}

__kernel void convection_ddt_v_ddt_p_ddt_T(
    const real3 inv_dxyz_,
    __global real_t* restrict ddt_v,
    const long4 ddt_v_frame_,
    __global real_t* restrict ddt_p,
    const long4 ddt_p_frame_,
    __global real_t* restrict ddt_T,
    const long4 ddt_T_frame_,
    __global const real_t* restrict v,
    const long4 v_frame_,
    __global const real_t* restrict p,
    const long4 p_frame_,
    __global const real_t* restrict T,
    const long4 T_frame_)
{
    real_t ans_ddt_v[3];
    real_t ans_ddt_p[1];
    real_t ans_ddt_T[1];
    convection_ddt_v_ddt_p_ddt_T_point(
        ans_ddt_v,
        ans_ddt_p,
        ans_ddt_T,
        stencil_at(v, v_frame_, this_point(), inv_dxyz_),
        stencil_at(p, p_frame_, this_point(), inv_dxyz_),
        stencil_at(T, T_frame_, this_point(), inv_dxyz_));
    const long to_ddt_v = offset_of(ddt_v_frame_, this_point());
    ddt_v[to_ddt_v + 0*COMPONENT] = ans_ddt_v[0];
    ddt_v[to_ddt_v + 1*COMPONENT] = ans_ddt_v[1];
    ddt_v[to_ddt_v + 2*COMPONENT] = ans_ddt_v[2];
    const long to_ddt_p = offset_of(ddt_p_frame_, this_point());
    ddt_p[to_ddt_p + 0*COMPONENT] = ans_ddt_p[0];
    const long to_ddt_T = offset_of(ddt_T_frame_, this_point());
    ddt_T[to_ddt_T + 0*COMPONENT] = ans_ddt_T[0];
}

__kernel void convection_ddt_v_ddt_p_ddt_T_step(
    const real3 inv_dxyz_,
    const real_t dt_,
    __global real_t* restrict ddt_v,
    const long4 ddt_v_frame_,
    __global real_t* restrict ddt_p,
    const long4 ddt_p_frame_,
    __global real_t* restrict ddt_T,
    const long4 ddt_T_frame_,
    __global const real_t* restrict v,
    const long4 v_frame_,
    __global const real_t* restrict p,
    const long4 p_frame_,
    __global const real_t* restrict T,
    const long4 T_frame_)
{
    real_t ans_ddt_v[3];
    real_t ans_ddt_p[1];
    real_t ans_ddt_T[1];
    convection_ddt_v_ddt_p_ddt_T_point(
        ans_ddt_v,
        ans_ddt_p,
        ans_ddt_T,
        stencil_at(v, v_frame_, this_point(), inv_dxyz_),
        stencil_at(p, p_frame_, this_point(), inv_dxyz_),
        stencil_at(T, T_frame_, this_point(), inv_dxyz_));
    const long to_ddt_v = offset_of(ddt_v_frame_, this_point());
    const long at_v = offset_of(v_frame_, this_point());
    ddt_v[to_ddt_v + 0*COMPONENT] = v[at_v + 0*COMPONENT] + dt_*ans_ddt_v[0];
    ddt_v[to_ddt_v + 1*COMPONENT] = v[at_v + 1*COMPONENT] + dt_*ans_ddt_v[1];
    ddt_v[to_ddt_v + 2*COMPONENT] = v[at_v + 2*COMPONENT] + dt_*ans_ddt_v[2];
    const long to_ddt_p = offset_of(ddt_p_frame_, this_point());
    const long at_p = offset_of(p_frame_, this_point());
    ddt_p[to_ddt_p + 0*COMPONENT] = p[at_p + 0*COMPONENT] + dt_*ans_ddt_p[0];
    const long to_ddt_T = offset_of(ddt_T_frame_, this_point());
    const long at_T = offset_of(T_frame_, this_point());
    ddt_T[to_ddt_T + 0*COMPONENT] = T[at_T + 0*COMPONENT] + dt_*ans_ddt_T[0];
}
