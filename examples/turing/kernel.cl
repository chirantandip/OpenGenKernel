//@ option KERNEL_OPTIMIZE auto
//@ option KERNEL_ORDER 2
//@ halo 1
//@ axes xy
//@ zero
//@ field u 1
//@ field v 1
//@ field ddt_u 1
//@ field ddt_v 1
//@ evolves u ddt_u
//@ evolves v ddt_v
//@ fill_halo u
//@ fill_halo v
//@ launch schnakenberg_ddt_u_ddt_v ddt_u,ddt_v u v

// auto: 27 operations, 10 loads, 2 stores, at most 7 live values
static inline void schnakenberg_ddt_u_ddt_v_point(
    real_t* ans_ddt_u,
    real_t* ans_ddt_v,
    const stencil_t u,
    const stencil_t v)
{
    const long3 str_u = u.stride;
    const long3 str_v = v.stride;
    const real_t idx2_0 = u.inv_dxyz.x*u.inv_dxyz.x;
    const real_t idx2_1 = u.inv_dxyz.y*u.inv_dxyz.y;
    const real_t u0_m1_0_0 = u.data[-str_u.x];
    const real_t u0_0_m1_0 = u.data[-str_u.y];
    const real_t u0_0_0_0 = u.data[0];
    const real_t u0_0_1_0 = u.data[str_u.y];
    const real_t u0_1_0_0 = u.data[str_u.x];
    const real_t v0_m1_0_0 = v.data[-str_v.x];
    const real_t v0_0_m1_0 = v.data[-str_v.y];
    const real_t v0_0_0_0 = v.data[0];
    const real_t v0_0_1_0 = v.data[str_v.y];
    const real_t v0_1_0_0 = v.data[str_v.x];
    const real_t xi_0 = -2*u0_0_0_0;
    const real_t xi_4 = (u0_0_0_0*u0_0_0_0)*v0_0_0_0;
    const real_t xi_6 = DiffusionU*(idx2_0*(u0_1_0_0 + u0_m1_0_0 + xi_0) + idx2_1*(u0_0_1_0 + u0_0_m1_0 + xi_0)) + Rate*(-u0_0_0_0 + A + xi_4);
    const real_t xi_7 = -2*v0_0_0_0;
    const real_t xi_12 = DiffusionV*(idx2_0*(v0_1_0_0 + v0_m1_0_0 + xi_7) + idx2_1*(v0_0_1_0 + v0_0_m1_0 + xi_7)) - Rate*(-B + xi_4);
    ans_ddt_u[0] = xi_6;
    ans_ddt_v[0] = xi_12;
}

__kernel void schnakenberg_ddt_u_ddt_v(
    const real3 inv_dxyz_,
    __global real_t* restrict ddt_u,
    const long4 ddt_u_frame_,
    __global real_t* restrict ddt_v,
    const long4 ddt_v_frame_,
    __global const real_t* restrict u,
    const long4 u_frame_,
    __global const real_t* restrict v,
    const long4 v_frame_)
{
    real_t ans_ddt_u[1];
    real_t ans_ddt_v[1];
    schnakenberg_ddt_u_ddt_v_point(
        ans_ddt_u,
        ans_ddt_v,
        stencil_at(u, u_frame_, this_point(), inv_dxyz_),
        stencil_at(v, v_frame_, this_point(), inv_dxyz_));
    const long to_ddt_u = offset_of(ddt_u_frame_, this_point());
    ddt_u[to_ddt_u + 0*COMPONENT] = ans_ddt_u[0];
    const long to_ddt_v = offset_of(ddt_v_frame_, this_point());
    ddt_v[to_ddt_v + 0*COMPONENT] = ans_ddt_v[0];
}

__kernel void schnakenberg_ddt_u_ddt_v_step(
    const real3 inv_dxyz_,
    const real_t dt_,
    __global real_t* restrict ddt_u,
    const long4 ddt_u_frame_,
    __global real_t* restrict ddt_v,
    const long4 ddt_v_frame_,
    __global const real_t* restrict u,
    const long4 u_frame_,
    __global const real_t* restrict v,
    const long4 v_frame_)
{
    real_t ans_ddt_u[1];
    real_t ans_ddt_v[1];
    schnakenberg_ddt_u_ddt_v_point(
        ans_ddt_u,
        ans_ddt_v,
        stencil_at(u, u_frame_, this_point(), inv_dxyz_),
        stencil_at(v, v_frame_, this_point(), inv_dxyz_));
    const long to_ddt_u = offset_of(ddt_u_frame_, this_point());
    const long at_u = offset_of(u_frame_, this_point());
    ddt_u[to_ddt_u + 0*COMPONENT] = u[at_u + 0*COMPONENT] + dt_*ans_ddt_u[0];
    const long to_ddt_v = offset_of(ddt_v_frame_, this_point());
    const long at_v = offset_of(v_frame_, this_point());
    ddt_v[to_ddt_v + 0*COMPONENT] = v[at_v + 0*COMPONENT] + dt_*ans_ddt_v[0];
}
