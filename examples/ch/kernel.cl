//@ halo 1
//@ zero Mobility_0_1 Mobility_0_2 Mobility_0_3 Mobility_1_0 Mobility_1_2 Mobility_1_3 Mobility_2_0 Mobility_2_1 Mobility_2_3 Mobility_3_0 Mobility_3_1 Mobility_3_2
//@ field c 4 SUM_TO_ONE
//@ field mu 4
//@ field ddt_c 4
//@ evolve c ddt_c
//@ kernel cahn_hilliard_mu mu c
//@ kernel cahn_hilliard_ddt_c ddt_c mu

static inline void cahn_hilliard_mu_point(
    __global real_t* restrict ans,
    const stencil_t c)
{
    const long3 str_c = c.stride;
    const real_t idx2_0 = c.inv_dxyz.x*c.inv_dxyz.x;
    const real_t idx2_1 = c.inv_dxyz.y*c.inv_dxyz.y;
    const real_t idx2_2 = c.inv_dxyz.z*c.inv_dxyz.z;
    const real_t c0_m1_0_0 = c.data[-str_c.x];
    const real_t c0_0_m1_0 = c.data[-str_c.y];
    const real_t c0_0_0_m1 = c.data[-str_c.z];
    const real_t c0_0_0_0 = c.data[0];
    const real_t c0_0_0_1 = c.data[str_c.z];
    const real_t c0_0_1_0 = c.data[str_c.y];
    const real_t c0_1_0_0 = c.data[str_c.x];
    const real_t c1_m1_0_0 = c.data[-str_c.x + 1];
    const real_t c1_0_m1_0 = c.data[-str_c.y + 1];
    const real_t c1_0_0_m1 = c.data[-str_c.z + 1];
    const real_t c1_0_0_0 = c.data[1];
    const real_t c1_0_0_1 = c.data[str_c.z + 1];
    const real_t c1_0_1_0 = c.data[str_c.y + 1];
    const real_t c1_1_0_0 = c.data[str_c.x + 1];
    const real_t c2_m1_0_0 = c.data[-str_c.x + 2];
    const real_t c2_0_m1_0 = c.data[-str_c.y + 2];
    const real_t c2_0_0_m1 = c.data[-str_c.z + 2];
    const real_t c2_0_0_0 = c.data[2];
    const real_t c2_0_0_1 = c.data[str_c.z + 2];
    const real_t c2_0_1_0 = c.data[str_c.y + 2];
    const real_t c2_1_0_0 = c.data[str_c.x + 2];
    const real_t c3_m1_0_0 = c.data[-str_c.x + 3];
    const real_t c3_0_m1_0 = c.data[-str_c.y + 3];
    const real_t c3_0_0_m1 = c.data[-str_c.z + 3];
    const real_t c3_0_0_0 = c.data[3];
    const real_t c3_0_0_1 = c.data[str_c.z + 3];
    const real_t c3_0_1_0 = c.data[str_c.y + 3];
    const real_t c3_1_0_0 = c.data[str_c.x + 3];
    const real_t xi_0 = 2.0 * c0_0_0_0;
    const real_t xi_1 = -1.0 * xi_0;
    const real_t xi_2 = idx2_0 * (xi_1 + c0_1_0_0 + c0_m1_0_0) + idx2_1 * (xi_1 + c0_0_1_0 + c0_0_m1_0) + idx2_2 * (xi_1 + c0_0_0_m1 + c0_0_0_1);
    const real_t xi_3 = 2.0 * c1_0_0_0;
    const real_t xi_4 = -1.0 * xi_3;
    const real_t xi_5 = idx2_0 * (xi_4 + c1_1_0_0 + c1_m1_0_0) + idx2_1 * (xi_4 + c1_0_1_0 + c1_0_m1_0) + idx2_2 * (xi_4 + c1_0_0_m1 + c1_0_0_1);
    const real_t xi_6 = 2.0 * c2_0_0_0;
    const real_t xi_7 = -1.0 * xi_6;
    const real_t xi_8 = idx2_0 * (xi_7 + c2_1_0_0 + c2_m1_0_0) + idx2_1 * (xi_7 + c2_0_1_0 + c2_0_m1_0) + idx2_2 * (xi_7 + c2_0_0_m1 + c2_0_0_1);
    const real_t xi_9 = 2.0 * c3_0_0_0;
    const real_t xi_10 = -1.0 * xi_9;
    const real_t xi_11 = idx2_0 * (xi_10 + c3_1_0_0 + c3_m1_0_0) + idx2_1 * (xi_10 + c3_0_1_0 + c3_0_m1_0) + idx2_2 * (xi_10 + c3_0_0_m1 + c3_0_0_1);
    ans[0] = -1.0 * xi_11 * Kappa_0_3 - xi_2 * Kappa_0_0 - xi_5 * Kappa_0_1 - xi_8 * Kappa_0_2 + 2.0 * WellHeight * (1.0 - xi_0) * (1.0 - c0_0_0_0) * c0_0_0_0;
    ans[1] = -1.0 * xi_11 * Kappa_1_3 - xi_2 * Kappa_1_0 - xi_5 * Kappa_1_1 - xi_8 * Kappa_1_2 + 2.0 * WellHeight * (1.0 - xi_3) * (1.0 - c1_0_0_0) * c1_0_0_0;
    ans[2] = -1.0 * xi_11 * Kappa_2_3 - xi_2 * Kappa_2_0 - xi_5 * Kappa_2_1 - xi_8 * Kappa_2_2 + 2.0 * WellHeight * (1.0 - xi_6) * (1.0 - c2_0_0_0) * c2_0_0_0;
    ans[3] = -1.0 * xi_11 * Kappa_3_3 - xi_2 * Kappa_3_0 - xi_5 * Kappa_3_1 - xi_8 * Kappa_3_2 + 2.0 * WellHeight * (1.0 - xi_9) * (1.0 - c3_0_0_0) * c3_0_0_0;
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
    const real_t idx2_2 = mu.inv_dxyz.z*mu.inv_dxyz.z;
    const real_t mu0_m1_0_0 = mu.data[-str_mu.x];
    const real_t mu0_0_m1_0 = mu.data[-str_mu.y];
    const real_t mu0_0_0_m1 = mu.data[-str_mu.z];
    const real_t mu0_0_0_0 = mu.data[0];
    const real_t mu0_0_0_1 = mu.data[str_mu.z];
    const real_t mu0_0_1_0 = mu.data[str_mu.y];
    const real_t mu0_1_0_0 = mu.data[str_mu.x];
    const real_t mu1_m1_0_0 = mu.data[-str_mu.x + 1];
    const real_t mu1_0_m1_0 = mu.data[-str_mu.y + 1];
    const real_t mu1_0_0_m1 = mu.data[-str_mu.z + 1];
    const real_t mu1_0_0_0 = mu.data[1];
    const real_t mu1_0_0_1 = mu.data[str_mu.z + 1];
    const real_t mu1_0_1_0 = mu.data[str_mu.y + 1];
    const real_t mu1_1_0_0 = mu.data[str_mu.x + 1];
    const real_t mu2_m1_0_0 = mu.data[-str_mu.x + 2];
    const real_t mu2_0_m1_0 = mu.data[-str_mu.y + 2];
    const real_t mu2_0_0_m1 = mu.data[-str_mu.z + 2];
    const real_t mu2_0_0_0 = mu.data[2];
    const real_t mu2_0_0_1 = mu.data[str_mu.z + 2];
    const real_t mu2_0_1_0 = mu.data[str_mu.y + 2];
    const real_t mu2_1_0_0 = mu.data[str_mu.x + 2];
    const real_t mu3_m1_0_0 = mu.data[-str_mu.x + 3];
    const real_t mu3_0_m1_0 = mu.data[-str_mu.y + 3];
    const real_t mu3_0_0_m1 = mu.data[-str_mu.z + 3];
    const real_t mu3_0_0_0 = mu.data[3];
    const real_t mu3_0_0_1 = mu.data[str_mu.z + 3];
    const real_t mu3_0_1_0 = mu.data[str_mu.y + 3];
    const real_t mu3_1_0_0 = mu.data[str_mu.x + 3];
    const real_t __c_1_0o4_0 = 1.0 / 4.0;
    const real_t xi_0 = -2.0 * mu0_0_0_0;
    const real_t xi_1 = idx2_0 * Mobility_0_0 * (xi_0 + mu0_1_0_0 + mu0_m1_0_0);
    const real_t xi_2 = idx2_1 * Mobility_0_0 * (xi_0 + mu0_0_1_0 + mu0_0_m1_0);
    const real_t xi_3 = idx2_2 * Mobility_0_0 * (xi_0 + mu0_0_0_m1 + mu0_0_0_1);
    const real_t xi_4 = -2.0 * mu1_0_0_0;
    const real_t xi_5 = idx2_0 * Mobility_1_1 * (xi_4 + mu1_1_0_0 + mu1_m1_0_0);
    const real_t xi_6 = idx2_1 * Mobility_1_1 * (xi_4 + mu1_0_1_0 + mu1_0_m1_0);
    const real_t xi_7 = idx2_2 * Mobility_1_1 * (xi_4 + mu1_0_0_m1 + mu1_0_0_1);
    const real_t xi_8 = -2.0 * mu2_0_0_0;
    const real_t xi_9 = idx2_0 * Mobility_2_2 * (xi_8 + mu2_1_0_0 + mu2_m1_0_0);
    const real_t xi_10 = idx2_1 * Mobility_2_2 * (xi_8 + mu2_0_1_0 + mu2_0_m1_0);
    const real_t xi_11 = idx2_2 * Mobility_2_2 * (xi_8 + mu2_0_0_m1 + mu2_0_0_1);
    const real_t xi_12 = -2.0 * mu3_0_0_0;
    const real_t xi_13 = idx2_0 * Mobility_3_3 * (xi_12 + mu3_1_0_0 + mu3_m1_0_0);
    const real_t xi_14 = idx2_1 * Mobility_3_3 * (xi_12 + mu3_0_1_0 + mu3_0_m1_0);
    const real_t xi_15 = idx2_2 * Mobility_3_3 * (xi_12 + mu3_0_0_m1 + mu3_0_0_1);
    const real_t c_mean = __c_1_0o4_0 * xi_1 + __c_1_0o4_0 * xi_10 + __c_1_0o4_0 * xi_11 + __c_1_0o4_0 * xi_13 + __c_1_0o4_0 * xi_14 + __c_1_0o4_0 * xi_15 + __c_1_0o4_0 * xi_2 + __c_1_0o4_0 * xi_3 + __c_1_0o4_0 * xi_5 + __c_1_0o4_0 * xi_6 + __c_1_0o4_0 * xi_7 + __c_1_0o4_0 * xi_9;
    const real_t xi_16 = -1.0 * c_mean;
    ans[0] = xi_1 + xi_16 + xi_2 + xi_3;
    ans[1] = xi_16 + xi_5 + xi_6 + xi_7;
    ans[2] = xi_10 + xi_11 + xi_16 + xi_9;
    ans[3] = xi_13 + xi_14 + xi_15 + xi_16;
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
