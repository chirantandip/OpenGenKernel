//@ option KERNEL_OPTIMIZE auto
//@ option KERNEL_ORDER 2
//@ halo 2
//@ axes xyz
//@ zero Solute_0_0 BulkEnergy_0 BulkEnergy_1 BulkEnergy_2 BulkEnergy_3 BulkEnergy_4 BulkEnergy_5 BulkEnergy_6 Excess_0_0 Excess_0_1 Excess_0_2 Excess_0_3 Excess_0_4 Excess_0_5 Excess_0_6 Excess_1_0 Excess_1_1 Excess_1_2 Excess_1_3 Excess_1_4 Excess_1_5 Excess_1_6 Excess_2_0 Excess_2_1 Excess_2_2 Excess_2_3 Excess_2_4 Excess_2_5 Excess_2_6 Excess_3_0 Excess_3_1 Excess_3_2 Excess_3_3 Excess_3_4 Excess_3_5 Excess_3_6 Excess_4_0 Excess_4_1 Excess_4_2 Excess_4_3 Excess_4_4 Excess_4_5 Excess_4_6 Excess_5_0 Excess_5_1 Excess_5_2 Excess_5_3 Excess_5_4 Excess_5_5 Excess_5_6 Excess_6_0 Excess_6_1 Excess_6_2 Excess_6_3 Excess_6_4 Excess_6_5 Excess_6_6 Kappa_0 TwoFold_0 TwoFold_3 TwoFold_4 TwoFold_5 TwoFold_6 Cubic_0 Cubic_1 Cubic_2 Cubic_5 Cubic_6 Hexagonal_0 Hexagonal_1 Hexagonal_2 Hexagonal_3 Hexagonal_4 Rotation_0_0_1 Rotation_0_0_2 Rotation_0_1_0 Rotation_0_1_2 Rotation_0_2_0 Rotation_0_2_1 Rotation_1_2_1 Rotation_2_2_1 Rotation_3_0_1 Rotation_3_0_2 Rotation_3_1_0 Rotation_3_1_2 Rotation_3_2_0 Rotation_3_2_1 Rotation_4_2_0 Rotation_5_0_1 Rotation_5_0_2 Rotation_5_1_0 Rotation_5_1_2 Rotation_5_2_0 Rotation_5_2_1 Rotation_6_0_1 Rotation_6_0_2 Rotation_6_1_0 Rotation_6_1_1 Rotation_6_2_0 Rotation_6_2_2
//@ pattern Solute 0 1 1 1 1 1 1
//@ pattern Diffusivity 2 2 2 2 2 2 2
//@ pattern BulkEnergy 0 0 0 0 0 0 0
//@ pattern Excess 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0
//@ pattern Kappa 0 2 2 2 2 2 2
//@ pattern TwoFold 0 2 -2 0 0 0 0
//@ pattern Cubic 0 0 0 2 -2 0 0
//@ pattern Hexagonal 0 0 0 0 0 2 2
//@ pattern Rotation 1 0 0 0 1 0 0 0 1 2 3 4 5 6 7 8 0 9 10 -9 11 12 -8 13 14 0 15 1 0 0 0 1 0 0 0 1 9 16 17 -8 18 16 0 -8 9 1 0 0 0 1 0 0 0 1 1 0 0 0 0 -1 0 1 0
//@ field phi 7 SUM_TO_ONE
//@ field mu 7
//@ field u 1
//@ field ddt_phi 7
//@ field ddt_u 1
//@ evolves phi ddt_phi
//@ stores mu
//@ evolves u ddt_u
//@ fill_halo phi
//@ fill_halo u
//@ launch allen_cahn_aniso_mu mu phi u
//@ fill_halo mu
//@ launch allen_cahn_aniso_ddt_phi_ddt_u ddt_phi,ddt_u mu phi u

// auto: 2238 operations, 152 loads, 7 stores, at most 48 live values
// a (267 operations) is computed at 7 points. A declared field that contains it is computed once.
static inline void allen_cahn_aniso_mu_point(
    real_t* ans,
    const stencil_t phi,
    const stencil_t u)
{
    const long3 str_phi = phi.stride;
    const real_t idx_0 = phi.inv_dxyz.x;
    const real_t idx_1 = phi.inv_dxyz.y;
    const real_t idx_2 = phi.inv_dxyz.z;
    const real_t idx2_0 = phi.inv_dxyz.x*phi.inv_dxyz.x;
    const real_t idx2_1 = phi.inv_dxyz.y*phi.inv_dxyz.y;
    const real_t idx2_2 = phi.inv_dxyz.z*phi.inv_dxyz.z;
    const real_t phi0_0_0_0 = phi.data[0];
    const real_t phi1_m2_0_0 = phi.data[COMPONENT - 2*str_phi.x];
    const real_t phi1_m1_m1_0 = phi.data[COMPONENT - str_phi.x - str_phi.y];
    const real_t phi1_m1_0_m1 = phi.data[COMPONENT - str_phi.x - str_phi.z];
    const real_t phi1_m1_0_0 = phi.data[COMPONENT - str_phi.x];
    const real_t phi1_m1_0_1 = phi.data[COMPONENT - str_phi.x + str_phi.z];
    const real_t phi1_m1_1_0 = phi.data[COMPONENT - str_phi.x + str_phi.y];
    const real_t phi1_0_m2_0 = phi.data[COMPONENT - 2*str_phi.y];
    const real_t phi1_0_m1_m1 = phi.data[COMPONENT - str_phi.y - str_phi.z];
    const real_t phi1_0_m1_0 = phi.data[COMPONENT - str_phi.y];
    const real_t phi1_0_m1_1 = phi.data[COMPONENT - str_phi.y + str_phi.z];
    const real_t phi1_0_0_m2 = phi.data[COMPONENT - 2*str_phi.z];
    const real_t phi1_0_0_m1 = phi.data[COMPONENT - str_phi.z];
    const real_t phi1_0_0_0 = phi.data[COMPONENT];
    const real_t phi1_0_0_1 = phi.data[COMPONENT + str_phi.z];
    const real_t phi1_0_0_2 = phi.data[COMPONENT + 2*str_phi.z];
    const real_t phi1_0_1_m1 = phi.data[COMPONENT + str_phi.y - str_phi.z];
    const real_t phi1_0_1_0 = phi.data[COMPONENT + str_phi.y];
    const real_t phi1_0_1_1 = phi.data[COMPONENT + str_phi.y + str_phi.z];
    const real_t phi1_0_2_0 = phi.data[COMPONENT + 2*str_phi.y];
    const real_t phi1_1_m1_0 = phi.data[COMPONENT + str_phi.x - str_phi.y];
    const real_t phi1_1_0_m1 = phi.data[COMPONENT + str_phi.x - str_phi.z];
    const real_t phi1_1_0_0 = phi.data[COMPONENT + str_phi.x];
    const real_t phi1_1_0_1 = phi.data[COMPONENT + str_phi.x + str_phi.z];
    const real_t phi1_1_1_0 = phi.data[COMPONENT + str_phi.x + str_phi.y];
    const real_t phi1_2_0_0 = phi.data[COMPONENT + 2*str_phi.x];
    const real_t phi2_m2_0_0 = phi.data[2*COMPONENT - 2*str_phi.x];
    const real_t phi2_m1_m1_0 = phi.data[2*COMPONENT - str_phi.x - str_phi.y];
    const real_t phi2_m1_0_m1 = phi.data[2*COMPONENT - str_phi.x - str_phi.z];
    const real_t phi2_m1_0_0 = phi.data[2*COMPONENT - str_phi.x];
    const real_t phi2_m1_0_1 = phi.data[2*COMPONENT - str_phi.x + str_phi.z];
    const real_t phi2_m1_1_0 = phi.data[2*COMPONENT - str_phi.x + str_phi.y];
    const real_t phi2_0_m2_0 = phi.data[2*COMPONENT - 2*str_phi.y];
    const real_t phi2_0_m1_m1 = phi.data[2*COMPONENT - str_phi.y - str_phi.z];
    const real_t phi2_0_m1_0 = phi.data[2*COMPONENT - str_phi.y];
    const real_t phi2_0_m1_1 = phi.data[2*COMPONENT - str_phi.y + str_phi.z];
    const real_t phi2_0_0_m2 = phi.data[2*COMPONENT - 2*str_phi.z];
    const real_t phi2_0_0_m1 = phi.data[2*COMPONENT - str_phi.z];
    const real_t phi2_0_0_0 = phi.data[2*COMPONENT];
    const real_t phi2_0_0_1 = phi.data[2*COMPONENT + str_phi.z];
    const real_t phi2_0_0_2 = phi.data[2*COMPONENT + 2*str_phi.z];
    const real_t phi2_0_1_m1 = phi.data[2*COMPONENT + str_phi.y - str_phi.z];
    const real_t phi2_0_1_0 = phi.data[2*COMPONENT + str_phi.y];
    const real_t phi2_0_1_1 = phi.data[2*COMPONENT + str_phi.y + str_phi.z];
    const real_t phi2_0_2_0 = phi.data[2*COMPONENT + 2*str_phi.y];
    const real_t phi2_1_m1_0 = phi.data[2*COMPONENT + str_phi.x - str_phi.y];
    const real_t phi2_1_0_m1 = phi.data[2*COMPONENT + str_phi.x - str_phi.z];
    const real_t phi2_1_0_0 = phi.data[2*COMPONENT + str_phi.x];
    const real_t phi2_1_0_1 = phi.data[2*COMPONENT + str_phi.x + str_phi.z];
    const real_t phi2_1_1_0 = phi.data[2*COMPONENT + str_phi.x + str_phi.y];
    const real_t phi2_2_0_0 = phi.data[2*COMPONENT + 2*str_phi.x];
    const real_t phi3_m2_0_0 = phi.data[3*COMPONENT - 2*str_phi.x];
    const real_t phi3_m1_m1_0 = phi.data[3*COMPONENT - str_phi.x - str_phi.y];
    const real_t phi3_m1_0_m1 = phi.data[3*COMPONENT - str_phi.x - str_phi.z];
    const real_t phi3_m1_0_0 = phi.data[3*COMPONENT - str_phi.x];
    const real_t phi3_m1_0_1 = phi.data[3*COMPONENT - str_phi.x + str_phi.z];
    const real_t phi3_m1_1_0 = phi.data[3*COMPONENT - str_phi.x + str_phi.y];
    const real_t phi3_0_m2_0 = phi.data[3*COMPONENT - 2*str_phi.y];
    const real_t phi3_0_m1_m1 = phi.data[3*COMPONENT - str_phi.y - str_phi.z];
    const real_t phi3_0_m1_0 = phi.data[3*COMPONENT - str_phi.y];
    const real_t phi3_0_m1_1 = phi.data[3*COMPONENT - str_phi.y + str_phi.z];
    const real_t phi3_0_0_m2 = phi.data[3*COMPONENT - 2*str_phi.z];
    const real_t phi3_0_0_m1 = phi.data[3*COMPONENT - str_phi.z];
    const real_t phi3_0_0_0 = phi.data[3*COMPONENT];
    const real_t phi3_0_0_1 = phi.data[3*COMPONENT + str_phi.z];
    const real_t phi3_0_0_2 = phi.data[3*COMPONENT + 2*str_phi.z];
    const real_t phi3_0_1_m1 = phi.data[3*COMPONENT + str_phi.y - str_phi.z];
    const real_t phi3_0_1_0 = phi.data[3*COMPONENT + str_phi.y];
    const real_t phi3_0_1_1 = phi.data[3*COMPONENT + str_phi.y + str_phi.z];
    const real_t phi3_0_2_0 = phi.data[3*COMPONENT + 2*str_phi.y];
    const real_t phi3_1_m1_0 = phi.data[3*COMPONENT + str_phi.x - str_phi.y];
    const real_t phi3_1_0_m1 = phi.data[3*COMPONENT + str_phi.x - str_phi.z];
    const real_t phi3_1_0_0 = phi.data[3*COMPONENT + str_phi.x];
    const real_t phi3_1_0_1 = phi.data[3*COMPONENT + str_phi.x + str_phi.z];
    const real_t phi3_1_1_0 = phi.data[3*COMPONENT + str_phi.x + str_phi.y];
    const real_t phi3_2_0_0 = phi.data[3*COMPONENT + 2*str_phi.x];
    const real_t phi4_m2_0_0 = phi.data[4*COMPONENT - 2*str_phi.x];
    const real_t phi4_m1_m1_0 = phi.data[4*COMPONENT - str_phi.x - str_phi.y];
    const real_t phi4_m1_0_m1 = phi.data[4*COMPONENT - str_phi.x - str_phi.z];
    const real_t phi4_m1_0_0 = phi.data[4*COMPONENT - str_phi.x];
    const real_t phi4_m1_0_1 = phi.data[4*COMPONENT - str_phi.x + str_phi.z];
    const real_t phi4_m1_1_0 = phi.data[4*COMPONENT - str_phi.x + str_phi.y];
    const real_t phi4_0_m2_0 = phi.data[4*COMPONENT - 2*str_phi.y];
    const real_t phi4_0_m1_m1 = phi.data[4*COMPONENT - str_phi.y - str_phi.z];
    const real_t phi4_0_m1_0 = phi.data[4*COMPONENT - str_phi.y];
    const real_t phi4_0_m1_1 = phi.data[4*COMPONENT - str_phi.y + str_phi.z];
    const real_t phi4_0_0_m2 = phi.data[4*COMPONENT - 2*str_phi.z];
    const real_t phi4_0_0_m1 = phi.data[4*COMPONENT - str_phi.z];
    const real_t phi4_0_0_0 = phi.data[4*COMPONENT];
    const real_t phi4_0_0_1 = phi.data[4*COMPONENT + str_phi.z];
    const real_t phi4_0_0_2 = phi.data[4*COMPONENT + 2*str_phi.z];
    const real_t phi4_0_1_m1 = phi.data[4*COMPONENT + str_phi.y - str_phi.z];
    const real_t phi4_0_1_0 = phi.data[4*COMPONENT + str_phi.y];
    const real_t phi4_0_1_1 = phi.data[4*COMPONENT + str_phi.y + str_phi.z];
    const real_t phi4_0_2_0 = phi.data[4*COMPONENT + 2*str_phi.y];
    const real_t phi4_1_m1_0 = phi.data[4*COMPONENT + str_phi.x - str_phi.y];
    const real_t phi4_1_0_m1 = phi.data[4*COMPONENT + str_phi.x - str_phi.z];
    const real_t phi4_1_0_0 = phi.data[4*COMPONENT + str_phi.x];
    const real_t phi4_1_0_1 = phi.data[4*COMPONENT + str_phi.x + str_phi.z];
    const real_t phi4_1_1_0 = phi.data[4*COMPONENT + str_phi.x + str_phi.y];
    const real_t phi4_2_0_0 = phi.data[4*COMPONENT + 2*str_phi.x];
    const real_t phi5_m2_0_0 = phi.data[5*COMPONENT - 2*str_phi.x];
    const real_t phi5_m1_m1_0 = phi.data[5*COMPONENT - str_phi.x - str_phi.y];
    const real_t phi5_m1_0_m1 = phi.data[5*COMPONENT - str_phi.x - str_phi.z];
    const real_t phi5_m1_0_0 = phi.data[5*COMPONENT - str_phi.x];
    const real_t phi5_m1_0_1 = phi.data[5*COMPONENT - str_phi.x + str_phi.z];
    const real_t phi5_m1_1_0 = phi.data[5*COMPONENT - str_phi.x + str_phi.y];
    const real_t phi5_0_m2_0 = phi.data[5*COMPONENT - 2*str_phi.y];
    const real_t phi5_0_m1_m1 = phi.data[5*COMPONENT - str_phi.y - str_phi.z];
    const real_t phi5_0_m1_0 = phi.data[5*COMPONENT - str_phi.y];
    const real_t phi5_0_m1_1 = phi.data[5*COMPONENT - str_phi.y + str_phi.z];
    const real_t phi5_0_0_m2 = phi.data[5*COMPONENT - 2*str_phi.z];
    const real_t phi5_0_0_m1 = phi.data[5*COMPONENT - str_phi.z];
    const real_t phi5_0_0_0 = phi.data[5*COMPONENT];
    const real_t phi5_0_0_1 = phi.data[5*COMPONENT + str_phi.z];
    const real_t phi5_0_0_2 = phi.data[5*COMPONENT + 2*str_phi.z];
    const real_t phi5_0_1_m1 = phi.data[5*COMPONENT + str_phi.y - str_phi.z];
    const real_t phi5_0_1_0 = phi.data[5*COMPONENT + str_phi.y];
    const real_t phi5_0_1_1 = phi.data[5*COMPONENT + str_phi.y + str_phi.z];
    const real_t phi5_0_2_0 = phi.data[5*COMPONENT + 2*str_phi.y];
    const real_t phi5_1_m1_0 = phi.data[5*COMPONENT + str_phi.x - str_phi.y];
    const real_t phi5_1_0_m1 = phi.data[5*COMPONENT + str_phi.x - str_phi.z];
    const real_t phi5_1_0_0 = phi.data[5*COMPONENT + str_phi.x];
    const real_t phi5_1_0_1 = phi.data[5*COMPONENT + str_phi.x + str_phi.z];
    const real_t phi5_1_1_0 = phi.data[5*COMPONENT + str_phi.x + str_phi.y];
    const real_t phi5_2_0_0 = phi.data[5*COMPONENT + 2*str_phi.x];
    const real_t phi6_m2_0_0 = phi.data[6*COMPONENT - 2*str_phi.x];
    const real_t phi6_m1_m1_0 = phi.data[6*COMPONENT - str_phi.x - str_phi.y];
    const real_t phi6_m1_0_m1 = phi.data[6*COMPONENT - str_phi.x - str_phi.z];
    const real_t phi6_m1_0_0 = phi.data[6*COMPONENT - str_phi.x];
    const real_t phi6_m1_0_1 = phi.data[6*COMPONENT - str_phi.x + str_phi.z];
    const real_t phi6_m1_1_0 = phi.data[6*COMPONENT - str_phi.x + str_phi.y];
    const real_t phi6_0_m2_0 = phi.data[6*COMPONENT - 2*str_phi.y];
    const real_t phi6_0_m1_m1 = phi.data[6*COMPONENT - str_phi.y - str_phi.z];
    const real_t phi6_0_m1_0 = phi.data[6*COMPONENT - str_phi.y];
    const real_t phi6_0_m1_1 = phi.data[6*COMPONENT - str_phi.y + str_phi.z];
    const real_t phi6_0_0_m2 = phi.data[6*COMPONENT - 2*str_phi.z];
    const real_t phi6_0_0_m1 = phi.data[6*COMPONENT - str_phi.z];
    const real_t phi6_0_0_0 = phi.data[6*COMPONENT];
    const real_t phi6_0_0_1 = phi.data[6*COMPONENT + str_phi.z];
    const real_t phi6_0_0_2 = phi.data[6*COMPONENT + 2*str_phi.z];
    const real_t phi6_0_1_m1 = phi.data[6*COMPONENT + str_phi.y - str_phi.z];
    const real_t phi6_0_1_0 = phi.data[6*COMPONENT + str_phi.y];
    const real_t phi6_0_1_1 = phi.data[6*COMPONENT + str_phi.y + str_phi.z];
    const real_t phi6_0_2_0 = phi.data[6*COMPONENT + 2*str_phi.y];
    const real_t phi6_1_m1_0 = phi.data[6*COMPONENT + str_phi.x - str_phi.y];
    const real_t phi6_1_0_m1 = phi.data[6*COMPONENT + str_phi.x - str_phi.z];
    const real_t phi6_1_0_0 = phi.data[6*COMPONENT + str_phi.x];
    const real_t phi6_1_0_1 = phi.data[6*COMPONENT + str_phi.x + str_phi.z];
    const real_t phi6_1_1_0 = phi.data[6*COMPONENT + str_phi.x + str_phi.y];
    const real_t phi6_2_0_0 = phi.data[6*COMPONENT + 2*str_phi.x];
    const real_t u0_0_0_0 = u.data[0];
    const real_t xi_1 = 2*phi0_0_0_0;
    const real_t xi_3 = phi1_1_1_0 - phi1_1_m1_0;
    const real_t xi_4 = phi1_1_0_m1 - phi1_1_0_1;
    const real_t xi_5 = -phi1_0_0_0;
    const real_t xi_6 = phi1_2_0_0 + xi_5;
    const real_t xi_7 = (idx_0*idx_0);
    const real_t xi_8 = (idx_1*idx_1);
    const real_t xi_9 = (idx_2*idx_2);
    const real_t xi_10 = (xi_3*xi_3)*xi_8 + (xi_4*xi_4)*xi_9 + (xi_6*xi_6)*xi_7;
    const real_t xi_11 = 4*SmallGradient;
    const real_t xi_12 = xi_10 + xi_11;
    const real_t xi_13 = (1.0/xi_12);
    const real_t xi_14 = Rotation_1_0_0*idx_0;
    const real_t xi_15 = Rotation_1_1_0*idx_1;
    const real_t xi_16 = Rotation_1_2_0*idx_2;
    const real_t xi_17 = xi_14*xi_6 + xi_15*xi_3 - xi_16*xi_4;
    const real_t xi_19 = TwoFold_1*(-2*xi_13*(xi_17*xi_17) + 1) - 1;
    const real_t xi_20 = phi1_m2_0_0 + xi_5;
    const real_t xi_21 = -phi1_m1_m1_0;
    const real_t xi_22 = phi1_m1_1_0 + xi_21;
    const real_t xi_23 = -phi1_m1_0_1;
    const real_t xi_24 = phi1_m1_0_m1 + xi_23;
    const real_t xi_25 = (xi_20*xi_20)*xi_7 + (xi_22*xi_22)*xi_8 + (xi_24*xi_24)*xi_9;
    const real_t xi_26 = xi_11 + xi_25;
    const real_t xi_27 = (1.0/xi_26);
    const real_t xi_28 = xi_14*xi_20 - xi_15*xi_22 + xi_16*xi_24;
    const real_t xi_30 = TwoFold_1*(-2*xi_27*(xi_28*xi_28) + 1) - 1;
    const real_t xi_31 = xi_13*xi_17;
    const real_t xi_32 = -Rotation_1_0_0;
    const real_t xi_34 = xi_27*xi_28;
    const real_t xi_38 = xi_19*xi_31*(idx_0*xi_31*xi_6 + xi_32)*(xi_10) + xi_30*xi_34*(idx_0*xi_20*xi_34 + xi_32)*(xi_25);
    const real_t xi_39 = phi1_1_1_0 - phi1_m1_1_0;
    const real_t xi_40 = phi1_0_1_m1 - phi1_0_1_1;
    const real_t xi_41 = phi1_0_2_0 + xi_5;
    const real_t xi_42 = (xi_39*xi_39)*xi_7 + (xi_40*xi_40)*xi_9 + (xi_41*xi_41)*xi_8;
    const real_t xi_43 = xi_11 + xi_42;
    const real_t xi_44 = (1.0/xi_43);
    const real_t xi_45 = xi_14*xi_39 + xi_15*xi_41 - xi_16*xi_40;
    const real_t xi_47 = TwoFold_1*(-2*xi_44*(xi_45*xi_45) + 1) - 1;
    const real_t xi_48 = phi1_1_m1_0 + xi_21;
    const real_t xi_49 = phi1_0_m2_0 + xi_5;
    const real_t xi_50 = -phi1_0_m1_1;
    const real_t xi_51 = phi1_0_m1_m1 + xi_50;
    const real_t xi_52 = (xi_48*xi_48)*xi_7 + (xi_49*xi_49)*xi_8 + (xi_51*xi_51)*xi_9;
    const real_t xi_53 = xi_11 + xi_52;
    const real_t xi_54 = (1.0/xi_53);
    const real_t xi_55 = -xi_14*xi_48 + xi_15*xi_49 + xi_16*xi_51;
    const real_t xi_57 = TwoFold_1*(-2*xi_54*(xi_55*xi_55) + 1) - 1;
    const real_t xi_58 = xi_44*xi_45;
    const real_t xi_59 = -Rotation_1_1_0;
    const real_t xi_61 = xi_54*xi_55;
    const real_t xi_65 = xi_47*xi_58*(idx_1*xi_41*xi_58 + xi_59)*(xi_42) + xi_57*xi_61*(idx_1*xi_49*xi_61 + xi_59)*(xi_52);
    const real_t xi_66 = phi1_1_0_1 + xi_23;
    const real_t xi_67 = phi1_0_1_1 + xi_50;
    const real_t xi_68 = phi1_0_0_2 + xi_5;
    const real_t xi_69 = (xi_66*xi_66)*xi_7 + (xi_67*xi_67)*xi_8 + (xi_68*xi_68)*xi_9;
    const real_t xi_70 = xi_11 + xi_69;
    const real_t xi_71 = (1.0/xi_70);
    const real_t xi_72 = xi_14*xi_66 + xi_15*xi_67 + xi_16*xi_68;
    const real_t xi_74 = TwoFold_1*(-2*xi_71*(xi_72*xi_72) + 1) - 1;
    const real_t xi_75 = phi1_1_0_m1 - phi1_m1_0_m1;
    const real_t xi_76 = phi1_0_1_m1 - phi1_0_m1_m1;
    const real_t xi_77 = phi1_0_0_m2 + xi_5;
    const real_t xi_78 = xi_7*(xi_75*xi_75) + (xi_76*xi_76)*xi_8 + (xi_77*xi_77)*xi_9;
    const real_t xi_79 = xi_11 + xi_78;
    const real_t xi_80 = (1.0/xi_79);
    const real_t xi_81 = xi_14*xi_75 + xi_15*xi_76 - xi_16*xi_77;
    const real_t xi_83 = TwoFold_1*(-2*xi_80*(xi_81*xi_81) + 1) - 1;
    const real_t xi_84 = xi_71*xi_72;
    const real_t xi_85 = -Rotation_1_2_0;
    const real_t xi_87 = xi_80*xi_81;
    const real_t xi_91 = xi_74*xi_84*(idx_2*xi_68*xi_84 + xi_85)*(xi_69) + xi_83*xi_87*(Rotation_1_2_0 + idx_2*xi_77*xi_87)*(xi_78);
    const real_t xi_93 = -phi1_m1_0_0;
    const real_t xi_94 = phi1_1_0_0 + xi_93;
    const real_t xi_95 = -phi1_0_m1_0;
    const real_t xi_96 = phi1_0_1_0 + xi_95;
    const real_t xi_97 = -phi1_0_0_1;
    const real_t xi_98 = phi1_0_0_m1 + xi_97;
    const real_t xi_99 = xi_11 + xi_7*(xi_94*xi_94) + xi_8*(xi_96*xi_96) + xi_9*(xi_98*xi_98);
    const real_t xi_101 = xi_14*xi_94 + xi_15*xi_96 - xi_16*xi_98;
    const real_t xi_103 = TwoFold_1*(-2*((1.0/xi_99))*(xi_101*xi_101) + 1) - 1;
    const real_t xi_104 = (xi_103*xi_103);
    const real_t xi_109 = (xi_104 + (xi_19*xi_19))*(phi1_0_0_0 - phi1_1_0_0) + (xi_104 + (xi_30*xi_30))*(phi1_0_0_0 + xi_93);
    const real_t xi_114 = (xi_104 + (xi_47*xi_47))*(phi1_0_0_0 - phi1_0_1_0) + (xi_104 + (xi_57*xi_57))*(phi1_0_0_0 + xi_95);
    const real_t xi_119 = (xi_104 + (xi_74*xi_74))*(phi1_0_0_0 + xi_97) - (xi_104 + (xi_83*xi_83))*(phi1_0_0_m1 + xi_5);
    const real_t xi_120 = 2*TwoFold_1;
    const real_t xi_121 = idx2_0*xi_109 + idx2_1*xi_114 + idx2_2*xi_119 - xi_120*(idx_0*xi_38 + idx_1*xi_65 + idx_2*xi_91);
    const real_t xi_123 = 3*u0_0_0_0*Drive;
    const real_t xi_127 = phi2_1_1_0 - phi2_1_m1_0;
    const real_t xi_128 = phi2_1_0_m1 - phi2_1_0_1;
    const real_t xi_129 = -phi2_0_0_0;
    const real_t xi_130 = phi2_2_0_0 + xi_129;
    const real_t xi_131 = (xi_127*xi_127)*xi_8 + (xi_128*xi_128)*xi_9 + (xi_130*xi_130)*xi_7;
    const real_t xi_132 = xi_11 + xi_131;
    const real_t xi_133 = (1.0/xi_132);
    const real_t xi_134 = Rotation_2_0_0*idx_0;
    const real_t xi_135 = Rotation_2_1_0*idx_1;
    const real_t xi_136 = Rotation_2_2_0*idx_2;
    const real_t xi_137 = xi_127*xi_135 - xi_128*xi_136 + xi_130*xi_134;
    const real_t xi_139 = TwoFold_1*(-2*xi_133*(xi_137*xi_137) + 1) + 1;
    const real_t xi_140 = phi2_m2_0_0 + xi_129;
    const real_t xi_141 = -phi2_m1_m1_0;
    const real_t xi_142 = phi2_m1_1_0 + xi_141;
    const real_t xi_143 = -phi2_m1_0_1;
    const real_t xi_144 = phi2_m1_0_m1 + xi_143;
    const real_t xi_145 = (xi_140*xi_140)*xi_7 + (xi_142*xi_142)*xi_8 + (xi_144*xi_144)*xi_9;
    const real_t xi_146 = xi_11 + xi_145;
    const real_t xi_147 = (1.0/xi_146);
    const real_t xi_148 = xi_134*xi_140 - xi_135*xi_142 + xi_136*xi_144;
    const real_t xi_150 = TwoFold_1*(-2*xi_147*(xi_148*xi_148) + 1) + 1;
    const real_t xi_151 = xi_147*xi_148;
    const real_t xi_152 = -Rotation_2_0_0;
    const real_t xi_154 = xi_133*xi_137;
    const real_t xi_158 = xi_139*xi_154*(idx_0*xi_130*xi_154 + xi_152)*(xi_131) + xi_150*xi_151*(idx_0*xi_140*xi_151 + xi_152)*(xi_145);
    const real_t xi_159 = phi2_1_1_0 - phi2_m1_1_0;
    const real_t xi_160 = phi2_0_1_m1 - phi2_0_1_1;
    const real_t xi_161 = phi2_0_2_0 + xi_129;
    const real_t xi_162 = (xi_159*xi_159)*xi_7 + (xi_160*xi_160)*xi_9 + (xi_161*xi_161)*xi_8;
    const real_t xi_163 = xi_11 + xi_162;
    const real_t xi_164 = (1.0/xi_163);
    const real_t xi_165 = xi_134*xi_159 + xi_135*xi_161 - xi_136*xi_160;
    const real_t xi_167 = TwoFold_1*(-2*xi_164*(xi_165*xi_165) + 1) + 1;
    const real_t xi_168 = phi2_1_m1_0 + xi_141;
    const real_t xi_169 = phi2_0_m2_0 + xi_129;
    const real_t xi_170 = -phi2_0_m1_1;
    const real_t xi_171 = phi2_0_m1_m1 + xi_170;
    const real_t xi_172 = (xi_168*xi_168)*xi_7 + (xi_169*xi_169)*xi_8 + (xi_171*xi_171)*xi_9;
    const real_t xi_173 = xi_11 + xi_172;
    const real_t xi_174 = (1.0/xi_173);
    const real_t xi_175 = -xi_134*xi_168 + xi_135*xi_169 + xi_136*xi_171;
    const real_t xi_177 = TwoFold_1*(-2*xi_174*(xi_175*xi_175) + 1) + 1;
    const real_t xi_178 = xi_174*xi_175;
    const real_t xi_179 = -Rotation_2_1_0;
    const real_t xi_181 = xi_164*xi_165;
    const real_t xi_185 = xi_167*xi_181*(idx_1*xi_161*xi_181 + xi_179)*(xi_162) + xi_177*xi_178*(idx_1*xi_169*xi_178 + xi_179)*(xi_172);
    const real_t xi_186 = phi2_1_0_1 + xi_143;
    const real_t xi_187 = phi2_0_1_1 + xi_170;
    const real_t xi_188 = phi2_0_0_2 + xi_129;
    const real_t xi_189 = (xi_186*xi_186)*xi_7 + (xi_187*xi_187)*xi_8 + (xi_188*xi_188)*xi_9;
    const real_t xi_190 = xi_11 + xi_189;
    const real_t xi_191 = (1.0/xi_190);
    const real_t xi_192 = xi_134*xi_186 + xi_135*xi_187 + xi_136*xi_188;
    const real_t xi_194 = TwoFold_1*(-2*xi_191*(xi_192*xi_192) + 1) + 1;
    const real_t xi_195 = phi2_1_0_m1 - phi2_m1_0_m1;
    const real_t xi_196 = phi2_0_1_m1 - phi2_0_m1_m1;
    const real_t xi_197 = phi2_0_0_m2 + xi_129;
    const real_t xi_198 = (xi_195*xi_195)*xi_7 + (xi_196*xi_196)*xi_8 + (xi_197*xi_197)*xi_9;
    const real_t xi_199 = xi_11 + xi_198;
    const real_t xi_200 = (1.0/xi_199);
    const real_t xi_201 = xi_134*xi_195 + xi_135*xi_196 - xi_136*xi_197;
    const real_t xi_203 = TwoFold_1*(-2*xi_200*(xi_201*xi_201) + 1) + 1;
    const real_t xi_204 = xi_200*xi_201;
    const real_t xi_206 = xi_191*xi_192;
    const real_t xi_210 = xi_194*xi_206*(-Rotation_2_2_0 + idx_2*xi_188*xi_206)*(xi_189) + xi_203*xi_204*(Rotation_2_2_0 + idx_2*xi_197*xi_204)*(xi_198);
    const real_t xi_212 = -phi2_m1_0_0;
    const real_t xi_213 = phi2_1_0_0 + xi_212;
    const real_t xi_214 = -phi2_0_m1_0;
    const real_t xi_215 = phi2_0_1_0 + xi_214;
    const real_t xi_216 = -phi2_0_0_1;
    const real_t xi_217 = phi2_0_0_m1 + xi_216;
    const real_t xi_218 = xi_11 + (xi_213*xi_213)*xi_7 + (xi_215*xi_215)*xi_8 + (xi_217*xi_217)*xi_9;
    const real_t xi_220 = xi_134*xi_213 + xi_135*xi_215 - xi_136*xi_217;
    const real_t xi_222 = TwoFold_1*(-2*((1.0/xi_218))*(xi_220*xi_220) + 1) + 1;
    const real_t xi_223 = (xi_222*xi_222);
    const real_t xi_228 = ((xi_139*xi_139) + xi_223)*(phi2_0_0_0 - phi2_1_0_0) + ((xi_150*xi_150) + xi_223)*(phi2_0_0_0 + xi_212);
    const real_t xi_233 = ((xi_167*xi_167) + xi_223)*(phi2_0_0_0 - phi2_0_1_0) + ((xi_177*xi_177) + xi_223)*(phi2_0_0_0 + xi_214);
    const real_t xi_238 = ((xi_194*xi_194) + xi_223)*(phi2_0_0_0 + xi_216) - ((xi_203*xi_203) + xi_223)*(phi2_0_0_m1 + xi_129);
    const real_t xi_239 = idx2_0*xi_228 + idx2_1*xi_233 + idx2_2*xi_238 - xi_120*(idx_0*xi_158 + idx_1*xi_185 + idx_2*xi_210);
    const real_t xi_244 = -phi3_m1_m1_0;
    const real_t xi_245 = phi3_m1_1_0 + xi_244;
    const real_t xi_246 = -phi3_m1_0_1;
    const real_t xi_247 = phi3_m1_0_m1 + xi_246;
    const real_t xi_248 = -phi3_0_0_0;
    const real_t xi_249 = phi3_m2_0_0 + xi_248;
    const real_t xi_250 = (xi_249*xi_249)*xi_7;
    const real_t xi_251 = (xi_245*xi_245)*xi_8 + (xi_247*xi_247)*xi_9 + xi_250;
    const real_t xi_252 = xi_11 + xi_251;
    const real_t xi_253 = (1.0/xi_252);
    const real_t xi_255 = ((idx_1*idx_1)*(idx_1*idx_1));
    const real_t xi_256 = ((xi_245*xi_245)*(xi_245*xi_245))*xi_255;
    const real_t xi_257 = ((idx_2*idx_2)*(idx_2*idx_2));
    const real_t xi_258 = ((xi_247*xi_247)*(xi_247*xi_247))*xi_257;
    const real_t xi_260 = phi3_1_1_0 - phi3_1_m1_0;
    const real_t xi_261 = phi3_1_0_m1 - phi3_1_0_1;
    const real_t xi_262 = phi3_2_0_0 + xi_248;
    const real_t xi_263 = (xi_262*xi_262)*xi_7;
    const real_t xi_264 = (xi_260*xi_260)*xi_8 + (xi_261*xi_261)*xi_9 + xi_263;
    const real_t xi_265 = xi_11 + xi_264;
    const real_t xi_266 = (1.0/xi_265);
    const real_t xi_268 = xi_255*((xi_260*xi_260)*(xi_260*xi_260));
    const real_t xi_269 = xi_257*((xi_261*xi_261)*(xi_261*xi_261));
    const real_t xi_271 = (xi_266*xi_266);
    const real_t xi_272 = 4*xi_271;
    const real_t xi_273 = ((idx_0*idx_0)*(idx_0*idx_0));
    const real_t xi_275 = Cubic_3*(((xi_262*xi_262)*(xi_262*xi_262))*xi_272*xi_273 + xi_268*xi_272 + xi_269*xi_272 - 3) + 1;
    const real_t xi_276 = (xi_253*xi_253);
    const real_t xi_277 = 4*xi_276;
    const real_t xi_279 = Cubic_3*(((xi_249*xi_249)*(xi_249*xi_249))*xi_273*xi_277 + xi_256*xi_277 + xi_258*xi_277 - 3) + 1;
    const real_t xi_282 = xi_249*(xi_250*(xi_250*xi_253 - 1) + xi_253*xi_256 + xi_253*xi_258)*xi_276*xi_279*(xi_251) + xi_262*(xi_263*(xi_263*xi_266 - 1) + xi_266*xi_268 + xi_266*xi_269)*xi_271*xi_275*(xi_264);
    const real_t xi_283 = phi3_1_m1_0 + xi_244;
    const real_t xi_284 = -phi3_0_m1_1;
    const real_t xi_285 = phi3_0_m1_m1 + xi_284;
    const real_t xi_286 = phi3_0_m2_0 + xi_248;
    const real_t xi_287 = (xi_286*xi_286)*xi_8;
    const real_t xi_288 = (xi_283*xi_283)*xi_7 + (xi_285*xi_285)*xi_9 + xi_287;
    const real_t xi_289 = xi_11 + xi_288;
    const real_t xi_290 = (1.0/xi_289);
    const real_t xi_292 = xi_273*((xi_283*xi_283)*(xi_283*xi_283));
    const real_t xi_293 = xi_257*((xi_285*xi_285)*(xi_285*xi_285));
    const real_t xi_295 = phi3_1_1_0 - phi3_m1_1_0;
    const real_t xi_296 = phi3_0_1_m1 - phi3_0_1_1;
    const real_t xi_297 = phi3_0_2_0 + xi_248;
    const real_t xi_298 = (xi_297*xi_297)*xi_8;
    const real_t xi_299 = (xi_295*xi_295)*xi_7 + (xi_296*xi_296)*xi_9 + xi_298;
    const real_t xi_300 = xi_11 + xi_299;
    const real_t xi_301 = (1.0/xi_300);
    const real_t xi_303 = xi_273*((xi_295*xi_295)*(xi_295*xi_295));
    const real_t xi_304 = xi_257*((xi_296*xi_296)*(xi_296*xi_296));
    const real_t xi_306 = (xi_301*xi_301);
    const real_t xi_307 = 4*xi_306;
    const real_t xi_309 = Cubic_3*(xi_255*((xi_297*xi_297)*(xi_297*xi_297))*xi_307 + xi_303*xi_307 + xi_304*xi_307 - 3) + 1;
    const real_t xi_310 = (xi_290*xi_290);
    const real_t xi_311 = 4*xi_310;
    const real_t xi_313 = Cubic_3*(xi_255*((xi_286*xi_286)*(xi_286*xi_286))*xi_311 + xi_292*xi_311 + xi_293*xi_311 - 3) + 1;
    const real_t xi_316 = xi_286*(xi_287*(xi_287*xi_290 - 1) + xi_290*xi_292 + xi_290*xi_293)*xi_310*xi_313*(xi_288) + xi_297*(xi_298*(xi_298*xi_301 - 1) + xi_301*xi_303 + xi_301*xi_304)*xi_306*xi_309*(xi_299);
    const real_t xi_317 = phi3_1_0_m1 - phi3_m1_0_m1;
    const real_t xi_318 = phi3_0_1_m1 - phi3_0_m1_m1;
    const real_t xi_319 = phi3_0_0_m2 + xi_248;
    const real_t xi_320 = (xi_319*xi_319)*xi_9;
    const real_t xi_321 = (xi_317*xi_317)*xi_7 + (xi_318*xi_318)*xi_8 + xi_320;
    const real_t xi_322 = xi_11 + xi_321;
    const real_t xi_323 = (1.0/xi_322);
    const real_t xi_325 = xi_273*((xi_317*xi_317)*(xi_317*xi_317));
    const real_t xi_326 = xi_255*((xi_318*xi_318)*(xi_318*xi_318));
    const real_t xi_328 = phi3_1_0_1 + xi_246;
    const real_t xi_329 = phi3_0_1_1 + xi_284;
    const real_t xi_330 = phi3_0_0_2 + xi_248;
    const real_t xi_331 = (xi_330*xi_330)*xi_9;
    const real_t xi_332 = (xi_328*xi_328)*xi_7 + (xi_329*xi_329)*xi_8 + xi_331;
    const real_t xi_333 = xi_11 + xi_332;
    const real_t xi_334 = (1.0/xi_333);
    const real_t xi_336 = xi_273*((xi_328*xi_328)*(xi_328*xi_328));
    const real_t xi_337 = xi_255*((xi_329*xi_329)*(xi_329*xi_329));
    const real_t xi_339 = (xi_334*xi_334);
    const real_t xi_340 = 4*xi_339;
    const real_t xi_342 = Cubic_3*(xi_257*((xi_330*xi_330)*(xi_330*xi_330))*xi_340 + xi_336*xi_340 + xi_337*xi_340 - 3) + 1;
    const real_t xi_343 = (xi_323*xi_323);
    const real_t xi_344 = 4*xi_343;
    const real_t xi_346 = Cubic_3*(xi_257*((xi_319*xi_319)*(xi_319*xi_319))*xi_344 + xi_325*xi_344 + xi_326*xi_344 - 3) + 1;
    const real_t xi_349 = xi_319*(xi_320*(xi_320*xi_323 - 1) + xi_323*xi_325 + xi_323*xi_326)*xi_343*xi_346*(xi_321) + xi_330*(xi_331*(xi_331*xi_334 - 1) + xi_334*xi_336 + xi_334*xi_337)*xi_339*xi_342*(xi_332);
    const real_t xi_351 = -phi3_m1_0_0;
    const real_t xi_352 = phi3_1_0_0 + xi_351;
    const real_t xi_353 = -phi3_0_m1_0;
    const real_t xi_354 = phi3_0_1_0 + xi_353;
    const real_t xi_355 = -phi3_0_0_1;
    const real_t xi_356 = phi3_0_0_m1 + xi_355;
    const real_t xi_357 = xi_11 + (xi_352*xi_352)*xi_7 + (xi_354*xi_354)*xi_8 + (xi_356*xi_356)*xi_9;
    const real_t xi_358 = (1.0/xi_357);
    const real_t xi_359 = 4*(xi_358*xi_358);
    const real_t xi_360 = xi_255*((xi_354*xi_354)*(xi_354*xi_354))*xi_359 + xi_257*((xi_356*xi_356)*(xi_356*xi_356))*xi_359 + xi_273*((xi_352*xi_352)*(xi_352*xi_352))*xi_359 - 3;
    const real_t xi_361 = Cubic_3*xi_360 + 1;
    const real_t xi_362 = (xi_361*xi_361);
    const real_t xi_367 = ((xi_275*xi_275) + xi_362)*(phi3_0_0_0 - phi3_1_0_0) + ((xi_279*xi_279) + xi_362)*(phi3_0_0_0 + xi_351);
    const real_t xi_372 = ((xi_309*xi_309) + xi_362)*(phi3_0_0_0 - phi3_0_1_0) + ((xi_313*xi_313) + xi_362)*(phi3_0_0_0 + xi_353);
    const real_t xi_377 = ((xi_342*xi_342) + xi_362)*(phi3_0_0_0 + xi_355) - ((xi_346*xi_346) + xi_362)*(phi3_0_0_m1 + xi_248);
    const real_t xi_378 = 8*Cubic_3;
    const real_t xi_379 = idx2_0*xi_367 + idx2_1*xi_372 + idx2_2*xi_377 + (xi_282*xi_7 + xi_316*xi_8 + xi_349*xi_9)*xi_378;
    const real_t xi_384 = phi4_1_1_0 - phi4_1_m1_0;
    const real_t xi_385 = phi4_1_0_m1 - phi4_1_0_1;
    const real_t xi_386 = -phi4_0_0_0;
    const real_t xi_387 = phi4_2_0_0 + xi_386;
    const real_t xi_388 = (xi_384*xi_384)*xi_8 + (xi_385*xi_385)*xi_9 + (xi_387*xi_387)*xi_7;
    const real_t xi_389 = xi_11 + xi_388;
    const real_t xi_390 = (1.0/xi_389);
    const real_t xi_391 = idx_0*xi_387;
    const real_t xi_392 = xi_390*xi_391;
    const real_t xi_393 = idx_1*xi_384;
    const real_t xi_394 = -Rotation_1_2_0*xi_393 + Rotation_1_2_2*xi_391;
    const real_t xi_395 = -Rotation_1_2_2;
    const real_t xi_397 = Rotation_1_2_2*idx_2;
    const real_t xi_398 = Rotation_4_0_1*xi_393 + Rotation_4_0_2*xi_391 - xi_385*xi_397;
    const real_t xi_399 = -Rotation_4_0_2;
    const real_t xi_401 = Rotation_4_0_1*xi_391 + Rotation_4_1_1*xi_393 + xi_16*xi_385;
    const real_t xi_402 = -Rotation_4_0_1;
    const real_t xi_404 = (xi_394*xi_394*xi_394)*(xi_392*xi_394 + xi_395) + (xi_398*xi_398*xi_398)*(xi_392*xi_398 + xi_399) + (xi_401*xi_401*xi_401)*(xi_392*xi_401 + xi_402);
    const real_t xi_405 = phi4_m2_0_0 + xi_386;
    const real_t xi_406 = -phi4_m1_m1_0;
    const real_t xi_407 = phi4_m1_1_0 + xi_406;
    const real_t xi_408 = -phi4_m1_0_1;
    const real_t xi_409 = phi4_m1_0_m1 + xi_408;
    const real_t xi_410 = (xi_405*xi_405)*xi_7 + (xi_407*xi_407)*xi_8 + (xi_409*xi_409)*xi_9;
    const real_t xi_411 = xi_11 + xi_410;
    const real_t xi_412 = (1.0/xi_411);
    const real_t xi_413 = idx_0*xi_405;
    const real_t xi_414 = xi_412*xi_413;
    const real_t xi_415 = idx_1*xi_407;
    const real_t xi_416 = Rotation_1_2_0*xi_415 + Rotation_1_2_2*xi_413;
    const real_t xi_418 = -Rotation_4_0_1*xi_415 + Rotation_4_0_2*xi_413 + xi_397*xi_409;
    const real_t xi_420 = -Rotation_4_0_1*xi_413 + Rotation_4_1_1*xi_415 + xi_16*xi_409;
    const real_t xi_422 = (xi_416*xi_416*xi_416)*(xi_395 + xi_414*xi_416) + (xi_418*xi_418*xi_418)*(xi_399 + xi_414*xi_418) + (xi_420*xi_420*xi_420)*(Rotation_4_0_1 + xi_414*xi_420);
    const real_t xi_423 = (xi_390*xi_390);
    const real_t xi_424 = 4*xi_423;
    const real_t xi_425 = ((xi_394*xi_394)*(xi_394*xi_394))*xi_424 + ((xi_398*xi_398)*(xi_398*xi_398))*xi_424 + ((xi_401*xi_401)*(xi_401*xi_401))*xi_424 - 3;
    const real_t xi_426 = Cubic_3*xi_425 - 1;
    const real_t xi_427 = (xi_412*xi_412);
    const real_t xi_428 = 4*xi_427;
    const real_t xi_429 = ((xi_416*xi_416)*(xi_416*xi_416))*xi_428 + ((xi_418*xi_418)*(xi_418*xi_418))*xi_428 + ((xi_420*xi_420)*(xi_420*xi_420))*xi_428 - 3;
    const real_t xi_430 = Cubic_3*xi_429 - 1;
    const real_t xi_434 = phi4_1_1_0 - phi4_m1_1_0;
    const real_t xi_435 = phi4_0_1_m1 - phi4_0_1_1;
    const real_t xi_436 = phi4_0_2_0 + xi_386;
    const real_t xi_437 = (xi_434*xi_434)*xi_7 + (xi_435*xi_435)*xi_9 + (xi_436*xi_436)*xi_8;
    const real_t xi_438 = xi_11 + xi_437;
    const real_t xi_439 = (1.0/xi_438);
    const real_t xi_440 = idx_1*xi_436;
    const real_t xi_441 = xi_439*xi_440;
    const real_t xi_442 = idx_0*xi_434;
    const real_t xi_443 = -Rotation_1_2_0*xi_440 + Rotation_1_2_2*xi_442;
    const real_t xi_445 = Rotation_4_0_1*xi_440 + Rotation_4_0_2*xi_442 - xi_397*xi_435;
    const real_t xi_447 = Rotation_4_0_1*xi_442 + Rotation_4_1_1*xi_440 + xi_16*xi_435;
    const real_t xi_449 = (xi_443*xi_443*xi_443)*(Rotation_1_2_0 + xi_441*xi_443) + (xi_445*xi_445*xi_445)*(xi_402 + xi_441*xi_445) + (xi_447*xi_447*xi_447)*(-Rotation_4_1_1 + xi_441*xi_447);
    const real_t xi_450 = phi4_1_m1_0 + xi_406;
    const real_t xi_451 = phi4_0_m2_0 + xi_386;
    const real_t xi_452 = -phi4_0_m1_1;
    const real_t xi_453 = phi4_0_m1_m1 + xi_452;
    const real_t xi_454 = (xi_450*xi_450)*xi_7 + (xi_451*xi_451)*xi_8 + (xi_453*xi_453)*xi_9;
    const real_t xi_455 = xi_11 + xi_454;
    const real_t xi_456 = (1.0/xi_455);
    const real_t xi_457 = idx_1*xi_451;
    const real_t xi_458 = xi_456*xi_457;
    const real_t xi_459 = idx_0*xi_450;
    const real_t xi_460 = Rotation_1_2_0*xi_457 + Rotation_1_2_2*xi_459;
    const real_t xi_462 = Rotation_4_0_1*xi_457 - Rotation_4_0_2*xi_459 + xi_397*xi_453;
    const real_t xi_464 = Rotation_4_0_1*xi_459 - Rotation_4_1_1*xi_457 + xi_16*xi_453;
    const real_t xi_466 = (xi_460*xi_460*xi_460)*(xi_458*xi_460 + xi_85) + (xi_462*xi_462*xi_462)*(xi_402 + xi_458*xi_462) + (xi_464*xi_464*xi_464)*(Rotation_4_1_1 + xi_458*xi_464);
    const real_t xi_467 = (xi_439*xi_439);
    const real_t xi_468 = 4*xi_467;
    const real_t xi_469 = ((xi_443*xi_443)*(xi_443*xi_443))*xi_468 + ((xi_445*xi_445)*(xi_445*xi_445))*xi_468 + ((xi_447*xi_447)*(xi_447*xi_447))*xi_468 - 3;
    const real_t xi_470 = Cubic_3*xi_469 - 1;
    const real_t xi_471 = (xi_456*xi_456);
    const real_t xi_472 = 4*xi_471;
    const real_t xi_473 = ((xi_460*xi_460)*(xi_460*xi_460))*xi_472 + ((xi_462*xi_462)*(xi_462*xi_462))*xi_472 + ((xi_464*xi_464)*(xi_464*xi_464))*xi_472 - 3;
    const real_t xi_474 = Cubic_3*xi_473 - 1;
    const real_t xi_478 = phi4_1_0_m1 - phi4_m1_0_m1;
    const real_t xi_479 = phi4_0_1_m1 - phi4_0_m1_m1;
    const real_t xi_480 = phi4_0_0_m2 + xi_386;
    const real_t xi_481 = (xi_478*xi_478)*xi_7 + (xi_479*xi_479)*xi_8 + (xi_480*xi_480)*xi_9;
    const real_t xi_482 = xi_11 + xi_481;
    const real_t xi_483 = (1.0/xi_482);
    const real_t xi_484 = idx_2*xi_480*xi_483;
    const real_t xi_485 = idx_0*xi_478;
    const real_t xi_486 = idx_1*xi_479;
    const real_t xi_487 = Rotation_4_0_1*xi_486 + Rotation_4_0_2*xi_485 - xi_397*xi_480;
    const real_t xi_489 = Rotation_4_0_1*xi_485 + Rotation_4_1_1*xi_486 + xi_16*xi_480;
    const real_t xi_491 = -Rotation_1_2_0*xi_486 + Rotation_1_2_2*xi_485;
    const real_t xi_492 = ((xi_491*xi_491)*(xi_491*xi_491));
    const real_t xi_493 = xi_484*xi_492 + (xi_487*xi_487*xi_487)*(Rotation_1_2_2 + xi_484*xi_487) + (xi_489*xi_489*xi_489)*(xi_484*xi_489 + xi_85);
    const real_t xi_494 = phi4_1_0_1 + xi_408;
    const real_t xi_495 = phi4_0_1_1 + xi_452;
    const real_t xi_496 = phi4_0_0_2 + xi_386;
    const real_t xi_497 = (xi_494*xi_494)*xi_7 + (xi_495*xi_495)*xi_8 + (xi_496*xi_496)*xi_9;
    const real_t xi_498 = xi_11 + xi_497;
    const real_t xi_499 = (1.0/xi_498);
    const real_t xi_500 = idx_2*xi_496*xi_499;
    const real_t xi_501 = idx_0*xi_494;
    const real_t xi_502 = idx_1*xi_495;
    const real_t xi_503 = Rotation_4_0_1*xi_502 + Rotation_4_0_2*xi_501 + xi_397*xi_496;
    const real_t xi_505 = Rotation_4_0_1*xi_501 + Rotation_4_1_1*xi_502 - xi_16*xi_496;
    const real_t xi_507 = -Rotation_1_2_0*xi_502 + Rotation_1_2_2*xi_501;
    const real_t xi_508 = ((xi_507*xi_507)*(xi_507*xi_507));
    const real_t xi_509 = xi_500*xi_508 + (xi_503*xi_503*xi_503)*(xi_395 + xi_500*xi_503) + (xi_505*xi_505*xi_505)*(Rotation_1_2_0 + xi_500*xi_505);
    const real_t xi_510 = (xi_483*xi_483);
    const real_t xi_511 = 4*xi_510;
    const real_t xi_512 = ((xi_487*xi_487)*(xi_487*xi_487))*xi_511 + ((xi_489*xi_489)*(xi_489*xi_489))*xi_511 + xi_492*xi_511 - 3;
    const real_t xi_513 = Cubic_3*xi_512 - 1;
    const real_t xi_514 = (xi_499*xi_499);
    const real_t xi_515 = 4*xi_514;
    const real_t xi_516 = ((xi_503*xi_503)*(xi_503*xi_503))*xi_515 + ((xi_505*xi_505)*(xi_505*xi_505))*xi_515 + xi_508*xi_515 - 3;
    const real_t xi_517 = Cubic_3*xi_516 - 1;
    const real_t xi_521 = idx_0*(xi_404*xi_423*xi_426*(xi_388) + xi_422*xi_427*xi_430*(xi_410)) + idx_1*(xi_449*xi_467*xi_470*(xi_437) + xi_466*xi_471*xi_474*(xi_454)) + idx_2*(xi_493*xi_510*xi_513*(xi_481) + xi_509*xi_514*xi_517*(xi_497));
    const real_t xi_522 = -phi4_m1_0_0;
    const real_t xi_523 = phi4_1_0_0 + xi_522;
    const real_t xi_524 = -phi4_0_m1_0;
    const real_t xi_525 = phi4_0_1_0 + xi_524;
    const real_t xi_526 = -phi4_0_0_1;
    const real_t xi_527 = phi4_0_0_m1 + xi_526;
    const real_t xi_528 = xi_11 + (xi_523*xi_523)*xi_7 + (xi_525*xi_525)*xi_8 + (xi_527*xi_527)*xi_9;
    const real_t xi_529 = (1.0/xi_528);
    const real_t xi_530 = 4*(xi_529*xi_529);
    const real_t xi_531 = idx_0*xi_523;
    const real_t xi_532 = idx_1*xi_525;
    const real_t xi_533 = Rotation_4_0_1*xi_532 + Rotation_4_0_2*xi_531 - xi_397*xi_527;
    const real_t xi_534 = Rotation_4_0_1*xi_531 + Rotation_4_1_1*xi_532 + xi_16*xi_527;
    const real_t xi_535 = -Rotation_1_2_0*xi_532 + Rotation_1_2_2*xi_531;
    const real_t xi_536 = xi_530*((xi_533*xi_533)*(xi_533*xi_533)) + xi_530*((xi_534*xi_534)*(xi_534*xi_534)) + xi_530*((xi_535*xi_535)*(xi_535*xi_535)) - 3;
    const real_t xi_537 = Cubic_3*xi_536 - 1;
    const real_t xi_538 = (xi_537*xi_537);
    const real_t xi_543 = ((xi_426*xi_426) + xi_538)*(phi4_0_0_0 - phi4_1_0_0) + ((xi_430*xi_430) + xi_538)*(phi4_0_0_0 + xi_522);
    const real_t xi_548 = ((xi_470*xi_470) + xi_538)*(phi4_0_0_0 - phi4_0_1_0) + ((xi_474*xi_474) + xi_538)*(phi4_0_0_0 + xi_524);
    const real_t xi_553 = -((xi_513*xi_513) + xi_538)*(phi4_0_0_m1 + xi_386) + ((xi_517*xi_517) + xi_538)*(phi4_0_0_0 + xi_526);
    const real_t xi_558 = 4*phi4_0_0_0*(WellHeight*(2*phi4_0_0_0 - 1) + xi_123)*(phi4_0_0_0 - 1) + Kappa_1*(idx2_0*xi_543 + idx2_1*xi_548 + idx2_2*xi_553 + xi_378*xi_521);
    const real_t xi_559 = phi5_1_1_0 - phi5_1_m1_0;
    const real_t xi_560 = (xi_559*xi_559)*xi_8;
    const real_t xi_561 = -phi5_0_0_0;
    const real_t xi_562 = phi5_2_0_0 + xi_561;
    const real_t xi_563 = (xi_562*xi_562)*xi_7;
    const real_t xi_564 = 15*xi_563;
    const real_t xi_566 = ((xi_562*xi_562)*(xi_562*xi_562));
    const real_t xi_567 = 15*xi_273;
    const real_t xi_569 = ((idx_0*idx_0*idx_0)*(idx_0*idx_0*idx_0));
    const real_t xi_570 = xi_560*(xi_560*(xi_560 - xi_564) + xi_566*xi_567) - ((xi_562*xi_562*xi_562)*(xi_562*xi_562*xi_562))*xi_569;
    const real_t xi_571 = phi5_1_0_m1 - phi5_1_0_1;
    const real_t xi_572 = xi_560 + xi_563 + (xi_571*xi_571)*xi_9;
    const real_t xi_573 = xi_11 + xi_572;
    const real_t xi_574 = (1.0/xi_573);
    const real_t xi_575 = (xi_574*xi_574*xi_574);
    const real_t xi_576 = -Hexagonal_5*xi_570*xi_575 + 1;
    const real_t xi_577 = -phi5_m1_m1_0;
    const real_t xi_578 = phi5_m1_1_0 + xi_577;
    const real_t xi_579 = (xi_578*xi_578)*xi_8;
    const real_t xi_580 = phi5_m2_0_0 + xi_561;
    const real_t xi_581 = (xi_580*xi_580)*xi_7;
    const real_t xi_582 = 15*xi_581;
    const real_t xi_584 = ((xi_580*xi_580)*(xi_580*xi_580));
    const real_t xi_586 = -xi_569*((xi_580*xi_580*xi_580)*(xi_580*xi_580*xi_580)) + xi_579*(xi_567*xi_584 + xi_579*(xi_579 - xi_582));
    const real_t xi_587 = -phi5_m1_0_1;
    const real_t xi_588 = phi5_m1_0_m1 + xi_587;
    const real_t xi_589 = xi_579 + xi_581 + (xi_588*xi_588)*xi_9;
    const real_t xi_590 = xi_11 + xi_589;
    const real_t xi_591 = (1.0/xi_590);
    const real_t xi_592 = (xi_591*xi_591*xi_591);
    const real_t xi_593 = -Hexagonal_5*xi_586*xi_592 + 1;
    const real_t xi_595 = xi_581*xi_591;
    const real_t xi_599 = -xi_273*xi_584*(xi_595 - 1) + xi_579*(xi_579*(xi_579*xi_591 - xi_582*xi_591 + 5) + 5*xi_581*(3*xi_595 - 2));
    const real_t xi_601 = xi_563*xi_574;
    const real_t xi_605 = -xi_273*xi_566*(xi_601 - 1) + xi_560*(xi_560*(xi_560*xi_574 - xi_564*xi_574 + 5) + 5*xi_563*(3*xi_601 - 2));
    const real_t xi_609 = phi5_1_1_0 - phi5_m1_1_0;
    const real_t xi_610 = (xi_609*xi_609)*xi_7;
    const real_t xi_611 = 15*xi_610;
    const real_t xi_612 = phi5_0_2_0 + xi_561;
    const real_t xi_613 = (xi_612*xi_612)*xi_8;
    const real_t xi_615 = ((xi_609*xi_609)*(xi_609*xi_609));
    const real_t xi_617 = -xi_569*((xi_609*xi_609*xi_609)*(xi_609*xi_609*xi_609)) + xi_613*(xi_567*xi_615 + xi_613*(-xi_611 + xi_613));
    const real_t xi_618 = phi5_0_1_m1 - phi5_0_1_1;
    const real_t xi_619 = xi_610 + xi_613 + (xi_618*xi_618)*xi_9;
    const real_t xi_620 = xi_11 + xi_619;
    const real_t xi_621 = (1.0/xi_620);
    const real_t xi_622 = (xi_621*xi_621*xi_621);
    const real_t xi_623 = -Hexagonal_5*xi_617*xi_622 + 1;
    const real_t xi_624 = phi5_0_m2_0 + xi_561;
    const real_t xi_625 = (xi_624*xi_624)*xi_8;
    const real_t xi_626 = phi5_1_m1_0 + xi_577;
    const real_t xi_627 = (xi_626*xi_626)*xi_7;
    const real_t xi_628 = 15*xi_627;
    const real_t xi_630 = ((xi_626*xi_626)*(xi_626*xi_626));
    const real_t xi_632 = -xi_569*((xi_626*xi_626*xi_626)*(xi_626*xi_626*xi_626)) + xi_625*(xi_567*xi_630 + xi_625*(xi_625 - xi_628));
    const real_t xi_633 = -phi5_0_m1_1;
    const real_t xi_634 = phi5_0_m1_m1 + xi_633;
    const real_t xi_635 = xi_625 + xi_627 + (xi_634*xi_634)*xi_9;
    const real_t xi_636 = xi_11 + xi_635;
    const real_t xi_637 = (1.0/xi_636);
    const real_t xi_638 = (xi_637*xi_637*xi_637);
    const real_t xi_639 = -Hexagonal_5*xi_632*xi_638 + 1;
    const real_t xi_641 = xi_627*xi_637;
    const real_t xi_645 = xi_273*xi_630*(xi_641 + 5) + xi_625*(xi_625*(-xi_625*xi_637 + xi_628*xi_637 + 1) - 5*xi_627*(3*xi_641 + 2));
    const real_t xi_647 = xi_610*xi_621;
    const real_t xi_651 = xi_273*xi_615*(xi_647 + 5) + xi_613*(-5*xi_610*(3*xi_647 + 2) + xi_613*(xi_611*xi_621 - xi_613*xi_621 + 1));
    const real_t xi_655 = phi5_0_0_2 + xi_561;
    const real_t xi_656 = phi5_0_1_1 + xi_633;
    const real_t xi_657 = (xi_656*xi_656)*xi_8;
    const real_t xi_658 = phi5_1_0_1 + xi_587;
    const real_t xi_659 = (xi_658*xi_658)*xi_7;
    const real_t xi_660 = (xi_655*xi_655)*xi_9 + xi_657 + xi_659;
    const real_t xi_661 = xi_11 + xi_660;
    const real_t xi_662 = (1.0/xi_661);
    const real_t xi_665 = -xi_569*((xi_658*xi_658*xi_658)*(xi_658*xi_658*xi_658)) + xi_657*(xi_567*((xi_658*xi_658)*(xi_658*xi_658)) + xi_657*(xi_657 - 15*xi_659));
    const real_t xi_666 = -Hexagonal_5*(xi_662*xi_662*xi_662)*xi_665 + 1;
    const real_t xi_667 = phi5_0_1_m1 - phi5_0_m1_m1;
    const real_t xi_668 = (xi_667*xi_667)*xi_8;
    const real_t xi_669 = phi5_1_0_m1 - phi5_m1_0_m1;
    const real_t xi_670 = (xi_669*xi_669)*xi_7;
    const real_t xi_673 = -xi_569*((xi_669*xi_669*xi_669)*(xi_669*xi_669*xi_669)) + xi_668*(xi_567*((xi_669*xi_669)*(xi_669*xi_669)) + xi_668*(xi_668 - 15*xi_670));
    const real_t xi_674 = phi5_0_0_m2 + xi_561;
    const real_t xi_675 = xi_668 + xi_670 + (xi_674*xi_674)*xi_9;
    const real_t xi_676 = xi_11 + xi_675;
    const real_t xi_677 = (1.0/xi_676);
    const real_t xi_678 = -Hexagonal_5*xi_673*(xi_677*xi_677*xi_677) + 1;
    const real_t xi_681 = xi_655*((xi_662*xi_662)*(xi_662*xi_662))*xi_665*xi_666*(xi_660) + xi_673*xi_674*((xi_677*xi_677)*(xi_677*xi_677))*xi_678*(xi_675);
    const real_t xi_682 = (xi_562*xi_575*xi_576*xi_605*(xi_572) + xi_580*xi_592*xi_593*xi_599*(xi_589))*xi_7 - (xi_612*xi_622*xi_623*xi_651*(xi_619) + xi_624*xi_638*xi_639*xi_645*(xi_635))*xi_8 + xi_681*xi_9;
    const real_t xi_683 = -phi5_0_0_1;
    const real_t xi_684 = phi5_0_0_m1 + xi_683;
    const real_t xi_685 = -phi5_0_m1_0;
    const real_t xi_686 = phi5_0_1_0 + xi_685;
    const real_t xi_687 = (xi_686*xi_686)*xi_8;
    const real_t xi_688 = -phi5_m1_0_0;
    const real_t xi_689 = phi5_1_0_0 + xi_688;
    const real_t xi_690 = (xi_689*xi_689)*xi_7;
    const real_t xi_691 = xi_11 + (xi_684*xi_684)*xi_9 + xi_687 + xi_690;
    const real_t xi_692 = (1.0/xi_691);
    const real_t xi_695 = -xi_569*((xi_689*xi_689*xi_689)*(xi_689*xi_689*xi_689)) + xi_687*(xi_567*((xi_689*xi_689)*(xi_689*xi_689)) + xi_687*(xi_687 - 15*xi_690));
    const real_t xi_696 = -Hexagonal_5*(xi_692*xi_692*xi_692)*xi_695 + 1;
    const real_t xi_697 = (xi_696*xi_696);
    const real_t xi_702 = ((xi_576*xi_576) + xi_697)*(phi5_0_0_0 - phi5_1_0_0) + ((xi_593*xi_593) + xi_697)*(phi5_0_0_0 + xi_688);
    const real_t xi_707 = ((xi_623*xi_623) + xi_697)*(phi5_0_0_0 - phi5_0_1_0) + ((xi_639*xi_639) + xi_697)*(phi5_0_0_0 + xi_685);
    const real_t xi_712 = ((xi_666*xi_666) + xi_697)*(phi5_0_0_0 + xi_683) - ((xi_678*xi_678) + xi_697)*(phi5_0_0_m1 + xi_561);
    const real_t xi_713 = 3*Hexagonal_5;
    const real_t xi_718 = 4*phi5_0_0_0*(WellHeight*(2*phi5_0_0_0 - 1) + xi_123)*(phi5_0_0_0 - 1) + Kappa_1*(idx2_0*xi_702 + idx2_1*xi_707 + idx2_2*xi_712 - xi_682*xi_713);
    const real_t xi_719 = phi6_1_0_m1 - phi6_1_0_1;
    const real_t xi_720 = (xi_719*xi_719)*xi_9;
    const real_t xi_721 = -phi6_0_0_0;
    const real_t xi_722 = phi6_2_0_0 + xi_721;
    const real_t xi_723 = xi_7*(xi_722*xi_722);
    const real_t xi_724 = 15*xi_723;
    const real_t xi_726 = ((xi_722*xi_722)*(xi_722*xi_722));
    const real_t xi_728 = -xi_569*((xi_722*xi_722*xi_722)*(xi_722*xi_722*xi_722)) + xi_720*(xi_567*xi_726 + xi_720*(xi_720 - xi_724));
    const real_t xi_729 = phi6_1_1_0 - phi6_1_m1_0;
    const real_t xi_730 = xi_720 + xi_723 + (xi_729*xi_729)*xi_8;
    const real_t xi_731 = xi_11 + xi_730;
    const real_t xi_732 = (1.0/xi_731);
    const real_t xi_733 = (xi_732*xi_732*xi_732);
    const real_t xi_734 = -Hexagonal_5*xi_728*xi_733 + 1;
    const real_t xi_735 = -phi6_m1_0_1;
    const real_t xi_736 = phi6_m1_0_m1 + xi_735;
    const real_t xi_737 = (xi_736*xi_736)*xi_9;
    const real_t xi_738 = phi6_m2_0_0 + xi_721;
    const real_t xi_739 = xi_7*(xi_738*xi_738);
    const real_t xi_740 = 15*xi_739;
    const real_t xi_742 = ((xi_738*xi_738)*(xi_738*xi_738));
    const real_t xi_744 = -xi_569*((xi_738*xi_738*xi_738)*(xi_738*xi_738*xi_738)) + xi_737*(xi_567*xi_742 + xi_737*(xi_737 - xi_740));
    const real_t xi_745 = -phi6_m1_m1_0;
    const real_t xi_746 = phi6_m1_1_0 + xi_745;
    const real_t xi_747 = xi_737 + xi_739 + (xi_746*xi_746)*xi_8;
    const real_t xi_748 = xi_11 + xi_747;
    const real_t xi_749 = (1.0/xi_748);
    const real_t xi_750 = (xi_749*xi_749*xi_749);
    const real_t xi_751 = -Hexagonal_5*xi_744*xi_750 + 1;
    const real_t xi_753 = xi_739*xi_749;
    const real_t xi_757 = -xi_273*xi_742*(xi_753 - 1) + xi_737*(xi_737*(xi_737*xi_749 - xi_740*xi_749 + 5) + 5*xi_739*(3*xi_753 - 2));
    const real_t xi_759 = xi_723*xi_732;
    const real_t xi_763 = -xi_273*xi_726*(xi_759 - 1) + xi_720*(xi_720*(xi_720*xi_732 - xi_724*xi_732 + 5) + 5*xi_723*(3*xi_759 - 2));
    const real_t xi_767 = phi6_0_1_m1 - phi6_0_1_1;
    const real_t xi_768 = (xi_767*xi_767)*xi_9;
    const real_t xi_769 = phi6_1_1_0 - phi6_m1_1_0;
    const real_t xi_770 = xi_7*(xi_769*xi_769);
    const real_t xi_773 = -xi_569*((xi_769*xi_769*xi_769)*(xi_769*xi_769*xi_769)) + xi_768*(xi_567*((xi_769*xi_769)*(xi_769*xi_769)) + xi_768*(xi_768 - 15*xi_770));
    const real_t xi_774 = phi6_0_2_0 + xi_721;
    const real_t xi_775 = xi_768 + xi_770 + (xi_774*xi_774)*xi_8;
    const real_t xi_776 = xi_11 + xi_775;
    const real_t xi_777 = (1.0/xi_776);
    const real_t xi_778 = -Hexagonal_5*xi_773*(xi_777*xi_777*xi_777) + 1;
    const real_t xi_779 = phi6_0_m2_0 + xi_721;
    const real_t xi_780 = -phi6_0_m1_1;
    const real_t xi_781 = phi6_0_m1_m1 + xi_780;
    const real_t xi_782 = (xi_781*xi_781)*xi_9;
    const real_t xi_783 = phi6_1_m1_0 + xi_745;
    const real_t xi_784 = xi_7*(xi_783*xi_783);
    const real_t xi_785 = (xi_779*xi_779)*xi_8 + xi_782 + xi_784;
    const real_t xi_786 = xi_11 + xi_785;
    const real_t xi_787 = (1.0/xi_786);
    const real_t xi_790 = -xi_569*((xi_783*xi_783*xi_783)*(xi_783*xi_783*xi_783)) + xi_782*(xi_567*((xi_783*xi_783)*(xi_783*xi_783)) + xi_782*(xi_782 - 15*xi_784));
    const real_t xi_791 = -Hexagonal_5*(xi_787*xi_787*xi_787)*xi_790 + 1;
    const real_t xi_794 = xi_773*xi_774*((xi_777*xi_777)*(xi_777*xi_777))*xi_778*(xi_775) + xi_779*((xi_787*xi_787)*(xi_787*xi_787))*xi_790*xi_791*(xi_785);
    const real_t xi_795 = phi6_0_0_2 + xi_721;
    const real_t xi_796 = (xi_795*xi_795)*xi_9;
    const real_t xi_797 = phi6_1_0_1 + xi_735;
    const real_t xi_798 = xi_7*(xi_797*xi_797);
    const real_t xi_799 = 15*xi_798;
    const real_t xi_801 = ((xi_797*xi_797)*(xi_797*xi_797));
    const real_t xi_803 = -xi_569*((xi_797*xi_797*xi_797)*(xi_797*xi_797*xi_797)) + xi_796*(xi_567*xi_801 + xi_796*(xi_796 - xi_799));
    const real_t xi_804 = phi6_0_1_1 + xi_780;
    const real_t xi_805 = xi_796 + xi_798 + xi_8*(xi_804*xi_804);
    const real_t xi_806 = xi_11 + xi_805;
    const real_t xi_807 = (1.0/xi_806);
    const real_t xi_808 = (xi_807*xi_807*xi_807);
    const real_t xi_809 = -Hexagonal_5*xi_803*xi_808 + 1;
    const real_t xi_810 = phi6_1_0_m1 - phi6_m1_0_m1;
    const real_t xi_811 = xi_7*(xi_810*xi_810);
    const real_t xi_812 = 15*xi_811;
    const real_t xi_813 = phi6_0_0_m2 + xi_721;
    const real_t xi_814 = (xi_813*xi_813)*xi_9;
    const real_t xi_816 = ((xi_810*xi_810)*(xi_810*xi_810));
    const real_t xi_818 = -xi_569*((xi_810*xi_810*xi_810)*(xi_810*xi_810*xi_810)) + xi_814*(xi_567*xi_816 + xi_814*(-xi_812 + xi_814));
    const real_t xi_819 = phi6_0_1_m1 - phi6_0_m1_m1;
    const real_t xi_820 = xi_8*(xi_819*xi_819) + xi_811 + xi_814;
    const real_t xi_821 = xi_11 + xi_820;
    const real_t xi_822 = (1.0/xi_821);
    const real_t xi_823 = (xi_822*xi_822*xi_822);
    const real_t xi_824 = -Hexagonal_5*xi_818*xi_823 + 1;
    const real_t xi_826 = xi_811*xi_822;
    const real_t xi_830 = xi_273*xi_816*(xi_826 + 5) + xi_814*(-5*xi_811*(3*xi_826 + 2) + xi_814*(xi_812*xi_822 - xi_814*xi_822 + 1));
    const real_t xi_832 = xi_798*xi_807;
    const real_t xi_836 = xi_273*xi_801*(xi_832 + 5) + xi_796*(xi_796*(-xi_796*xi_807 + xi_799*xi_807 + 1) - 5*xi_798*(3*xi_832 + 2));
    const real_t xi_840 = xi_7*(xi_722*xi_733*xi_734*xi_763*(xi_730) + xi_738*xi_750*xi_751*xi_757*(xi_747)) + xi_794*xi_8 - (xi_795*xi_808*xi_809*xi_836*(xi_805) + xi_813*xi_823*xi_824*xi_830*(xi_820))*xi_9;
    const real_t xi_841 = -phi6_0_m1_0;
    const real_t xi_842 = phi6_0_1_0 + xi_841;
    const real_t xi_843 = -phi6_0_0_1;
    const real_t xi_844 = phi6_0_0_m1 + xi_843;
    const real_t xi_845 = (xi_844*xi_844)*xi_9;
    const real_t xi_846 = -phi6_m1_0_0;
    const real_t xi_847 = phi6_1_0_0 + xi_846;
    const real_t xi_848 = xi_7*(xi_847*xi_847);
    const real_t xi_849 = xi_11 + xi_8*(xi_842*xi_842) + xi_845 + xi_848;
    const real_t xi_850 = (1.0/xi_849);
    const real_t xi_853 = -xi_569*((xi_847*xi_847*xi_847)*(xi_847*xi_847*xi_847)) + xi_845*(xi_567*((xi_847*xi_847)*(xi_847*xi_847)) + xi_845*(xi_845 - 15*xi_848));
    const real_t xi_854 = -Hexagonal_5*(xi_850*xi_850*xi_850)*xi_853 + 1;
    const real_t xi_855 = (xi_854*xi_854);
    const real_t xi_860 = ((xi_734*xi_734) + xi_855)*(phi6_0_0_0 - phi6_1_0_0) + ((xi_751*xi_751) + xi_855)*(phi6_0_0_0 + xi_846);
    const real_t xi_865 = ((xi_778*xi_778) + xi_855)*(phi6_0_0_0 - phi6_0_1_0) + ((xi_791*xi_791) + xi_855)*(phi6_0_0_0 + xi_841);
    const real_t xi_870 = ((xi_809*xi_809) + xi_855)*(phi6_0_0_0 + xi_843) - ((xi_824*xi_824) + xi_855)*(phi6_0_0_m1 + xi_721);
    const real_t xi_875 = 4*phi6_0_0_0*(WellHeight*(2*phi6_0_0_0 - 1) + xi_123)*(phi6_0_0_0 - 1) + Kappa_1*(idx2_0*xi_860 + idx2_1*xi_865 + idx2_2*xi_870 - xi_713*xi_840);
    ans[0] = WellHeight*(phi0_0_0_0 - 1)*xi_1*(xi_1 - 1);
    ans[1] = (1.0/2.0)*(4*phi1_0_0_0*(WellHeight*(2*phi1_0_0_0 - 1) + xi_123)*(phi1_0_0_0 - 1) + Kappa_1*xi_121);
    ans[2] = (1.0/2.0)*(4*phi2_0_0_0*(WellHeight*(2*phi2_0_0_0 - 1) + xi_123)*(phi2_0_0_0 - 1) + Kappa_1*xi_239);
    ans[3] = (1.0/2.0)*(4*phi3_0_0_0*(WellHeight*(2*phi3_0_0_0 - 1) + xi_123)*(phi3_0_0_0 - 1) + Kappa_1*xi_379);
    ans[4] = (1.0/2.0)*xi_558;
    ans[5] = (1.0/2.0)*xi_718;
    ans[6] = (1.0/2.0)*xi_875;
}

__kernel void allen_cahn_aniso_mu(
    const real3 inv_dxyz_,
    __global real_t* restrict mu,
    const long4 mu_frame_,
    __global const real_t* restrict phi,
    const long4 phi_frame_,
    __global const real_t* restrict u,
    const long4 u_frame_)
{
    real_t ans[7];
    allen_cahn_aniso_mu_point(
        ans,
        stencil_at(phi, phi_frame_, this_point(), inv_dxyz_),
        stencil_at(u, u_frame_, this_point(), inv_dxyz_));
    const long to_mu = offset_of(mu_frame_, this_point());
    mu[to_mu + 0*COMPONENT] = ans[0];
    mu[to_mu + 1*COMPONENT] = ans[1];
    mu[to_mu + 2*COMPONENT] = ans[2];
    mu[to_mu + 3*COMPONENT] = ans[3];
    mu[to_mu + 4*COMPONENT] = ans[4];
    mu[to_mu + 5*COMPONENT] = ans[5];
    mu[to_mu + 6*COMPONENT] = ans[6];
}

// auto: 358 operations, 63 loads, 8 stores, at most 29 live values
static inline void allen_cahn_aniso_ddt_phi_ddt_u_point(
    real_t* ans_ddt_phi,
    real_t* ans_ddt_u,
    const stencil_t mu,
    const stencil_t phi,
    const stencil_t u)
{
    const long3 str_phi = phi.stride;
    const long3 str_u = u.stride;
    const real_t idx2_0 = mu.inv_dxyz.x*mu.inv_dxyz.x;
    const real_t idx2_1 = mu.inv_dxyz.y*mu.inv_dxyz.y;
    const real_t idx2_2 = mu.inv_dxyz.z*mu.inv_dxyz.z;
    const real_t mu0_0_0_0 = mu.data[0];
    const real_t mu1_0_0_0 = mu.data[COMPONENT];
    const real_t mu2_0_0_0 = mu.data[2*COMPONENT];
    const real_t mu3_0_0_0 = mu.data[3*COMPONENT];
    const real_t mu4_0_0_0 = mu.data[4*COMPONENT];
    const real_t mu5_0_0_0 = mu.data[5*COMPONENT];
    const real_t mu6_0_0_0 = mu.data[6*COMPONENT];
    const real_t phi0_m1_0_0 = phi.data[-str_phi.x];
    const real_t phi0_0_m1_0 = phi.data[-str_phi.y];
    const real_t phi0_0_0_m1 = phi.data[-str_phi.z];
    const real_t phi0_0_0_0 = phi.data[0];
    const real_t phi0_0_0_1 = phi.data[str_phi.z];
    const real_t phi0_0_1_0 = phi.data[str_phi.y];
    const real_t phi0_1_0_0 = phi.data[str_phi.x];
    const real_t phi1_m1_0_0 = phi.data[COMPONENT - str_phi.x];
    const real_t phi1_0_m1_0 = phi.data[COMPONENT - str_phi.y];
    const real_t phi1_0_0_m1 = phi.data[COMPONENT - str_phi.z];
    const real_t phi1_0_0_0 = phi.data[COMPONENT];
    const real_t phi1_0_0_1 = phi.data[COMPONENT + str_phi.z];
    const real_t phi1_0_1_0 = phi.data[COMPONENT + str_phi.y];
    const real_t phi1_1_0_0 = phi.data[COMPONENT + str_phi.x];
    const real_t phi2_m1_0_0 = phi.data[2*COMPONENT - str_phi.x];
    const real_t phi2_0_m1_0 = phi.data[2*COMPONENT - str_phi.y];
    const real_t phi2_0_0_m1 = phi.data[2*COMPONENT - str_phi.z];
    const real_t phi2_0_0_0 = phi.data[2*COMPONENT];
    const real_t phi2_0_0_1 = phi.data[2*COMPONENT + str_phi.z];
    const real_t phi2_0_1_0 = phi.data[2*COMPONENT + str_phi.y];
    const real_t phi2_1_0_0 = phi.data[2*COMPONENT + str_phi.x];
    const real_t phi3_m1_0_0 = phi.data[3*COMPONENT - str_phi.x];
    const real_t phi3_0_m1_0 = phi.data[3*COMPONENT - str_phi.y];
    const real_t phi3_0_0_m1 = phi.data[3*COMPONENT - str_phi.z];
    const real_t phi3_0_0_0 = phi.data[3*COMPONENT];
    const real_t phi3_0_0_1 = phi.data[3*COMPONENT + str_phi.z];
    const real_t phi3_0_1_0 = phi.data[3*COMPONENT + str_phi.y];
    const real_t phi3_1_0_0 = phi.data[3*COMPONENT + str_phi.x];
    const real_t phi4_m1_0_0 = phi.data[4*COMPONENT - str_phi.x];
    const real_t phi4_0_m1_0 = phi.data[4*COMPONENT - str_phi.y];
    const real_t phi4_0_0_m1 = phi.data[4*COMPONENT - str_phi.z];
    const real_t phi4_0_0_0 = phi.data[4*COMPONENT];
    const real_t phi4_0_0_1 = phi.data[4*COMPONENT + str_phi.z];
    const real_t phi4_0_1_0 = phi.data[4*COMPONENT + str_phi.y];
    const real_t phi4_1_0_0 = phi.data[4*COMPONENT + str_phi.x];
    const real_t phi5_m1_0_0 = phi.data[5*COMPONENT - str_phi.x];
    const real_t phi5_0_m1_0 = phi.data[5*COMPONENT - str_phi.y];
    const real_t phi5_0_0_m1 = phi.data[5*COMPONENT - str_phi.z];
    const real_t phi5_0_0_0 = phi.data[5*COMPONENT];
    const real_t phi5_0_0_1 = phi.data[5*COMPONENT + str_phi.z];
    const real_t phi5_0_1_0 = phi.data[5*COMPONENT + str_phi.y];
    const real_t phi5_1_0_0 = phi.data[5*COMPONENT + str_phi.x];
    const real_t phi6_m1_0_0 = phi.data[6*COMPONENT - str_phi.x];
    const real_t phi6_0_m1_0 = phi.data[6*COMPONENT - str_phi.y];
    const real_t phi6_0_0_m1 = phi.data[6*COMPONENT - str_phi.z];
    const real_t phi6_0_0_0 = phi.data[6*COMPONENT];
    const real_t phi6_0_0_1 = phi.data[6*COMPONENT + str_phi.z];
    const real_t phi6_0_1_0 = phi.data[6*COMPONENT + str_phi.y];
    const real_t phi6_1_0_0 = phi.data[6*COMPONENT + str_phi.x];
    const real_t u0_m1_0_0 = u.data[-str_u.x];
    const real_t u0_0_m1_0 = u.data[-str_u.y];
    const real_t u0_0_0_m1 = u.data[-str_u.z];
    const real_t u0_0_0_0 = u.data[0];
    const real_t u0_0_0_1 = u.data[str_u.z];
    const real_t u0_0_1_0 = u.data[str_u.y];
    const real_t u0_1_0_0 = u.data[str_u.x];
    const real_t xi_0 = mu0_0_0_0 + mu1_0_0_0 + mu2_0_0_0 + mu3_0_0_0 + mu4_0_0_0 + mu5_0_0_0 - 6*mu6_0_0_0;
    const real_t xi_1 = mu2_0_0_0 + mu3_0_0_0 + mu4_0_0_0 + mu5_0_0_0 + mu6_0_0_0;
    const real_t xi_2 = -6*mu0_0_0_0 + mu1_0_0_0 + xi_1;
    const real_t xi_3 = mu0_0_0_0 - 6*mu1_0_0_0 + xi_1;
    const real_t xi_4 = mu0_0_0_0 + mu1_0_0_0 + mu4_0_0_0 + mu5_0_0_0 + mu6_0_0_0;
    const real_t xi_5 = -6*mu2_0_0_0 + mu3_0_0_0 + xi_4;
    const real_t xi_6 = mu2_0_0_0 - 6*mu3_0_0_0 + xi_4;
    const real_t xi_7 = mu0_0_0_0 + mu1_0_0_0 + mu2_0_0_0 + mu3_0_0_0 + mu6_0_0_0;
    const real_t xi_8 = -6*mu4_0_0_0 + mu5_0_0_0 + xi_7;
    const real_t xi_9 = mu4_0_0_0 - 6*mu5_0_0_0 + xi_7;
    const real_t xi_11 = -(xi_0 + xi_2 + xi_3 + xi_5 + xi_6 + xi_8 + xi_9);
    const real_t xi_13 = (1.0/49.0)*Mobility;
    const real_t xi_26 = phi1_0_0_0*(phi1_0_0_0 - 1)*xi_3 + phi2_0_0_0*(phi2_0_0_0 - 1)*xi_5 + phi3_0_0_0*(phi3_0_0_0 - 1)*xi_6 + phi4_0_0_0*(phi4_0_0_0 - 1)*xi_8 + phi5_0_0_0*(phi5_0_0_0 - 1)*xi_9 + phi6_0_0_0*xi_0*(phi6_0_0_0 - 1);
    const real_t xi_34 = (phi0_0_0_0*phi0_0_0_0)*(2*phi0_0_0_0 - 3) + (phi1_0_0_0*phi1_0_0_0)*(2*phi1_0_0_0 - 3) + (phi2_0_0_0*phi2_0_0_0)*(2*phi2_0_0_0 - 3) + (phi3_0_0_0*phi3_0_0_0)*(2*phi3_0_0_0 - 3) + (phi4_0_0_0*phi4_0_0_0)*(2*phi4_0_0_0 - 3) + (phi5_0_0_0*phi5_0_0_0)*(2*phi5_0_0_0 - 3) + (phi6_0_0_0*phi6_0_0_0)*(2*phi6_0_0_0 - 3);
    const real_t xi_42 = (phi0_1_0_0*phi0_1_0_0)*(2*phi0_1_0_0 - 3) + (phi1_1_0_0*phi1_1_0_0)*(2*phi1_1_0_0 - 3) + (phi2_1_0_0*phi2_1_0_0)*(2*phi2_1_0_0 - 3) + (phi3_1_0_0*phi3_1_0_0)*(2*phi3_1_0_0 - 3) + (phi4_1_0_0*phi4_1_0_0)*(2*phi4_1_0_0 - 3) + (phi5_1_0_0*phi5_1_0_0)*(2*phi5_1_0_0 - 3) + (phi6_1_0_0*phi6_1_0_0)*(2*phi6_1_0_0 - 3) + xi_34;
    const real_t xi_50 = (phi0_m1_0_0*phi0_m1_0_0)*(2*phi0_m1_0_0 - 3) + (phi1_m1_0_0*phi1_m1_0_0)*(2*phi1_m1_0_0 - 3) + (phi2_m1_0_0*phi2_m1_0_0)*(2*phi2_m1_0_0 - 3) + (phi3_m1_0_0*phi3_m1_0_0)*(2*phi3_m1_0_0 - 3) + (phi4_m1_0_0*phi4_m1_0_0)*(2*phi4_m1_0_0 - 3) + (phi5_m1_0_0*phi5_m1_0_0)*(2*phi5_m1_0_0 - 3) + (phi6_m1_0_0*phi6_m1_0_0)*(2*phi6_m1_0_0 - 3) + xi_34;
    const real_t xi_61 = (phi0_0_1_0*phi0_0_1_0)*(2*phi0_0_1_0 - 3) + (phi1_0_1_0*phi1_0_1_0)*(2*phi1_0_1_0 - 3) + (phi2_0_1_0*phi2_0_1_0)*(2*phi2_0_1_0 - 3) + (phi3_0_1_0*phi3_0_1_0)*(2*phi3_0_1_0 - 3) + (phi4_0_1_0*phi4_0_1_0)*(2*phi4_0_1_0 - 3) + (phi5_0_1_0*phi5_0_1_0)*(2*phi5_0_1_0 - 3) + (phi6_0_1_0*phi6_0_1_0)*(2*phi6_0_1_0 - 3) + xi_34;
    const real_t xi_69 = (phi0_0_m1_0*phi0_0_m1_0)*(2*phi0_0_m1_0 - 3) + (phi1_0_m1_0*phi1_0_m1_0)*(2*phi1_0_m1_0 - 3) + (phi2_0_m1_0*phi2_0_m1_0)*(2*phi2_0_m1_0 - 3) + (phi3_0_m1_0*phi3_0_m1_0)*(2*phi3_0_m1_0 - 3) + (phi4_0_m1_0*phi4_0_m1_0)*(2*phi4_0_m1_0 - 3) + (phi5_0_m1_0*phi5_0_m1_0)*(2*phi5_0_m1_0 - 3) + (phi6_0_m1_0*phi6_0_m1_0)*(2*phi6_0_m1_0 - 3) + xi_34;
    const real_t xi_80 = (phi0_0_0_1*phi0_0_0_1)*(2*phi0_0_0_1 - 3) + (phi1_0_0_1*phi1_0_0_1)*(2*phi1_0_0_1 - 3) + (phi2_0_0_1*phi2_0_0_1)*(2*phi2_0_0_1 - 3) + (phi3_0_0_1*phi3_0_0_1)*(2*phi3_0_0_1 - 3) + (phi4_0_0_1*phi4_0_0_1)*(2*phi4_0_0_1 - 3) + (phi5_0_0_1*phi5_0_0_1)*(2*phi5_0_0_1 - 3) + (phi6_0_0_1*phi6_0_0_1)*(2*phi6_0_0_1 - 3) + xi_34;
    const real_t xi_88 = (phi0_0_0_m1*phi0_0_0_m1)*(2*phi0_0_0_m1 - 3) + (phi1_0_0_m1*phi1_0_0_m1)*(2*phi1_0_0_m1 - 3) + (phi2_0_0_m1*phi2_0_0_m1)*(2*phi2_0_0_m1 - 3) + (phi3_0_0_m1*phi3_0_0_m1)*(2*phi3_0_0_m1 - 3) + (phi4_0_0_m1*phi4_0_0_m1)*(2*phi4_0_0_m1 - 3) + (phi5_0_0_m1*phi5_0_0_m1)*(2*phi5_0_0_m1 - 3) + (phi6_0_0_m1*phi6_0_0_m1)*(2*phi6_0_0_m1 - 3) + xi_34;
    const real_t xi_92 = idx2_0*(xi_42*(u0_0_0_0 - u0_1_0_0) + xi_50*(u0_0_0_0 - u0_m1_0_0)) + idx2_1*(xi_61*(u0_0_0_0 - u0_0_1_0) + xi_69*(u0_0_0_0 - u0_0_m1_0)) + idx2_2*(xi_80*(u0_0_0_0 - u0_0_0_1) - xi_88*(u0_0_0_m1 - u0_0_0_0));
    ans_ddt_phi[0] = (xi_11 + 7*xi_2)*xi_13;
    ans_ddt_phi[1] = xi_13*(xi_11 + 7*xi_3);
    ans_ddt_phi[2] = xi_13*(xi_11 + 7*xi_5);
    ans_ddt_phi[3] = xi_13*(xi_11 + 7*xi_6);
    ans_ddt_phi[4] = xi_13*(xi_11 + 7*xi_8);
    ans_ddt_phi[5] = xi_13*(xi_11 + 7*xi_9);
    ans_ddt_phi[6] = xi_13*(7*xi_0 + xi_11);
    ans_ddt_u[0] = (1.0/14.0)*(7*Diffusivity_0_0*xi_92 + 12*Mobility*xi_26);
}

__kernel void allen_cahn_aniso_ddt_phi_ddt_u(
    const real3 inv_dxyz_,
    __global real_t* restrict ddt_phi,
    const long4 ddt_phi_frame_,
    __global real_t* restrict ddt_u,
    const long4 ddt_u_frame_,
    __global const real_t* restrict mu,
    const long4 mu_frame_,
    __global const real_t* restrict phi,
    const long4 phi_frame_,
    __global const real_t* restrict u,
    const long4 u_frame_)
{
    real_t ans_ddt_phi[7];
    real_t ans_ddt_u[1];
    allen_cahn_aniso_ddt_phi_ddt_u_point(
        ans_ddt_phi,
        ans_ddt_u,
        stencil_at(mu, mu_frame_, this_point(), inv_dxyz_),
        stencil_at(phi, phi_frame_, this_point(), inv_dxyz_),
        stencil_at(u, u_frame_, this_point(), inv_dxyz_));
    const long to_ddt_phi = offset_of(ddt_phi_frame_, this_point());
    ddt_phi[to_ddt_phi + 0*COMPONENT] = ans_ddt_phi[0];
    ddt_phi[to_ddt_phi + 1*COMPONENT] = ans_ddt_phi[1];
    ddt_phi[to_ddt_phi + 2*COMPONENT] = ans_ddt_phi[2];
    ddt_phi[to_ddt_phi + 3*COMPONENT] = ans_ddt_phi[3];
    ddt_phi[to_ddt_phi + 4*COMPONENT] = ans_ddt_phi[4];
    ddt_phi[to_ddt_phi + 5*COMPONENT] = ans_ddt_phi[5];
    ddt_phi[to_ddt_phi + 6*COMPONENT] = ans_ddt_phi[6];
    const long to_ddt_u = offset_of(ddt_u_frame_, this_point());
    ddt_u[to_ddt_u + 0*COMPONENT] = ans_ddt_u[0];
}

__kernel void allen_cahn_aniso_ddt_phi_ddt_u_step(
    const real3 inv_dxyz_,
    const real_t dt_,
    __global real_t* restrict ddt_phi,
    const long4 ddt_phi_frame_,
    __global real_t* restrict ddt_u,
    const long4 ddt_u_frame_,
    __global const real_t* restrict mu,
    const long4 mu_frame_,
    __global const real_t* restrict phi,
    const long4 phi_frame_,
    __global const real_t* restrict u,
    const long4 u_frame_)
{
    real_t ans_ddt_phi[7];
    real_t ans_ddt_u[1];
    allen_cahn_aniso_ddt_phi_ddt_u_point(
        ans_ddt_phi,
        ans_ddt_u,
        stencil_at(mu, mu_frame_, this_point(), inv_dxyz_),
        stencil_at(phi, phi_frame_, this_point(), inv_dxyz_),
        stencil_at(u, u_frame_, this_point(), inv_dxyz_));
    const long to_ddt_phi = offset_of(ddt_phi_frame_, this_point());
    const long at_phi = offset_of(phi_frame_, this_point());
    ddt_phi[to_ddt_phi + 0*COMPONENT] = phi[at_phi + 0*COMPONENT] + dt_*ans_ddt_phi[0];
    ddt_phi[to_ddt_phi + 1*COMPONENT] = phi[at_phi + 1*COMPONENT] + dt_*ans_ddt_phi[1];
    ddt_phi[to_ddt_phi + 2*COMPONENT] = phi[at_phi + 2*COMPONENT] + dt_*ans_ddt_phi[2];
    ddt_phi[to_ddt_phi + 3*COMPONENT] = phi[at_phi + 3*COMPONENT] + dt_*ans_ddt_phi[3];
    ddt_phi[to_ddt_phi + 4*COMPONENT] = phi[at_phi + 4*COMPONENT] + dt_*ans_ddt_phi[4];
    ddt_phi[to_ddt_phi + 5*COMPONENT] = phi[at_phi + 5*COMPONENT] + dt_*ans_ddt_phi[5];
    ddt_phi[to_ddt_phi + 6*COMPONENT] = phi[at_phi + 6*COMPONENT] + dt_*ans_ddt_phi[6];
    const long to_ddt_u = offset_of(ddt_u_frame_, this_point());
    const long at_u = offset_of(u_frame_, this_point());
    ddt_u[to_ddt_u + 0*COMPONENT] = u[at_u + 0*COMPONENT] + dt_*ans_ddt_u[0];
}
