//@ option KERNEL_INTERFACE_SOLVE phi, 1e-6
//@ option KERNEL_OPTIMIZE auto
//@ option KERNEL_ORDER 2
//@ halo 2
//@ axes xyz
//@ zero TwoFold Hexagonal Rotation_0_1 Rotation_0_2 Rotation_1_0 Rotation_1_2 Rotation_2_0 Rotation_2_1
//@ pattern Rotation 1 0 0 0 1 0 0 0 1
//@ field phi 1
//@ field T 1
//@ field ddt_phi 1
//@ field ddt_T 1
//@ evolves phi ddt_phi
//@ evolves T ddt_T
//@ fill_halo phi
//@ fill_halo T
//@ launch kobayashi_ddt_phi_ddt_T ddt_phi,ddt_T phi T

// whether the field changes between this point and its nearest neighbors; the spacing does not count
static inline bool at_interface(const stencil_t f_)
{
    real_t sum_ = 0;
    for (int l_ = 0; l_ < 1; ++l_) {
        __global const real_t* value_ = f_.data + l_*COMPONENT;
        sum_ += (value_[f_.stride.x] - value_[0])*(value_[f_.stride.x] - value_[0])
              + (value_[-f_.stride.x] - value_[0])*(value_[-f_.stride.x] - value_[0])
              + (value_[f_.stride.y] - value_[0])*(value_[f_.stride.y] - value_[0])
              + (value_[-f_.stride.y] - value_[0])*(value_[-f_.stride.y] - value_[0])
              + (value_[f_.stride.z] - value_[0])*(value_[f_.stride.z] - value_[0])
              + (value_[-f_.stride.z] - value_[0])*(value_[-f_.stride.z] - value_[0]);
    }
    return sum_ > (real_t)(1e-06)*(real_t)(1e-06);
}

// auto: 418 operations, 32 loads, 2 stores, at most 34 live values
// a (98 operations) is computed at 7 points. A declared field that contains it is computed once.
static inline void kobayashi_ddt_phi_ddt_T_point(
    real_t* ans_ddt_phi,
    real_t* ans_ddt_T,
    const stencil_t phi,
    const stencil_t T)
{
    if (!at_interface(phi)) {        // 44 operations, 8 loads
        const long3 str_T = T.stride;
        const real_t idx2_0 = phi.inv_dxyz.x*phi.inv_dxyz.x;
        const real_t idx2_1 = phi.inv_dxyz.y*phi.inv_dxyz.y;
        const real_t idx2_2 = phi.inv_dxyz.z*phi.inv_dxyz.z;
        const real_t T0_m1_0_0 = T.data[-str_T.x];
        const real_t T0_0_m1_0 = T.data[-str_T.y];
        const real_t T0_0_0_m1 = T.data[-str_T.z];
        const real_t T0_0_0_0 = T.data[0];
        const real_t T0_0_0_1 = T.data[str_T.z];
        const real_t T0_0_1_0 = T.data[str_T.y];
        const real_t T0_1_0_0 = T.data[str_T.x];
        const real_t phi0_0_0_0 = phi.data[0];
        const real_t xi_4 = phi0_0_0_0*(phi0_0_0_0 - 1)*(-phi0_0_0_0 + 0.31830988654751274*Alpha*atan(Gamma*(T0_0_0_0 - Melting)) + 0.5)*((1.0/Tau));
        const real_t xi_5 = -2*T0_0_0_0;
        const real_t xi_9 = LatentHeat*xi_4 + idx2_0*(T0_1_0_0 + T0_m1_0_0 + xi_5) + idx2_1*(T0_0_1_0 + T0_0_m1_0 + xi_5) + idx2_2*(T0_0_0_m1 + T0_0_0_1 + xi_5);
        ans_ddt_phi[0] = xi_4;
        ans_ddt_T[0] = xi_9;
        return;
    }
    const long3 str_T = T.stride;
    const long3 str_phi = phi.stride;
    const real_t idx_0 = phi.inv_dxyz.x;
    const real_t idx_1 = phi.inv_dxyz.y;
    const real_t idx_2 = phi.inv_dxyz.z;
    const real_t idx2_0 = phi.inv_dxyz.x*phi.inv_dxyz.x;
    const real_t idx2_1 = phi.inv_dxyz.y*phi.inv_dxyz.y;
    const real_t idx2_2 = phi.inv_dxyz.z*phi.inv_dxyz.z;
    const real_t T0_m1_0_0 = T.data[-str_T.x];
    const real_t T0_0_m1_0 = T.data[-str_T.y];
    const real_t T0_0_0_m1 = T.data[-str_T.z];
    const real_t T0_0_0_0 = T.data[0];
    const real_t T0_0_0_1 = T.data[str_T.z];
    const real_t T0_0_1_0 = T.data[str_T.y];
    const real_t T0_1_0_0 = T.data[str_T.x];
    const real_t phi0_m2_0_0 = phi.data[-2*str_phi.x];
    const real_t phi0_m1_m1_0 = phi.data[-str_phi.x - str_phi.y];
    const real_t phi0_m1_0_m1 = phi.data[-str_phi.x - str_phi.z];
    const real_t phi0_m1_0_0 = phi.data[-str_phi.x];
    const real_t phi0_m1_0_1 = phi.data[-str_phi.x + str_phi.z];
    const real_t phi0_m1_1_0 = phi.data[-str_phi.x + str_phi.y];
    const real_t phi0_0_m2_0 = phi.data[-2*str_phi.y];
    const real_t phi0_0_m1_m1 = phi.data[-str_phi.y - str_phi.z];
    const real_t phi0_0_m1_0 = phi.data[-str_phi.y];
    const real_t phi0_0_m1_1 = phi.data[-str_phi.y + str_phi.z];
    const real_t phi0_0_0_m2 = phi.data[-2*str_phi.z];
    const real_t phi0_0_0_m1 = phi.data[-str_phi.z];
    const real_t phi0_0_0_0 = phi.data[0];
    const real_t phi0_0_0_1 = phi.data[str_phi.z];
    const real_t phi0_0_0_2 = phi.data[2*str_phi.z];
    const real_t phi0_0_1_m1 = phi.data[str_phi.y - str_phi.z];
    const real_t phi0_0_1_0 = phi.data[str_phi.y];
    const real_t phi0_0_1_1 = phi.data[str_phi.y + str_phi.z];
    const real_t phi0_0_2_0 = phi.data[2*str_phi.y];
    const real_t phi0_1_m1_0 = phi.data[str_phi.x - str_phi.y];
    const real_t phi0_1_0_m1 = phi.data[str_phi.x - str_phi.z];
    const real_t phi0_1_0_0 = phi.data[str_phi.x];
    const real_t phi0_1_0_1 = phi.data[str_phi.x + str_phi.z];
    const real_t phi0_1_1_0 = phi.data[str_phi.x + str_phi.y];
    const real_t phi0_2_0_0 = phi.data[2*str_phi.x];
    const real_t xi_0 = -phi0_m1_m1_0;
    const real_t xi_1 = phi0_m1_1_0 + xi_0;
    const real_t xi_2 = -phi0_m1_0_1;
    const real_t xi_3 = phi0_m1_0_m1 + xi_2;
    const real_t xi_4 = -phi0_0_0_0;
    const real_t xi_5 = phi0_m2_0_0 + xi_4;
    const real_t xi_6 = (idx_0*idx_0);
    const real_t xi_7 = (xi_5*xi_5)*xi_6;
    const real_t xi_8 = (idx_1*idx_1);
    const real_t xi_9 = (idx_2*idx_2);
    const real_t xi_10 = (xi_1*xi_1)*xi_8 + (xi_3*xi_3)*xi_9 + xi_7;
    const real_t xi_11 = 4*SmallGradient;
    const real_t xi_12 = xi_10 + xi_11;
    const real_t xi_13 = (1.0/xi_12);
    const real_t xi_15 = ((idx_1*idx_1)*(idx_1*idx_1));
    const real_t xi_16 = ((xi_1*xi_1)*(xi_1*xi_1))*xi_15;
    const real_t xi_17 = ((idx_2*idx_2)*(idx_2*idx_2));
    const real_t xi_18 = xi_17*((xi_3*xi_3)*(xi_3*xi_3));
    const real_t xi_20 = phi0_1_1_0 - phi0_1_m1_0;
    const real_t xi_21 = phi0_1_0_m1 - phi0_1_0_1;
    const real_t xi_22 = phi0_2_0_0 + xi_4;
    const real_t xi_23 = (xi_22*xi_22)*xi_6;
    const real_t xi_24 = (xi_20*xi_20)*xi_8 + (xi_21*xi_21)*xi_9 + xi_23;
    const real_t xi_25 = xi_11 + xi_24;
    const real_t xi_26 = (1.0/xi_25);
    const real_t xi_28 = xi_15*((xi_20*xi_20)*(xi_20*xi_20));
    const real_t xi_29 = xi_17*((xi_21*xi_21)*(xi_21*xi_21));
    const real_t xi_31 = (xi_26*xi_26);
    const real_t xi_32 = 4*xi_31;
    const real_t xi_33 = ((idx_0*idx_0)*(idx_0*idx_0));
    const real_t xi_35 = Cubic*(((xi_22*xi_22)*(xi_22*xi_22))*xi_32*xi_33 + xi_28*xi_32 + xi_29*xi_32 - 3) + 1;
    const real_t xi_36 = (xi_13*xi_13);
    const real_t xi_37 = 4*xi_36;
    const real_t xi_39 = Cubic*(xi_16*xi_37 + xi_18*xi_37 + xi_33*xi_37*((xi_5*xi_5)*(xi_5*xi_5)) - 3) + 1;
    const real_t xi_42 = (xi_13*xi_16 + xi_13*xi_18 + (xi_13*xi_7 - 1)*xi_7)*xi_36*xi_39*(xi_10)*xi_5 + xi_22*(xi_23*(xi_23*xi_26 - 1) + xi_26*xi_28 + xi_26*xi_29)*xi_31*xi_35*(xi_24);
    const real_t xi_43 = phi0_1_m1_0 + xi_0;
    const real_t xi_44 = -phi0_0_m1_1;
    const real_t xi_45 = phi0_0_m1_m1 + xi_44;
    const real_t xi_46 = phi0_0_m2_0 + xi_4;
    const real_t xi_47 = (xi_46*xi_46)*xi_8;
    const real_t xi_48 = (xi_43*xi_43)*xi_6 + (xi_45*xi_45)*xi_9 + xi_47;
    const real_t xi_49 = xi_11 + xi_48;
    const real_t xi_50 = (1.0/xi_49);
    const real_t xi_52 = xi_33*((xi_43*xi_43)*(xi_43*xi_43));
    const real_t xi_53 = xi_17*((xi_45*xi_45)*(xi_45*xi_45));
    const real_t xi_55 = phi0_1_1_0 - phi0_m1_1_0;
    const real_t xi_56 = phi0_0_1_m1 - phi0_0_1_1;
    const real_t xi_57 = phi0_0_2_0 + xi_4;
    const real_t xi_58 = (xi_57*xi_57)*xi_8;
    const real_t xi_59 = (xi_55*xi_55)*xi_6 + (xi_56*xi_56)*xi_9 + xi_58;
    const real_t xi_60 = xi_11 + xi_59;
    const real_t xi_61 = (1.0/xi_60);
    const real_t xi_63 = xi_33*((xi_55*xi_55)*(xi_55*xi_55));
    const real_t xi_64 = xi_17*((xi_56*xi_56)*(xi_56*xi_56));
    const real_t xi_66 = (xi_61*xi_61);
    const real_t xi_67 = 4*xi_66;
    const real_t xi_69 = Cubic*(xi_15*((xi_57*xi_57)*(xi_57*xi_57))*xi_67 + xi_63*xi_67 + xi_64*xi_67 - 3) + 1;
    const real_t xi_70 = (xi_50*xi_50);
    const real_t xi_71 = 4*xi_70;
    const real_t xi_73 = Cubic*(xi_15*((xi_46*xi_46)*(xi_46*xi_46))*xi_71 + xi_52*xi_71 + xi_53*xi_71 - 3) + 1;
    const real_t xi_76 = xi_46*(xi_47*(xi_47*xi_50 - 1) + xi_50*xi_52 + xi_50*xi_53)*xi_70*xi_73*(xi_48) + xi_57*(xi_58*(xi_58*xi_61 - 1) + xi_61*xi_63 + xi_61*xi_64)*xi_66*xi_69*(xi_59);
    const real_t xi_77 = phi0_1_0_m1 - phi0_m1_0_m1;
    const real_t xi_78 = phi0_0_1_m1 - phi0_0_m1_m1;
    const real_t xi_79 = phi0_0_0_m2 + xi_4;
    const real_t xi_80 = (xi_79*xi_79)*xi_9;
    const real_t xi_81 = xi_6*(xi_77*xi_77) + (xi_78*xi_78)*xi_8 + xi_80;
    const real_t xi_82 = xi_11 + xi_81;
    const real_t xi_83 = (1.0/xi_82);
    const real_t xi_85 = xi_33*((xi_77*xi_77)*(xi_77*xi_77));
    const real_t xi_86 = xi_15*((xi_78*xi_78)*(xi_78*xi_78));
    const real_t xi_88 = phi0_1_0_1 + xi_2;
    const real_t xi_89 = phi0_0_1_1 + xi_44;
    const real_t xi_90 = phi0_0_0_2 + xi_4;
    const real_t xi_91 = xi_9*(xi_90*xi_90);
    const real_t xi_92 = xi_6*(xi_88*xi_88) + xi_8*(xi_89*xi_89) + xi_91;
    const real_t xi_93 = xi_11 + xi_92;
    const real_t xi_94 = (1.0/xi_93);
    const real_t xi_96 = xi_33*((xi_88*xi_88)*(xi_88*xi_88));
    const real_t xi_97 = xi_15*((xi_89*xi_89)*(xi_89*xi_89));
    const real_t xi_99 = (xi_94*xi_94);
    const real_t xi_100 = 4*xi_99;
    const real_t xi_102 = Cubic*(xi_100*xi_17*((xi_90*xi_90)*(xi_90*xi_90)) + xi_100*xi_96 + xi_100*xi_97 - 3) + 1;
    const real_t xi_103 = (xi_83*xi_83);
    const real_t xi_104 = 4*xi_103;
    const real_t xi_106 = Cubic*(xi_104*xi_17*((xi_79*xi_79)*(xi_79*xi_79)) + xi_104*xi_85 + xi_104*xi_86 - 3) + 1;
    const real_t xi_109 = xi_102*(xi_92)*xi_90*(xi_91*(xi_91*xi_94 - 1) + xi_94*xi_96 + xi_94*xi_97)*xi_99 + xi_103*xi_106*(xi_81)*xi_79*(xi_80*(xi_80*xi_83 - 1) + xi_83*xi_85 + xi_83*xi_86);
    const real_t xi_111 = -phi0_m1_0_0;
    const real_t xi_112 = phi0_1_0_0 + xi_111;
    const real_t xi_113 = -phi0_0_m1_0;
    const real_t xi_114 = phi0_0_1_0 + xi_113;
    const real_t xi_115 = -phi0_0_0_1;
    const real_t xi_116 = phi0_0_0_m1 + xi_115;
    const real_t xi_117 = xi_11 + (xi_112*xi_112)*xi_6 + (xi_114*xi_114)*xi_8 + (xi_116*xi_116)*xi_9;
    const real_t xi_118 = (1.0/xi_117);
    const real_t xi_119 = 4*(xi_118*xi_118);
    const real_t xi_120 = ((xi_112*xi_112)*(xi_112*xi_112))*xi_119*xi_33 + ((xi_114*xi_114)*(xi_114*xi_114))*xi_119*xi_15 + ((xi_116*xi_116)*(xi_116*xi_116))*xi_119*xi_17 - 3;
    const real_t xi_121 = Cubic*xi_120 + 1;
    const real_t xi_122 = (xi_121*xi_121);
    const real_t xi_127 = (xi_122 + (xi_35*xi_35))*(phi0_0_0_0 - phi0_1_0_0) + (xi_122 + (xi_39*xi_39))*(phi0_0_0_0 + xi_111);
    const real_t xi_132 = (xi_122 + (xi_69*xi_69))*(phi0_0_0_0 - phi0_0_1_0) + (xi_122 + (xi_73*xi_73))*(phi0_0_0_0 + xi_113);
    const real_t xi_137 = ((xi_102*xi_102) + xi_122)*(phi0_0_0_0 + xi_115) - ((xi_106*xi_106) + xi_122)*(phi0_0_0_m1 + xi_4);
    const real_t xi_138 = 8*Cubic*(xi_109*xi_9 + xi_42*xi_6 + xi_76*xi_8) + idx2_0*xi_127 + idx2_1*xi_132 + idx2_2*xi_137;
    const real_t xi_142 = 2*phi0_0_0_0*(0.31830988654751274*Alpha*atan(Gamma*(T0_0_0_0 - Melting)) + xi_4 + 0.5)*(phi0_0_0_0 - 1) - (Epsilon*Epsilon)*xi_138;
    const real_t xi_144 = xi_142*((1.0/Tau));
    const real_t xi_145 = -2*T0_0_0_0;
    const real_t xi_149 = LatentHeat*xi_144 + 2*idx2_0*(T0_1_0_0 + T0_m1_0_0 + xi_145) + 2*idx2_1*(T0_0_1_0 + T0_0_m1_0 + xi_145) + 2*idx2_2*(T0_0_0_m1 + T0_0_0_1 + xi_145);
    ans_ddt_phi[0] = (1.0/2.0)*xi_144;
    ans_ddt_T[0] = (1.0/2.0)*xi_149;
}

__kernel void kobayashi_ddt_phi_ddt_T(
    const real3 inv_dxyz_,
    __global real_t* restrict ddt_phi,
    const long4 ddt_phi_frame_,
    __global real_t* restrict ddt_T,
    const long4 ddt_T_frame_,
    __global const real_t* restrict phi,
    const long4 phi_frame_,
    __global const real_t* restrict T,
    const long4 T_frame_)
{
    real_t ans_ddt_phi[1];
    real_t ans_ddt_T[1];
    kobayashi_ddt_phi_ddt_T_point(
        ans_ddt_phi,
        ans_ddt_T,
        stencil_at(phi, phi_frame_, this_point(), inv_dxyz_),
        stencil_at(T, T_frame_, this_point(), inv_dxyz_));
    const long to_ddt_phi = offset_of(ddt_phi_frame_, this_point());
    ddt_phi[to_ddt_phi + 0*COMPONENT] = ans_ddt_phi[0];
    const long to_ddt_T = offset_of(ddt_T_frame_, this_point());
    ddt_T[to_ddt_T + 0*COMPONENT] = ans_ddt_T[0];
}

__kernel void kobayashi_ddt_phi_ddt_T_step(
    const real3 inv_dxyz_,
    const real_t dt_,
    __global real_t* restrict ddt_phi,
    const long4 ddt_phi_frame_,
    __global real_t* restrict ddt_T,
    const long4 ddt_T_frame_,
    __global const real_t* restrict phi,
    const long4 phi_frame_,
    __global const real_t* restrict T,
    const long4 T_frame_)
{
    real_t ans_ddt_phi[1];
    real_t ans_ddt_T[1];
    kobayashi_ddt_phi_ddt_T_point(
        ans_ddt_phi,
        ans_ddt_T,
        stencil_at(phi, phi_frame_, this_point(), inv_dxyz_),
        stencil_at(T, T_frame_, this_point(), inv_dxyz_));
    const long to_ddt_phi = offset_of(ddt_phi_frame_, this_point());
    const long at_phi = offset_of(phi_frame_, this_point());
    ddt_phi[to_ddt_phi + 0*COMPONENT] = phi[at_phi + 0*COMPONENT] + dt_*ans_ddt_phi[0];
    const long to_ddt_T = offset_of(ddt_T_frame_, this_point());
    const long at_T = offset_of(T_frame_, this_point());
    ddt_T[to_ddt_T + 0*COMPONENT] = T[at_T + 0*COMPONENT] + dt_*ans_ddt_T[0];
}
