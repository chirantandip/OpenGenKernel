//@ option KERNEL_OPTIMIZE auto
//@ option KERNEL_ORDER 2
//@ halo 2
//@ axes xy
//@ zero Excess_0_0 Excess_0_1 Excess_0_2 Excess_0_3 Excess_1_0 Excess_1_1 Excess_1_2 Excess_1_3 Excess_2_0 Excess_2_1 Excess_2_2 Excess_2_3 Excess_3_0 Excess_3_1 Excess_3_2 Excess_3_3 Kappa_0_0 Kappa_1_1 Kappa_2_2 Kappa_3_3 TwoFold_0_0 TwoFold_0_2 TwoFold_0_3 TwoFold_1_1 TwoFold_1_2 TwoFold_1_3 TwoFold_2_0 TwoFold_2_1 TwoFold_2_2 TwoFold_2_3 TwoFold_3_0 TwoFold_3_1 TwoFold_3_2 TwoFold_3_3 Cubic_0_0 Cubic_0_1 Cubic_0_3 Cubic_1_0 Cubic_1_1 Cubic_1_2 Cubic_1_3 Cubic_2_1 Cubic_2_2 Cubic_2_3 Cubic_3_0 Cubic_3_1 Cubic_3_2 Cubic_3_3 Hexagonal_0_0 Hexagonal_0_1 Hexagonal_0_2 Hexagonal_1_0 Hexagonal_1_1 Hexagonal_1_2 Hexagonal_1_3 Hexagonal_2_0 Hexagonal_2_1 Hexagonal_2_2 Hexagonal_2_3 Hexagonal_3_1 Hexagonal_3_2 Hexagonal_3_3 Rotation_0_0_0_1 Rotation_0_0_0_2 Rotation_0_0_1_0 Rotation_0_0_1_2 Rotation_0_0_2_0 Rotation_0_0_2_1 Rotation_0_1_0_1 Rotation_0_1_0_2 Rotation_0_1_1_0 Rotation_0_1_1_2 Rotation_0_1_2_0 Rotation_0_1_2_1 Rotation_0_2_0_2 Rotation_0_2_1_2 Rotation_0_2_2_0 Rotation_0_2_2_1 Rotation_0_3_0_1 Rotation_0_3_0_2 Rotation_0_3_1_0 Rotation_0_3_1_2 Rotation_0_3_2_0 Rotation_0_3_2_1 Rotation_1_0_0_1 Rotation_1_0_0_2 Rotation_1_0_1_0 Rotation_1_0_1_2 Rotation_1_0_2_0 Rotation_1_0_2_1 Rotation_1_1_0_1 Rotation_1_1_0_2 Rotation_1_1_1_0 Rotation_1_1_1_2 Rotation_1_1_2_0 Rotation_1_1_2_1 Rotation_1_2_0_1 Rotation_1_2_0_2 Rotation_1_2_1_0 Rotation_1_2_1_2 Rotation_1_2_2_0 Rotation_1_2_2_1 Rotation_1_3_0_1 Rotation_1_3_0_2 Rotation_1_3_1_0 Rotation_1_3_1_2 Rotation_1_3_2_0 Rotation_1_3_2_1 Rotation_2_0_0_2 Rotation_2_0_1_2 Rotation_2_0_2_0 Rotation_2_0_2_1 Rotation_2_1_0_1 Rotation_2_1_0_2 Rotation_2_1_1_0 Rotation_2_1_1_2 Rotation_2_1_2_0 Rotation_2_1_2_1 Rotation_2_2_0_1 Rotation_2_2_0_2 Rotation_2_2_1_0 Rotation_2_2_1_2 Rotation_2_2_2_0 Rotation_2_2_2_1 Rotation_2_3_0_1 Rotation_2_3_0_2 Rotation_2_3_1_0 Rotation_2_3_1_2 Rotation_2_3_2_0 Rotation_2_3_2_1 Rotation_3_0_0_1 Rotation_3_0_0_2 Rotation_3_0_1_0 Rotation_3_0_1_2 Rotation_3_0_2_0 Rotation_3_0_2_1 Rotation_3_1_0_1 Rotation_3_1_0_2 Rotation_3_1_1_0 Rotation_3_1_1_2 Rotation_3_1_2_0 Rotation_3_1_2_1 Rotation_3_2_0_1 Rotation_3_2_0_2 Rotation_3_2_1_0 Rotation_3_2_1_2 Rotation_3_2_2_0 Rotation_3_2_2_1 Rotation_3_3_0_1 Rotation_3_3_0_2 Rotation_3_3_1_0 Rotation_3_3_1_2 Rotation_3_3_2_0 Rotation_3_3_2_1 Mobility_0_1 Mobility_0_2 Mobility_0_3 Mobility_1_0 Mobility_1_2 Mobility_1_3 Mobility_2_0 Mobility_2_1 Mobility_2_3 Mobility_3_0 Mobility_3_1 Mobility_3_2 Reaction_0_0 Reaction_0_1 Reaction_0_2 Reaction_0_3 Reaction_1_0 Reaction_1_1 Reaction_1_2 Reaction_1_3 Reaction_2_0 Reaction_2_1 Reaction_2_2 Reaction_2_3 Reaction_3_0 Reaction_3_1 Reaction_3_2 Reaction_3_3
//@ pattern Excess 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0
//@ pattern Kappa 0 2 2 2 2 0 2 2 2 2 0 2 2 2 2 0
//@ pattern TwoFold 0 2 0 0 2 0 0 0 0 0 0 0 0 0 0 0
//@ pattern Cubic 0 0 2 0 0 0 0 0 2 0 0 0 0 0 0 0
//@ pattern Hexagonal 0 0 0 2 0 0 0 0 0 0 0 0 2 0 0 0
//@ pattern Rotation 1 0 0 0 1 0 0 0 1 1 0 0 0 1 0 0 0 1 2 -2 0 2 2 0 0 0 1 1 0 0 0 1 0 0 0 1 1 0 0 0 1 0 0 0 1 1 0 0 0 1 0 0 0 1 1 0 0 0 1 0 0 0 1 1 0 0 0 1 0 0 0 1 2 -2 0 2 2 0 0 0 1 1 0 0 0 1 0 0 0 1 1 0 0 0 1 0 0 0 1 1 0 0 0 1 0 0 0 1 1 0 0 0 1 0 0 0 1 1 0 0 0 1 0 0 0 1 1 0 0 0 1 0 0 0 1 1 0 0 0 1 0 0 0 1
//@ pattern Mobility 1 0 0 0 0 1 0 0 0 0 1 0 0 0 0 1
//@ pattern Reaction 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0
//@ field c 4 SUM_TO_ONE
//@ field mu 4
//@ field ddt_c 4
//@ evolves c ddt_c
//@ stores mu
//@ fill_halo c
//@ launch cahn_hilliard_aniso_mu mu c
//@ fill_halo mu
//@ launch cahn_hilliard_aniso_ddt_c ddt_c mu c

// auto: 845 operations, 52 loads, 4 stores, at most 57 live values
// a (163 operations) is computed at 5 points. A declared field that contains it is computed once.
static inline void cahn_hilliard_aniso_mu_point(
    real_t* ans,
    const stencil_t c)
{
    const long3 str_c = c.stride;
    const real_t idx_0 = c.inv_dxyz.x;
    const real_t idx_1 = c.inv_dxyz.y;
    const real_t idx2_0 = c.inv_dxyz.x*c.inv_dxyz.x;
    const real_t idx2_1 = c.inv_dxyz.y*c.inv_dxyz.y;
    const real_t c0_m2_0_0 = c.data[-2*str_c.x];
    const real_t c0_m1_m1_0 = c.data[-str_c.x - str_c.y];
    const real_t c0_m1_0_0 = c.data[-str_c.x];
    const real_t c0_m1_1_0 = c.data[-str_c.x + str_c.y];
    const real_t c0_0_m2_0 = c.data[-2*str_c.y];
    const real_t c0_0_m1_0 = c.data[-str_c.y];
    const real_t c0_0_0_0 = c.data[0];
    const real_t c0_0_1_0 = c.data[str_c.y];
    const real_t c0_0_2_0 = c.data[2*str_c.y];
    const real_t c0_1_m1_0 = c.data[str_c.x - str_c.y];
    const real_t c0_1_0_0 = c.data[str_c.x];
    const real_t c0_1_1_0 = c.data[str_c.x + str_c.y];
    const real_t c0_2_0_0 = c.data[2*str_c.x];
    const real_t c1_m2_0_0 = c.data[COMPONENT - 2*str_c.x];
    const real_t c1_m1_m1_0 = c.data[COMPONENT - str_c.x - str_c.y];
    const real_t c1_m1_0_0 = c.data[COMPONENT - str_c.x];
    const real_t c1_m1_1_0 = c.data[COMPONENT - str_c.x + str_c.y];
    const real_t c1_0_m2_0 = c.data[COMPONENT - 2*str_c.y];
    const real_t c1_0_m1_0 = c.data[COMPONENT - str_c.y];
    const real_t c1_0_0_0 = c.data[COMPONENT];
    const real_t c1_0_1_0 = c.data[COMPONENT + str_c.y];
    const real_t c1_0_2_0 = c.data[COMPONENT + 2*str_c.y];
    const real_t c1_1_m1_0 = c.data[COMPONENT + str_c.x - str_c.y];
    const real_t c1_1_0_0 = c.data[COMPONENT + str_c.x];
    const real_t c1_1_1_0 = c.data[COMPONENT + str_c.x + str_c.y];
    const real_t c1_2_0_0 = c.data[COMPONENT + 2*str_c.x];
    const real_t c2_m2_0_0 = c.data[2*COMPONENT - 2*str_c.x];
    const real_t c2_m1_m1_0 = c.data[2*COMPONENT - str_c.x - str_c.y];
    const real_t c2_m1_0_0 = c.data[2*COMPONENT - str_c.x];
    const real_t c2_m1_1_0 = c.data[2*COMPONENT - str_c.x + str_c.y];
    const real_t c2_0_m2_0 = c.data[2*COMPONENT - 2*str_c.y];
    const real_t c2_0_m1_0 = c.data[2*COMPONENT - str_c.y];
    const real_t c2_0_0_0 = c.data[2*COMPONENT];
    const real_t c2_0_1_0 = c.data[2*COMPONENT + str_c.y];
    const real_t c2_0_2_0 = c.data[2*COMPONENT + 2*str_c.y];
    const real_t c2_1_m1_0 = c.data[2*COMPONENT + str_c.x - str_c.y];
    const real_t c2_1_0_0 = c.data[2*COMPONENT + str_c.x];
    const real_t c2_1_1_0 = c.data[2*COMPONENT + str_c.x + str_c.y];
    const real_t c2_2_0_0 = c.data[2*COMPONENT + 2*str_c.x];
    const real_t c3_m2_0_0 = c.data[3*COMPONENT - 2*str_c.x];
    const real_t c3_m1_m1_0 = c.data[3*COMPONENT - str_c.x - str_c.y];
    const real_t c3_m1_0_0 = c.data[3*COMPONENT - str_c.x];
    const real_t c3_m1_1_0 = c.data[3*COMPONENT - str_c.x + str_c.y];
    const real_t c3_0_m2_0 = c.data[3*COMPONENT - 2*str_c.y];
    const real_t c3_0_m1_0 = c.data[3*COMPONENT - str_c.y];
    const real_t c3_0_0_0 = c.data[3*COMPONENT];
    const real_t c3_0_1_0 = c.data[3*COMPONENT + str_c.y];
    const real_t c3_0_2_0 = c.data[3*COMPONENT + 2*str_c.y];
    const real_t c3_1_m1_0 = c.data[3*COMPONENT + str_c.x - str_c.y];
    const real_t c3_1_0_0 = c.data[3*COMPONENT + str_c.x];
    const real_t c3_1_1_0 = c.data[3*COMPONENT + str_c.x + str_c.y];
    const real_t c3_2_0_0 = c.data[3*COMPONENT + 2*str_c.x];
    const real_t xi_0 = c0_1_1_0 - c0_1_m1_0;
    const real_t xi_1 = c3_1_1_0 - c3_1_m1_0;
    const real_t xi_2 = xi_0 - xi_1;
    const real_t xi_3 = (idx_1*idx_1);
    const real_t xi_4 = (xi_2*xi_2)*xi_3;
    const real_t xi_5 = -c0_0_0_0;
    const real_t xi_6 = c0_2_0_0 + xi_5;
    const real_t xi_7 = -c3_0_0_0;
    const real_t xi_8 = c3_2_0_0 + xi_7;
    const real_t xi_9 = xi_6 - xi_8;
    const real_t xi_10 = (idx_0*idx_0);
    const real_t xi_11 = xi_10*(xi_9*xi_9);
    const real_t xi_12 = 4*SmallGradient;
    const real_t xi_13 = xi_11 + xi_12 + xi_4;
    const real_t xi_14 = (1.0/xi_13);
    const real_t xi_15 = 15*xi_4;
    const real_t xi_17 = xi_14*xi_4;
    const real_t xi_21 = ((idx_1*idx_1)*(idx_1*idx_1));
    const real_t xi_22 = ((xi_2*xi_2)*(xi_2*xi_2))*xi_21;
    const real_t xi_24 = c0_m2_0_0 + xi_5;
    const real_t xi_25 = c3_m2_0_0 + xi_7;
    const real_t xi_26 = xi_24 - xi_25;
    const real_t xi_27 = xi_10*(xi_26*xi_26);
    const real_t xi_28 = -c0_m1_m1_0;
    const real_t xi_29 = c0_m1_1_0 + xi_28;
    const real_t xi_30 = -c3_m1_m1_0;
    const real_t xi_31 = c3_m1_1_0 + xi_30;
    const real_t xi_32 = xi_29 - xi_31;
    const real_t xi_33 = xi_3*(xi_32*xi_32);
    const real_t xi_34 = xi_12 + xi_27 + xi_33;
    const real_t xi_35 = (1.0/xi_34);
    const real_t xi_36 = 15*xi_33;
    const real_t xi_38 = xi_33*xi_35;
    const real_t xi_42 = xi_21*((xi_32*xi_32)*(xi_32*xi_32));
    const real_t xi_46 = ((idx_1*idx_1*idx_1)*(idx_1*idx_1*idx_1));
    const real_t xi_48 = (xi_14*xi_14*xi_14);
    const real_t xi_49 = Hexagonal_0_3*(xi_11*(xi_11*(xi_11 - xi_15) + 15*xi_22) - ((xi_2*xi_2*xi_2)*(xi_2*xi_2*xi_2))*xi_46)*xi_48 + 1;
    const real_t xi_50 = xi_0*xi_3;
    const real_t xi_51 = xi_10*xi_6;
    const real_t xi_56 = (xi_35*xi_35*xi_35);
    const real_t xi_57 = Hexagonal_0_3*(xi_27*(xi_27*(xi_27 - xi_36) + 15*xi_42) - ((xi_32*xi_32*xi_32)*(xi_32*xi_32*xi_32))*xi_46)*xi_56 + 1;
    const real_t xi_58 = xi_10*xi_24;
    const real_t xi_59 = xi_29*xi_3;
    const real_t xi_61 = (xi_11*(xi_11*(-xi_11*xi_14 + xi_14*xi_15 + 1) - 5*(3*xi_17 + 2)*xi_4) + (xi_17 + 5)*xi_22)*xi_48*xi_49*(xi_1*xi_50 + xi_51*xi_8)*xi_9 + xi_26*(xi_27*(xi_27*(-xi_27*xi_35 + xi_35*xi_36 + 1) - 5*xi_33*(3*xi_38 + 2)) + (xi_38 + 5)*xi_42)*xi_56*xi_57*(xi_25*xi_58 + xi_31*xi_59);
    const real_t xi_62 = c1_1_1_0 - c1_1_m1_0;
    const real_t xi_63 = -c1_0_0_0;
    const real_t xi_64 = c1_2_0_0 + xi_63;
    const real_t xi_66 = c1_m2_0_0 + xi_63;
    const real_t xi_67 = -c1_m1_m1_0;
    const real_t xi_68 = c1_m1_1_0 + xi_67;
    const real_t xi_70 = xi_0 - xi_62;
    const real_t xi_71 = xi_6 - xi_64;
    const real_t xi_72 = xi_10*(xi_71*xi_71);
    const real_t xi_73 = xi_12 + xi_3*(xi_70*xi_70) + xi_72;
    const real_t xi_74 = (1.0/xi_73);
    const real_t xi_75 = xi_29 - xi_68;
    const real_t xi_76 = xi_24 - xi_66;
    const real_t xi_77 = xi_10*(xi_76*xi_76);
    const real_t xi_78 = xi_12 + xi_3*(xi_75*xi_75) + xi_77;
    const real_t xi_79 = (1.0/xi_78);
    const real_t xi_80 = xi_72*xi_74;
    const real_t xi_82 = TwoFold_0_1*(2*xi_80 - 1) + 1;
    const real_t xi_84 = xi_77*xi_79;
    const real_t xi_86 = TwoFold_0_1*(2*xi_84 - 1) + 1;
    const real_t xi_88 = (xi_50*xi_62 + xi_51*xi_64)*xi_71*xi_74*xi_82*(xi_80 - 1) + (xi_58*xi_66 + xi_59*xi_68)*xi_76*xi_79*xi_86*(xi_84 - 1);
    const real_t xi_89 = 3*Hexagonal_0_3;
    const real_t xi_90 = 2*TwoFold_0_1;
    const real_t xi_92 = c2_1_1_0 - c2_1_m1_0;
    const real_t xi_93 = xi_0 - xi_92;
    const real_t xi_94 = -c2_0_0_0;
    const real_t xi_95 = c2_2_0_0 + xi_94;
    const real_t xi_96 = xi_6 - xi_95;
    const real_t xi_97 = xi_10*(xi_96*xi_96) + xi_12 + xi_3*(xi_93*xi_93);
    const real_t xi_98 = (1.0/xi_97);
    const real_t xi_99 = idx_0*xi_96;
    const real_t xi_100 = xi_98*xi_99;
    const real_t xi_101 = idx_1*xi_93;
    const real_t xi_102 = xi_101 + xi_99;
    const real_t xi_104 = -xi_101 + xi_99;
    const real_t xi_107 = c2_m2_0_0 + xi_94;
    const real_t xi_108 = -xi_107 + xi_24;
    const real_t xi_109 = -c2_m1_m1_0;
    const real_t xi_110 = c2_m1_1_0 + xi_109;
    const real_t xi_111 = -xi_110 + xi_29;
    const real_t xi_112 = xi_10*(xi_108*xi_108) + (xi_111*xi_111)*xi_3 + xi_12;
    const real_t xi_113 = (1.0/xi_112);
    const real_t xi_114 = idx_0*xi_108;
    const real_t xi_115 = xi_113*xi_114;
    const real_t xi_116 = idx_1*xi_111;
    const real_t xi_117 = xi_114 - xi_116;
    const real_t xi_119 = xi_114 + xi_116;
    const real_t xi_123 = (xi_98*xi_98);
    const real_t xi_124 = ((Rotation_0_2_0_0*Rotation_0_2_0_0)*(Rotation_0_2_0_0*Rotation_0_2_0_0));
    const real_t xi_125 = 4*xi_124;
    const real_t xi_127 = Cubic_0_2*(-(((xi_102*xi_102)*(xi_102*xi_102)) + ((xi_104*xi_104)*(xi_104*xi_104)))*xi_123*xi_125 + 3) - 1;
    const real_t xi_129 = (xi_113*xi_113);
    const real_t xi_131 = Cubic_0_2*(-xi_125*(((xi_117*xi_117)*(xi_117*xi_117)) + ((xi_119*xi_119)*(xi_119*xi_119)))*xi_129 + 3) - 1;
    const real_t xi_134 = ((xi_102*xi_102*xi_102)*(xi_100*xi_102 - 1) + (xi_104*xi_104*xi_104)*(xi_100*xi_104 - 1))*xi_123*xi_127*(xi_50*xi_92 + xi_51*xi_95) + ((xi_117*xi_117*xi_117)*(xi_115*xi_117 - 1) + (xi_119*xi_119*xi_119)*(xi_115*xi_119 - 1))*xi_129*xi_131*(xi_107*xi_58 + xi_110*xi_59);
    const real_t xi_135 = 8*Cubic_0_2*xi_124;
    const real_t xi_137 = c0_1_1_0 - c0_m1_1_0;
    const real_t xi_138 = c3_1_1_0 - c3_m1_1_0;
    const real_t xi_139 = xi_137 - xi_138;
    const real_t xi_140 = xi_10*(xi_139*xi_139);
    const real_t xi_141 = c0_0_2_0 + xi_5;
    const real_t xi_142 = c3_0_2_0 + xi_7;
    const real_t xi_143 = xi_141 - xi_142;
    const real_t xi_144 = (xi_143*xi_143)*xi_3;
    const real_t xi_145 = xi_12 + xi_140 + xi_144;
    const real_t xi_146 = (1.0/xi_145);
    const real_t xi_147 = 15*xi_144;
    const real_t xi_149 = xi_144*xi_146;
    const real_t xi_153 = ((xi_143*xi_143)*(xi_143*xi_143))*xi_21;
    const real_t xi_154 = xi_140*(xi_140*(xi_140*xi_146 - xi_146*xi_147 + 5) + 5*xi_144*(3*xi_149 - 2)) - (xi_149 - 1)*xi_153;
    const real_t xi_155 = c0_1_m1_0 + xi_28;
    const real_t xi_156 = c3_1_m1_0 + xi_30;
    const real_t xi_157 = xi_155 - xi_156;
    const real_t xi_158 = xi_10*(xi_157*xi_157);
    const real_t xi_159 = c0_0_m2_0 + xi_5;
    const real_t xi_160 = c3_0_m2_0 + xi_7;
    const real_t xi_161 = xi_159 - xi_160;
    const real_t xi_162 = (xi_161*xi_161)*xi_3;
    const real_t xi_163 = xi_12 + xi_158 + xi_162;
    const real_t xi_164 = (1.0/xi_163);
    const real_t xi_165 = 15*xi_162;
    const real_t xi_167 = xi_162*xi_164;
    const real_t xi_171 = ((xi_161*xi_161)*(xi_161*xi_161))*xi_21;
    const real_t xi_172 = xi_158*(xi_158*(xi_158*xi_164 - xi_164*xi_165 + 5) + 5*xi_162*(3*xi_167 - 2)) - (xi_167 - 1)*xi_171;
    const real_t xi_175 = xi_140*(xi_140*(xi_140 - xi_147) + 15*xi_153) - ((xi_143*xi_143*xi_143)*(xi_143*xi_143*xi_143))*xi_46;
    const real_t xi_176 = (xi_146*xi_146*xi_146);
    const real_t xi_177 = Hexagonal_0_3*xi_175*xi_176 + 1;
    const real_t xi_178 = xi_10*xi_137;
    const real_t xi_179 = xi_141*xi_3;
    const real_t xi_183 = xi_158*(xi_158*(xi_158 - xi_165) + 15*xi_171) - ((xi_161*xi_161*xi_161)*(xi_161*xi_161*xi_161))*xi_46;
    const real_t xi_184 = (xi_164*xi_164*xi_164);
    const real_t xi_185 = Hexagonal_0_3*xi_183*xi_184 + 1;
    const real_t xi_186 = xi_10*xi_155;
    const real_t xi_187 = xi_159*xi_3;
    const real_t xi_189 = xi_143*xi_154*xi_176*xi_177*(xi_138*xi_178 + xi_142*xi_179) + xi_161*xi_172*xi_184*xi_185*(xi_156*xi_186 + xi_160*xi_187);
    const real_t xi_190 = c1_1_1_0 - c1_m1_1_0;
    const real_t xi_191 = xi_137 - xi_190;
    const real_t xi_192 = (xi_191*xi_191);
    const real_t xi_193 = xi_10*xi_192;
    const real_t xi_194 = c1_0_2_0 + xi_63;
    const real_t xi_195 = xi_141 - xi_194;
    const real_t xi_196 = xi_12 + xi_193 + (xi_195*xi_195)*xi_3;
    const real_t xi_197 = (1.0/xi_196);
    const real_t xi_199 = TwoFold_0_1*(2*xi_193*xi_197 - 1) + 1;
    const real_t xi_201 = c1_1_m1_0 + xi_67;
    const real_t xi_202 = c1_0_m2_0 + xi_63;
    const real_t xi_204 = xi_159 - xi_202;
    const real_t xi_205 = xi_155 - xi_201;
    const real_t xi_206 = (xi_205*xi_205);
    const real_t xi_207 = xi_10*xi_206;
    const real_t xi_208 = xi_12 + (xi_204*xi_204)*xi_3 + xi_207;
    const real_t xi_209 = (1.0/xi_208);
    const real_t xi_211 = TwoFold_0_1*(2*xi_207*xi_209 - 1) + 1;
    const real_t xi_212 = xi_192*xi_195*(xi_197*xi_197)*xi_199*(xi_178*xi_190 + xi_179*xi_194) + (xi_186*xi_201 + xi_187*xi_202)*xi_204*xi_206*(xi_209*xi_209)*xi_211;
    const real_t xi_214 = c2_1_1_0 - c2_m1_1_0;
    const real_t xi_215 = xi_137 - xi_214;
    const real_t xi_216 = c2_0_2_0 + xi_94;
    const real_t xi_217 = xi_141 - xi_216;
    const real_t xi_218 = xi_10*(xi_215*xi_215) + xi_12 + (xi_217*xi_217)*xi_3;
    const real_t xi_219 = (1.0/xi_218);
    const real_t xi_220 = idx_1*xi_217;
    const real_t xi_221 = xi_219*xi_220;
    const real_t xi_222 = idx_0*xi_215;
    const real_t xi_223 = xi_220 + xi_222;
    const real_t xi_225 = -xi_220 + xi_222;
    const real_t xi_228 = c2_1_m1_0 + xi_109;
    const real_t xi_229 = xi_155 - xi_228;
    const real_t xi_230 = c2_0_m2_0 + xi_94;
    const real_t xi_231 = xi_159 - xi_230;
    const real_t xi_232 = xi_10*(xi_229*xi_229) + xi_12 + (xi_231*xi_231)*xi_3;
    const real_t xi_233 = (1.0/xi_232);
    const real_t xi_234 = idx_1*xi_231;
    const real_t xi_235 = xi_233*xi_234;
    const real_t xi_236 = idx_0*xi_229;
    const real_t xi_237 = -xi_234 + xi_236;
    const real_t xi_239 = xi_234 + xi_236;
    const real_t xi_243 = (xi_219*xi_219);
    const real_t xi_245 = Cubic_0_2*(-xi_125*(((xi_223*xi_223)*(xi_223*xi_223)) + ((xi_225*xi_225)*(xi_225*xi_225)))*xi_243 + 3) - 1;
    const real_t xi_247 = (xi_233*xi_233);
    const real_t xi_249 = Cubic_0_2*(-xi_125*(((xi_237*xi_237)*(xi_237*xi_237)) + ((xi_239*xi_239)*(xi_239*xi_239)))*xi_247 + 3) - 1;
    const real_t xi_252 = ((xi_223*xi_223*xi_223)*(xi_221*xi_223 - 1) + (xi_225*xi_225*xi_225)*(xi_221*xi_225 + 1))*xi_243*xi_245*(xi_178*xi_214 + xi_179*xi_216) + ((xi_237*xi_237*xi_237)*(xi_235*xi_237 + 1) + (xi_239*xi_239*xi_239)*(xi_235*xi_239 - 1))*xi_247*xi_249*(xi_186*xi_228 + xi_187*xi_230);
    const real_t xi_254 = -c0_m1_0_0;
    const real_t xi_255 = c0_1_0_0 + xi_254;
    const real_t xi_256 = -c2_m1_0_0;
    const real_t xi_258 = xi_255 - (c2_1_0_0 + xi_256);
    const real_t xi_259 = -c0_0_m1_0;
    const real_t xi_260 = c0_0_1_0 + xi_259;
    const real_t xi_261 = -c2_0_m1_0;
    const real_t xi_263 = xi_260 - (c2_0_1_0 + xi_261);
    const real_t xi_264 = xi_10*(xi_258*xi_258) + xi_12 + (xi_263*xi_263)*xi_3;
    const real_t xi_265 = (1.0/xi_264);
    const real_t xi_266 = idx_0*xi_258;
    const real_t xi_267 = idx_1*xi_263;
    const real_t xi_268 = xi_266 + xi_267;
    const real_t xi_269 = xi_266 - xi_267;
    const real_t xi_271 = -xi_125*(xi_265*xi_265)*(((xi_268*xi_268)*(xi_268*xi_268)) + ((xi_269*xi_269)*(xi_269*xi_269))) + 3;
    const real_t xi_272 = Cubic_0_2*xi_271 - 1;
    const real_t xi_273 = (xi_272*xi_272);
    const real_t xi_274 = (xi_127*xi_127) + xi_273;
    const real_t xi_275 = (xi_131*xi_131) + xi_273;
    const real_t xi_279 = -c3_m1_0_0;
    const real_t xi_281 = xi_255 - (c3_1_0_0 + xi_279);
    const real_t xi_282 = xi_10*(xi_281*xi_281);
    const real_t xi_283 = -c3_0_m1_0;
    const real_t xi_285 = xi_260 - (c3_0_1_0 + xi_283);
    const real_t xi_286 = (xi_285*xi_285)*xi_3;
    const real_t xi_289 = xi_282*(15*xi_21*((xi_285*xi_285)*(xi_285*xi_285)) + xi_282*(xi_282 - 15*xi_286)) - ((xi_285*xi_285*xi_285)*(xi_285*xi_285*xi_285))*xi_46;
    const real_t xi_290 = xi_12 + xi_282 + xi_286;
    const real_t xi_291 = (1.0/xi_290);
    const real_t xi_292 = Hexagonal_0_3*xi_289*(xi_291*xi_291*xi_291) + 1;
    const real_t xi_293 = (xi_292*xi_292);
    const real_t xi_294 = xi_293 + (xi_49*xi_49);
    const real_t xi_295 = xi_293 + (xi_57*xi_57);
    const real_t xi_299 = -c1_0_m1_0;
    const real_t xi_301 = xi_260 - (c1_0_1_0 + xi_299);
    const real_t xi_302 = -c1_m1_0_0;
    const real_t xi_304 = xi_255 - (c1_1_0_0 + xi_302);
    const real_t xi_305 = xi_10*(xi_304*xi_304);
    const real_t xi_306 = xi_12 + xi_3*(xi_301*xi_301) + xi_305;
    const real_t xi_309 = TwoFold_0_1*(2*xi_305*((1.0/xi_306)) - 1) + 1;
    const real_t xi_310 = (xi_309*xi_309);
    const real_t xi_311 = xi_310 + (xi_82*xi_82);
    const real_t xi_312 = xi_310 + (xi_86*xi_86);
    const real_t xi_316 = 0.5*(xi_274*(c2_0_0_0 - c2_1_0_0) + xi_275*(c2_0_0_0 + xi_256)) + 0.5*(xi_294*(c3_0_0_0 - c3_1_0_0) + xi_295*(c3_0_0_0 + xi_279)) + 0.5*(xi_311*(c1_0_0_0 - c1_1_0_0) + xi_312*(c1_0_0_0 + xi_302));
    const real_t xi_317 = (xi_245*xi_245) + xi_273;
    const real_t xi_318 = (xi_249*xi_249) + xi_273;
    const real_t xi_322 = (xi_177*xi_177) + xi_293;
    const real_t xi_323 = (xi_185*xi_185) + xi_293;
    const real_t xi_327 = (xi_199*xi_199) + xi_310;
    const real_t xi_328 = (xi_211*xi_211) + xi_310;
    const real_t xi_332 = 0.5*(xi_317*(c2_0_0_0 - c2_0_1_0) + xi_318*(c2_0_0_0 + xi_261)) + 0.5*(xi_322*(c3_0_0_0 - c3_0_1_0) + xi_323*(c3_0_0_0 + xi_283)) + 0.5*(xi_327*(c1_0_0_0 - c1_0_1_0) + xi_328*(c1_0_0_0 + xi_299));
    const real_t xi_333 = idx2_0*xi_316 + idx2_1*xi_332 - idx_0*(idx_0*(xi_61*xi_89 - xi_88*xi_90) + xi_134*xi_135) + idx_1*(idx_1*(xi_10*xi_212*xi_90 + xi_189*xi_89) - xi_135*xi_252);
    const real_t xi_336 = 4*WellHeight;
    const real_t xi_339 = c0_0_0_0 - c0_1_0_0;
    const real_t xi_340 = c0_0_0_0 + xi_254;
    const real_t xi_342 = 2*c2_0_0_0;
    const real_t xi_343 = -xi_342;
    const real_t xi_344 = c2_1_0_0 + c2_m1_0_0 + xi_343;
    const real_t xi_345 = 2*c3_0_0_0;
    const real_t xi_346 = -xi_345;
    const real_t xi_348 = 0.5*(c3_1_0_0 + c3_m1_0_0 + xi_346);
    const real_t xi_350 = c0_0_0_0 - c0_0_1_0;
    const real_t xi_351 = c0_0_0_0 + xi_259;
    const real_t xi_353 = c2_0_1_0 + c2_0_m1_0 + xi_343;
    const real_t xi_355 = 0.5*(c3_0_1_0 + c3_0_m1_0 + xi_346);
    const real_t xi_357 = TwoFold_0_1*xi_10*(xi_212*xi_3 + xi_88) + idx2_0*(-0.25*(xi_311*xi_339 + xi_312*xi_340) + 0.5*xi_344 + xi_348) + idx2_1*(-0.25*(xi_327*xi_350 + xi_328*xi_351) + 0.5*xi_353 + xi_355);
    const real_t xi_359 = 2*c1_0_0_0;
    const real_t xi_364 = -xi_359;
    const real_t xi_365 = c1_1_0_0 + c1_m1_0_0 + xi_364;
    const real_t xi_368 = c1_0_1_0 + c1_0_m1_0 + xi_364;
    const real_t xi_370 = -Cubic_0_2*xi_125*(idx_0*xi_134 + idx_1*xi_252) + idx2_0*(xi_348 - 0.25*(xi_274*xi_339 + xi_275*xi_340) + 0.5*xi_365) + idx2_1*(xi_355 - 0.25*(xi_317*xi_350 + xi_318*xi_351) + 0.5*xi_368);
    const real_t xi_379 = idx2_0*(1.0*xi_344 + 1.0*xi_365 - 0.5*(xi_294*xi_339 + xi_295*xi_340)) + idx2_1*(1.0*xi_353 + 1.0*xi_368 - 0.5*(xi_322*xi_350 + xi_323*xi_351)) - (xi_10*xi_61 - xi_189*xi_3)*xi_89;
    ans[0] = (1.0/2.0)*(c0_0_0_0*(c0_0_0_0 - 1)*(2*c0_0_0_0 - 1)*xi_336 - Kappa_0_1*xi_333);
    ans[1] = (Kappa_0_1*xi_357 + WellHeight*(c1_0_0_0 - 1)*xi_359*(xi_359 - 1));
    ans[2] = (Kappa_0_1*xi_370 + WellHeight*xi_342*(c2_0_0_0 - 1)*(xi_342 - 1));
    ans[3] = (1.0/2.0)*(c3_0_0_0*xi_336*(c3_0_0_0 - 1)*(xi_345 - 1) + Kappa_0_1*xi_379);
}

__kernel void cahn_hilliard_aniso_mu(
    const real3 inv_dxyz_,
    __global real_t* restrict mu,
    const long4 mu_frame_,
    __global const real_t* restrict c,
    const long4 c_frame_)
{
    real_t ans[4];
    cahn_hilliard_aniso_mu_point(
        ans,
        stencil_at(c, c_frame_, this_point(), inv_dxyz_));
    const long to_mu = offset_of(mu_frame_, this_point());
    mu[to_mu + 0*COMPONENT] = ans[0];
    mu[to_mu + 1*COMPONENT] = ans[1];
    mu[to_mu + 2*COMPONENT] = ans[2];
    mu[to_mu + 3*COMPONENT] = ans[3];
}

// auto: 47 operations, 20 loads, 4 stores, at most 8 live values
static inline void cahn_hilliard_aniso_ddt_c_point(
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

__kernel void cahn_hilliard_aniso_ddt_c(
    const real3 inv_dxyz_,
    __global real_t* restrict ddt_c,
    const long4 ddt_c_frame_,
    __global const real_t* restrict mu,
    const long4 mu_frame_,
    __global const real_t* restrict c,
    const long4 c_frame_)
{
    real_t ans[4];
    cahn_hilliard_aniso_ddt_c_point(
        ans,
        stencil_at(mu, mu_frame_, this_point(), inv_dxyz_),
        stencil_at(c, c_frame_, this_point(), inv_dxyz_));
    const long to_ddt_c = offset_of(ddt_c_frame_, this_point());
    ddt_c[to_ddt_c + 0*COMPONENT] = ans[0];
    ddt_c[to_ddt_c + 1*COMPONENT] = ans[1];
    ddt_c[to_ddt_c + 2*COMPONENT] = ans[2];
    ddt_c[to_ddt_c + 3*COMPONENT] = ans[3];
}

__kernel void cahn_hilliard_aniso_ddt_c_step(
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
    cahn_hilliard_aniso_ddt_c_point(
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
