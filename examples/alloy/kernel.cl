//@ option KERNEL_INTERFACE_SOLVE phi, 1e-6
//@ option KERNEL_OPTIMIZE auto
//@ option KERNEL_ORDER 2
//@ halo 2
//@ axes xy
//@ zero
//@ field phi 1
//@ field U 1
//@ field rate 1
//@ field trapping 1
//@ field ddt_phi 1
//@ field ddt_U 1
//@ evolves phi ddt_phi
//@ evolves U ddt_U
//@ stores rate
//@ stores trapping
//@ fill_halo phi
//@ fill_halo U
//@ launch alloy_rate rate phi U
//@ fill_halo rate
//@ launch alloy_trapping trapping phi U rate
//@ fill_halo trapping
//@ launch alloy_ddt_phi_ddt_U ddt_phi,ddt_U rate phi U trapping

// whether the field changes between this point and its nearest neighbors; the spacing does not count
static inline bool at_interface(const stencil_t f_)
{
    real_t sum_ = 0;
    for (int l_ = 0; l_ < 1; ++l_) {
        __global const real_t* value_ = f_.data + l_*COMPONENT;
        sum_ += (value_[f_.stride.x] - value_[0])*(value_[f_.stride.x] - value_[0])
              + (value_[-f_.stride.x] - value_[0])*(value_[-f_.stride.x] - value_[0])
              + (value_[f_.stride.y] - value_[0])*(value_[f_.stride.y] - value_[0])
              + (value_[-f_.stride.y] - value_[0])*(value_[-f_.stride.y] - value_[0]);
    }
    return sum_ > (real_t)(1e-06)*(real_t)(1e-06);
}

// auto: 792 operations, 14 loads, 1 stores, at most 88 live values
// a (54 operations) is computed at 5 points. A declared field that contains it is computed once.
static inline void alloy_rate_point(
    real_t* ans,
    const stencil_t phi,
    const stencil_t U)
{
    if (!at_interface(phi)) {        // 52 operations, 2 loads
        const real_t U0_0_0_0 = U.data[0];
        const real_t phi0_0_0_0 = phi.data[0];
        const real_t xi_2 = 3*phi0_0_0_0;
        const real_t xi_3 = (1.0/Epsilon);
        const real_t xi_7 = 3*Cubic - 1;
        const real_t xi_8 = (1.0/xi_7);
        const real_t xi_9 = TimeStep*(xi_8*xi_8);
        const real_t xi_10 = (xi_3*xi_3)*xi_9;
        const real_t xi_11 = xi_10*(U0_0_0_0*(13.532953418221041*phi0_0_0_0 - 13.532953418221041) + 7.3129325954366298*xi_3) + 1;
        const real_t xi_13 = 4.510984472740347*xi_10*(U0_0_0_0*(phi0_0_0_0 - 1)*xi_2 + 0.81056947099112342*(2*phi0_0_0_0 - 1)*xi_3) + fabs((phi0_0_0_0*xi_11 - 3.6564662977183149*(xi_3*xi_3*xi_3)*xi_9));
        ans[0] = (1.0/4.0)*(xi_13 - xi_2 - fabs((phi0_0_0_0 + xi_13 - 2)) + 2)*((1.0/TimeStep));
        return;
    }
    const long3 str_phi = phi.stride;
    const real_t idx_0 = phi.inv_dxyz.x;
    const real_t idx_1 = phi.inv_dxyz.y;
    const real_t idx2_0 = phi.inv_dxyz.x*phi.inv_dxyz.x;
    const real_t idx2_1 = phi.inv_dxyz.y*phi.inv_dxyz.y;
    const real_t U0_0_0_0 = U.data[0];
    const real_t phi0_m2_0_0 = phi.data[-2*str_phi.x];
    const real_t phi0_m1_m1_0 = phi.data[-str_phi.x - str_phi.y];
    const real_t phi0_m1_0_0 = phi.data[-str_phi.x];
    const real_t phi0_m1_1_0 = phi.data[-str_phi.x + str_phi.y];
    const real_t phi0_0_m2_0 = phi.data[-2*str_phi.y];
    const real_t phi0_0_m1_0 = phi.data[-str_phi.y];
    const real_t phi0_0_0_0 = phi.data[0];
    const real_t phi0_0_1_0 = phi.data[str_phi.y];
    const real_t phi0_0_2_0 = phi.data[2*str_phi.y];
    const real_t phi0_1_m1_0 = phi.data[str_phi.x - str_phi.y];
    const real_t phi0_1_0_0 = phi.data[str_phi.x];
    const real_t phi0_1_1_0 = phi.data[str_phi.x + str_phi.y];
    const real_t phi0_2_0_0 = phi.data[2*str_phi.x];
    const real_t xi_0 = phi0_1_1_0 - phi0_1_m1_0;
    const real_t xi_1 = (xi_0*xi_0);
    const real_t xi_2 = -phi0_0_0_0;
    const real_t xi_3 = phi0_2_0_0 + xi_2;
    const real_t xi_4 = (xi_3*xi_3);
    const real_t xi_5 = (idx_0*idx_0);
    const real_t xi_6 = xi_4*xi_5;
    const real_t xi_7 = (idx_1*idx_1);
    const real_t xi_8 = xi_1*xi_7 + xi_6;
    const real_t xi_9 = 4*SmallGradient;
    const real_t xi_10 = xi_8 + xi_9;
    const real_t xi_11 = (1.0/xi_10);
    const real_t xi_12 = ((xi_11*xi_11)*(xi_11*xi_11)*xi_11);
    const real_t xi_13 = 72.175751563845552*xi_12;
    const real_t xi_14 = ((xi_0*xi_0*xi_0)*(xi_0*xi_0*xi_0));
    const real_t xi_15 = ((xi_3*xi_3)*(xi_3*xi_3));
    const real_t xi_16 = xi_14*xi_15;
    const real_t xi_17 = phi0_m2_0_0 + xi_2;
    const real_t xi_18 = (xi_17*xi_17);
    const real_t xi_19 = xi_18*xi_5;
    const real_t xi_20 = -phi0_m1_m1_0;
    const real_t xi_21 = phi0_m1_1_0 + xi_20;
    const real_t xi_22 = (xi_21*xi_21);
    const real_t xi_23 = xi_19 + xi_22*xi_7;
    const real_t xi_24 = xi_23 + xi_9;
    const real_t xi_25 = (1.0/xi_24);
    const real_t xi_26 = ((xi_25*xi_25)*(xi_25*xi_25)*xi_25);
    const real_t xi_27 = 72.175751563845552*xi_26;
    const real_t xi_28 = ((xi_17*xi_17)*(xi_17*xi_17));
    const real_t xi_29 = ((xi_21*xi_21*xi_21)*(xi_21*xi_21*xi_21));
    const real_t xi_30 = xi_28*xi_29;
    const real_t xi_31 = phi0_1_1_0 - phi0_m1_1_0;
    const real_t xi_32 = (xi_31*xi_31);
    const real_t xi_33 = phi0_0_2_0 + xi_2;
    const real_t xi_34 = (xi_33*xi_33);
    const real_t xi_35 = xi_34*xi_7;
    const real_t xi_36 = xi_32*xi_5 + xi_35;
    const real_t xi_37 = xi_36 + xi_9;
    const real_t xi_38 = (1.0/xi_37);
    const real_t xi_39 = ((xi_38*xi_38)*(xi_38*xi_38)*xi_38);
    const real_t xi_40 = 72.175751563845552*xi_39;
    const real_t xi_41 = ((xi_31*xi_31*xi_31)*(xi_31*xi_31*xi_31));
    const real_t xi_42 = ((xi_33*xi_33)*(xi_33*xi_33));
    const real_t xi_43 = xi_41*xi_42;
    const real_t xi_44 = phi0_1_m1_0 + xi_20;
    const real_t xi_45 = (xi_44*xi_44);
    const real_t xi_46 = phi0_0_m2_0 + xi_2;
    const real_t xi_47 = (xi_46*xi_46);
    const real_t xi_48 = xi_47*xi_7;
    const real_t xi_49 = xi_45*xi_5 + xi_48;
    const real_t xi_50 = xi_49 + xi_9;
    const real_t xi_51 = (1.0/xi_50);
    const real_t xi_52 = ((xi_51*xi_51)*(xi_51*xi_51)*xi_51);
    const real_t xi_53 = 72.175751563845552*xi_52;
    const real_t xi_54 = ((xi_46*xi_46)*(xi_46*xi_46));
    const real_t xi_55 = ((xi_44*xi_44*xi_44)*(xi_44*xi_44*xi_44));
    const real_t xi_56 = xi_54*xi_55;
    const real_t xi_58 = 72.175751563845552*phi0_2_0_0;
    const real_t xi_60 = xi_12*(72.175751563845552*xi_3 + xi_58);
    const real_t xi_61 = 72.175751563845552*phi0_m2_0_0;
    const real_t xi_63 = xi_26*(72.175751563845552*xi_17 + xi_61);
    const real_t xi_64 = 72.175751563845552*phi0_0_2_0;
    const real_t xi_66 = xi_39*(72.175751563845552*xi_33 + xi_64);
    const real_t xi_67 = 72.175751563845552*phi0_0_m2_0;
    const real_t xi_69 = xi_52*(72.175751563845552*xi_46 + xi_67);
    const real_t xi_70 = -phi0_0_0_0*(xi_13*xi_16 + xi_27*xi_30 + xi_40*xi_43 + xi_53*xi_56) + xi_16*xi_60 + xi_30*xi_63 + xi_43*xi_66 + xi_56*xi_69;
    const real_t xi_71 = ((xi_0*xi_0)*(xi_0*xi_0));
    const real_t xi_72 = ((xi_3*xi_3*xi_3)*(xi_3*xi_3*xi_3))*xi_71;
    const real_t xi_73 = ((xi_21*xi_21)*(xi_21*xi_21));
    const real_t xi_74 = ((xi_17*xi_17*xi_17)*(xi_17*xi_17*xi_17))*xi_73;
    const real_t xi_75 = (((xi_31*xi_31)*(xi_31*xi_31))*((xi_31*xi_31)*(xi_31*xi_31)))*xi_34;
    const real_t xi_76 = (((xi_44*xi_44)*(xi_44*xi_44))*((xi_44*xi_44)*(xi_44*xi_44)))*xi_47;
    const real_t xi_78 = xi_39*xi_64;
    const real_t xi_79 = xi_52*xi_67;
    const real_t xi_80 = -phi0_0_0_0*(xi_13*xi_72 + xi_27*xi_74 + xi_40*xi_75 + xi_53*xi_76) + xi_60*xi_72 + xi_63*xi_74 + xi_75*xi_78 + xi_76*xi_79;
    const real_t xi_81 = ((xi_11*xi_11)*(xi_11*xi_11));
    const real_t xi_82 = 72.175751563845552*xi_81;
    const real_t xi_83 = ((xi_25*xi_25)*(xi_25*xi_25));
    const real_t xi_84 = 72.175751563845552*xi_83;
    const real_t xi_85 = ((xi_38*xi_38)*(xi_38*xi_38));
    const real_t xi_86 = 72.175751563845552*xi_85;
    const real_t xi_87 = ((xi_51*xi_51)*(xi_51*xi_51));
    const real_t xi_88 = 72.175751563845552*xi_87;
    const real_t xi_89 = ((xi_3*xi_3)*(xi_3*xi_3)*xi_3);
    const real_t xi_90 = ((xi_17*xi_17)*(xi_17*xi_17)*xi_17);
    const real_t xi_91 = (xi_33*xi_33*xi_33);
    const real_t xi_92 = (xi_46*xi_46*xi_46);
    const real_t xi_93 = xi_41*xi_86*xi_91 - xi_5*xi_80 + xi_55*xi_88*xi_92 - xi_7*xi_70 + xi_71*xi_82*xi_89 + xi_73*xi_84*xi_90;
    const real_t xi_94 = (((xi_0*xi_0)*(xi_0*xi_0))*((xi_0*xi_0)*(xi_0*xi_0)))*xi_4;
    const real_t xi_95 = xi_18*(((xi_21*xi_21)*(xi_21*xi_21))*((xi_21*xi_21)*(xi_21*xi_21)));
    const real_t xi_96 = ((xi_31*xi_31)*(xi_31*xi_31));
    const real_t xi_97 = ((xi_33*xi_33*xi_33)*(xi_33*xi_33*xi_33))*xi_96;
    const real_t xi_98 = ((xi_44*xi_44)*(xi_44*xi_44));
    const real_t xi_99 = ((xi_46*xi_46*xi_46)*(xi_46*xi_46*xi_46))*xi_98;
    const real_t xi_101 = xi_12*xi_58;
    const real_t xi_102 = xi_26*xi_61;
    const real_t xi_103 = -phi0_0_0_0*(xi_13*xi_94 + xi_27*xi_95 + xi_40*xi_97 + xi_53*xi_99) + xi_101*xi_94 + xi_102*xi_95 + xi_66*xi_97 + xi_69*xi_99;
    const real_t xi_104 = (xi_3*xi_3*xi_3);
    const real_t xi_105 = (xi_17*xi_17*xi_17);
    const real_t xi_106 = ((xi_33*xi_33)*(xi_33*xi_33)*xi_33);
    const real_t xi_107 = ((xi_46*xi_46)*(xi_46*xi_46)*xi_46);
    const real_t xi_108 = -xi_103*xi_7 + xi_104*xi_14*xi_82 + xi_105*xi_29*xi_84 + xi_106*xi_86*xi_96 + xi_107*xi_88*xi_98;
    const real_t xi_109 = xi_4*xi_71;
    const real_t xi_110 = (xi_11*xi_11*xi_11);
    const real_t xi_111 = 54.131813672884164*xi_110;
    const real_t xi_112 = xi_109*xi_111;
    const real_t xi_113 = (xi_25*xi_25*xi_25);
    const real_t xi_114 = 54.131813672884164*xi_113;
    const real_t xi_115 = xi_18*xi_73;
    const real_t xi_116 = xi_114*xi_115;
    const real_t xi_117 = (xi_38*xi_38*xi_38);
    const real_t xi_118 = 54.131813672884164*xi_117;
    const real_t xi_119 = xi_34*xi_96;
    const real_t xi_120 = xi_118*xi_119;
    const real_t xi_121 = (xi_51*xi_51*xi_51);
    const real_t xi_122 = 54.131813672884164*xi_121;
    const real_t xi_123 = xi_47*xi_98;
    const real_t xi_124 = xi_122*xi_123;
    const real_t xi_126 = phi0_2_0_0*xi_112 + phi0_0_2_0*xi_120 + phi0_0_m2_0*xi_124 + phi0_m2_0_0*xi_116 - phi0_0_0_0*(xi_112 + xi_116 + xi_120 + xi_124) + xi_108*xi_7 + xi_5*xi_93;
    const real_t xi_127 = pow((real_t)(xi_31), (real_t)(10));
    const real_t xi_128 = pow((real_t)(xi_44), (real_t)(10));
    const real_t xi_130 = pow((real_t)(xi_3), (real_t)(9));
    const real_t xi_131 = pow((real_t)(xi_17), (real_t)(9));
    const real_t xi_132 = -phi0_0_0_0*(xi_127*xi_40 + xi_128*xi_53) + xi_1*xi_13*xi_130 + xi_127*xi_78 + xi_128*xi_79 + xi_131*xi_22*xi_27;
    const real_t xi_133 = ((xi_3*xi_3*xi_3)*(xi_3*xi_3*xi_3)*xi_3);
    const real_t xi_134 = ((xi_17*xi_17*xi_17)*(xi_17*xi_17*xi_17)*xi_17);
    const real_t xi_136 = xi_117*xi_41;
    const real_t xi_137 = 54.131813672884164*xi_136;
    const real_t xi_138 = xi_121*xi_55;
    const real_t xi_139 = 54.131813672884164*xi_138;
    const real_t xi_141 = xi_1*xi_89;
    const real_t xi_142 = xi_22*xi_90;
    const real_t xi_143 = phi0_0_2_0*xi_137 + phi0_0_m2_0*xi_139 - phi0_0_0_0*(xi_137 + xi_139) + xi_111*xi_141 + xi_114*xi_142 + (xi_1*xi_133*xi_82 - xi_132*xi_5 + xi_134*xi_22*xi_84)*xi_5;
    const real_t xi_144 = (xi_11*xi_11);
    const real_t xi_145 = xi_1*xi_104*xi_144;
    const real_t xi_146 = (xi_25*xi_25);
    const real_t xi_147 = xi_105*xi_146*xi_22;
    const real_t xi_149 = pow((real_t)(xi_0), (real_t)(10));
    const real_t xi_150 = pow((real_t)(xi_21), (real_t)(10));
    const real_t xi_152 = pow((real_t)(xi_33), (real_t)(9));
    const real_t xi_153 = pow((real_t)(xi_46), (real_t)(9));
    const real_t xi_154 = -phi0_0_0_0*(xi_13*xi_149 + xi_150*xi_27) + xi_101*xi_149 + xi_102*xi_150 + xi_152*xi_32*xi_40 + xi_153*xi_45*xi_53;
    const real_t xi_155 = ((xi_33*xi_33*xi_33)*(xi_33*xi_33*xi_33)*xi_33);
    const real_t xi_156 = ((xi_46*xi_46*xi_46)*(xi_46*xi_46*xi_46)*xi_46);
    const real_t xi_158 = xi_110*xi_14;
    const real_t xi_159 = 54.131813672884164*xi_158;
    const real_t xi_160 = xi_113*xi_29;
    const real_t xi_161 = 54.131813672884164*xi_160;
    const real_t xi_163 = xi_106*xi_32;
    const real_t xi_164 = xi_107*xi_45;
    const real_t xi_165 = phi0_2_0_0*xi_159 + phi0_m2_0_0*xi_161 - phi0_0_0_0*(xi_159 + xi_161) + xi_118*xi_163 + xi_122*xi_164 + (-xi_154*xi_7 + xi_155*xi_32*xi_86 + xi_156*xi_45*xi_88)*xi_7;
    const real_t xi_166 = (xi_38*xi_38);
    const real_t xi_167 = xi_166*xi_32*xi_91;
    const real_t xi_168 = (xi_51*xi_51);
    const real_t xi_169 = xi_168*xi_45*xi_92;
    const real_t xi_171 = (-xi_126*xi_7 - xi_143*xi_5 + 54.131813672884164*xi_145 + 54.131813672884164*xi_147)*xi_5 + (-xi_165*xi_7 + 54.131813672884164*xi_167 + 54.131813672884164*xi_169)*xi_7;
    const real_t xi_172 = 18.043937890961388*xi_136;
    const real_t xi_173 = 18.043937890961388*xi_138;
    const real_t xi_175 = 18.043937890961388*xi_110;
    const real_t xi_176 = 18.043937890961388*xi_113;
    const real_t xi_177 = phi0_0_2_0*xi_172 + phi0_0_m2_0*xi_173 - phi0_0_0_0*(xi_172 + xi_173) + xi_141*xi_175 + xi_142*xi_176;
    const real_t xi_178 = xi_109*xi_175;
    const real_t xi_179 = xi_115*xi_176;
    const real_t xi_180 = 18.043937890961388*xi_117;
    const real_t xi_181 = xi_119*xi_180;
    const real_t xi_182 = 18.043937890961388*xi_121;
    const real_t xi_183 = xi_123*xi_182;
    const real_t xi_185 = phi0_2_0_0*xi_178 + phi0_0_2_0*xi_181 + phi0_0_m2_0*xi_183 + phi0_m2_0_0*xi_179 - phi0_0_0_0*(xi_178 + xi_179 + xi_181 + xi_183);
    const real_t xi_187 = 18.043937890961388*xi_158;
    const real_t xi_188 = 18.043937890961388*xi_160;
    const real_t xi_190 = phi0_2_0_0*xi_187 + phi0_m2_0_0*xi_188 - phi0_0_0_0*(xi_187 + xi_188) + xi_163*xi_180 + xi_164*xi_182;
    const real_t xi_192 = -Cubic*xi_171 + (18.043937890961388*xi_145 + 18.043937890961388*xi_147 - xi_177*xi_5 - xi_185*xi_7)*xi_5 + (18.043937890961388*xi_167 + 18.043937890961388*xi_169 - xi_190*xi_7)*xi_7;
    const real_t xi_193 = xi_11*xi_6;
    const real_t xi_195 = xi_19*xi_25;
    const real_t xi_197 = xi_130*(72.175751563845552*xi_193 - 72.175751563845552)*xi_81 + xi_131*(72.175751563845552*xi_195 - 72.175751563845552)*xi_83;
    const real_t xi_199 = xi_144*xi_89;
    const real_t xi_200 = xi_146*xi_90;
    const real_t xi_201 = -(xi_111*xi_133 + xi_114*xi_134 - xi_197*xi_5)*xi_5 + 54.131813672884164*xi_199 + 54.131813672884164*xi_200;
    const real_t xi_204 = Cubic*xi_201 + xi_199*(18.043937890961388*xi_193 - 18.043937890961388) + xi_200*(18.043937890961388*xi_195 - 18.043937890961388);
    const real_t xi_205 = ((idx_0*idx_0)*(idx_0*idx_0));
    const real_t xi_207 = xi_35*xi_38;
    const real_t xi_209 = xi_48*xi_51;
    const real_t xi_211 = xi_152*(72.175751563845552*xi_207 - 72.175751563845552)*xi_85 + xi_153*(72.175751563845552*xi_209 - 72.175751563845552)*xi_87;
    const real_t xi_213 = xi_106*xi_166;
    const real_t xi_214 = xi_107*xi_168;
    const real_t xi_215 = -(xi_118*xi_155 + xi_122*xi_156 - xi_211*xi_7)*xi_7 + 54.131813672884164*xi_213 + 54.131813672884164*xi_214;
    const real_t xi_218 = Cubic*xi_215 + xi_213*(18.043937890961388*xi_207 - 18.043937890961388) + xi_214*(18.043937890961388*xi_209 - 18.043937890961388);
    const real_t xi_220 = -phi0_m1_0_0;
    const real_t xi_221 = phi0_1_0_0 + xi_220;
    const real_t xi_222 = -phi0_0_m1_0;
    const real_t xi_223 = phi0_0_1_0 + xi_222;
    const real_t xi_224 = (xi_221*xi_221)*xi_5 + (xi_223*xi_223)*xi_7 + xi_9;
    const real_t xi_225 = (1.0/xi_224);
    const real_t xi_226 = 4*(xi_225*xi_225);
    const real_t xi_227 = ((idx_1*idx_1)*(idx_1*idx_1));
    const real_t xi_228 = xi_205*((xi_221*xi_221)*(xi_221*xi_221))*xi_226 + ((xi_223*xi_223)*(xi_223*xi_223))*xi_226*xi_227 - 3;
    const real_t xi_229 = Cubic*xi_228 + 1;
    const real_t xi_230 = (1.0/xi_229);
    const real_t xi_231 = (xi_230*xi_230);
    const real_t xi_232 = 2.2554922363701735*xi_231;
    const real_t xi_233 = 4*xi_144;
    const real_t xi_234 = xi_227*xi_71;
    const real_t xi_236 = Cubic*(xi_15*xi_205*xi_233 + xi_233*xi_234 - 3) + 1;
    const real_t xi_237 = (xi_236*xi_236);
    const real_t xi_238 = xi_232*xi_237;
    const real_t xi_239 = 4*xi_146;
    const real_t xi_240 = xi_227*xi_73;
    const real_t xi_242 = Cubic*(xi_205*xi_239*xi_28 + xi_239*xi_240 - 3) + 1;
    const real_t xi_243 = (xi_242*xi_242);
    const real_t xi_244 = xi_232*xi_243;
    const real_t xi_246 = xi_205*xi_96;
    const real_t xi_247 = 4*xi_166;
    const real_t xi_249 = Cubic*(xi_227*xi_247*xi_42 + xi_246*xi_247 - 3) + 1;
    const real_t xi_250 = (xi_249*xi_249);
    const real_t xi_251 = xi_232*xi_250;
    const real_t xi_252 = 4*xi_168;
    const real_t xi_253 = xi_205*xi_98;
    const real_t xi_255 = Cubic*(xi_227*xi_252*xi_54 + xi_252*xi_253 - 3) + 1;
    const real_t xi_256 = (xi_255*xi_255);
    const real_t xi_257 = xi_232*xi_256;
    const real_t xi_259 = (1.0/Epsilon);
    const real_t xi_260 = (xi_259*xi_259);
    const real_t xi_261 = xi_231*xi_260;
    const real_t xi_263 = U0_0_0_0*xi_259;
    const real_t xi_264 = -idx2_0*(xi_238 + xi_244 + 4.510984472740347) - idx2_1*(xi_251 + xi_257 + 4.510984472740347) + xi_231*(13.532953418221041*phi0_0_0_0 - 13.532953418221041)*xi_263 + 7.3129325954366298*xi_261;
    const real_t xi_271 = phi0_0_0_0*xi_264 + Cubic*(-((idx_1*idx_1*idx_1)*(idx_1*idx_1*idx_1))*xi_218 + (xi_192*xi_7 - xi_204*xi_205)*xi_5)*xi_231 + idx2_0*(phi0_1_0_0*(xi_238 + 2.2554922363701735) + phi0_m1_0_0*(xi_244 + 2.2554922363701735)) + idx2_1*(phi0_0_1_0*(xi_251 + 2.2554922363701735) + phi0_0_m1_0*(xi_257 + 2.2554922363701735)) - 3.6564662977183149*xi_261;
    const real_t xi_272 = TimeStep*xi_259;
    const real_t xi_274 = fabs((phi0_0_0_0 + xi_271*xi_272));
    const real_t xi_281 = xi_144*xi_236*(xi_11*xi_234 + (xi_193 - 1)*xi_6)*(xi_8)*xi_3 + xi_146*xi_17*xi_242*(xi_19*(xi_195 - 1) + xi_240*xi_25)*(xi_23);
    const real_t xi_288 = xi_166*xi_249*(xi_246*xi_38 + (xi_207 - 1)*xi_35)*(xi_36)*xi_33 + xi_168*xi_255*(xi_253*xi_51 + (xi_209 - 1)*xi_48)*(xi_49)*xi_46;
    const real_t xi_290 = (xi_229*xi_229);
    const real_t xi_303 = -6*phi0_0_0_0*xi_263*(phi0_0_0_0 - 1) + 8*Cubic*(xi_281*xi_5 + xi_288*xi_7) + idx2_0*((xi_237 + xi_290)*(phi0_0_0_0 - phi0_1_0_0) + (xi_243 + xi_290)*(phi0_0_0_0 + xi_220)) + idx2_1*((xi_250 + xi_290)*(phi0_0_0_0 - phi0_0_1_0) + (xi_256 + xi_290)*(phi0_0_0_0 + xi_222)) - 1.6211389419822468*xi_260*(2*phi0_0_0_0 - 1);
    const real_t xi_304 = xi_232*xi_272*xi_303;
    ans[0] = -1.0/4.0*(3*phi0_0_0_0 - xi_274 + xi_304 + fabs((phi0_0_0_0 + xi_274 - xi_304 - 2)) - 2)*((1.0/TimeStep));
}

__kernel void alloy_rate(
    const real3 inv_dxyz_,
    __global real_t* restrict rate,
    const long4 rate_frame_,
    __global const real_t* restrict phi,
    const long4 phi_frame_,
    __global const real_t* restrict U,
    const long4 U_frame_)
{
    real_t ans[1];
    alloy_rate_point(
        ans,
        stencil_at(phi, phi_frame_, this_point(), inv_dxyz_),
        stencil_at(U, U_frame_, this_point(), inv_dxyz_));
    const long to_rate = offset_of(rate_frame_, this_point());
    rate[to_rate + 0*COMPONENT] = ans[0];
}

// auto: 55 operations, 7 loads, 1 stores, at most 9 live values
static inline void alloy_trapping_point(
    real_t* ans,
    const stencil_t phi,
    const stencil_t U,
    const stencil_t rate)
{
    if (!at_interface(phi)) {        // 27 operations, 3 loads
        const real_t U0_0_0_0 = U.data[0];
        const real_t phi0_0_0_0 = phi.data[0];
        const real_t rate0_0_0_0 = rate.data[0];
        const real_t xi_0 = phi0_0_0_0 - 1;
        const real_t xi_1 = 2*phi0_0_0_0;
        ans[0] = -0.78539816250000005*rate0_0_0_0*Epsilon*(xi_1 + 1)*(U0_0_0_0*(Partition - 1) - 1)*(xi_1 - 3)*(rsqrt(SmallGradient))*(3*Cubic - 1)*(sqrt(fabs(phi0_0_0_0*xi_0))*sqrt(fabs(phi0_0_0_0*xi_0))*sqrt(fabs(phi0_0_0_0*xi_0)));
        return;
    }
    const long3 str_phi = phi.stride;
    const real_t idx_0 = phi.inv_dxyz.x;
    const real_t idx_1 = phi.inv_dxyz.y;
    const real_t U0_0_0_0 = U.data[0];
    const real_t phi0_m1_0_0 = phi.data[-str_phi.x];
    const real_t phi0_0_m1_0 = phi.data[-str_phi.y];
    const real_t phi0_0_0_0 = phi.data[0];
    const real_t phi0_0_1_0 = phi.data[str_phi.y];
    const real_t phi0_1_0_0 = phi.data[str_phi.x];
    const real_t rate0_0_0_0 = rate.data[0];
    const real_t xi_0 = phi0_1_0_0 - phi0_m1_0_0;
    const real_t xi_1 = phi0_0_1_0 - phi0_0_m1_0;
    const real_t xi_3 = rsqrt((4*SmallGradient + (idx_0*idx_0)*(xi_0*xi_0) + (idx_1*idx_1)*(xi_1*xi_1)));
    const real_t xi_4 = 4*((xi_3*xi_3)*(xi_3*xi_3));
    const real_t xi_5 = ((idx_0*idx_0)*(idx_0*idx_0))*((xi_0*xi_0)*(xi_0*xi_0))*xi_4 + ((idx_1*idx_1)*(idx_1*idx_1))*((xi_1*xi_1)*(xi_1*xi_1))*xi_4 - 3;
    const real_t xi_7 = phi0_0_0_0 - 1;
    const real_t xi_8 = 2*phi0_0_0_0;
    ans[0] = 1.5707963250000001*rate0_0_0_0*Epsilon*(U0_0_0_0*(Partition - 1) - 1)*(xi_8 - 3)*xi_3*(Cubic*xi_5 + 1)*(xi_8 + 1)*(sqrt(fabs(phi0_0_0_0*xi_7))*sqrt(fabs(phi0_0_0_0*xi_7))*sqrt(fabs(phi0_0_0_0*xi_7)));
}

__kernel void alloy_trapping(
    const real3 inv_dxyz_,
    __global real_t* restrict trapping,
    const long4 trapping_frame_,
    __global const real_t* restrict phi,
    const long4 phi_frame_,
    __global const real_t* restrict U,
    const long4 U_frame_,
    __global const real_t* restrict rate,
    const long4 rate_frame_)
{
    real_t ans[1];
    alloy_trapping_point(
        ans,
        stencil_at(phi, phi_frame_, this_point(), inv_dxyz_),
        stencil_at(U, U_frame_, this_point(), inv_dxyz_),
        stencil_at(rate, rate_frame_, this_point(), inv_dxyz_));
    const long to_trapping = offset_of(trapping_frame_, this_point());
    trapping[to_trapping + 0*COMPONENT] = ans[0];
}

// auto: 71 operations, 16 loads, 2 stores, at most 12 live values
static inline void alloy_ddt_phi_ddt_U_point(
    real_t* ans_ddt_phi,
    real_t* ans_ddt_U,
    const stencil_t rate,
    const stencil_t phi,
    const stencil_t U,
    const stencil_t trapping)
{
    if (!at_interface(phi)) {        // 31 operations, 7 loads
        const long3 str_U = U.stride;
        const real_t idx2_0 = rate.inv_dxyz.x*rate.inv_dxyz.x;
        const real_t idx2_1 = rate.inv_dxyz.y*rate.inv_dxyz.y;
        const real_t U0_m1_0_0 = U.data[-str_U.x];
        const real_t U0_0_m1_0 = U.data[-str_U.y];
        const real_t U0_0_0_0 = U.data[0];
        const real_t U0_0_1_0 = U.data[str_U.y];
        const real_t U0_1_0_0 = U.data[str_U.x];
        const real_t phi0_0_0_0 = phi.data[0];
        const real_t rate0_0_0_0 = rate.data[0];
        const real_t xi_6 = idx2_0*((U0_0_0_0 - U0_1_0_0) + (U0_0_0_0 - U0_m1_0_0)) + idx2_1*((U0_0_0_0 - U0_0_1_0) + (U0_0_0_0 - U0_0_m1_0));
        const real_t xi_8 = (phi0_0_0_0*phi0_0_0_0)*(2*phi0_0_0_0 - 3);
        const real_t xi_11 = Partition - 1;
        const real_t xi_14 = xi_11*xi_8 - 1;
        ans_ddt_phi[0] = rate0_0_0_0;
        ans_ddt_U[0] = -(6*phi0_0_0_0*rate0_0_0_0*(phi0_0_0_0 - 1)*(U0_0_0_0*xi_11 - 1) - xi_6*(xi_8 + 1))*((1.0/xi_14));
        return;
    }
    const long3 str_U = U.stride;
    const long3 str_phi = phi.stride;
    const long3 str_trapping = trapping.stride;
    const real_t idx2_0 = rate.inv_dxyz.x*rate.inv_dxyz.x;
    const real_t idx2_1 = rate.inv_dxyz.y*rate.inv_dxyz.y;
    const real_t U0_m1_0_0 = U.data[-str_U.x];
    const real_t U0_0_m1_0 = U.data[-str_U.y];
    const real_t U0_0_0_0 = U.data[0];
    const real_t U0_0_1_0 = U.data[str_U.y];
    const real_t U0_1_0_0 = U.data[str_U.x];
    const real_t phi0_m1_0_0 = phi.data[-str_phi.x];
    const real_t phi0_0_m1_0 = phi.data[-str_phi.y];
    const real_t phi0_0_0_0 = phi.data[0];
    const real_t phi0_0_1_0 = phi.data[str_phi.y];
    const real_t phi0_1_0_0 = phi.data[str_phi.x];
    const real_t rate0_0_0_0 = rate.data[0];
    const real_t trapping0_m1_0_0 = trapping.data[-str_trapping.x];
    const real_t trapping0_0_m1_0 = trapping.data[-str_trapping.y];
    const real_t trapping0_0_0_0 = trapping.data[0];
    const real_t trapping0_0_1_0 = trapping.data[str_trapping.y];
    const real_t trapping0_1_0_0 = trapping.data[str_trapping.x];
    const real_t xi_4 = (trapping0_0_0_0 + trapping0_1_0_0)*(phi0_0_0_0 - phi0_1_0_0) + (trapping0_0_0_0 + trapping0_m1_0_0)*(phi0_0_0_0 - phi0_m1_0_0);
    const real_t xi_8 = (phi0_0_0_0*phi0_0_0_0)*(2*phi0_0_0_0 - 3);
    const real_t xi_9 = xi_8 + 2;
    const real_t xi_14 = ((phi0_1_0_0*phi0_1_0_0)*(2*phi0_1_0_0 - 3) + xi_9)*(U0_0_0_0 - U0_1_0_0) + (U0_0_0_0 - U0_m1_0_0)*((phi0_m1_0_0*phi0_m1_0_0)*(2*phi0_m1_0_0 - 3) + xi_9);
    const real_t xi_20 = (trapping0_0_0_0 + trapping0_0_1_0)*(phi0_0_0_0 - phi0_0_1_0) + (trapping0_0_0_0 + trapping0_0_m1_0)*(phi0_0_0_0 - phi0_0_m1_0);
    const real_t xi_27 = (U0_0_0_0 - U0_0_1_0)*((phi0_0_1_0*phi0_0_1_0)*(2*phi0_0_1_0 - 3) + xi_9) + (U0_0_0_0 - U0_0_m1_0)*((phi0_0_m1_0*phi0_0_m1_0)*(2*phi0_0_m1_0 - 3) + xi_9);
    const real_t xi_30 = Partition - 1;
    const real_t xi_32 = -12*phi0_0_0_0*rate0_0_0_0*(phi0_0_0_0 - 1)*(U0_0_0_0*xi_30 - 1) + idx2_0*(xi_14 + xi_4) + idx2_1*(xi_20 + xi_27);
    const real_t xi_33 = xi_30*xi_8 - 1;
    ans_ddt_phi[0] = rate0_0_0_0;
    ans_ddt_U[0] = (1.0/2.0)*xi_32*((1.0/xi_33));
}

__kernel void alloy_ddt_phi_ddt_U(
    const real3 inv_dxyz_,
    __global real_t* restrict ddt_phi,
    const long4 ddt_phi_frame_,
    __global real_t* restrict ddt_U,
    const long4 ddt_U_frame_,
    __global const real_t* restrict rate,
    const long4 rate_frame_,
    __global const real_t* restrict phi,
    const long4 phi_frame_,
    __global const real_t* restrict U,
    const long4 U_frame_,
    __global const real_t* restrict trapping,
    const long4 trapping_frame_)
{
    real_t ans_ddt_phi[1];
    real_t ans_ddt_U[1];
    alloy_ddt_phi_ddt_U_point(
        ans_ddt_phi,
        ans_ddt_U,
        stencil_at(rate, rate_frame_, this_point(), inv_dxyz_),
        stencil_at(phi, phi_frame_, this_point(), inv_dxyz_),
        stencil_at(U, U_frame_, this_point(), inv_dxyz_),
        stencil_at(trapping, trapping_frame_, this_point(), inv_dxyz_));
    const long to_ddt_phi = offset_of(ddt_phi_frame_, this_point());
    ddt_phi[to_ddt_phi + 0*COMPONENT] = ans_ddt_phi[0];
    const long to_ddt_U = offset_of(ddt_U_frame_, this_point());
    ddt_U[to_ddt_U + 0*COMPONENT] = ans_ddt_U[0];
}

__kernel void alloy_ddt_phi_ddt_U_step(
    const real3 inv_dxyz_,
    const real_t dt_,
    __global real_t* restrict ddt_phi,
    const long4 ddt_phi_frame_,
    __global real_t* restrict ddt_U,
    const long4 ddt_U_frame_,
    __global const real_t* restrict rate,
    const long4 rate_frame_,
    __global const real_t* restrict phi,
    const long4 phi_frame_,
    __global const real_t* restrict U,
    const long4 U_frame_,
    __global const real_t* restrict trapping,
    const long4 trapping_frame_)
{
    real_t ans_ddt_phi[1];
    real_t ans_ddt_U[1];
    alloy_ddt_phi_ddt_U_point(
        ans_ddt_phi,
        ans_ddt_U,
        stencil_at(rate, rate_frame_, this_point(), inv_dxyz_),
        stencil_at(phi, phi_frame_, this_point(), inv_dxyz_),
        stencil_at(U, U_frame_, this_point(), inv_dxyz_),
        stencil_at(trapping, trapping_frame_, this_point(), inv_dxyz_));
    const long to_ddt_phi = offset_of(ddt_phi_frame_, this_point());
    const long at_phi = offset_of(phi_frame_, this_point());
    ddt_phi[to_ddt_phi + 0*COMPONENT] = phi[at_phi + 0*COMPONENT] + dt_*ans_ddt_phi[0];
    const long to_ddt_U = offset_of(ddt_U_frame_, this_point());
    const long at_U = offset_of(U_frame_, this_point());
    ddt_U[to_ddt_U + 0*COMPONENT] = U[at_U + 0*COMPONENT] + dt_*ans_ddt_U[0];
}
