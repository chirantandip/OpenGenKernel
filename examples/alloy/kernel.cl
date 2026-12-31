//@ option KERNEL_INTERFACE_SOLVE phi, 1e-6
//@ option KERNEL_OPTIMIZE auto
//@ option KERNEL_ORDER 2
//@ halo 2
//@ axes xy
//@ zero
//@ field phi 1 i32
//@ field U 1 i32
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
static inline bool at_interface(const int_stencil_t f_)
{
    real_t sum_ = 0;
    for (int l_ = 0; l_ < 1; ++l_) {
        __global const int* value_ = f_.data + l_*COMPONENT;
        sum_ += change_i32(value_[f_.stride.x], value_[0])*change_i32(value_[f_.stride.x], value_[0])
              + change_i32(value_[-f_.stride.x], value_[0])*change_i32(value_[-f_.stride.x], value_[0])
              + change_i32(value_[f_.stride.y], value_[0])*change_i32(value_[f_.stride.y], value_[0])
              + change_i32(value_[-f_.stride.y], value_[0])*change_i32(value_[-f_.stride.y], value_[0]);
    }
    return sum_ > (real_t)(1e-06)*(real_t)(1e-06);
}

// auto: 844 operations, 14 loads, 1 stores, at most 94 live values
// a (54 operations) is computed at 5 points. A declared field that contains it is computed once.
static inline void alloy_rate_point(
    real_t* ans,
    const int_stencil_t phi,
    const int_stencil_t U)
{
    if (!at_interface(phi)) {        // 53 operations, 2 loads
        const int U0_0_0_0 = U.data[0];
        const int phi0_0_0_0 = phi.data[0];
        const real_t xi_0 = value_i32(phi0_0_0_0);
        const real_t xi_3 = value_i32(U0_0_0_0);
        const real_t xi_4 = 3*xi_0;
        const real_t xi_5 = (1.0/Epsilon);
        const real_t xi_9 = xi_0*(xi_3*(13.532953418221041*xi_0 - 13.532953418221041) + 7.3129325954366298*xi_5) - 3.6564662977183149*xi_5;
        const real_t xi_10 = 3*Cubic - 1;
        const real_t xi_11 = (1.0/xi_10);
        const real_t xi_12 = TimeStep*(xi_11*xi_11)*(xi_5*xi_5);
        const real_t xi_14 = 4.510984472740347*xi_12*(0.81056947099112342*(2*xi_0 - 1)*xi_5 + (xi_0 - 1)*xi_3*xi_4) + fabs((xi_0 + xi_12*xi_9));
        ans[0] = (1.0/4.0)*(xi_14 - xi_4 - fabs((xi_0 + xi_14 - 2)) + 2)*((1.0/TimeStep));
        return;
    }
    const long3 str_phi = phi.stride;
    const real_t idx_0 = phi.inv_dxyz.x;
    const real_t idx_1 = phi.inv_dxyz.y;
    const real_t idx2_0 = phi.inv_dxyz.x*phi.inv_dxyz.x;
    const real_t idx2_1 = phi.inv_dxyz.y*phi.inv_dxyz.y;
    const int U0_0_0_0 = U.data[0];
    const int phi0_m2_0_0 = phi.data[-2*str_phi.x];
    const int phi0_m1_m1_0 = phi.data[-str_phi.x - str_phi.y];
    const int phi0_m1_0_0 = phi.data[-str_phi.x];
    const int phi0_m1_1_0 = phi.data[-str_phi.x + str_phi.y];
    const int phi0_0_m2_0 = phi.data[-2*str_phi.y];
    const int phi0_0_m1_0 = phi.data[-str_phi.y];
    const int phi0_0_0_0 = phi.data[0];
    const int phi0_0_1_0 = phi.data[str_phi.y];
    const int phi0_0_2_0 = phi.data[2*str_phi.y];
    const int phi0_1_m1_0 = phi.data[str_phi.x - str_phi.y];
    const int phi0_1_0_0 = phi.data[str_phi.x];
    const int phi0_1_1_0 = phi.data[str_phi.x + str_phi.y];
    const int phi0_2_0_0 = phi.data[2*str_phi.x];
    const real_t xi_0 = change_i32(phi0_1_1_0, phi0_0_0_0);
    const real_t xi_1 = change_i32(phi0_1_m1_0, phi0_0_0_0);
    const real_t xi_2 = xi_0 - xi_1;
    const real_t xi_3 = (xi_2*xi_2);
    const real_t xi_4 = change_i32(phi0_2_0_0, phi0_0_0_0);
    const real_t xi_5 = (xi_4*xi_4);
    const real_t xi_6 = (idx_0*idx_0);
    const real_t xi_7 = xi_5*xi_6;
    const real_t xi_8 = (idx_1*idx_1);
    const real_t xi_9 = xi_3*xi_8 + xi_7;
    const real_t xi_10 = 4*SmallGradient;
    const real_t xi_11 = xi_10 + xi_9;
    const real_t xi_12 = (1.0/xi_11);
    const real_t xi_13 = ((xi_12*xi_12)*(xi_12*xi_12)*xi_12);
    const real_t xi_14 = 72.175751563845552*xi_13;
    const real_t xi_15 = change_i32(phi0_m1_1_0, phi0_0_0_0);
    const real_t xi_16 = -change_i32(phi0_m1_m1_0, phi0_0_0_0);
    const real_t xi_17 = xi_15 + xi_16;
    const real_t xi_18 = (xi_17*xi_17);
    const real_t xi_19 = change_i32(phi0_m2_0_0, phi0_0_0_0);
    const real_t xi_20 = (xi_19*xi_19);
    const real_t xi_21 = xi_20*xi_6;
    const real_t xi_22 = xi_18*xi_8 + xi_21;
    const real_t xi_23 = xi_10 + xi_22;
    const real_t xi_24 = (1.0/xi_23);
    const real_t xi_25 = ((xi_24*xi_24)*(xi_24*xi_24)*xi_24);
    const real_t xi_26 = 72.175751563845552*xi_25;
    const real_t xi_27 = xi_0 - xi_15;
    const real_t xi_28 = (xi_27*xi_27);
    const real_t xi_29 = change_i32(phi0_0_2_0, phi0_0_0_0);
    const real_t xi_30 = (xi_29*xi_29);
    const real_t xi_31 = xi_30*xi_8;
    const real_t xi_32 = xi_28*xi_6 + xi_31;
    const real_t xi_33 = xi_10 + xi_32;
    const real_t xi_34 = (1.0/xi_33);
    const real_t xi_35 = ((xi_34*xi_34)*(xi_34*xi_34)*xi_34);
    const real_t xi_36 = 72.175751563845552*xi_35;
    const real_t xi_37 = xi_1 + xi_16;
    const real_t xi_38 = (xi_37*xi_37);
    const real_t xi_39 = change_i32(phi0_0_m2_0, phi0_0_0_0);
    const real_t xi_40 = (xi_39*xi_39);
    const real_t xi_41 = xi_40*xi_8;
    const real_t xi_42 = xi_38*xi_6 + xi_41;
    const real_t xi_43 = xi_10 + xi_42;
    const real_t xi_44 = (1.0/xi_43);
    const real_t xi_45 = ((xi_44*xi_44)*(xi_44*xi_44)*xi_44);
    const real_t xi_46 = 72.175751563845552*xi_45;
    const real_t xi_47 = ((xi_2*xi_2)*(xi_2*xi_2));
    const real_t xi_48 = ((xi_4*xi_4*xi_4)*(xi_4*xi_4*xi_4))*xi_47;
    const real_t xi_49 = ((xi_17*xi_17)*(xi_17*xi_17));
    const real_t xi_50 = ((xi_19*xi_19*xi_19)*(xi_19*xi_19*xi_19))*xi_49;
    const real_t xi_51 = (((xi_27*xi_27)*(xi_27*xi_27))*((xi_27*xi_27)*(xi_27*xi_27)))*xi_30;
    const real_t xi_52 = (((xi_37*xi_37)*(xi_37*xi_37))*((xi_37*xi_37)*(xi_37*xi_37)))*xi_40;
    const real_t xi_54 = value_i32(phi0_0_0_0);
    const real_t xi_55 = xi_4 + xi_54;
    const real_t xi_56 = 72.175751563845552*xi_55;
    const real_t xi_58 = xi_13*(72.175751563845552*xi_4 + xi_56);
    const real_t xi_59 = xi_19 + xi_54;
    const real_t xi_60 = 72.175751563845552*xi_59;
    const real_t xi_62 = xi_25*(72.175751563845552*xi_19 + xi_60);
    const real_t xi_63 = xi_29 + xi_54;
    const real_t xi_64 = 72.175751563845552*xi_63;
    const real_t xi_65 = xi_39 + xi_54;
    const real_t xi_66 = 72.175751563845552*xi_65;
    const real_t xi_67 = xi_35*xi_51*xi_64 + xi_45*xi_52*xi_66 + xi_48*xi_58 + xi_50*xi_62 - (xi_14*xi_48 + xi_26*xi_50 + xi_36*xi_51 + xi_46*xi_52)*xi_54;
    const real_t xi_68 = ((xi_2*xi_2*xi_2)*(xi_2*xi_2*xi_2));
    const real_t xi_69 = ((xi_4*xi_4)*(xi_4*xi_4));
    const real_t xi_70 = xi_68*xi_69;
    const real_t xi_71 = ((xi_17*xi_17*xi_17)*(xi_17*xi_17*xi_17));
    const real_t xi_72 = ((xi_19*xi_19)*(xi_19*xi_19));
    const real_t xi_73 = xi_71*xi_72;
    const real_t xi_74 = ((xi_27*xi_27*xi_27)*(xi_27*xi_27*xi_27));
    const real_t xi_75 = ((xi_29*xi_29)*(xi_29*xi_29));
    const real_t xi_76 = xi_74*xi_75;
    const real_t xi_77 = ((xi_37*xi_37*xi_37)*(xi_37*xi_37*xi_37));
    const real_t xi_78 = ((xi_39*xi_39)*(xi_39*xi_39));
    const real_t xi_79 = xi_77*xi_78;
    const real_t xi_82 = xi_35*(72.175751563845552*xi_29 + xi_64);
    const real_t xi_84 = xi_45*(72.175751563845552*xi_39 + xi_66);
    const real_t xi_85 = -xi_54*(xi_14*xi_70 + xi_26*xi_73 + xi_36*xi_76 + xi_46*xi_79) + xi_58*xi_70 + xi_62*xi_73 + xi_76*xi_82 + xi_79*xi_84;
    const real_t xi_86 = 72.175751563845552*((xi_12*xi_12)*(xi_12*xi_12));
    const real_t xi_87 = 72.175751563845552*((xi_24*xi_24)*(xi_24*xi_24));
    const real_t xi_88 = 72.175751563845552*((xi_34*xi_34)*(xi_34*xi_34));
    const real_t xi_89 = 72.175751563845552*((xi_44*xi_44)*(xi_44*xi_44));
    const real_t xi_90 = ((xi_4*xi_4)*(xi_4*xi_4)*xi_4);
    const real_t xi_91 = ((xi_19*xi_19)*(xi_19*xi_19)*xi_19);
    const real_t xi_92 = (xi_29*xi_29*xi_29);
    const real_t xi_93 = (xi_39*xi_39*xi_39);
    const real_t xi_94 = xi_47*xi_86*xi_90 + xi_49*xi_87*xi_91 - xi_6*xi_67 + xi_74*xi_88*xi_92 + xi_77*xi_89*xi_93 - xi_8*xi_85;
    const real_t xi_95 = (((xi_2*xi_2)*(xi_2*xi_2))*((xi_2*xi_2)*(xi_2*xi_2)))*xi_5;
    const real_t xi_96 = (((xi_17*xi_17)*(xi_17*xi_17))*((xi_17*xi_17)*(xi_17*xi_17)))*xi_20;
    const real_t xi_97 = ((xi_27*xi_27)*(xi_27*xi_27));
    const real_t xi_98 = ((xi_29*xi_29*xi_29)*(xi_29*xi_29*xi_29))*xi_97;
    const real_t xi_99 = ((xi_37*xi_37)*(xi_37*xi_37));
    const real_t xi_100 = ((xi_39*xi_39*xi_39)*(xi_39*xi_39*xi_39))*xi_99;
    const real_t xi_102 = xi_100*xi_84 - (xi_100*xi_46 + xi_14*xi_95 + xi_26*xi_96 + xi_36*xi_98)*xi_54 + xi_13*xi_56*xi_95 + xi_25*xi_60*xi_96 + xi_82*xi_98;
    const real_t xi_103 = (xi_4*xi_4*xi_4);
    const real_t xi_104 = (xi_19*xi_19*xi_19);
    const real_t xi_105 = ((xi_29*xi_29)*(xi_29*xi_29)*xi_29);
    const real_t xi_106 = ((xi_39*xi_39)*(xi_39*xi_39)*xi_39);
    const real_t xi_107 = -xi_102*xi_8 + xi_103*xi_68*xi_86 + xi_104*xi_71*xi_87 + xi_105*xi_88*xi_97 + xi_106*xi_89*xi_99;
    const real_t xi_108 = (xi_12*xi_12*xi_12);
    const real_t xi_109 = 54.131813672884164*xi_108;
    const real_t xi_110 = xi_47*xi_5;
    const real_t xi_111 = (xi_24*xi_24*xi_24);
    const real_t xi_112 = 54.131813672884164*xi_111;
    const real_t xi_113 = xi_20*xi_49;
    const real_t xi_114 = (xi_34*xi_34*xi_34);
    const real_t xi_115 = 54.131813672884164*xi_114;
    const real_t xi_116 = xi_30*xi_97;
    const real_t xi_117 = (xi_44*xi_44*xi_44);
    const real_t xi_118 = 54.131813672884164*xi_117;
    const real_t xi_119 = xi_40*xi_99;
    const real_t xi_121 = xi_108*xi_110;
    const real_t xi_122 = xi_111*xi_113;
    const real_t xi_123 = xi_114*xi_116;
    const real_t xi_124 = xi_117*xi_119;
    const real_t xi_125 = 54.131813672884164*xi_55;
    const real_t xi_126 = 54.131813672884164*xi_59;
    const real_t xi_127 = 54.131813672884164*xi_63;
    const real_t xi_128 = 54.131813672884164*xi_65;
    const real_t xi_129 = xi_107*xi_8 - (xi_109*xi_110 + xi_112*xi_113 + xi_115*xi_116 + xi_118*xi_119)*xi_54 + xi_121*xi_125 + xi_122*xi_126 + xi_123*xi_127 + xi_124*xi_128 + xi_6*xi_94;
    const real_t xi_130 = -72.175751563845552*xi_54;
    const real_t xi_133 = pow((real_t)(xi_4), (real_t)(9));
    const real_t xi_134 = pow((real_t)(xi_19), (real_t)(9));
    const real_t xi_135 = (xi_130 + xi_64)*pow((real_t)(xi_27), (real_t)(10))*xi_35 + (xi_130 + xi_66)*pow((real_t)(xi_37), (real_t)(10))*xi_45 + xi_133*xi_14*xi_3 + xi_134*xi_18*xi_26;
    const real_t xi_136 = ((xi_4*xi_4*xi_4)*(xi_4*xi_4*xi_4)*xi_4);
    const real_t xi_137 = ((xi_19*xi_19*xi_19)*(xi_19*xi_19*xi_19)*xi_19);
    const real_t xi_139 = xi_114*xi_74;
    const real_t xi_140 = xi_117*xi_77;
    const real_t xi_141 = xi_3*xi_90;
    const real_t xi_142 = xi_18*xi_91;
    const real_t xi_143 = -54.131813672884164*xi_54;
    const real_t xi_146 = xi_109*xi_141 + xi_112*xi_142 + (-xi_135*xi_6 + xi_136*xi_3*xi_86 + xi_137*xi_18*xi_87)*xi_6 + xi_139*(xi_127 + xi_143) + xi_140*(xi_128 + xi_143);
    const real_t xi_147 = (xi_12*xi_12);
    const real_t xi_148 = xi_103*xi_147*xi_3;
    const real_t xi_149 = (xi_24*xi_24);
    const real_t xi_150 = xi_104*xi_149*xi_18;
    const real_t xi_154 = pow((real_t)(xi_29), (real_t)(9));
    const real_t xi_155 = pow((real_t)(xi_39), (real_t)(9));
    const real_t xi_156 = xi_13*(xi_130 + xi_56)*pow((real_t)(xi_2), (real_t)(10)) + (xi_130 + xi_60)*pow((real_t)(xi_17), (real_t)(10))*xi_25 + xi_154*xi_28*xi_36 + xi_155*xi_38*xi_46;
    const real_t xi_157 = ((xi_29*xi_29*xi_29)*(xi_29*xi_29*xi_29)*xi_29);
    const real_t xi_158 = ((xi_39*xi_39*xi_39)*(xi_39*xi_39*xi_39)*xi_39);
    const real_t xi_160 = xi_108*xi_68;
    const real_t xi_161 = xi_111*xi_71;
    const real_t xi_162 = xi_105*xi_28;
    const real_t xi_163 = xi_106*xi_38;
    const real_t xi_166 = xi_115*xi_162 + xi_118*xi_163 + (-xi_156*xi_8 + xi_157*xi_28*xi_88 + xi_158*xi_38*xi_89)*xi_8 + xi_160*(xi_125 + xi_143) + xi_161*(xi_126 + xi_143);
    const real_t xi_167 = (xi_34*xi_34);
    const real_t xi_168 = xi_167*xi_28*xi_92;
    const real_t xi_169 = (xi_44*xi_44);
    const real_t xi_170 = xi_169*xi_38*xi_93;
    const real_t xi_172 = (-xi_129*xi_8 - xi_146*xi_6 + 54.131813672884164*xi_148 + 54.131813672884164*xi_150)*xi_6 + (-xi_166*xi_8 + 54.131813672884164*xi_168 + 54.131813672884164*xi_170)*xi_8;
    const real_t xi_173 = 18.043937890961388*xi_108;
    const real_t xi_174 = 18.043937890961388*xi_111;
    const real_t xi_175 = 18.043937890961388*xi_114;
    const real_t xi_176 = 18.043937890961388*xi_117;
    const real_t xi_178 = 18.043937890961388*xi_55;
    const real_t xi_179 = 18.043937890961388*xi_59;
    const real_t xi_180 = 18.043937890961388*xi_63;
    const real_t xi_181 = 18.043937890961388*xi_65;
    const real_t xi_182 = xi_121*xi_178 + xi_122*xi_179 + xi_123*xi_180 + xi_124*xi_181 - (xi_110*xi_173 + xi_113*xi_174 + xi_116*xi_175 + xi_119*xi_176)*xi_54;
    const real_t xi_183 = -18.043937890961388*xi_54;
    const real_t xi_187 = 18.043937890961388*xi_148 + 18.043937890961388*xi_150 - xi_182*xi_8 - (xi_139*(xi_180 + xi_183) + xi_140*(xi_181 + xi_183) + xi_141*xi_173 + xi_142*xi_174)*xi_6;
    const real_t xi_191 = 18.043937890961388*xi_168 + 18.043937890961388*xi_170 - (xi_160*(xi_178 + xi_183) + xi_161*(xi_179 + xi_183) + xi_162*xi_175 + xi_163*xi_176)*xi_8;
    const real_t xi_194 = xi_133*xi_86 + xi_134*xi_87 - (xi_14*pow((real_t)(xi_4), (real_t)(11)) + pow((real_t)(xi_19), (real_t)(11))*xi_26)*xi_6;
    const real_t xi_195 = xi_108*xi_136;
    const real_t xi_196 = xi_111*xi_137;
    const real_t xi_198 = xi_147*xi_90;
    const real_t xi_199 = xi_149*xi_91;
    const real_t xi_200 = -(xi_194*xi_6 + 54.131813672884164*xi_195 + 54.131813672884164*xi_196)*xi_6 + 54.131813672884164*xi_198 + 54.131813672884164*xi_199;
    const real_t xi_202 = Cubic*xi_200 - 18.043937890961388*xi_198 - 18.043937890961388*xi_199 + (18.043937890961388*xi_195 + 18.043937890961388*xi_196)*xi_6;
    const real_t xi_203 = ((idx_0*idx_0)*(idx_0*idx_0));
    const real_t xi_206 = xi_154*xi_88 + xi_155*xi_89 - (pow((real_t)(xi_29), (real_t)(11))*xi_36 + pow((real_t)(xi_39), (real_t)(11))*xi_46)*xi_8;
    const real_t xi_207 = xi_114*xi_157;
    const real_t xi_208 = xi_117*xi_158;
    const real_t xi_210 = xi_105*xi_167;
    const real_t xi_211 = xi_106*xi_169;
    const real_t xi_212 = -(xi_206*xi_8 + 54.131813672884164*xi_207 + 54.131813672884164*xi_208)*xi_8 + 54.131813672884164*xi_210 + 54.131813672884164*xi_211;
    const real_t xi_214 = Cubic*xi_212 - 18.043937890961388*xi_210 - 18.043937890961388*xi_211 + (18.043937890961388*xi_207 + 18.043937890961388*xi_208)*xi_8;
    const real_t xi_215 = -((idx_1*idx_1*idx_1)*(idx_1*idx_1*idx_1))*xi_214 + ((-Cubic*xi_172 + xi_187*xi_6 + xi_191*xi_8)*xi_8 - xi_202*xi_203)*xi_6;
    const real_t xi_216 = change_i32(phi0_1_0_0, phi0_0_0_0);
    const real_t xi_217 = change_i32(phi0_m1_0_0, phi0_0_0_0);
    const real_t xi_218 = xi_216 - xi_217;
    const real_t xi_219 = change_i32(phi0_0_1_0, phi0_0_0_0);
    const real_t xi_220 = change_i32(phi0_0_m1_0, phi0_0_0_0);
    const real_t xi_221 = xi_219 - xi_220;
    const real_t xi_222 = xi_10 + (xi_218*xi_218)*xi_6 + (xi_221*xi_221)*xi_8;
    const real_t xi_223 = (1.0/xi_222);
    const real_t xi_224 = 4*(xi_223*xi_223);
    const real_t xi_225 = ((idx_1*idx_1)*(idx_1*idx_1));
    const real_t xi_226 = xi_203*((xi_218*xi_218)*(xi_218*xi_218))*xi_224 + ((xi_221*xi_221)*(xi_221*xi_221))*xi_224*xi_225 - 3;
    const real_t xi_227 = Cubic*xi_226 + 1;
    const real_t xi_228 = (1.0/xi_227);
    const real_t xi_229 = (xi_228*xi_228);
    const real_t xi_230 = 2.2554922363701735*xi_229;
    const real_t xi_231 = xi_225*xi_47;
    const real_t xi_232 = 4*xi_147;
    const real_t xi_234 = Cubic*(xi_203*xi_232*xi_69 + xi_231*xi_232 - 3) + 1;
    const real_t xi_235 = (xi_234*xi_234);
    const real_t xi_236 = xi_230*xi_235;
    const real_t xi_237 = xi_225*xi_49;
    const real_t xi_238 = 4*xi_149;
    const real_t xi_240 = Cubic*(xi_203*xi_238*xi_72 + xi_237*xi_238 - 3) + 1;
    const real_t xi_241 = (xi_240*xi_240);
    const real_t xi_242 = xi_230*xi_241;
    const real_t xi_244 = xi_203*xi_97;
    const real_t xi_245 = 4*xi_167;
    const real_t xi_247 = Cubic*(xi_225*xi_245*xi_75 + xi_244*xi_245 - 3) + 1;
    const real_t xi_248 = (xi_247*xi_247);
    const real_t xi_249 = xi_230*xi_248;
    const real_t xi_250 = xi_203*xi_99;
    const real_t xi_251 = 4*xi_169;
    const real_t xi_253 = Cubic*(xi_225*xi_251*xi_78 + xi_250*xi_251 - 3) + 1;
    const real_t xi_254 = (xi_253*xi_253);
    const real_t xi_255 = xi_230*xi_254;
    const real_t xi_257 = (1.0/Epsilon);
    const real_t xi_258 = (xi_257*xi_257);
    const real_t xi_259 = xi_229*xi_258;
    const real_t xi_261 = xi_257*value_i32(U0_0_0_0);
    const real_t xi_262 = idx2_0*(xi_236 + xi_242 + 4.510984472740347) + idx2_1*(xi_249 + xi_255 + 4.510984472740347) - xi_229*(13.532953418221041*xi_54 - 13.532953418221041)*xi_261 - 7.3129325954366298*xi_259;
    const real_t xi_267 = (xi_236 + 2.2554922363701735)*(xi_216 + xi_54) + (xi_242 + 2.2554922363701735)*(xi_217 + xi_54);
    const real_t xi_272 = (xi_249 + 2.2554922363701735)*(xi_219 + xi_54) + (xi_255 + 2.2554922363701735)*(xi_220 + xi_54);
    const real_t xi_273 = Cubic*xi_215*xi_229 + idx2_0*xi_267 + idx2_1*xi_272 - 3.6564662977183149*xi_259 - xi_262*xi_54;
    const real_t xi_274 = TimeStep*xi_257;
    const real_t xi_282 = xi_147*xi_234*(xi_12*xi_231 - (-xi_12*xi_7 + 1)*xi_7)*(xi_9)*xi_4 + xi_149*xi_19*xi_240*(-xi_21*(-xi_21*xi_24 + 1) + xi_237*xi_24)*(xi_22);
    const real_t xi_289 = xi_167*xi_247*(xi_244*xi_34 - (-xi_31*xi_34 + 1)*xi_31)*(xi_32)*xi_29 + xi_169*xi_253*(xi_250*xi_44 - (-xi_41*xi_44 + 1)*xi_41)*(xi_42)*xi_39;
    const real_t xi_291 = (xi_227*xi_227);
    const real_t xi_300 = -8*Cubic*(xi_282*xi_6 + xi_289*xi_8) + idx2_0*(xi_216*(xi_235 + xi_291) + xi_217*(xi_241 + xi_291)) + idx2_1*(xi_219*(xi_248 + xi_291) + xi_220*(xi_254 + xi_291)) + 1.6211389419822468*xi_258*(2*xi_54 - 1) + 6*xi_261*(xi_54 - 1)*xi_54;
    const real_t xi_301 = xi_230*xi_274*xi_300 + fabs((xi_273*xi_274 + xi_54));
    ans[0] = (1.0/4.0)*(xi_301 - 3*xi_54 - fabs((xi_301 + xi_54 - 2)) + 2)*((1.0/TimeStep));
}

__kernel void alloy_rate(
    const real3 inv_dxyz_,
    __global real_t* restrict rate,
    const long4 rate_frame_,
    __global const int* restrict phi,
    const long4 phi_frame_,
    __global const int* restrict U,
    const long4 U_frame_)
{
    real_t ans[1];
    alloy_rate_point(
        ans,
        int_stencil_at(phi, phi_frame_, this_point(), inv_dxyz_),
        int_stencil_at(U, U_frame_, this_point(), inv_dxyz_));
    const long to_rate = offset_of(rate_frame_, this_point());
    rate[to_rate + 0*COMPONENT] = ans[0];
}

// auto: 67 operations, 7 loads, 1 stores, at most 9 live values
static inline void alloy_trapping_point(
    real_t* ans,
    const int_stencil_t phi,
    const int_stencil_t U,
    const stencil_t rate)
{
    if (!at_interface(phi)) {        // 31 operations, 3 loads
        const int U0_0_0_0 = U.data[0];
        const int phi0_0_0_0 = phi.data[0];
        const real_t rate0_0_0_0 = rate.data[0];
        const real_t xi_0 = value_i32(phi0_0_0_0);
        const real_t xi_1 = xi_0 - 1;
        const real_t xi_2 = 2*xi_0;
        ans[0] = -0.78539816250000005*rate0_0_0_0*Epsilon*(xi_2 + 1)*((Partition - 1)*value_i32(U0_0_0_0) - 1)*(xi_2 - 3)*(rsqrt(SmallGradient))*(3*Cubic - 1)*(sqrt(fabs(xi_0*xi_1))*sqrt(fabs(xi_0*xi_1))*sqrt(fabs(xi_0*xi_1)));
        return;
    }
    const long3 str_phi = phi.stride;
    const real_t idx_0 = phi.inv_dxyz.x;
    const real_t idx_1 = phi.inv_dxyz.y;
    const int U0_0_0_0 = U.data[0];
    const int phi0_m1_0_0 = phi.data[-str_phi.x];
    const int phi0_0_m1_0 = phi.data[-str_phi.y];
    const int phi0_0_0_0 = phi.data[0];
    const int phi0_0_1_0 = phi.data[str_phi.y];
    const int phi0_1_0_0 = phi.data[str_phi.x];
    const real_t rate0_0_0_0 = rate.data[0];
    const real_t xi_0 = change_i32(phi0_1_0_0, phi0_0_0_0) - change_i32(phi0_m1_0_0, phi0_0_0_0);
    const real_t xi_1 = change_i32(phi0_0_1_0, phi0_0_0_0) - change_i32(phi0_0_m1_0, phi0_0_0_0);
    const real_t xi_3 = rsqrt((4*SmallGradient + (idx_0*idx_0)*(xi_0*xi_0) + (idx_1*idx_1)*(xi_1*xi_1)));
    const real_t xi_4 = 4*((xi_3*xi_3)*(xi_3*xi_3));
    const real_t xi_5 = ((idx_0*idx_0)*(idx_0*idx_0))*((xi_0*xi_0)*(xi_0*xi_0))*xi_4 + ((idx_1*idx_1)*(idx_1*idx_1))*((xi_1*xi_1)*(xi_1*xi_1))*xi_4 - 3;
    const real_t xi_7 = value_i32(phi0_0_0_0);
    const real_t xi_8 = xi_7 - 1;
    const real_t xi_9 = 2*xi_7;
    ans[0] = 1.5707963250000001*rate0_0_0_0*Epsilon*(xi_9 + 1)*((Partition - 1)*value_i32(U0_0_0_0) - 1)*(xi_9 - 3)*xi_3*(Cubic*xi_5 + 1)*(sqrt(fabs(xi_7*xi_8))*sqrt(fabs(xi_7*xi_8))*sqrt(fabs(xi_7*xi_8)));
}

__kernel void alloy_trapping(
    const real3 inv_dxyz_,
    __global real_t* restrict trapping,
    const long4 trapping_frame_,
    __global const int* restrict phi,
    const long4 phi_frame_,
    __global const int* restrict U,
    const long4 U_frame_,
    __global const real_t* restrict rate,
    const long4 rate_frame_)
{
    real_t ans[1];
    alloy_trapping_point(
        ans,
        int_stencil_at(phi, phi_frame_, this_point(), inv_dxyz_),
        int_stencil_at(U, U_frame_, this_point(), inv_dxyz_),
        stencil_at(rate, rate_frame_, this_point(), inv_dxyz_));
    const long to_trapping = offset_of(trapping_frame_, this_point());
    trapping[to_trapping + 0*COMPONENT] = ans[0];
}

// auto: 87 operations, 16 loads, 2 stores, at most 13 live values
static inline void alloy_ddt_phi_ddt_U_point(
    real_t* ans_ddt_phi,
    real_t* ans_ddt_U,
    const stencil_t rate,
    const int_stencil_t phi,
    const int_stencil_t U,
    const stencil_t trapping)
{
    if (!at_interface(phi)) {        // 39 operations, 7 loads
        const long3 str_U = U.stride;
        const real_t idx2_0 = rate.inv_dxyz.x*rate.inv_dxyz.x;
        const real_t idx2_1 = rate.inv_dxyz.y*rate.inv_dxyz.y;
        const int U0_m1_0_0 = U.data[-str_U.x];
        const int U0_0_m1_0 = U.data[-str_U.y];
        const int U0_0_0_0 = U.data[0];
        const int U0_0_1_0 = U.data[str_U.y];
        const int U0_1_0_0 = U.data[str_U.x];
        const int phi0_0_0_0 = phi.data[0];
        const real_t rate0_0_0_0 = rate.data[0];
        const real_t xi_2 = idx2_0*(change_i32(U0_1_0_0, U0_0_0_0) + change_i32(U0_m1_0_0, U0_0_0_0)) + idx2_1*(change_i32(U0_0_1_0, U0_0_0_0) + change_i32(U0_0_m1_0, U0_0_0_0));
        const real_t xi_3 = value_i32(phi0_0_0_0);
        const real_t xi_5 = (xi_3*xi_3)*(2*xi_3 - 3);
        const real_t xi_8 = Partition - 1;
        const real_t xi_11 = xi_5*xi_8 - 1;
        ans_ddt_phi[0] = rate0_0_0_0;
        ans_ddt_U[0] = -(6*rate0_0_0_0*xi_3*(xi_3 - 1)*(xi_8*value_i32(U0_0_0_0) - 1) + xi_2*(xi_5 + 1))*((1.0/xi_11));
        return;
    }
    const long3 str_U = U.stride;
    const long3 str_phi = phi.stride;
    const long3 str_trapping = trapping.stride;
    const real_t idx2_0 = rate.inv_dxyz.x*rate.inv_dxyz.x;
    const real_t idx2_1 = rate.inv_dxyz.y*rate.inv_dxyz.y;
    const int U0_m1_0_0 = U.data[-str_U.x];
    const int U0_0_m1_0 = U.data[-str_U.y];
    const int U0_0_0_0 = U.data[0];
    const int U0_0_1_0 = U.data[str_U.y];
    const int U0_1_0_0 = U.data[str_U.x];
    const int phi0_m1_0_0 = phi.data[-str_phi.x];
    const int phi0_0_m1_0 = phi.data[-str_phi.y];
    const int phi0_0_0_0 = phi.data[0];
    const int phi0_0_1_0 = phi.data[str_phi.y];
    const int phi0_1_0_0 = phi.data[str_phi.x];
    const real_t rate0_0_0_0 = rate.data[0];
    const real_t trapping0_m1_0_0 = trapping.data[-str_trapping.x];
    const real_t trapping0_0_m1_0 = trapping.data[-str_trapping.y];
    const real_t trapping0_0_0_0 = trapping.data[0];
    const real_t trapping0_0_1_0 = trapping.data[str_trapping.y];
    const real_t trapping0_1_0_0 = trapping.data[str_trapping.x];
    const real_t xi_2 = change_i32(phi0_1_0_0, phi0_0_0_0);
    const real_t xi_3 = change_i32(phi0_m1_0_0, phi0_0_0_0);
    const real_t xi_5 = value_i32(phi0_0_0_0);
    const real_t xi_6 = xi_2 + xi_5;
    const real_t xi_7 = 2*xi_5 - 3;
    const real_t xi_10 = (xi_5*xi_5)*(xi_7);
    const real_t xi_11 = xi_10 + 2;
    const real_t xi_13 = xi_3 + xi_5;
    const real_t xi_16 = (xi_11 + (xi_6*xi_6)*(2*xi_2 + xi_7))*change_i32(U0_1_0_0, U0_0_0_0) + (xi_11 + (xi_13*xi_13)*(2*xi_3 + xi_7))*change_i32(U0_m1_0_0, U0_0_0_0);
    const real_t xi_17 = xi_16 + ((trapping0_0_0_0 + trapping0_1_0_0)*xi_2 + (trapping0_0_0_0 + trapping0_m1_0_0)*xi_3);
    const real_t xi_20 = change_i32(phi0_0_1_0, phi0_0_0_0);
    const real_t xi_21 = change_i32(phi0_0_m1_0, phi0_0_0_0);
    const real_t xi_23 = xi_20 + xi_5;
    const real_t xi_26 = xi_21 + xi_5;
    const real_t xi_29 = (xi_11 + (xi_23*xi_23)*(2*xi_20 + xi_7))*change_i32(U0_0_1_0, U0_0_0_0) + (xi_11 + (xi_26*xi_26)*(2*xi_21 + xi_7))*change_i32(U0_0_m1_0, U0_0_0_0);
    const real_t xi_30 = ((trapping0_0_0_0 + trapping0_0_1_0)*xi_20 + (trapping0_0_0_0 + trapping0_0_m1_0)*xi_21) + xi_29;
    const real_t xi_32 = Partition - 1;
    const real_t xi_34 = 12*rate0_0_0_0*(xi_5 - 1)*(xi_32*value_i32(U0_0_0_0) - 1)*xi_5 + idx2_0*xi_17 + idx2_1*xi_30;
    const real_t xi_35 = xi_10*xi_32 - 1;
    ans_ddt_phi[0] = rate0_0_0_0;
    ans_ddt_U[0] = -1.0/2.0*xi_34*((1.0/xi_35));
}

__kernel void alloy_ddt_phi_ddt_U(
    const real3 inv_dxyz_,
    __global real_t* restrict ddt_phi,
    const long4 ddt_phi_frame_,
    __global real_t* restrict ddt_U,
    const long4 ddt_U_frame_,
    __global const real_t* restrict rate,
    const long4 rate_frame_,
    __global const int* restrict phi,
    const long4 phi_frame_,
    __global const int* restrict U,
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
        int_stencil_at(phi, phi_frame_, this_point(), inv_dxyz_),
        int_stencil_at(U, U_frame_, this_point(), inv_dxyz_),
        stencil_at(trapping, trapping_frame_, this_point(), inv_dxyz_));
    const long to_ddt_phi = offset_of(ddt_phi_frame_, this_point());
    ddt_phi[to_ddt_phi + 0*COMPONENT] = ans_ddt_phi[0];
    const long to_ddt_U = offset_of(ddt_U_frame_, this_point());
    ddt_U[to_ddt_U + 0*COMPONENT] = ans_ddt_U[0];
}

__kernel void alloy_ddt_phi_ddt_U_step(
    const real3 inv_dxyz_,
    const real_t dt_,
    __global int* restrict ddt_phi,
    const long4 ddt_phi_frame_,
    __global int* restrict ddt_U,
    const long4 ddt_U_frame_,
    __global const real_t* restrict rate,
    const long4 rate_frame_,
    __global const int* restrict phi,
    const long4 phi_frame_,
    __global const int* restrict U,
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
        int_stencil_at(phi, phi_frame_, this_point(), inv_dxyz_),
        int_stencil_at(U, U_frame_, this_point(), inv_dxyz_),
        stencil_at(trapping, trapping_frame_, this_point(), inv_dxyz_));
    const long to_ddt_phi = offset_of(ddt_phi_frame_, this_point());
    const long at_phi = offset_of(phi_frame_, this_point());
    ddt_phi[to_ddt_phi + 0*COMPONENT] = plus_i32(phi[at_phi + 0*COMPONENT], units_i32(dt_*ans_ddt_phi[0]));
    const long to_ddt_U = offset_of(ddt_U_frame_, this_point());
    const long at_U = offset_of(U_frame_, this_point());
    ddt_U[to_ddt_U + 0*COMPONENT] = plus_i32(U[at_U + 0*COMPONENT], units_i32(dt_*ans_ddt_U[0]));
}
