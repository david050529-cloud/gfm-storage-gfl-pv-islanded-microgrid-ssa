function I = ind_prepare()
%IND_PREPARE  独立 Simscape 对照模型（1 GFM + 1 GFL，单母线）的初值与参数。
%   平衡点只用于初始化物理电路电感电流/电容电压与控制器积分器状态；
%   独立模型的动力学完全由 Simscape 物理电路 + 独立控制器函数决定。
p = mg_default_params('base');
[x0, ws, info] = mg_equilibrium(p);
p = info.p;
L = mg_layout(p); nG = p.m*L.Lg;
% ---- GFM ----
thg = x0(L.g.delta);
I.vcg = invpark3(x0(L.g.vcd), x0(L.g.vcq), thg);
I.iLg = invpark3(x0(L.g.iLd), x0(L.g.iLq), thg);
I.iog = invpark3(x0(L.g.iod), x0(L.g.ioq), thg);
I.xg0 = [x0(L.g.delta); x0(L.g.omega); x0(L.g.Pf); x0(L.g.Qf); x0(L.g.wh); ...
         x0(L.g.xvd); x0(L.g.xvq); x0(L.g.xid); x0(L.g.xiq)];
% ---- GFL ----
thp = x0(nG+L.p.delta);
I.vcf = invpark3(x0(nG+L.p.vcd), x0(nG+L.p.vcq), thp);
I.iLf = invpark3(x0(nG+L.p.iLd), x0(nG+L.p.iLq), thp);
I.iof = invpark3(x0(nG+L.p.iod), x0(nG+L.p.ioq), thp);
I.xf0 = [x0(nG+L.p.delta); x0(nG+L.p.xipll); x0(nG+L.p.xid); x0(nG+L.p.xiq)];
% ---- 母线/负荷 ----
I.vbus = invpark3(x0(L.b0+1), x0(L.b0+2), 0);
I.iLoad = invpark3(x0(L.r0+1), x0(L.r0+2), 0);
% 额外 +1% 恒导纳负荷（由受控电流源近似实现）在平衡点的电流幅值
I.g_extra = 0.01 * p.RL(1)/(p.RL(1)^2 + (p.w0*p.LL(1))^2);
I.par_g = [p.w0, p.ws, p.Vpk, p.M, p.D, p.m_droop, p.tau_wh, p.tau_P, p.tau_Q, ...
    p.n_q, p.Rv, p.Lv, p.Kpvg, p.Kivg, p.Kpig, p.Kiig, p.gamma_iff, p.gamma_cdec, ...
    p.gamma_ff, p.gamma_dec, p.L1, p.R1, p.Cf, p.L2, p.R2, p.P0(1), p.Q0(1), p.k_ad];
I.par_f = [p.w0, p.ws, p.Vpk, p.Kp_pll, p.Ki_pll, p.Kpip, p.Kiip, p.gamma_ffp, ...
    p.gamma_decp, p.L1, p.R1, p.Cf, p.L2, p.R2, p.Pp(1), p.Qp(1), p.pv_mode, ...
    p.i_ref_d, p.i_ref_q, p.k_ad];
I.L = L; I.p = p; I.x0 = x0; I.ws = ws; I.info = info;
end

function v = invpark3(vd, vq, th)
c1=cos(th); s1=sin(th);
c2=cos(th-2*pi/3); s2=sin(th-2*pi/3);
c3=cos(th+2*pi/3); s3=sin(th+2*pi/3);
v=[vd*c1-vq*s1; vd*c2-vq*s2; vd*c3-vq*s3];
end
