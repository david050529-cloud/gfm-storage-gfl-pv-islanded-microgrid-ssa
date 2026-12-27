function x0 = mg_init_guess(p)
%MG_INIT_GUESS  由稳态关系反求各状态初值（平启动 φ=0, |v_b|=V0, ws=w0）。
%   平衡点求解 fsolve 的初值；不是严格平衡点。
L = mg_layout(p);
x0 = zeros(L.N,1);
ws = p.ws; w0 = p.w0; V0 = p.Vpk;
Vb = V0*ones(p.NB,1);          % 平启动：所有母线电压同相

% ---- 母线电压初值（公共轴系 dq）----
for z = 1:p.NB
    o = L.b0 + 2*(z-1);
    x0(o+1) = Vb(z);
    x0(o+2) = 0;
end

% ---- GFM ----
for g = 1:p.m
    o = L.off_gfm(g);
    Pf = p.P0(g); Qf = p.Q0(g);
    S  = Pf + 1j*Qf;
    vc = V0 + 0j;
    for it = 1:3
        io = conj(S/(1.5*vc));
        vc = V0 - (p.Rv + 1j*ws*p.Lv)*io;
    end
    io = conj(S/(1.5*vc));
    il = io + 1j*ws*p.Cf*vc;
    vbg = vc - (p.R2 + 1j*ws*p.L2)*io;
    delta = -angle(vbg);                 % 与母线 v_b^c = V0∠0 对齐

    x0(o+L.g.delta) = delta;
    x0(o+L.g.omega) = ws;
    x0(o+L.g.Pf) = Pf;
    x0(o+L.g.Qf) = Qf;
    if p.eps_wh > 0.5, x0(o+L.g.wh) = ws - w0; end
    x0(o+L.g.xvd) = (real(il) - p.gamma_iff*real(io) + p.gamma_cdec*ws*p.Cf*imag(vc))/p.Kivg;
    x0(o+L.g.xvq) = (imag(il) - p.gamma_iff*imag(io) - p.gamma_cdec*ws*p.Cf*real(vc))/p.Kivg;
    vid = real(vc) + p.R1*real(il) - ws*p.L1*imag(il);
    viq = imag(vc) + p.R1*imag(il) + ws*p.L1*real(il);
    x0(o+L.g.xid) = (vid - p.gamma_ff*real(vc) + p.gamma_dec*ws*p.L1*imag(il))/p.Kiig;
    x0(o+L.g.xiq) = (viq - p.gamma_ff*imag(vc) - p.gamma_dec*ws*p.L1*real(il))/p.Kiig;
    x0(o+L.g.iLd) = real(il); x0(o+L.g.iLq) = imag(il);
    x0(o+L.g.vcd) = real(vc); x0(o+L.g.vcq) = imag(vc);
    x0(o+L.g.iod) = real(io); x0(o+L.g.ioq) = imag(io);
    if p.eps_d > 0.5
        x0(o+L.g.xtd) = vid; x0(o+L.g.xtq) = viq;
    end
end

% ---- GFL ----
for j = 1:p.n
    o = L.off_gfl(j);
    vb = V0 + 0j;
    Pp = p.Pp(j); Qp = p.Qp(j);
    io = conj((Pp + 1j*Qp)/(1.5*vb));
    vc = vb + (p.R2 + 1j*ws*p.L2)*io;
    il = io + 1j*ws*p.Cf*vc;
    x0(o+L.p.delta) = 0;
    x0(o+L.p.xipll) = (ws - w0)/p.Ki_pll;
    vid = real(vc) + p.R1*real(il) - ws*p.L1*imag(il);
    viq = imag(vc) + p.R1*imag(il) + ws*p.L1*real(il);
    x0(o+L.p.xid) = (vid - p.gamma_ffp*real(vc) + p.gamma_decp*ws*p.L1*imag(il))/p.Kiip;
    x0(o+L.p.xiq) = (viq - p.gamma_ffp*imag(vc) - p.gamma_decp*ws*p.L1*real(il))/p.Kiip;
    x0(o+L.p.iLd) = real(il); x0(o+L.p.iLq) = imag(il);
    x0(o+L.p.vcd) = real(vc); x0(o+L.p.vcq) = imag(vc);
    x0(o+L.p.iod) = real(io); x0(o+L.p.ioq) = imag(io);
    if p.eps_d > 0.5
        x0(o+L.p.xtd) = vid; x0(o+L.p.xtq) = viq;
    end
    if p.eps_dc > 0.5
        x0(o+L.p.vdc) = p.Vdc_ref;
        x0(o+L.p.xidc) = real(il)/p.Ki_dc;
    end
end

% ---- 线路 ----
for l = 1:p.NL
    o = L.l0 + 2*(l-1);
    Z = p.Rline(l) + 1j*ws*p.Lline(l);
    i = (Vb(p.lf(l)) - Vb(p.lt(l)))/Z;
    x0(o+1) = real(i); x0(o+2) = imag(i);
end

% ---- RL 负荷 ----
for z = 1:p.NB
    o = L.r0 + 2*(z-1);
    Z = p.RL(z) + 1j*ws*p.LL(z);
    i = Vb(z)/Z;
    x0(o+1) = real(i); x0(o+2) = imag(i);
end

% ---- CPL 负荷 ----
kk = 0;
for z = 1:p.NB
    if p.cpl_flag(z) > 0.5
        o = L.c0 + 2*kk;
        i = (p.Pcpl(z) - 1j*p.Qcpl(z))/(1.5*conj(Vb(z)));
        x0(o+1) = real(i); x0(o+2) = imag(i);
        kk = kk + 1;
    end
end
end
