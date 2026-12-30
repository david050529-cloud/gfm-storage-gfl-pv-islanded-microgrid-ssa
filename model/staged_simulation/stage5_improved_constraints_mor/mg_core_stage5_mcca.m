function [dx, y] = mg_core_stage5_mcca(x, t, par, u)
%MG_CORE_STAGE5_MCCA  Stage-5 grid-interface model with MCCA multi-layer adaptive constraints.
%
%   Four coordinated constraint layers added on top of the fixed Stage-5 model:
%     1) Smooth dynamic virtual-impedance current limiting (Bouaoud 2025, Wang 2022)
%     2) Grid-connected low-SOC discharge-budget reserve guard (Yi 2024, Chen 2026)
%     3) Pre-sync coordinated PV overfrequency curtailment (Xu 2026, Zheng 2026)
%     4) Decoupled m_droop feedforward, smoothed w_soc, bounded m_eff,
%        conditional-integration anti-windup PI, and all-GFM sync_ok check.
%
%   Optional extra inputs u (backward-compatible if length >= 9):
%     u(1) load admittance scale, u(2) PV scale, u(3..4) dP0, u(5..7) dPpv,
%     u(8) close request, u(9) pre-sync enable,
%     u(10) grid voltage multiplier (default 1.0, used for grid-sag FRT test).
%
%   Optional MCCA flags appended at end of par (defaults enabled if omitted).

%#codegen

% ---------------- Scalar parameters ----------------
w0       = par(1);
ws       = par(2);
V0       = par(3);
M        = par(4);
D        = par(5);
m_droop  = par(6);
tau_wh   = par(7);
tau_P    = par(8);
tau_Q    = par(9);
n_q      = par(10);
Rv       = par(11);
Lv       = par(12);
Kpvg     = par(13);
Kivg     = par(14);
Kpig     = par(15);
Kiig     = par(16);
g_iff    = par(17);
g_cdec   = par(18);
g_ff     = par(19);
g_dec    = par(20);
L1       = par(21);
R1       = par(22);
Cf       = par(23);
L2       = par(24);
R2       = par(25);
Kppll    = par(26);
Kipll    = par(27);
Kpip     = par(28);
Kiip     = par(29);
g_ffp    = par(30);
g_decp   = par(31);
Td       = par(32);
eps_wh   = par(33);
eps_d    = par(34);
eps_dc   = par(35);
Cdc      = par(36);
Vdc_ref  = par(37);
Kp_dc    = par(38);
Ki_dc    = par(39);
Ploss_dc = par(40);
pv_mode  = par(41);
iref_d   = par(42);
iref_q   = par(43);
% ==== CODEGEN_CONSTANTS_BEGIN ====
m  = par(44);
n  = par(45);
NB = par(46);
NL = par(47);
% ==== CODEGEN_CONSTANTS_END ====

k = 48;
bus_gfm = par(k:k+m-1);          k = k + m;
bus_gfl = par(k:k+n-1);          k = k + n;
P0      = par(k:k+m-1);          k = k + m;
Q0      = par(k:k+m-1);          k = k + m;
Pp      = par(k:k+n-1);          k = k + n;
Qp      = par(k:k+n-1);          k = k + n;
Cb      = par(k:k+NB-1);         k = k + NB;
Rline   = par(k:k+NL-1);         k = k + NL;
Lline   = par(k:k+NL-1);         k = k + NL;
lf      = par(k:k+NL-1);         k = k + NL;
lt      = par(k:k+NL-1);         k = k + NL;
RL      = par(k:k+NB-1);         k = k + NB;
LL      = par(k:k+NB-1);         k = k + NB;
Pcpl    = par(k:k+NB-1);         k = k + NB;
Qcpl    = par(k:k+NB-1);         k = k + NB;
tauL    = par(k:k+NB-1);         k = k + NB;
cplflag = par(k:k+NB-1);

e2_mode = 0; Vdc_e2 = 800; fc_e2 = 1e4;
if numel(par) >= k + NB + 2
    e2_mode = par(k+NB);
    Vdc_e2  = par(k+NB+1);
    fc_e2   = par(k+NB+2);
end
k_ad = 0;
if numel(par) >= k + NB + 3
    k_ad = par(k+NB+3);
end

Sp = 60e3;
soc_mode = 0; k_soc = 1; K_soc_hi = 0; K_soc_lo = 0;
soc_ref = 0.5; soc_hi_mid = 0.85; soc_lo_mid = 0.15; delta_soc = 0.025;
E_eq = 1.5e6; k_curt = 1.25; f_th = 50.20; eps_f = 2*pi*0.02;
soc_init = 0.5*ones(m,1);
Rg = 0.02; Lg_grid = 0.25e-3; tau_sw = 0.01; tau_off = 0.02;
Kp_th = 4.0; Ki_th = 3.0; Kp_v = 0.5; Ki_v = 2.0;
tau_sync = 0.05; tau_rel = 0.5; tau_reset = 0.2;
dw_lim = 2*pi*0.5; dv_lim = 0.1*V0;
Vg = V0; wg_grid = w0; theta_g0 = 0;

% MCCA constraint defaults
vi_en = 1;            % Layer 1: dynamic virtual-impedance current limiter
I_th_pk = 225.0;      % Soft current-limiting onset (~1.10 * I_rated_pk=204.1 A)
eps_I = 10.0;         % Smooth ReLU corner width (A)
K_vi_r = 0.0025;      % Adaptive virtual resistance slope (Ohm/A)
XR_vi = 2.0;          % Fixed Xv/Rv ratio tuned for LV outer-voltage-loop stability
dR_max = 0.15;        % Max added virtual resistance (Ohm, ~0.094 pu @ 100kVA/400V)
soc_guard_en = 1;     % Layer 2: GC low-SOC discharge-budget reserve guard
soc_gc_lo = 0.20;     % GC reserve midpoint
K_gc_lo = 60e3;       % Max GC discharge relief per GFM (W) -> grid supplies deficit
pv_sync_en = 1;       % Layer 3: smooth pre-sync coordinated PV curtailment (driven by filtered domega_sync)
k_curt_sync = 3.2;    % Smooth curtailment gain on negative domega_sync (pu/Hz)
f_th_sync = 50.03;    % Reserved threshold parameter (Hz)

if numel(par) >= k + NB + 4 + 13 + m
    q = k + NB + 4;
    Sp         = par(q);
    soc_mode   = par(q+1);
    k_soc      = par(q+2);
    K_soc_hi   = par(q+3);
    K_soc_lo   = par(q+4);
    soc_ref    = par(q+5);
    soc_hi_mid = par(q+6);
    soc_lo_mid = par(q+7);
    delta_soc  = par(q+8);
    % par(q+9) reserved (legacy P_trans)
    E_eq       = par(q+10);
    k_curt     = par(q+11);
    f_th       = par(q+12);
    eps_f      = par(q+13);
    soc_init   = par(q+14:q+13+m);
    grid0      = q + 14 + m;
    if numel(par) >= grid0 + 15
        Rg       = par(grid0);
        Lg_grid  = par(grid0+1);
        tau_sw   = par(grid0+2);
        tau_off  = par(grid0+3);
        Kp_th    = par(grid0+4);
        Ki_th    = par(grid0+5);
        Kp_v     = par(grid0+6);
        Ki_v     = par(grid0+7);
        tau_sync = par(grid0+8);
        tau_rel  = par(grid0+9);
        tau_reset= par(grid0+10);
        dw_lim   = par(grid0+11);
        dv_lim   = par(grid0+12);
        Vg       = par(grid0+13);
        wg_grid  = par(grid0+14);
        theta_g0 = par(grid0+15);
    end
    mcca0 = grid0 + 16;
    if numel(par) >= mcca0 + 11
        vi_en        = par(mcca0);
        I_th_pk      = par(mcca0+1);
        eps_I        = par(mcca0+2);
        K_vi_r       = par(mcca0+3);
        XR_vi        = par(mcca0+4);
        dR_max       = par(mcca0+5);
        soc_guard_en = par(mcca0+6);
        soc_gc_lo    = par(mcca0+7);
        K_gc_lo      = par(mcca0+8);
        pv_sync_en   = par(mcca0+9);
        k_curt_sync  = par(mcca0+10);
        f_th_sync    = par(mcca0+11);
    end
end

% ---------------- State layout (85 states) ----------------
Lg  = 14 + eps_wh + 2*eps_d;
Lp  = 10 + 2*eps_d + 2*eps_dc;
b0  = m*Lg + n*Lp;
l0  = b0 + 2*NB;
r0  = l0 + 2*NL;
c0  = r0 + 2*NB;
ncpl = sum(cplflag);
nsoc = m * double(soc_mode > 1.5);
s0  = c0 + 2*ncpl;
Nbase = s0 + nsoc;
i_igd = Nbase + 1;
i_igq = Nbase + 2;
i_ksw = Nbase + 3;
i_xth = Nbase + 4;
i_dw  = Nbase + 5;
i_xv  = Nbase + 6;
i_dv  = Nbase + 7;
N   = Nbase + 7;

dx   = zeros(N,1);
injd = zeros(NB,1);
injq = zeros(NB,1);

Pg  = zeros(m,1); Qg = zeros(m,1); wg = zeros(m,1);
Ppv = zeros(n,1); Qpv = zeros(n,1); wpl_arr = zeros(n,1);
Prl_out = zeros(NB,1); Qrl_out = zeros(NB,1);
dRv_arr = zeros(m,1);

% ---- Grid voltage magnitude multiplier (optional u(10) for sag tests) ----
vg_scale = 1.0;
if numel(u) >= 10
    vg_scale = u(10);
end
Vg_eff = Vg * vg_scale;

% ---- Grid interface and pre-synchronization supervisor ----
vb1d = x(b0+1); vb1q = x(b0+2);
theta_g = (wg_grid - ws)*t + theta_g0;
vgd = Vg_eff*cos(theta_g); vgq = Vg_eff*sin(theta_g);
theta_b = atan2(vb1q, vb1d);
e_th = atan2(sin(theta_g - theta_b), cos(theta_g - theta_b));
Vb1 = sqrt(vb1d*vb1d + vb1q*vb1q);
e_v = Vg_eff - Vb1;
ksw = max(min(x(i_ksw), 1), 0);
sync_en = (u(9) > 0.5) && (ksw < 0.5);
igd = x(i_igd); igq = x(i_igq);
xth = x(i_xth); xv = x(i_xv);
domega_sync = max(-dw_lim, min(dw_lim, x(i_dw)));
dV_sync = max(-dv_lim, min(dv_lim, x(i_dv)));
sync_ok = (abs(e_th) < 0.034906585) && (abs(e_v) < 0.02*Vg_eff);
for g_chk = 1:m
    sync_ok = sync_ok && (abs(x((g_chk-1)*Lg + 2) - wg_grid) < 2*pi*0.05);
end
if (u(8) > 0.5) && (ksw > 0.5 || sync_ok)
    sw_cmd = 1;
else
    sw_cmd = 0;
end

% =====================================================================
%  GFM-ESS with MCCA adaptive constraints
% =====================================================================
for g = 1:m
    off = (g-1)*Lg;
    ib  = bus_gfm(g);
    vb  = b0 + 2*(ib-1);
    vgB = off + 4 + eps_wh;

    delta = x(off+1);
    om    = x(off+2);
    Pf    = x(off+3);
    Qf    = x(off+4);
    if eps_wh > 0.5, xwh = x(off+5); else, xwh = 0; end
    xvd = x(vgB+1); xvq = x(vgB+2);
    xid = x(vgB+3); xiq = x(vgB+4);
    iLd = x(vgB+5); iLq = x(vgB+6);
    vcd = x(vgB+7); vcq = x(vgB+8);
    iod = x(vgB+9); ioq = x(vgB+10);

    vbd = x(vb+1); vbq = x(vb+2);
    c = cos(delta); s = sin(delta);
    vbgd =  c*vbd + s*vbq;
    vbgq = -s*vbd + c*vbq;

    pg = 1.5*(vcd*iod + vcq*ioq);
    qg = 1.5*(vcq*iod - vcd*ioq);
    dx(off+3) = (pg - Pf)/tau_P;
    dx(off+4) = (qg - Qf)/tau_Q;

    dx(off+1) = om - ws;
    dw = om - w0;
    if eps_wh > 0.5
        dx(off+5) = (dw - xwh)/tau_wh;
        dtran = dw - xwh;
    else
        dtran = dw;
    end

    % ---- Layer 2 & 4: SOC adaptive droop + GC low-SOC reserve guard ----
    m_eff = m_droop;
    dP0_soc = 0;
    if soc_mode > 0.5
        if soc_mode > 1.5
            socg = max(min(x(s0+g), 1.0), 0.0);
        else
            socg = max(min(soc_init(g), 1.0), 0.0);
        end
        soc_safe = max(socg, 0.02);
        w_soc = 2*pi*0.05;
        w_sign = tanh(dw/w_soc);
        m_eff = m_droop*(soc_safe/soc_ref)^(k_soc*w_sign);
        m_eff = max(0.5*m_droop, min(1.5*m_droop, m_eff));
        s_hi = 0.5*(1 + tanh((soc_safe - soc_hi_mid)/delta_soc));
        s_lo = 0.5*(1 + tanh((soc_lo_mid - soc_safe)/delta_soc));
        dP0_soc = K_soc_hi*s_hi - K_soc_lo*s_lo;
        % Grid-connected low-SOC discharge relief: shift deficit to utility grid
        if soc_guard_en > 0.5
            s_gc = 0.5*(1 + tanh((soc_gc_lo - soc_safe)/0.04));
            dP0_soc = dP0_soc - ksw * K_gc_lo * s_gc;
        end
    end

    Peff = P0(g) + u(2+g) + dP0_soc + domega_sync/m_droop;
    dx(off+2) = (Peff - Pf - dw/m_eff - D*dtran)/M;

    % ---- Layer 1: Smooth dynamic virtual-impedance current limiter ----
    Rv_eff = Rv;
    Lv_eff = Lv;
    if vi_en > 0.5
        Imag = sqrt(iod*iod + ioq*ioq + 1e-6);
        diff_I = Imag - I_th_pk;
        dI = 0.5*(diff_I + sqrt(diff_I*diff_I + eps_I*eps_I)) - 0.5*eps_I;
        if dI < 0, dI = 0; end
        dR_raw = K_vi_r * dI;
        dR_v = dR_max * tanh(dR_raw / max(dR_max, 1e-6));
        Rv_eff = Rv + dR_v;
        Lv_eff = Lv + (XR_vi * dR_v) / w0;
        dRv_arr(g) = dR_v;
    end

    % ---- Q-V droop + adaptive virtual impedance ----
    Vstar = V0 + n_q*(Q0(g) - Qf) + dV_sync;
    vcdv  = Vstar - Rv_eff*iod + om*Lv_eff*ioq;
    vcqv  = -Rv_eff*ioq - om*Lv_eff*iod;
    evd   = vcdv - vcd;
    evq   = vcqv - vcq;
    dx(vgB+1) = evd;
    dx(vgB+2) = evq;

    iLdref = Kpvg*evd + Kivg*xvd + g_iff*iod - g_cdec*om*Cf*vcq;
    iLqref = Kpvg*evq + Kivg*xvq + g_iff*ioq + g_cdec*om*Cf*vcd;
    eid = iLdref - iLd;
    eiq = iLqref - iLq;
    dx(vgB+3) = eid;
    dx(vgB+4) = eiq;

    vid_cmd = Kpig*eid + Kiig*xid + g_ff*vcd - g_dec*om*L1*iLq;
    viq_cmd = Kpig*eiq + Kiig*xiq + g_ff*vcq + g_dec*om*L1*iLd;
    if k_ad ~= 0
        vid_cmd = vid_cmd - k_ad*(iLd - iod);
        viq_cmd = viq_cmd - k_ad*(iLq - ioq);
    end
    if eps_d > 0.5
        xtd = x(vgB+11); xtq = x(vgB+12);
        dx(vgB+11) = (-xtd + vid_cmd)/(Td/2);
        dx(vgB+12) = (-xtq + viq_cmd)/(Td/2);
        vid = 2*xtd - vid_cmd;
        viq = 2*xtq - viq_cmd;
    else
        vid = vid_cmd;
        viq = viq_cmd;
    end
    if e2_mode > 0.5
        [vid, viq] = pwm_sw(vid, viq, ws*t + delta, t, Vdc_e2, fc_e2);
    end

    dx(vgB+5)  = (vid - vcd - R1*iLd + om*L1*iLq)/L1;
    dx(vgB+6)  = (viq - vcq - R1*iLq - om*L1*iLd)/L1;
    dx(vgB+7)  = (iLd - iod + om*Cf*vcq)/Cf;
    dx(vgB+8)  = (iLq - ioq - om*Cf*vcd)/Cf;
    dx(vgB+9)  = (vcd - vbgd - R2*iod + om*L2*ioq)/L2;
    dx(vgB+10) = (vcq - vbgq - R2*ioq - om*L2*iod)/L2;

    iocd = c*iod - s*ioq;
    iocq = s*iod + c*ioq;
    injd(ib) = injd(ib) + iocd;
    injq(ib) = injq(ib) + iocq;

    Pg(g) = pg; Qg(g) = qg; wg(g) = om;
end

if soc_mode > 1.5
    for g = 1:m
        dx(s0+g) = -x((g-1)*Lg + 3)/E_eq;
    end
end

% =====================================================================
%  GFL-PV with FBS + Layer 3 pre-sync coordinated curtailment
% =====================================================================
for j = 1:n
    off = m*Lg + (j-1)*Lp;
    ib  = bus_gfl(j);
    vb  = b0 + 2*(ib-1);

    delta = x(off+1);
    xipll = x(off+2);
    xid   = x(off+3);
    xiq   = x(off+4);
    iLd   = x(off+5); iLq = x(off+6);
    vcd   = x(off+7); vcq = x(off+8);
    iod   = x(off+9); ioq = x(off+10);

    vbd = x(vb+1); vbq = x(vb+2);
    c = cos(delta); s = sin(delta);
    vpd =  c*vbd + s*vbq;
    vpq = -s*vbd + c*vbq;

    dx(off+2) = vpq;
    wpl = w0 + Kppll*vpq + Kipll*xipll;
    dx(off+1) = wpl - ws;

    pp = 1.5*(vcd*iod + vcq*ioq);
    qq = 1.5*(vcq*iod - vcd*ioq);
    Ppv(j) = pp; Qpv(j) = qq; wpl_arr(j) = wpl;

    vpd_safe = max(vpd, 0.25*V0);
    Ppv_eff  = Pp(j)*u(2) + u(2+m+j);
    if soc_mode > 0.5
        if m >= 1, w_fbs = wg(1); else, w_fbs = wpl; end
        uf = w_fbs - 2*pi*f_th;
        sp = eps_f*log(1 + exp(min(uf/eps_f, 40)));
        Pcurt = k_curt*Sp*sp/(2*pi);
        % Layer 3: Smooth pre-sync coordinated PV curtailment driven by filtered domega_sync
        % Zero step at sync_en 0->1 edge (since domega_sync starts at 0 and ramps with tau_sync).
        if pv_sync_en > 0.5 && sync_en
            dw_neg = 0.5*(-domega_sync + sqrt(domega_sync*domega_sync + 0.04*0.04)) - 0.02;
            if dw_neg < 0, dw_neg = 0; end
            Pcurt = Pcurt + k_curt_sync*Sp*dw_neg/(2*pi);
        end
        Praw = Ppv_eff - Pcurt;
        dlt = 1e-3*Sp;
        Ppv_eff = 0.5*(Praw + sqrt(Praw*Praw + dlt*dlt));
    end
    if eps_dc > 0.5
        idc_off = off + 10 + 2*eps_d;
        vdc  = x(idc_off+1);
        xidc = x(idc_off+2);
        edc  = vdc - Vdc_ref;
        dx(idc_off+2) = edc;
        dx(idc_off+1) = (Ppv_eff - pp - Ploss_dc)/(Cdc*vdc);
        iLdref = Kp_dc*edc + Ki_dc*xidc;
        iLqref = -(2/3)*Qp(j)/vpd_safe;
    else
        if pv_mode > 0.5
            iLdref = (2/3)*Ppv_eff/vpd_safe;
            iLqref = -(2/3)*Qp(j)/vpd_safe;
        else
            iLdref = iref_d;
            iLqref = iref_q;
        end
    end

    eid = iLdref - iLd;
    eiq = iLqref - iLq;
    dx(off+3) = eid;
    dx(off+4) = eiq;

    vid_cmd = Kpip*eid + Kiip*xid + g_ffp*vcd - g_decp*wpl*L1*iLq;
    viq_cmd = Kpip*eiq + Kiip*xiq + g_ffp*vcq + g_decp*wpl*L1*iLd;
    if k_ad ~= 0
        vid_cmd = vid_cmd - k_ad*(iLd - iod);
        viq_cmd = viq_cmd - k_ad*(iLq - ioq);
    end
    if eps_d > 0.5
        xtd = x(off+11); xtq = x(off+12);
        dx(off+11) = (-xtd + vid_cmd)/(Td/2);
        dx(off+12) = (-xtq + viq_cmd)/(Td/2);
        vid = 2*xtd - vid_cmd;
        viq = 2*xtq - viq_cmd;
    else
        vid = vid_cmd;
        viq = viq_cmd;
    end
    if e2_mode > 0.5
        [vid, viq] = pwm_sw(vid, viq, ws*t + delta, t, Vdc_e2, fc_e2);
    end

    dx(off+5)  = (vid - vcd - R1*iLd + wpl*L1*iLq)/L1;
    dx(off+6)  = (viq - vcq - R1*iLq - wpl*L1*iLd)/L1;
    dx(off+7)  = (iLd - iod + wpl*Cf*vcq)/Cf;
    dx(off+8)  = (iLq - ioq - wpl*Cf*vcd)/Cf;
    dx(off+9)  = (vcd - vpd - R2*iod + wpl*L2*ioq)/L2;
    dx(off+10) = (vcq - vpq - R2*ioq - wpl*L2*iod)/L2;

    iocd = c*iod - s*ioq;
    iocq = s*iod + c*ioq;
    injd(ib) = injd(ib) + iocd;
    injq(ib) = injq(ib) + iocq;
end

% =====================================================================
%  Network tie lines & RL/CPL loads
% =====================================================================
for l = 1:NL
    off = l0 + 2*(l-1);
    a = lf(l); b = lt(l);
    va = b0 + 2*(a-1); vb = b0 + 2*(b-1);
    ild = x(off+1); ilq = x(off+2);
    dx(off+1) = (x(va+1) - x(vb+1) - Rline(l)*ild + ws*Lline(l)*ilq)/Lline(l);
    dx(off+2) = (x(va+2) - x(vb+2) - Rline(l)*ilq - ws*Lline(l)*ild)/Lline(l);
    injd(a) = injd(a) - ild;  injq(a) = injq(a) - ilq;
    injd(b) = injd(b) + ild;  injq(b) = injq(b) + ilq;
end

lscale = max(u(1), 1e-3);
for z = 1:NB
    off = r0 + 2*(z-1);
    vz  = b0 + 2*(z-1);
    vbd = x(vz+1); vbq = x(vz+2);
    ild = x(off+1); ilq = x(off+2);
    Rz  = RL(z)/lscale; Lz = LL(z)/lscale;
    dx(off+1) = (vbd - Rz*ild + ws*Lz*ilq)/Lz;
    dx(off+2) = (vbq - Rz*ilq - ws*Lz*ild)/Lz;
    injd(z) = injd(z) - ild;
    injq(z) = injq(z) - ilq;
    Prl_out(z) = 1.5*(vbd*ild + vbq*ilq);
    Qrl_out(z) = 1.5*(vbq*ild - vbd*ilq);
end

cplcount = 0;
for z = 1:NB
    if cplflag(z) > 0.5
        off = c0 + 2*cplcount;
        vz  = b0 + 2*(z-1);
        vbd = x(vz+1); vbq = x(vz+2);
        ild = x(off+1); ilq = x(off+2);
        vmag2 = max(vbd*vbd + vbq*vbq, (0.05*V0)^2);
        Pd = Pcpl(z)*u(1); Qd = Qcpl(z)*u(1);
        icd = (Pd*vbd + Qd*vbq)/(1.5*vmag2);
        icq = (Pd*vbq - Qd*vbd)/(1.5*vmag2);
        dx(off+1) = (icd - ild)/tauL(z);
        dx(off+2) = (icq - ilq)/tauL(z);
        injd(z) = injd(z) - ild;
        injq(z) = injq(z) - ilq;
        cplcount = cplcount + 1;
    end
end

i_grid_d = ksw*igd;
i_grid_q = ksw*igq;
injd(1) = injd(1) - i_grid_d;
injq(1) = injq(1) - i_grid_q;

for z = 1:NB
    vz  = b0 + 2*(z-1);
    vbd = x(vz+1); vbq = x(vz+2);
    dx(vz+1) = (injd(z) + ws*Cb(z)*vbq)/Cb(z);
    dx(vz+2) = (injq(z) - ws*Cb(z)*vbd)/Cb(z);
end

% ---- Grid interface states, STS and pre-sync PI with anti-windup ----
dx(i_ksw) = (sw_cmd - ksw)/tau_sw;
dx(i_igd) = ksw*(vb1d - vgd - Rg*igd + ws*Lg_grid*igq)/Lg_grid - (1-ksw)*igd/tau_off;
dx(i_igq) = ksw*(vb1q - vgq - Rg*igq - ws*Lg_grid*igd)/Lg_grid - (1-ksw)*igq/tau_off;
if sync_en
    raw_dw_unsat = Kp_th*e_th + Ki_th*xth;
    raw_dv_unsat = Kp_v*e_v + Ki_v*xv;
    if (raw_dw_unsat >= dw_lim && e_th > 0) || (raw_dw_unsat <= -dw_lim && e_th < 0)
        dx(i_xth) = 0;
    else
        dx(i_xth) = e_th;
    end
    if (raw_dv_unsat >= dv_lim && e_v > 0) || (raw_dv_unsat <= -dv_lim && e_v < 0)
        dx(i_xv) = 0;
    else
        dx(i_xv) = e_v;
    end
    raw_dw = raw_dw_unsat;
    raw_dv = raw_dv_unsat;
else
    dx(i_xth) = -xth/tau_reset;
    dx(i_xv)  = -xv/tau_reset;
    raw_dw = 0;
    raw_dv = 0;
end
raw_dw = max(-dw_lim, min(dw_lim, raw_dw));
raw_dv = max(-dv_lim, min(dv_lim, raw_dv));
if sync_en
    dx(i_dw) = (raw_dw - domega_sync)/tau_sync;
    dx(i_dv) = (raw_dv - dV_sync)/tau_sync;
else
    dx(i_dw) = (0 - domega_sync)/tau_rel;
    dx(i_dv) = (0 - dV_sync)/tau_rel;
end

Vbus = zeros(NB,1);
fbus = zeros(NB,1);
for z = 1:NB
    vz  = b0 + 2*(z-1);
    vbd = x(vz+1); vbq = x(vz+2);
    vmag2 = max(vbd*vbd + vbq*vbq, 1e-9);
    Vbus(z) = sqrt(vmag2);
    wb = ws + (vbd*dx(vz+2) - vbq*dx(vz+1))/vmag2;
    fbus(z) = wb/(2*pi);
end

Pcc = 1.5*(vb1d*i_grid_d + vb1q*i_grid_q);
Qcc = 1.5*(vb1q*i_grid_d - vb1d*i_grid_q);
y = [Pg; Qg; wg; Ppv; Qpv; wpl_arr; Vbus; fbus; Prl_out; Qrl_out; ...
     Pcc; Qcc; i_grid_d; i_grid_q; Vb1; Vg_eff; e_th; e_v; ksw; domega_sync; dV_sync; ...
     double(sync_ok); sw_cmd];
end

function [vd, vq] = pwm_sw(vdref, vqref, theta, t, Vdc, fc)
c = cos(theta); s = sin(theta);
va_ref = vdref*c - vqref*s;
vb_ref = vdref*cos(theta-2*pi/3) - vqref*sin(theta-2*pi/3);
vc_ref = vdref*cos(theta+2*pi/3) - vqref*sin(theta+2*pi/3);
ph = fc*t - floor(fc*t);
tri = 4*abs(ph-0.5) - 1;
h = Vdc/2;
sa = 2*(va_ref > h*tri) - 1;
sb = 2*(vb_ref > h*tri) - 1;
sc = 2*(vc_ref > h*tri) - 1;
v0 = (sa + sb + sc)/3;
van = h*(sa - v0); vbn = h*(sb - v0); vcn = h*(sc - v0);
vd = (2/3)*(van*cos(theta) + vbn*cos(theta-2*pi/3) + vcn*cos(theta+2*pi/3));
vq = (2/3)*(-van*sin(theta) - vbn*sin(theta-2*pi/3) - vcn*sin(theta+2*pi/3));
end
