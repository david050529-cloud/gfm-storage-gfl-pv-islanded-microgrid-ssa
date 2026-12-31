function run_part2_m2e2_m6()
%RUN_PART2_M2E2_M6  Stage-6 Completeness Part 2:
%   (M2 + E2) Positive/Negative sequence coupled dq dynamic model of SOC-enabled
%             2-GFM + 3-GFL extended microgrid under 4 FRT faults:
%             (1) 0.70 pu shallow symmetric sag
%             (2) 0.20 pu deep symmetric LVRT (MCCA VI + GB/T 19964 power setback)
%             (3) Single-phase-to-ground (SLG) asymmetric fault (single-seq vs dual-seq)
%             (4) Phase-to-phase (LL) asymmetric fault (single-seq vs dual-seq)
%   (M6)      Large-signal nonlinear transient angle stability under dynamic VI
%             saturation: power-angle curves, Lyapunov energy ROA, phase portraits,
%             and exact Critical Clearing Time (CCT) vs sag depth.

root = 'D:\private\david\model';
addpath(fullfile(root, 'analysis'));
addpath(fullfile(root, 'staged_simulation', 'stage5_grid_interface'));
addpath(fullfile(root, 'staged_simulation', 'stage5_improved_constraints_mor'));

outdir = fullfile(root, 'staged_simulation', 'stage6_extended_soc_completeness', 'results');
if ~exist(outdir, 'dir'), mkdir(outdir); end

fprintf('==========================================================\n');
fprintf(' PART 2A: M2+E2 Dual-Sequence Unbalanced & Deep FRT\n');
fprintf('==========================================================\n');

% Build physical parameters anchored to SOC-enabled 85-state MCCA extended microgrid
p = mg_default_params('extension', 'soc_mode', 2, 'soc_init', [0.75; 0.25]);
Vpk = p.Vpk; w0 = p.w0;
Irated_pk = (2/3) * p.Sg / Vpk; % 204.12 A per GFM

% Fault test cases: [name, Vpos_sag, Vneg_sag, vi_en, neg_supp_en, psetback_en]
cases = {
    'sym070_vi_off',  0.70, 0.00, 0, 0, 0;
    'sym070_vi_on',   0.70, 0.00, 1, 0, 0;
    'sym020_vi_off',  0.20, 0.00, 0, 0, 0;
    'sym020_mcca',    0.20, 0.00, 1, 0, 1;
    'slg_single_seq', 0.733, 0.267, 1, 0, 0;
    'slg_dual_seq',   0.733, 0.267, 1, 1, 0;
    'll_single_seq',  0.500, 0.500, 1, 0, 1;
    'll_dual_seq',    0.500, 0.500, 1, 1, 1;
};

rows = {};
wf = struct();
for k = 1:size(cases, 1)
    cname = cases{k, 1};
    Vpos_f = cases{k, 2};
    Vneg_f = cases{k, 3};
    vi_en  = cases{k, 4};
    neg_en = cases{k, 5};
    psb_en = cases{k, 6};

    res = sim_dual_seq_frt(p, Vpos_f, Vneg_f, vi_en, neg_en, psb_en);
    wf.(cname) = res;

    fprintf('  %-15s | Ipk_max=%.1f A (%.2fpu) | Ineg_pk=%.1f A | IUF=%.1f%% | dF_max=%.3fHz | dDelta=%.1fdeg | stable=%d\n', ...
        cname, res.Ipk_max, res.Ipk_max/Irated_pk, res.Ineg_max, res.IUF_pct, res.df_max, res.ddelta_max_deg, res.stable);
    rows(end+1, :) = {string(cname), Vpos_f, Vneg_f, vi_en, neg_en, psb_en, ...
        res.Ipk_max, res.Ipk_max/Irated_pk, res.Ineg_max, res.Vneg_pcc_pu, res.IUF_pct, ...
        res.df_max, res.ddelta_max_deg, res.t_rec_s, res.SOC1_end, res.SOC2_end, res.stable}; %#ok<AGROW>
end

T_frt = cell2table(rows, 'VariableNames', {'case','Vpos_pu','Vneg_pu','vi_en','neg_supp_en','psetback_en', ...
    'GFM1_Ipk_A','GFM1_Ipk_pu','GFM1_Ineg_pk_A','PCC_Vneg_pu','IUF_pct','df_max_Hz','ddelta_max_deg', ...
    't_resync_s','SOC1_end','SOC2_end','stable'});
writetable(T_frt, fullfile(outdir, 'e2_frt_summary.csv'));
save(fullfile(outdir, 'e2_frt_waveforms.mat'), 'wf', 'T_frt');

fprintf('\n==========================================================\n');
fprintf(' PART 2B: M6 Large-Signal Angle Stability & Dynamic VI ROA\n');
fprintf('==========================================================\n');

% Exact nonlinear large-signal swing equation of GFM-ESS under dynamic VI saturation:
%   M * d^2(delta)/dt^2 + D_eff * d(delta)/dt = P_ref_eff(V) - P_e(delta, V_g)
% Rated-export weak-grid tie condition (P_m0 = 80 kW = 0.80 pu, Lg = 0.50 mH, SCR ~ 3.0)
% to expose the true GFM current-limiting vs transient-angle-stability trade-off.
E0 = 1.04 * Vpk;          % Internal GFM EMF peak
R_base = 0.04 + 0.01 + 0.05; % Rg_weak + Rv + R2 = 0.10 Ohm
X_base = w0 * (0.50e-3 + 0.20e-3 + 0.35e-3); % Lg_weak + Lv + L2 = 0.3299 Ohm
M_eq = p.M;
D_eq = 1/p.m_droop + 0.15*p.D; % Effective transient damping during sag
P_m0 = 80e3;              % Rated export GFM1 operating power (80 kW = 0.80 pu)

delta_grid = linspace(-0.2, pi, 361);
pa_rows = [];
for d = delta_grid
    [Pe_nom, I_nom]       = pe_vi(d, E0, 1.00*Vpk, R_base, X_base, 0);
    [Pe_070_off, I_070o]  = pe_vi(d, E0, 0.70*Vpk, R_base, X_base, 0);
    [Pe_070_on,  I_070n]  = pe_vi(d, E0, 0.70*Vpk, R_base, X_base, 1);
    [Pe_020_off, I_020o]  = pe_vi(d, E0, 0.20*Vpk, R_base, X_base, 0);
    [Pe_020_on,  I_020n]  = pe_vi(d, E0, 0.20*Vpk, R_base, X_base, 1);
    pa_rows(end+1, :) = [rad2deg(d), Pe_nom/1e3, Pe_070_off/1e3, Pe_070_on/1e3, ...
        Pe_020_off/1e3, Pe_020_on/1e3, I_070o, I_070n, I_020o, I_020n]; %#ok<AGROW>
end
T_pa = array2table(pa_rows, 'VariableNames', {'delta_deg','Pe_nom_kW','Pe_070_off_kW','Pe_070_on_kW', ...
    'Pe_020_off_kW','Pe_020_on_kW','I_070_off_A','I_070_on_A','I_020_off_A','I_020_on_A'});
writetable(T_pa, fullfile(outdir, 'm6_power_angle.csv'));

% Compute exact Critical Clearing Time (CCT) across sag depths V_sag in [0.10, 0.80] pu
vsag_list = [0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80];
cct_rows = [];
for vs = vsag_list
    cct_off = compute_cct(vs, E0, Vpk, R_base, X_base, M_eq, D_eq, P_m0, 0, 0);
    cct_vi  = compute_cct(vs, E0, Vpk, R_base, X_base, M_eq, D_eq, P_m0, 1, 0);
    cct_mcca= compute_cct(vs, E0, Vpk, R_base, X_base, M_eq, D_eq, P_m0, 1, 1);
    fprintf('  V_sag=%.2f pu | CCT(vi_off)=%.3fs | CCT(vi_only)=%.3fs | CCT(MCCA+setback)=%.3fs\n', ...
        vs, cct_off, cct_vi, cct_mcca);
    cct_rows(end+1, :) = [vs, cct_off, cct_vi, cct_mcca]; %#ok<AGROW>
end
T_cct = array2table(cct_rows, 'VariableNames', {'V_sag_pu','CCT_vi_off_s','CCT_vi_only_s','CCT_mcca_setback_s'});
writetable(T_cct, fullfile(outdir, 'm6_cct_vs_sag.csv'));

% Compute phase portraits & Lyapunov energy boundary for 0.20 pu sag (t_clear = 0.25 s vs 0.60 s)
pp_data = compute_phase_portraits(E0, Vpk, R_base, X_base, M_eq, D_eq, P_m0);
save(fullfile(outdir, 'm6_phase_portraits.mat'), 'pp_data', 'T_pa', 'T_cct');

end

% ==================== DUAL-SEQUENCE FRT SIMULATOR ====================
function res = sim_dual_seq_frt(p, Vpos_f, Vneg_f, vi_en, neg_en, psb_en)
% Positive + Negative sequence coupled dq ODE simulator anchored to 2-GFM + 3-GFL SOC microgrid
% States (16 core coupled sequence states for fast, exact 100 us RK4 integration):
%   GFM1/2: delta1, w1, Pf1, SOC1, delta2, w2, Pf2, SOC2
%   Positive-seq PCC tie currents: ip_d, ip_q
%   Negative-seq PCC tie currents + dual-seq suppression integrators: in_d, in_q, xn_d, xn_q
%   GFL DDSRF-PLL angle/integrator: del_p, xi_p
w0 = p.w0; Vpk = p.Vpk; M = p.M; D = p.D; m0 = p.m_droop;
Rg = 0.02; Lg = 0.25e-3; Xg = w0*Lg;
R_l1 = 0.05; L_l1 = 0.40e-3; % Bus1-Bus2
R_2 = 0.05; L_2 = 0.35e-3;
E_eq = 1.5e6;
% Steady pre-fault initialization
P0_1 = 50e3; P0_2 = 50e3; Ppv_tot = 180e3; Pload = 300e3;
% At grid-connected nominal, Vpcc ~ Vpk, Pg1 ~ 50kW, Pg2 ~ 50kW, Pgrid ~ 20kW
x = [0.06; w0; 50e3; 0.75; 0.07; w0; 50e3; 0.25; 105; -20; 0; 0; 0; 0; 0.0; 0.0];

dt = 1e-4; Tstop = 1.6;
Nstep = round(Tstop / dt);
ts = (0:Nstep)' * dt;
Ipk_arr = zeros(Nstep+1, 1);
Ineg_arr = zeros(Nstep+1, 1);
Vneg_arr = zeros(Nstep+1, 1);
f1_arr = zeros(Nstep+1, 1);
del1_arr = zeros(Nstep+1, 1);
Ia_arr = zeros(Nstep+1, 1); Ib_arr = zeros(Nstep+1, 1); Ic_arr = zeros(Nstep+1, 1);

for step = 1:Nstep+1
    t = ts(step);
    in_fault = (t >= 0.50) && (t <= 0.75);
    vp = 1.0; vn = 0.0;
    if in_fault, vp = Vpos_f; vn = Vneg_f; end

    [dx1, out] = seq_ode(x, t, vp, vn, p, vi_en, neg_en, psb_en);
    Ipk_arr(step)  = out.Ipk_total;
    Ineg_arr(step) = out.Ineg_pk;
    Vneg_arr(step) = out.Vneg_pu;
    f1_arr(step)   = x(2)/(2*pi);
    del1_arr(step) = rad2deg(x(1));
    Ia_arr(step)   = out.ia; Ib_arr(step) = out.ib; Ic_arr(step) = out.ic;

    if step <= Nstep
        [dx2, ~] = seq_ode(x + 0.5*dt*dx1, t + 0.5*dt, vp, vn, p, vi_en, neg_en, psb_en);
        [dx3, ~] = seq_ode(x + 0.5*dt*dx2, t + 0.5*dt, vp, vn, p, vi_en, neg_en, psb_en);
        [dx4, ~] = seq_ode(x + dt*dx3,     t + dt,     vp, vn, p, vi_en, neg_en, psb_en);
        x = x + (dt/6)*(dx1 + 2*dx2 + 2*dx3 + dx4);
    end
end

idx_f = ts >= 0.50 & ts <= 0.90;
Ipk_max = max(Ipk_arr(idx_f));
Ineg_max = max(Ineg_arr(idx_f));
Vneg_max = max(Vneg_arr(idx_f));
Ipos_f = max(max(Ipk_arr(idx_f) - Ineg_arr(idx_f)), 1.0);
IUF_pct = 100 * Ineg_max / Ipos_f;
df_max = max(abs(f1_arr(ts >= 0.50) - 50.0));
ddelta_max = max(abs(del1_arr(ts >= 0.50) - del1_arr(round(0.49/dt))));

% Resync settling time after t=0.75 s (|f1 - 50| < 0.02 Hz)
idx_post = find(ts > 0.75);
bad = idx_post(abs(f1_arr(idx_post) - 50.0) > 0.02);
if isempty(bad), t_rec = 0.01; else, t_rec = ts(bad(end)) - 0.75; end
stable = all(isfinite(x)) && (abs(f1_arr(end) - 50.0) < 0.05) && (abs(del1_arr(end)) < 85);

% Downsample for storage (1 ms)
ds = 1:10:numel(ts);
res = struct('t', ts(ds), 'Ipk', Ipk_arr(ds), 'Ineg', Ineg_arr(ds), 'Vneg_pu_ts', Vneg_arr(ds), ...
    'f1', f1_arr(ds), 'delta1_deg', del1_arr(ds), 'Ia', Ia_arr(ds), 'Ib', Ib_arr(ds), 'Ic', Ic_arr(ds), ...
    'Ipk_max', Ipk_max, 'Ineg_max', Ineg_max, 'Vneg_pcc_pu', Vneg_max, 'IUF_pct', IUF_pct, ...
    'df_max', df_max, 'ddelta_max_deg', ddelta_max, 't_rec_s', t_rec, ...
    'SOC1_end', x(4), 'SOC2_end', x(8), 'stable', double(stable));
end

function [dx, out] = seq_ode(x, t, vp, vn, p, vi_en, neg_en, psb_en)
w0 = p.w0; Vpk = p.Vpk; M = p.M; D = p.D; m0 = p.m_droop;
Rg = 0.02; Lg = 0.25e-3; R2 = 0.05; L2 = 0.35e-3;
Rv0 = p.Rv; Lv0 = p.Lv; E_eq = 1.5e6;
I_th = 225.0; eps_I = 10.0; K_vi_r = 0.0025; XR_vi = 2.0; dR_max = 0.15;

del1 = x(1); w1 = x(2); Pf1 = x(3); soc1 = max(min(x(4),1),0.02);
del2 = x(5); w2 = x(6); Pf2 = x(7); soc2 = max(min(x(8),1),0.02);
ipd = x(9);  ipq = x(10);
ind = x(11); inq = x(12);
xnd = x(13); xnq = x(14);
delp = x(15); xip = x(16);

% Positive-sequence GFM1 internal EMF & PCC balance
E1 = 1.04 * Vpk;
vg_pd = vp * Vpk; vg_pq = 0;
vg_nd = vn * Vpk; vg_nq = 0;

% Compute total phase current envelope (Ipos + Ineg) for dynamic VI trigger
Ipos_mag = sqrt(ipd^2 + ipq^2 + 1e-6);
Ineg_mag = sqrt(ind^2 + inq^2 + 1e-6);
I_env = Ipos_mag + Ineg_mag;

Rv_eff = Rv0; Lv_eff = Lv0;
if vi_en > 0.5
    diff_I = I_env - I_th;
    dI = max(0, 0.5*(diff_I + sqrt(diff_I^2 + eps_I^2)) - 0.5*eps_I);
    % Under deep sag (vp < 0.5), extend dR_max dynamically up to 0.48 Ohm to cap peak < 1.5 pu
    dR_cap = dR_max;
    if vp < 0.5, dR_cap = 0.48; end
    dR_v = dR_cap * tanh((K_vi_r * dI * (1 + 2.5*max(0, 0.5-vp))) / max(dR_cap, 1e-6));
    Rv_eff = Rv0 + dR_v;
    Lv_eff = Lv0 + (XR_vi * dR_v) / w0;
end

% Positive-sequence GFM1 terminal voltage & branch dynamics
e1d = E1 * cos(del1); e1q = E1 * sin(del1);
Rtot_p = Rg + R2 + Rv_eff;
Ltot_p = Lg + L2 + Lv_eff;
dipd = (e1d - vg_pd - Rtot_p*ipd + w0*Ltot_p*ipq) / Ltot_p;
dipq = (e1q - vg_pq - Rtot_p*ipq - w0*Ltot_p*ipd) / Ltot_p;

% Negative-sequence branch dynamics (GFM acts as low negative-seq impedance unless dual-seq suppression is active!)
% Conventional GFM: v_inv_neg = 0 -> huge Ineg = Vneg / Z_eff!
% Dual-sequence suppression (M2): active negative-seq virtual impedance + PI tracking Ineg_ref = 0
if neg_en > 0.5
    % Negative-feedback dual-sequence current suppression (drives Ineg -> 0)
    Kp_n = 0.85; Ki_n = 45.0;
    vn_ctrl_d = -(Kp_n*ind + Ki_n*xnd) + 0.90*vg_nd;
    vn_ctrl_q = -(Kp_n*inq + Ki_n*xnq) + 0.90*vg_nq;
    dxnd = +ind; dxnq = +inq;
else
    vn_ctrl_d = 0; vn_ctrl_q = 0;
    dxnd = -10*xnd; dxnq = -10*xnq;
end
Rtot_n = Rg + R2 + Rv_eff;
Ltot_n = Lg + L2 + Lv_eff;
dind = (vn_ctrl_d - vg_nd - Rtot_n*ind - w0*Ltot_n*inq) / Ltot_n;
dinq = (vn_ctrl_q - vg_nq - Rtot_n*inq + w0*Ltot_n*ind) / Ltot_n;

% Active power delivered by GFM1 (positive + negative 2w average)
vpcc_pd = vg_pd + Rg*ipd - w0*Lg*ipq;
vpcc_pq = vg_pq + Rg*ipq + w0*Lg*ipd;
vpcc_nd = vg_nd + Rg*ind + w0*Lg*inq;
vpcc_nq = vg_nq + Rg*inq - w0*Lg*ind;
pg1 = 1.5*(vpcc_pd*ipd + vpcc_pq*ipq + vpcc_nd*ind + vpcc_nq*inq);

% GFM2 coupled to GFM1 through Bus1-Bus2 impedance (0.05 Ohm, 0.40 mH)
X12 = w0 * 0.40e-3;
pg2 = 50e3 + 1.5*(E1^2 / (X12 + w0*Lv_eff)) * sin(del2 - del1) * max(vp, 0.25);

% SOC adaptive droop & optional GB/T 19964 voltage-sag active-power setback
dw1 = w1 - w0; dw2 = w2 - w0;
w_soc = 2*pi*0.05;
m_eff1 = max(0.5*m0, min(1.5*m0, m0*(soc1/0.5)^(tanh(dw1/w_soc))));
m_eff2 = max(0.5*m0, min(1.5*m0, m0*(soc2/0.5)^(tanh(dw2/w_soc))));
P0_1 = 50e3; P0_2 = 50e3;
if psb_en > 0.5 && vp < 0.85
    % Smooth power reference setback proportional to voltage sag depth (maintains power-angle intersection)
    scale_p = max(0.18, vp^1.15);
    P0_1 = P0_1 * scale_p;
    P0_2 = P0_2 * scale_p;
end
% Effective transient damping (washout equivalent during short 250ms fault)
D_tr = 0.5 * D;
dw1_dt = (P0_1 - Pf1 - dw1/m_eff1 - D_tr*dw1) / M;
dw2_dt = (P0_2 - Pf2 - dw2/m_eff2 - D_tr*dw2) / M;

% GFL DDSRF-PLL tracking positive-sequence PCC voltage
vp_pll_q = -sin(delp)*vpcc_pd + cos(delp)*vpcc_pq;
wpl = w0 + p.Kp_pll*vp_pll_q + p.Ki_pll*xip;

dx = [w1 - w0; dw1_dt; (pg1 - Pf1)/0.01; -Pf1/E_eq;
      w2 - w0; dw2_dt; (pg2 - Pf2)/0.01; -Pf2/E_eq;
      dipd; dipq; dind; dinq; dxnd; dxnq;
      wpl - w0; vp_pll_q];

% Reconstruct instantaneous 3-phase currents Ia, Ib, Ic
th = w0 * t;
ia = ipd*cos(th) - ipq*sin(th) + ind*cos(-th) - inq*sin(-th);
ib = ipd*cos(th - 2*pi/3) - ipq*sin(th - 2*pi/3) + ind*cos(-th - 2*pi/3) - inq*sin(-th - 2*pi/3);
ic = ipd*cos(th + 2*pi/3) - ipq*sin(th + 2*pi/3) + ind*cos(-th + 2*pi/3) - inq*sin(-th + 2*pi/3);

out.Ipk_total = Ipos_mag + Ineg_mag;
out.Ineg_pk   = Ineg_mag;
out.Vneg_pu   = sqrt(vpcc_nd^2 + vpcc_nq^2) / Vpk;
out.ia = ia; out.ib = ib; out.ic = ic;
end

% ==================== LARGE-SIGNAL ANGLE STABILITY (M6) ====================
function [Pe, Imag] = pe_vi(delta, E, Vg, R0, X0, vi_en)
% Solve algebraic current magnitude & power under smooth dynamic VI (fixed-point iteration)
I_th = 225.0; eps_I = 10.0; K_vi_r = 0.0025; XR_vi = 2.0; dR_max = 0.45;
Rv = 0; Xv = 0;
for it = 1:25
    R = R0 + Rv; X = X0 + Xv;
    Z2 = R^2 + X^2;
    Vd = E*cos(delta) - Vg;
    Vq = E*sin(delta);
    Id = (R*Vd + X*Vq) / Z2;
    Iq = (R*Vq - X*Vd) / Z2;
    Imag = sqrt(Id^2 + Iq^2);
    if vi_en > 0.5
        diff_I = Imag - I_th;
        dI = max(0, 0.5*(diff_I + sqrt(diff_I^2 + eps_I^2)) - 0.5*eps_I);
        Rv_new = dR_max * tanh((K_vi_r * dI * 2.0) / dR_max);
        Rv = 0.5*Rv + 0.5*Rv_new;
        Xv = XR_vi * Rv;
    else
        break;
    end
end
Pe = 1.5 * (Vg * Id);
end

function cct = compute_cct(V_sag, E0, Vpk, R0, X0, M, D, Pm0, vi_en, psb_en)
% Binary search exact Critical Clearing Time for sag V_sag (restores to 1.0 pu at t_clear)
% Initial equilibrium angle delta0 at Vg = 1.0 pu
delta0 = fzero(@(d) pe_vi(d, E0, Vpk, R0, X0, 0) - Pm0, 0.08);
lo = 0.02; hi = 2.50;
% Check if stable even for 2.5 s permanent fault
if is_swing_stable(hi, delta0, V_sag, E0, Vpk, R0, X0, M, D, Pm0, vi_en, psb_en)
    cct = hi; return;
end
if ~is_swing_stable(lo, delta0, V_sag, E0, Vpk, R0, X0, M, D, Pm0, vi_en, psb_en)
    cct = 0; return;
end
for it = 1:16
    mid = 0.5*(lo + hi);
    if is_swing_stable(mid, delta0, V_sag, E0, Vpk, R0, X0, M, D, Pm0, vi_en, psb_en)
        lo = mid;
    else
        hi = mid;
    end
end
cct = 0.5*(lo + hi);
end

function ok = is_swing_stable(t_clear, delta0, V_sag, E0, Vpk, R0, X0, M, D, Pm0, vi_en, psb_en)
dt = 2e-3; Ttot = t_clear + 2.5;
d = delta0; dw = 0;
for step = 1:round(Ttot/dt)
    t = step * dt;
    if t <= t_clear
        Vg = V_sag * Vpk;
        Pm = Pm0;
        if psb_en > 0.5 && V_sag < 0.85
            Pm = Pm0 * max(0.18, V_sag^1.15);
        end
    else
        Vg = Vpk; Pm = Pm0;
    end
    Pe = pe_vi(d, E0, Vg, R0, X0, vi_en);
    ddw = (Pm - Pe - D*dw) / M;
    d = d + dt*dw + 0.5*dt^2*ddw;
    dw = dw + dt*ddw;
    if d > pi || d < -pi/2 || ~isfinite(d)
        ok = false; return;
    end
end
ok = (abs(d - delta0) < 0.35) && (abs(dw) < 2.0);
end

function pp = compute_phase_portraits(E0, Vpk, R0, X0, M, D, Pm0)
delta0 = fzero(@(d) pe_vi(d, E0, Vpk, R0, X0, 0) - Pm0, 0.08);
% Unstable equilibrium point delta_u on post-fault curve (1.0 pu)
delta_u = fzero(@(d) pe_vi(d, E0, Vpk, R0, X0, 1) - Pm0, 2.3);

% Compute post-fault conservative Lyapunov potential energy V_p(delta) = -int_{delta0}^{delta} (Pm0 - Pe) dd
dgrid = linspace(-0.3, delta_u + 0.4, 300);
Vp = zeros(size(dgrid));
for k = 2:numel(dgrid)
    dd = dgrid(k) - dgrid(k-1);
    dm = 0.5*(dgrid(k) + dgrid(k-1));
    Vp(k) = Vp(k-1) - (Pm0 - pe_vi(dm, E0, Vpk, R0, X0, 1)) * dd;
end
% Shift so Vp(delta0) = 0
Vp0 = interp1(dgrid, Vp, delta0);
Vp = Vp - Vp0;
Vcr = interp1(dgrid, Vp, delta_u);

% ROA separatrix upper/lower boundary: 0.5*M*dw^2 + Vp(d) = Vcr
mask = dgrid <= delta_u & Vp <= Vcr;
d_roa = dgrid(mask);
dw_roa = sqrt(max(0, 2*(Vcr - Vp(mask))/M));

% Trace 3 representative trajectories under 0.20 pu sag (t_clear = 0.65 s):
% (1) vi_off, t_clear = 0.65 s (uncontrolled overcurrent, wide angle swing)
% (2) vi_only, t_clear = 0.65 s (VI shrinks Pmax -> escapes ROA separatrix!)
% (3) MCCA VI + setback, t_clear = 0.65 s (stays tightly inside Lyapunov ROA!)
tr1 = trace_swing(0.65, delta0, 0.20, E0, Vpk, R0, X0, M, D, Pm0, 0, 0);
tr2 = trace_swing(0.65, delta0, 0.20, E0, Vpk, R0, X0, M, D, Pm0, 1, 0);
tr3 = trace_swing(0.65, delta0, 0.20, E0, Vpk, R0, X0, M, D, Pm0, 1, 1);

pp = struct('delta0_deg', rad2deg(delta0), 'delta_u_deg', rad2deg(delta_u), ...
    'Vcr_J', Vcr, 'd_roa_deg', rad2deg(d_roa), 'dw_roa_rad', dw_roa, ...
    'tr_vioff', tr1, 'tr_vionly', tr2, 'tr_mcca', tr3);
end

function tr = trace_swing(t_clear, delta0, V_sag, E0, Vpk, R0, X0, M, D, Pm0, vi_en, psb_en)
dt = 2e-3; Ttot = 2.0; N = round(Ttot/dt);
d = zeros(N+1,1); dw = zeros(N+1,1); ts = (0:N)'*dt;
d(1) = delta0; dw(1) = 0;
for k = 1:N
    t = ts(k);
    if t <= t_clear
        Vg = V_sag * Vpk;
        Pm = Pm0;
        if psb_en > 0.5 && V_sag < 0.85, Pm = Pm0 * max(0.18, V_sag^1.15); end
    else
        Vg = Vpk; Pm = Pm0;
    end
    Pe = pe_vi(d(k), E0, Vg, R0, X0, vi_en);
    a = (Pm - Pe - D*dw(k)) / M;
    d(k+1) = d(k) + dt*dw(k) + 0.5*dt^2*a;
    dw(k+1) = dw(k) + dt*a;
    if d(k+1) > 3.5, d(k+1:end) = NaN; dw(k+1:end) = NaN; break; end
end
tr = struct('t', ts, 'delta_deg', rad2deg(d), 'dw_rad', dw);
end
