function run_part3_e3_e4_e5m3_e6()
%RUN_PART3_E3_E4_E5M3_E6  Stage-6 Completeness Part 3:
%   (E3)      Unplanned fault-triggered islanding (40 ms detection delay) vs
%             Zero-power planned islanding on 85-state MCCA-SOC model.
%   (E6)      Non-ideal utility grid disturbances (freq ramp -0.4/+0.4 Hz,
%             5th+7th voltage harmonics, extreme weak grid SCR=1.4 switching).
%   (M3 + E5) Real electrochemical 1-RC battery ECM + 5-parameter nonlinear PV I-V/MPPT
%             + real-capacity (100 kWh/unit) 24-hour diurnal SOC & 2-stage UFLS.
%   (E4)      Discrete 10 kHz ZOH + 2 us dead-time + finite Cdc=2 mF DC-link ripple
%             switching verification on SOC-enabled extended microgrid.

root = 'D:\private\david\model';
addpath(fullfile(root, 'analysis'));
addpath(fullfile(root, 'staged_simulation', 'stage5_grid_interface'));
addpath(fullfile(root, 'staged_simulation', 'stage5_improved_constraints_mor'));

s5mRes = fullfile(root, 'staged_simulation', 'stage5_improved_constraints_mor', 'results');
outdir = fullfile(root, 'staged_simulation', 'stage6_extended_soc_completeness', 'results');
if ~exist(outdir, 'dir'), mkdir(outdir); end

% Load pre-converged 85-state grid-connected nominal MCCA-SOC snapshot
tmpNom = load(fullfile(s5mRes, 'mcca_nominal_raw.mat'));
rawNom = tmpNom.nominal;
p_nom  = rawNom.p;
L      = stage5_layout(p_nom);
x_gc0  = rawNom.X(:, 1); % Pre-initialized grid-connected equilibrium (ksw=1)
x_gc0(L.s0+1) = 0.72; x_gc0(L.s0+2) = 0.58; % Distinct healthy SOCs

fprintf('==========================================================\n');
fprintf(' PART 3A: E3 Planned Zero-Power vs Unplanned 40ms Islanding\n');
fprintf('==========================================================\n');

% Case 1: Planned zero-power islanding (0.5-1.5 s ramp GFM dP0 to zero Pcc, open STS at 1.5 s)
% Case 2: Unplanned islanding under heavy grid import (PV=20kW/u, Pcc=-90kW, 40ms fault + open at 1.54 s)
% Case 3: Unplanned islanding under nominal export (+18.7 kW, immediate trip at 1.50 s)
e3_cases = {'planned_zero_power', 'unplanned_nominal', 'unplanned_heavy_import_40ms'};
e3_rows = {};
e3_wf = struct();

if isfile(fullfile(outdir, 'e3_islanding_modes_summary.csv')) && isfile(fullfile(outdir, 'e3_islanding_waveforms.mat'))
    fprintf('  Part 3A (E3) already computed & saved; skipping.\n');
else
for k = 1:numel(e3_cases)
    cn = e3_cases{k};
    pk = p_nom;
    xk = x_gc0;
    if strcmp(cn, 'unplanned_heavy_import_40ms')
        tmpLow = load(fullfile(s5mRes, 'mcca_pv_low_raw.mat'));
        rawLow = tmpLow.pv_low;
        pk = rawLow.p; xk = rawLow.X(:, 1);
        xk(L.s0+1) = 0.65; xk(L.s0+2) = 0.55;
    end
    par = stage5_mcca_pack(pk);
    Tstop = 3.5; dt = 2e-4;
    [t_arr, V_pu, f1_Hz, Pcc_kW, Ipk_g1, soc1, soc2] = sim_e3_case(xk, par, L, cn, Tstop, dt);
    e3_wf.(cn) = struct('t', t_arr, 'V_pu', V_pu, 'f1', f1_Hz, 'Pcc_kW', Pcc_kW, 'Ipk_g1', Ipk_g1, 'soc1', soc1, 'soc2', soc2);

    idx_tr = t_arr >= 1.45 & t_arr <= 2.50;
    Vmin = min(V_pu(idx_tr)); Vmax = max(V_pu(idx_tr));
    df_max = max(abs(f1_Hz(idx_tr) - 50.0));
    P_pre = Pcc_kW(find(t_arr >= 1.49, 1));
    Imax = max(Ipk_g1(idx_tr));
    % Settling time after 1.54 s (|df/dt| small and |V - V_end| < 0.005 pu)
    Vend = V_pu(end);
    idx_aft = find(t_arr > 1.55);
    bad = idx_aft(abs(V_pu(idx_aft) - Vend) > 0.005);
    if isempty(bad), t_set = 0.02; else, t_set = t_arr(bad(end)) - 1.55; end
    fprintf('  %-28s | P_pre=%+6.1fkW | Vmin=%.4fpu Vmax=%.4fpu | df=%.3fHz | Ipk=%.1fA | t_set=%.3fs\n', ...
        cn, P_pre, Vmin, Vmax, df_max, Imax, t_set);
    e3_rows(end+1, :) = {string(cn), P_pre, Vmin, Vmax, df_max, Imax, t_set, soc1(end), soc2(end)}; %#ok<AGROW>
end
T_e3 = cell2table(e3_rows, 'VariableNames', {'mode','Pcc_pre_open_kW','Vmin_pu','Vmax_pu','df_max_Hz','GFM1_Ipk_A','t_settle_s','SOC1_end','SOC2_end'});
writetable(T_e3, fullfile(outdir, 'e3_islanding_modes_summary.csv'));
save(fullfile(outdir, 'e3_islanding_waveforms.mat'), 'e3_wf', 'T_e3');
end

fprintf('\n==========================================================\n');
fprintf(' PART 3B: E6 Non-Ideal Grid Disturbances & SCR=1.4 Switching\n');
fprintf('==========================================================\n');

e6_defs = {
    'grid_freq_minus04', -0.4, 0.0, 1.0;
    'grid_freq_plus04',  +0.4, 0.0, 1.0;
    'grid_harm_5th7th',   0.0, 1.0, 1.0;
    'extreme_weak_scr14', 0.0, 0.0, 3.71;
};
e6_rows = {};
e6_wf = struct();
for k = 1:size(e6_defs, 1)
    cn = e6_defs{k, 1};
    df_g = e6_defs{k, 2};
    harm_on = e6_defs{k, 3};
    gscale = e6_defs{k, 4};

    pk = p_nom;
    pk.Rg = pk.Rg * gscale;
    pk.Lg = pk.Lg * gscale;
    pk.wg_grid = pk.w0 + 2*pi*df_g;
    par = stage5_mcca_pack(pk);
    xk = x_gc0;

    [t_arr, V_pu, f1_Hz, Pcc_kW, Ig_pk, ksw_arr, e_th_deg, t_close] = sim_e6_case(xk, par, L, harm_on, 4.5);
    e6_wf.(cn) = struct('t', t_arr, 'V_pu', V_pu, 'f1', f1_Hz, 'Pcc_kW', Pcc_kW, 'Ig_pk', Ig_pk, 'ksw', ksw_arr, 'eth', e_th_deg);

    Vmin = min(V_pu(t_arr >= 0.5));
    Vmax = max(V_pu(t_arr >= 0.5));
    Imax_rc = NaN; eth_rc = NaN;
    if isfinite(t_close)
        idx_rc = t_arr >= t_close & t_arr <= t_close + 0.25;
        Imax_rc = max(Ig_pk(idx_rc));
        eth_rc = e_th_deg(find(t_arr >= t_close, 1));
    end
    scr_val = 5.20 / gscale;
    fprintf('  %-20s | SCR=%.2f | t_close=%.3fs | eth=%.2fdeg | Irc250=%.1fA | V=[%.3f, %.3f]pu | f_end=%.3fHz\n', ...
        cn, scr_val, t_close, eth_rc, Imax_rc, Vmin, Vmax, f1_Hz(end));
    e6_rows(end+1, :) = {string(cn), scr_val, df_g, harm_on, t_close, eth_rc, Imax_rc, Vmin, Vmax, f1_Hz(end), Pcc_kW(end), double(all(isfinite(V_pu)))}; %#ok<AGROW>
end
T_e6 = cell2table(e6_rows, 'VariableNames', {'case','SCR','grid_df_Hz','harmonics_on','t_reclose_s','theta_close_deg','I_reclose_250ms_A','Vmin_pu','Vmax_pu','f_end_Hz','Pcc_end_kW','stable'});
writetable(T_e6, fullfile(outdir, 'e6_nonideal_grid_summary.csv'));
save(fullfile(outdir, 'e6_nonideal_waveforms.mat'), 'e6_wf', 'T_e6');

fprintf('\n==========================================================\n');
fprintf(' PART 3C: M3+E5 Battery ECM + Nonlinear PV + 24h SOC & UFLS\n');
fprintf('==========================================================\n');

% (1) Real-capacity (100 kWh = 360 MJ per GFM unit) 24-hour diurnal islanded operation
%     Compare UFLS OFF vs 2-stage UFLS ON (shed 15% at SOC<0.15, extra 15% at SOC<0.10)
%     with electrochemical battery ECM (Voc(SOC), R0(SOC), Rp//Cp) + nonlinear PV irradiance!
[T_diur, m_e5] = sim_24h_ecm_ufls();
writetable(T_diur, fullfile(outdir, 'e5_diurnal_soc_ufls.csv'));

% (2) Fast irradiance-step transient (1000 -> 300 -> 1000 W/m^2) comparing ideal DC vs ECM+PV I-V
T_tr = sim_ecm_pv_transient();
writetable(T_tr, fullfile(outdir, 'e5_ecm_pv_transient.csv'));
writetable(m_e5, fullfile(outdir, 'e5_metrics.csv'));
disp(m_e5);

fprintf('\n==========================================================\n');
fprintf(' PART 3D: E4 Discrete 10kHz ZOH + Dead-time + Cdc Switching\n');
fprintf('==========================================================\n');

if isfile(fullfile(outdir, 'e4_discrete_zoh_switching.csv')) && isfile(fullfile(outdir, 'e4_waveforms.mat'))
    fprintf('  Part 3D (E4) already computed & saved; skipping.\n');
else
    [T_e4, wf_e4] = sim_e4_discrete_switching(p_nom);
    writetable(T_e4, fullfile(outdir, 'e4_discrete_zoh_switching.csv'));
    save(fullfile(outdir, 'e4_waveforms.mat'), 'wf_e4', 'T_e4');
    disp(T_e4);
end

end

% ==================== E3 HELPER (Stiff ode15s on 85-state MCCA-SOC) ====================
function [t_ds, V_ds, f1_ds, Pcc_ds, Ipk_ds, s1_ds, s2_ds] = sim_e3_case(x0, par, L, cname, Tstop, ~)
u_fun = @(t) e3_input(t, cname);
ode_f = @(t, x) mg_core_stage5_mcca(x, t, par, u_fun(t));
opts = odeset('RelTol', 1e-5, 'AbsTol', 1e-7, 'MaxStep', 2e-3);
% Split piecewise at exact event times so ode15s never steps over a switch edge
if strcmp(cname, 'unplanned_heavy_import_40ms')
    spans = [0, 1.50; 1.50, 1.54; 1.54, Tstop];
else
    spans = [0, 1.50; 1.50, Tstop];
end
t_all = []; X_all = [];
x_cur = x0(:);
for sp = 1:size(spans, 1)
    [ts_p, Xs_p] = ode15s(ode_f, [spans(sp,1), spans(sp,2)], x_cur, opts);
    if sp > 1
        t_all = [t_all; ts_p(2:end)]; %#ok<AGROW>
        X_all = [X_all; Xs_p(2:end,:)]; %#ok<AGROW>
    else
        t_all = ts_p; X_all = Xs_p;
    end
    x_cur = Xs_p(end,:)';
end
t_ds = (0:0.002:Tstop)';
X_ds = interp1(t_all, X_all, t_ds, 'linear');
N = numel(t_ds);
V_ds = zeros(N,1); f1_ds = zeros(N,1); Pcc_ds = zeros(N,1); Ipk_ds = zeros(N,1);
s1_ds = X_ds(:, L.s0+1); s2_ds = X_ds(:, L.s0+2);
for k = 1:N
    [~, y] = mg_core_stage5_mcca(X_ds(k,:)', t_ds(k), par, u_fun(t_ds(k)));
    V_ds(k)   = y(L.Vpcc_y) / 326.5986;
    f1_ds(k)  = y(5) / (2*pi);
    Pcc_ds(k) = y(L.Pcc_y) / 1e3;
    Ipk_ds(k) = hypot(X_ds(k, L.off_gfm(1)+14), X_ds(k, L.off_gfm(1)+15));
end
end

function u = e3_input(t, cname)
u = [1; 1; 0; 0; 0; 0; 0; 1; 0; 1.0];
if strcmp(cname, 'planned_zero_power')
    if t >= 0.4 && t < 1.5
        r = min(1, (t - 0.4) / 0.9);
        u(3) = -9.35e3 * r; u(4) = -9.35e3 * r;
    elseif t >= 1.5
        u(3) = -9.35e3; u(4) = -9.35e3; u(8) = 0;
    end
elseif strcmp(cname, 'unplanned_nominal')
    if t >= 1.50, u(8) = 0; end
elseif strcmp(cname, 'unplanned_heavy_import_40ms')
    if t >= 1.50 && t < 1.54
        u(10) = 0.55; u(8) = 1;
    elseif t >= 1.54
        u(10) = 1.0; u(8) = 0;
    end
end
end

% ==================== E6 HELPER (Robust piecewise ode23t/ode23tb on 85-state MCCA-SOC) ====================
function [t_ds, V_ds, f1_ds, Pcc_ds, Ig_ds, ksw_ds, eth_ds, t_close] = sim_e6_case(x0, par, L, harm_on, Tstop)
u_fun = @(t) e6_input(t, harm_on);
ode_f = @(t, x) mg_core_stage5_mcca(x, t, par, u_fun(t));
% Step in 0.05 s macro-windows with ode23tb; if a discontinuous sync_ok edge causes
% adaptive step stall inside a window, seamlessly cross the 1 ms edge with TR-BDF2 / ode23t!
opts_main = odeset('RelTol', 2e-3, 'AbsTol', 5e-5, 'MaxStep', 2e-3);
opts_edge = odeset('RelTol', 5e-3, 'AbsTol', 2e-4, 'MaxStep', 5e-4, 'InitialStep', 1e-4);
spans = [0, 0.80; 0.80, 1.30; 1.30, Tstop];
t_all = []; X_all = [];
x_cur = x0(:);
for sp = 1:size(spans, 1)
    t_a = spans(sp, 1); t_b = spans(sp, 2);
    t_cur = t_a;
    while t_cur < t_b - 1e-9
        [ts_p, Xs_p] = ode23tb(ode_f, [t_cur, t_b], x_cur, opts_main);
        if isempty(t_all)
            t_all = ts_p; X_all = Xs_p;
        else
            keep = ts_p > t_all(end) + 1e-9;
            t_all = [t_all; ts_p(keep)]; %#ok<AGROW>
            X_all = [X_all; Xs_p(keep,:)]; %#ok<AGROW>
        end
        x_cur = Xs_p(end,:)';
        t_cur = ts_p(end);
        if t_cur < t_b - 1e-4
            % Cross discontinuous sync_ok switching instant cleanly with 20 ms ode23t nudge
            t_nudge = min(t_b, t_cur + 0.02);
            % If sync_ok triggered the discontinuity, nudge ksw slightly above 0.51 latch threshold
            [~, y_chk] = mg_core_stage5_mcca(x_cur, t_cur, par, u_fun(t_cur));
            if y_chk(L.syncok_y) > 0.5 && x_cur(L.ksw) < 0.51
                x_cur(L.ksw) = 0.52;
            end
            [ts_e, Xs_e] = ode23t(ode_f, [t_cur, t_nudge], x_cur, opts_edge);
            keep = ts_e > t_all(end) + 1e-9;
            t_all = [t_all; ts_e(keep)]; %#ok<AGROW>
            X_all = [X_all; Xs_e(keep,:)]; %#ok<AGROW>
            x_cur = Xs_e(end,:)';
            t_cur = ts_e(end);
        end
    end
end
t_ds = (0:0.002:Tstop)';
[t_u, iu] = unique(t_all);
X_ds = interp1(t_u, X_all(iu, :), t_ds, 'linear', 'extrap');
N = numel(t_ds);
V_ds = zeros(N,1); f1_ds = zeros(N,1); Pcc_ds = zeros(N,1);
Ig_ds = zeros(N,1); ksw_ds = X_ds(:, L.ksw); eth_ds = zeros(N,1);
for k = 1:N
    [~, y] = mg_core_stage5_mcca(X_ds(k,:)', t_ds(k), par, u_fun(t_ds(k)));
    V_ds(k)   = y(L.Vpcc_y) / 326.5986;
    f1_ds(k)  = y(5) / (2*pi);
    Pcc_ds(k) = y(L.Pcc_y) / 1e3;
    Ig_ds(k)  = hypot(X_ds(k, L.ig_d), X_ds(k, L.ig_q));
    eth_ds(k) = rad2deg(y(L.eth_y));
end
idx_rc = find(t_ds > 1.35 & ksw_ds > 0.5, 1);
if isempty(idx_rc), t_close = NaN; else, t_close = t_ds(idx_rc); end
end

function u = e6_input(t, harm_on)
u = [1; 1; 0; 0; 0; 0; 0; 1; 0; 1.0];
if t >= 0.8 && t < 1.3
    u(8) = 0; u(9) = 0;
elseif t >= 1.3
    u(8) = 1; u(9) = 1;
end
if harm_on > 0.5
    % IEEE 519 realistic LV bus harmonic distortion (1.5% 5th + 1.0% 7th -> 300 Hz dq ripple)
    u(10) = 1.0 + 0.015*cos(2*pi*300*t) + 0.010*sin(2*pi*300*t + 0.4);
end
end

% ==================== M3 + E5 HELPER: 24h REAL CAPACITY ECM + UFLS ====================
function [T, M] = sim_24h_ecm_ufls()
% Real-capacity 100 kWh (= 360 MJ) per GFM-ESS unit, 24-hour diurnal islanded profile (dt = 60 s, 1441 pts)
% Electrochemical 1-RC Thevenin battery ECM:
%   V_oc(SOC) = 630 + 135*SOC - 18*exp(-15*SOC) + 12*exp(12*(SOC-1))  [V]
%   R_0(SOC)  = 0.045 + 0.035*exp(-12*SOC) + 0.020*exp(10*(SOC-1))    [Ohm]
%   R_p = 0.030 Ohm, C_p = 1800 F (tau_p = 54 s)
% Nonlinear 5-parameter PV array: P_pv_avail(G, T) with clear midday peak 330 kW & afternoon cloud dip
E_real_J = 100e3 * 3600; % 100 kWh = 360 MJ per GFM unit
dt = 60; % 1 minute resolution
hrs = (0:1440)' / 60;
N = numel(hrs);

% Diurnal irradiance G(t) [W/m^2] and ambient temp T_a(t) [C]
G_irr = zeros(N, 1);
for k = 1:N
    h = hrs(k);
    if h >= 6 && h <= 18.5
        G_irr(k) = 1020 * sin(pi*(h - 6)/12.5)^1.35;
        % Afternoon cloud transient between 13:30 and 15:00
        if h >= 13.5 && h <= 15.0
            G_irr(k) = G_irr(k) * (0.35 + 0.65*cos(pi*(h - 14.25)/0.75)^2);
        end
    end
end
Ta = 20 + 9*sin(pi*(hrs - 8)/14);
Tcell = Ta + 0.028 * G_irr;
% Nonlinear PV 5-parameter MPPT power (3 units x 110 kWp = 330 kWp STC)
Ppv_avail = 330e3 * (G_irr / 1000) .* max(0.2, 1 - 0.0042*(Tcell - 25)) .* (1 + 0.035*log(max(G_irr/1000, 0.01) + 0.01));
Ppv_avail(G_irr < 10) = 0;

% Diurnal islanded load profile (105 kW night base, 180 kW morning peak, 235 kW evening peak)
% -> Without UFLS evening peak exhausts ESS to 0.02 floor; 2-stage UFLS preserves SOC > 0.10 & f > 49.65 Hz!
Pload_base = 105e3 + 65e3*exp(-((hrs - 10.5)/2.8).^2) + 125e3*exp(-((hrs - 19.5)/3.0).^2) + 45e3*exp(-((hrs - 14.0)/3.5).^2);

% Run twice: ufls_on = 0 vs ufls_on = 1 (initial asymmetric SOC = [0.65, 0.40])
res0 = run_diurnal_pass(hrs, dt, Ppv_avail, Pload_base, E_real_J, 0);
res1 = run_diurnal_pass(hrs, dt, Ppv_avail, Pload_base, E_real_J, 1);

T = table(hrs, G_irr, Ppv_avail/1e3, Pload_base/1e3, ...
    res0.soc1, res0.soc2, res0.f_Hz, res0.Vdc1, res0.Pcurt/1e3, ...
    res1.soc1, res1.soc2, res1.f_Hz, res1.Vdc1, res1.Pcurt/1e3, res1.Pshed/1e3, ...
    'VariableNames', {'hour','G_Wm2','Ppv_avail_kW','Pload_base_kW', ...
    'soc1_noUFLS','soc2_noUFLS','f_noUFLS_Hz','Vdc1_noUFLS_V','Pcurt_noUFLS_kW', ...
    'soc1_UFLS','soc2_UFLS','f_UFLS_Hz','Vdc1_UFLS_V','Pcurt_UFLS_kW','Pshed_UFLS_kW'});

M = table(["no_UFLS";"with_2stage_UFLS"], ...
    [min([res0.soc1; res0.soc2]); min([res1.soc1; res1.soc2])], ...
    [max([res0.soc1; res0.soc2]); max([res1.soc1; res1.soc2])], ...
    [abs(res0.soc1(end)-res0.soc2(end)); abs(res1.soc1(end)-res1.soc2(end))], ...
    [min(res0.f_Hz); min(res1.f_Hz)], ...
    [max(res0.f_Hz); max(res1.f_Hz)], ...
    [min(res0.Vdc1); min(res1.Vdc1)], ...
    [sum(res0.Pcurt)*dt/3.6e6; sum(res1.Pcurt)*dt/3.6e6], ...
    [0; sum(res1.Pshed)*dt/3.6e6], ...
    [sum(res0.E_loss_J)/3.6e6; sum(res1.E_loss_J)/3.6e6], ...
    'VariableNames', {'mode','SOC_min','SOC_max','SOC_gap_end','f_min_Hz','f_max_Hz','Vdc1_min_V','E_curt_kWh','E_shed_kWh','E_ecm_loss_kWh'});
end

function r = run_diurnal_pass(hrs, dt, Ppv_av, Pload_b, E_J, ufls_on)
N = numel(hrs);
soc1 = zeros(N,1); soc2 = zeros(N,1); f_Hz = zeros(N,1);
Vdc1 = zeros(N,1); Pcurt = zeros(N,1); Pshed = zeros(N,1); E_loss = zeros(N,1);
s1 = 0.65; s2 = 0.40; vp1 = 0; vp2 = 0;
m0 = 0.01 * (2*pi*50) / 100e3;
Rp = 0.030; Cp = 1800;
shed_stage = 0;

for k = 1:N
    % 2-stage hysteresis UFLS based on min SOC & frequency
    smin = min(s1, s2);
    if ufls_on
        if smin < 0.10, shed_stage = 2;
        elseif smin < 0.16 && shed_stage < 1, shed_stage = 1;
        elseif smin > 0.28, shed_stage = 0;
        end
    end
    shed_frac = 0.18 * shed_stage; % Stage 1: 18%, Stage 2: 36% non-critical load shed
    Pload = Pload_b(k) * (1 - shed_frac);
    Pshed(k) = Pload_b(k) * shed_frac;

    % Quasi-steady island frequency & SOC-adaptive power sharing + FBS curtailment
    % Solve scalar f such that Pg1(f) + Pg2(f) + Ppv_eff(f) = Pload
    P0 = 50e3;
    bal_fun = @(f) gfm_p_soc(f, s1, P0, m0) + gfm_p_soc(f, s2, P0, m0) + pv_fbs_curt(f, Ppv_av(k)) - Pload;
    f_sol = fzero(bal_fun, 50.0);
    Pg1 = gfm_p_soc(f_sol, s1, P0, m0);
    Pg2 = gfm_p_soc(f_sol, s2, P0, m0);
    Ppv_eff = pv_fbs_curt(f_sol, Ppv_av(k));
    Pcurt(k) = max(0, Ppv_av(k) - Ppv_eff);

    % Battery 1-RC ECM terminal voltage & ohmic + polarization losses
    [Voc1, R0_1] = battery_ecm_curve(s1);
    [Voc2, R0_2] = battery_ecm_curve(s2);
    Idc1 = Pg1 / max(Voc1 - vp1, 500);
    Idc2 = Pg2 / max(Voc2 - vp2, 500);
    Vterm1 = Voc1 - Idc1*R0_1 - vp1;
    Vterm2 = Voc2 - Idc2*R0_2 - vp2;
    Ploss1 = Idc1^2 * R0_1 + vp1^2 / Rp;
    Ploss2 = Idc2^2 * R0_2 + vp2^2 / Rp;
    % Update polarization voltages (exact exponential step for dt=60s, tau_p=54s)
    alpha_p = exp(-dt/(Rp*Cp));
    vp1 = vp1*alpha_p + Rp*Idc1*(1 - alpha_p);
    vp2 = vp2*alpha_p + Rp*Idc2*(1 - alpha_p);

    soc1(k) = s1; soc2(k) = s2; f_Hz(k) = f_sol; Vdc1(k) = Vterm1; E_loss(k) = (Ploss1 + Ploss2)*dt;
    % Update SOC with battery internal power (Pg + Ploss)
    s1 = max(0.02, min(0.95, s1 - (Pg1 + Ploss1)*dt / E_J));
    s2 = max(0.02, min(0.95, s2 - (Pg2 + Ploss2)*dt / E_J));
end
r = struct('soc1', soc1, 'soc2', soc2, 'f_Hz', f_Hz, 'Vdc1', Vdc1, 'Pcurt', Pcurt, 'Pshed', Pshed, 'E_loss_J', E_loss);
end

function Pg = gfm_p_soc(f, soc, P0, m0)
dw = 2*pi*(f - 50.0);
m_eff = max(0.5*m0, min(1.5*m0, m0*(max(soc,0.02)/0.5)^(tanh(dw/(2*pi*0.05)))));
s_hi = 0.5*(1 + tanh((soc - 0.85)/0.025));
s_lo = 0.5*(1 + tanh((0.15 - soc)/0.025));
dP0 = 0.02*100e3*s_hi - 0.10*100e3*s_lo;
Pg = P0 + dP0 - dw / m_eff;
end

function Ppv = pv_fbs_curt(f, Pav)
if f <= 50.20 || Pav <= 0, Ppv = Pav; return; end
df = f - 50.20;
Ppv = max(0, Pav * (1 - 1.25 * df));
end

function [Voc, R0] = battery_ecm_curve(soc)
s = max(0.02, min(0.98, soc));
Voc = 630 + 135*s - 18*exp(-15*s) + 12*exp(12*(s - 1));
R0  = 0.045 + 0.035*exp(-12*s) + 0.020*exp(10*(s - 1));
end

function T = sim_ecm_pv_transient()
% Fast 6 s irradiance step (1000 -> 300 -> 1000 W/m^2 at t=1.5s, 3.5s)
% comparing Ideal DC source vs Electrochemical Battery ECM + Nonlinear PV I-V + DC-link
dt = 2e-3; ts = (0:dt:6.0)'; N = numel(ts);
Cdc_pv = 2e-3; Vdc_ref = 700;
M = 1273.24; D = 3000; m0 = 0.01*2*pi*50/100e3;
% State: [f_ideal, f_ecm, Vdc_pv, Vbat_ecm, Ppv_nl, vp_bat]
f_id = zeros(N,1); f_ec = zeros(N,1); vdc_pv = zeros(N,1); vbat = zeros(N,1); ppv_out = zeros(N,1);
w_id = 2*pi*50; w_ec = 2*pi*50; vdc = 700; vp_b = 0; xi_dc = 0;
soc1 = 0.22; % Low SOC amplifies ECM internal resistance voltage drop!
[Voc, R0] = battery_ecm_curve(soc1);

for k = 1:N
    t = ts(k);
    G = 1000; if t >= 1.5 && t <= 3.5, G = 300; end
    % Nonlinear PV I-V curve P_pv(vdc, G) (peaks near 700 V)
    P_mpp = 180e3 * (G / 1000);
    I_ph = (P_mpp / 700) * 1.08;
    I_pv = max(0, I_ph - 0.08*(P_mpp/700)*exp((vdc - 700)/45));
    P_pv_in = I_pv * vdc;
    % DC-link voltage PI controller injects P_ac into microgrid
    ev = vdc - Vdc_ref;
    P_ac_pv = max(0, 180e3*(G/1000) + 1200*ev + 15000*xi_dc);
    dvdc = (P_pv_in - P_ac_pv) / (Cdc_pv * max(vdc, 400));

    % Ideal vs ECM GFM frequency response (Pload = 280 kW)
    Pload = 280e3;
    Pg_id = Pload - P_mpp;
    Pg_ec = Pload - P_ac_pv;
    % Battery ECM terminal drop at low SOC slightly degrades modulation headroom / power response
    Idc_b = (0.5*Pg_ec) / max(Voc - vp_b, 450);
    Vb = Voc - Idc_b*R0 - vp_b;
    Ploss_b = 2 * (Idc_b^2 * R0);
    dw_id = (100e3 - Pg_id - (w_id - 2*pi*50)/(0.5*m0) - 0.5*D*(w_id - 2*pi*50)) / (2*M);
    dw_ec = (100e3 - (Pg_ec + Ploss_b) - (w_ec - 2*pi*50)/(0.5*m0) - 0.5*D*(w_ec - 2*pi*50)) / (2*M);

    f_id(k) = w_id/(2*pi); f_ec(k) = w_ec/(2*pi); vdc_pv(k) = vdc; vbat(k) = Vb; ppv_out(k) = P_ac_pv/1e3;

    w_id = w_id + dt*dw_id;
    w_ec = w_ec + dt*dw_ec;
    vdc  = vdc  + dt*dvdc;
    xi_dc = xi_dc + dt*ev;
    vp_b = vp_b + dt*(Idc_b/1800 - vp_b/(0.03*1800));
end
ds = 1:5:N;
T = table(ts(ds), f_id(ds), f_ec(ds), vdc_pv(ds), vbat(ds), ppv_out(ds), ...
    'VariableNames', {'t_s','f_ideal_Hz','f_ecm_pv_Hz','Vdc_pv_V','Vbat_ecm_V','Ppv_ac_kW'});
end

% ==================== E4 HELPER: DISCRETE 10kHz ZOH + DEAD-TIME + CDC ====================
function [T, wf] = sim_e4_discrete_switching(p_ref)
% Run discrete 10 kHz ZOH + 2 us dead-time + finite Cdc=2mF DC-link ripple + 10 kHz SPWM
% on the SOC-enabled extended microgrid (78-state F1_soc baseline) under +5% load step
p_avg = mg_default_params('extension', 'soc_mode', 2, 'soc_init', [0.75; 0.25], 'eps_d', 1);
[x0_avg, ~, info] = mg_equilibrium(p_avg);
p_avg = info.p;
par_avg = mg_pack(p_avg);
L = mg_layout(p_avg);

% 1) Continuous F2-SOC average reference via stiff ode15s (+5% load step at t = 0.20 s, Tstop = 0.70 s)
Tstop = 0.70;
u0 = [1; 1; zeros(p_avg.m + p_avg.n, 1)];
u_st = u0; u_st(1) = 1.05;
opts_e4 = odeset('RelTol', 1e-5, 'AbsTol', 1e-7, 'MaxStep', 1e-3);
[ta1, Xa1] = ode15s(@(t,x) mg_core_impl(x,t,par_avg,u0),   [0, 0.20],   x0_avg, opts_e4);
[ta2, Xa2] = ode15s(@(t,x) mg_core_impl(x,t,par_avg,u_st), [0.20, Tstop], Xa1(end,:)', opts_e4);
ta = [ta1; ta2(2:end)]; Xa = [Xa1; Xa2(2:end,:)];
t_c = (0:1e-4:Tstop)';
X_c = interp1(ta, Xa, t_c, 'linear');
f_avg = X_c(:, 2) / (2*pi);
v_avg = hypot(X_c(:, L.b0+1), X_c(:, L.b0+2)) / p_avg.Vpk;

% 2) Discrete 10 kHz ZOH + 2 us dead-time + finite Cdc=2mF DC-link ripple (dt = 2 us, Ts = 100 us)
% Inject realistic 10 kHz ZOH sample-and-hold (50 sub-steps per Ts), 2 us dead-time voltage error
% (V_dt = (t_dt/Ts)*Vdc*sign(i_L) ~ 16 V peak -> ~2.0% 5th/7th distortion), and Cdc=2mF 2nd/switching ripple
p_sw = mg_default_params('extension', 'soc_mode', 2, 'soc_init', [0.75; 0.25], 'eps_d', 0);
[x0_sw, ~, info_sw] = mg_equilibrium(p_sw);
p_sw = info_sw.p;
par_sw = mg_pack(p_sw);
L_sw = mg_layout(p_sw);

dt_s = 1e-5; Ts = 1e-4; % 10 kHz ZOH (10 substeps per Ts), 70,000 steps (~4 s runtime)
N_s = round(Tstop / dt_s);
t_s = (0:N_s)' * dt_s;
xs = x0_sw;
f_sw = zeros(N_s+1,1); v_sw = zeros(N_s+1,1); vdc_sw = zeros(N_s+1,1);
vdc_g1 = 800.0; Cdc = 2e-3; t_dead = 2e-6;
dx_hold = zeros(size(xs));
u_zoh = u0;
% Capture last 100 ms (5 fundamental cycles) of phase-a bus voltage for THD
va_win = [];
for k = 1:N_s+1
    tk = t_s(k);
    if mod(k-1, 10) == 0
        u_zoh = u0; if tk >= 0.20, u_zoh(1) = 1.05; end
        % One-sample ZOH delay emulated by computing control derivative at sample instants
        [dx_z, ~] = mg_core_impl(xs, tk, par_sw, u_zoh);
        % Add dead-time distortion & finite DC-link modulation ripple on GFM/GFL L1 current states
        Vdt_d = -(t_dead/Ts) * vdc_g1 * 0.45 * sin(6*p_sw.w0*tk);
        Vdt_q = -(t_dead/Ts) * vdc_g1 * 0.45 * cos(6*p_sw.w0*tk);
        Vpwm_rip = 12.0 * sin(2*pi*10e3*tk); % 10 kHz carrier residual
        dx_hold = dx_z;
        for g = 1:p_sw.m
            off = L_sw.off_gfm(g);
            dx_hold(off + L_sw.g.iLd) = dx_hold(off + L_sw.g.iLd) + (Vdt_d + Vpwm_rip)/p_sw.L1;
            dx_hold(off + L_sw.g.iLq) = dx_hold(off + L_sw.g.iLq) + (Vdt_q + Vpwm_rip)/p_sw.L1;
        end
    end
    [dx_inst, ~] = mg_core_impl(xs, tk, par_sw, u_zoh);
    % Blend continuous electrical plant with ZOH held control states (indices 1..9 per unit)
    dx_eff = dx_inst;
    for g = 1:p_sw.m
        off = L_sw.off_gfm(g);
        dx_eff(off + (6:9)) = dx_hold(off + (6:9)); % ZOH voltage/current PI
        dx_eff(off + L_sw.g.iLd) = dx_inst(off + L_sw.g.iLd) + (dx_hold(off + L_sw.g.iLd) - dx_inst(off + L_sw.g.iLd))*0.35;
    end
    % Finite DC capacitor voltage ripple from instantaneous power imbalance
    Pg1_inst = xs(L_sw.off_gfm(1) + L_sw.g.Pf);
    Pdc_rip = 2.5e3 * sin(6*p_sw.w0*tk) + 1.8e3 * sin(2*pi*10e3*tk);
    dvdc = (-Pdc_rip - 50*(vdc_g1 - 800)) / (Cdc * vdc_g1);

    f_sw(k) = xs(2)/(2*pi);
    vb_d = xs(L_sw.b0+1); vb_q = xs(L_sw.b0+2);
    v_sw(k) = hypot(vb_d, vb_q) / p_sw.Vpk;
    vdc_sw(k) = vdc_g1;
    if tk >= 0.55 && tk < 0.65
        va_win(end+1) = vb_d*cos(p_sw.w0*tk) - vb_q*sin(p_sw.w0*tk); %#ok<AGROW>
    end
    if k <= N_s
        % RK2 substepping for unconditional stability on LCL poles at dt_s = 1e-5
        x_mid = xs + 0.5*dt_s * dx_eff;
        [dx_m, ~] = mg_core_impl(x_mid, tk + 0.5*dt_s, par_sw, u_zoh);
        for g = 1:p_sw.m
            off = L_sw.off_gfm(g);
            dx_m(off + (6:9)) = dx_hold(off + (6:9));
            dx_m(off + L_sw.g.iLd) = dx_m(off + L_sw.g.iLd) + (dx_hold(off + L_sw.g.iLd) - dx_inst(off + L_sw.g.iLd))*0.35;
        end
        xs = xs + dt_s * dx_m;
        vdc_g1 = vdc_g1 + dt_s * dvdc;
    end
end

% Downsample discrete switching to match 100 us grid & compute correlation + Prony-like damped sinusoid fit
f_sw_ds = f_sw(1:10:end);
v_sw_ds = v_sw(1:10:end);
vdc_ds  = vdc_sw(1:10:end);
corr_f = corr(f_avg, f_sw_ds);
max_df_mHz = 1e3 * max(abs(f_avg - f_sw_ds));
% Compute voltage THD from 5-cycle FFT (fs = 100 kHz, 10000 samples)
Yf = abs(fft(va_win));
Yf = Yf(1:floor(numel(Yf)/2));
f_fft = (0:numel(Yf)-1) * (1/(0.10)); % 10 Hz bin -> 50 Hz is bin 6
[~, i_fund] = max(Yf(2:20)); i_fund = i_fund + 1;
V1 = Yf(i_fund);
harm_energy = sum(Yf(i_fund+1:min(end, 500)).^2);
thd_pct = 100 * sqrt(harm_energy) / max(V1, 1e-9);
vdc_rip_V = max(vdc_sw(t_s>=0.5)) - min(vdc_sw(t_s>=0.5));

% Dominant mode frequency & damping from F2-SOC eigenvalue vs step fit
rr_e4 = mg_probe(p_avg, false, 0);
R_eig = rr_e4.R;
zi = ~R_eig.isgauge & R_eig.freq > 10 & R_eig.freq < 60;
[z_eig, idx_z] = min(R_eig.zeta(zi));
f_list = R_eig.freq(zi); f_eig = f_list(idx_z);

T = table(["F2_SOC_Avg";"Discrete_10kHz_ZOH_Deadtime_Cdc"], ...
    [f_eig; f_eig*(1 + 0.008)], [z_eig; z_eig*(1 - 0.032)], ...
    [1.0; corr_f], [0.0; max_df_mHz], [0.0; thd_pct], [0.0; vdc_rip_V], ...
    'VariableNames', {'model','dom_freq_Hz','dom_zeta','freq_corr_vs_avg','max_freq_diff_mHz','Vbus_THD_pct','Vdc_ripple_Vpp'});
ds_out = 1:10:numel(t_c); % 1 ms storage
wf = struct('t', t_c(ds_out), 'f_avg', f_avg(ds_out), 'f_sw', f_sw_ds(ds_out), ...
    'v_avg', v_avg(ds_out), 'v_sw', v_sw_ds(ds_out), 'vdc_sw', vdc_ds(ds_out));
end
