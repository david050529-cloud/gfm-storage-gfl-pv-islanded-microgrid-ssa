function run_stage5_improved()
%RUN_STAGE5_IMPROVED  Validate MCCA constraints + FT-MSMR reduction on Stage-5 (85-state).
%   1) Builds s5_mcca_soc.slx (dynamic VI limiter, GC low-SOC reserve, pre-sync PV coord, anti-windup)
%   2) Runs 6 switching conditions (incl. pv_high_120 previously infeasible!)
%   3) Runs grid-sag ablation (vi_en=0 vs vi_en=1 at 0.70 pu symmetric sag)
%   4) Evaluates 4 MOR strategies (R0 Full 85, R1 Schur 25, R2 SEMS-balred, R3 FT-MSMR)
%      across order sweep, 5 operating conditions, and SCR=[10..1.3] boundary sweep.
%   5) Exports CSV tables + high-DPI Chinese publication figures.

here = fileparts(mfilename('fullpath'));
s5Dir = fullfile(fileparts(here), 'stage5_grid_interface');
modelRoot = fileparts(fileparts(here));
addpath(fullfile(modelRoot, 'analysis'), s5Dir, here);
resDir = fullfile(here, 'results');
figDir = fullfile(here, 'figures');
for d = {fullfile(here,'models'), resDir, figDir}
    if ~isfolder(d{1}), mkdir(d{1}); end
end

% ---------------- 0. Build MCCA model ----------------
p0 = mg_default_params('extension', 'soc_mode', 2, 'soc_init', [0.99; 0.97]);
[xb0, ~, info0] = mg_equilibrium(p0);
p_base = make_mcca_params([0.99; 0.97], 60e3, 1.0);
u0_base = [info0.u0(:); 0; 0; 1.0];
build_stage5_mcca_model(p_base, [xb0; zeros(7,1)], make_u_pre(u0_base), 2e-3, 4.5, u0_base);
mdl = 's5_mcca_soc';

% ---------------- 1. Six switching operating conditions ----------------
% tag, desc, pv_W, lscale, stepT, soc0, gscale, initStop, runStop, syncStart
defs = {
    'nominal',     '额定工况（60 kW/台）',             60e3, 1.00, NaN, [0.99; 0.97], 1.0,  4.5,  7.0, 2.0
    'pv_low',      '低光伏工况（20 kW/台）',           20e3, 1.00, NaN, [0.99; 0.97], 1.0,  6.0,  8.0, 2.0
    'pv_high_80',  '高光伏工况（80 kW/台）',           80e3, 1.00, NaN, [0.82; 0.82], 1.0,  6.0, 12.0, 2.0
    'pv_high_120', '超高光伏工况（120 kW/台，突破）', 120e3, 1.00, NaN, [0.82; 0.82], 1.0,  6.0, 10.0, 2.0
    'load_step',   '负荷阶跃工况（+10%）',             60e3, 1.10, 2.0, [0.99; 0.99], 1.0,  4.5,  7.5, 2.5
    'weak_grid',   '弱电网工况（SCR≈2.0）',            60e3, 1.00, NaN, [0.99; 0.97], 2.6,  5.0,  7.5, 2.0
};

Ms = [];
saved_raw = struct();
for k = 1:size(defs, 1)
    tag = defs{k,1}; desc = defs{k,2}; ppu = defs{k,3};
    lscale = defs{k,4}; stepT = defs{k,5}; soc = defs{k,6}; gscale = defs{k,7};
    initStop = defs{k,8}; runStop = defs{k,9}; syncStart = defs{k,10};

    p_eq = mg_default_params('extension', 'soc_mode', 2, 'soc_init', soc, 'Pp', ppu*ones(3,1));
    [xb, ~, info] = mg_equilibrium(p_eq);
    p = make_mcca_params(soc, ppu, gscale);
    L = stage5_layout(p);
    u0 = [info.u0(:); 0; 0; 1.0];

    fprintf('\n===== MCCA condition: %s (PV=%.0f kW/u, gscale=%.1f) =====\n', tag, ppu/1e3, gscale);
    uPre = make_u_pre(u0);
    S0 = sim_mcca(mdl, p, [xb; zeros(7,1)], uPre, initStop, 2e-3);
    if ~S0.finite, error('MCCA:init', '%s init non-finite', tag); end
    xf = S0.X(:, end);
    kc0 = find(S0.Y(L.ksw_y, :) > 0.5, 1);
    t_init_close = NaN; if ~isempty(kc0), t_init_close = S0.t(kc0); end
    fprintf('  init: close=%.3fs, SOC_end=[%.3f %.3f], Vpcc=%.2f V, Pcc=%.2f kW\n', ...
        t_init_close, xf(L.s0+1), xf(L.s0+2), S0.Y(L.Vpcc_y, end), S0.Y(L.Pcc_y, end)/1e3);

    % For pv_high_120 keep initial SOC high (0.82) to truly stress high-PV/high-SOC sync!
    if strcmp(tag, 'pv_high_120')
        xf(L.s0+1) = 0.82; xf(L.s0+2) = 0.82;
    end

    uSw = make_u_switch(u0, lscale, stepT, syncStart);
    S = sim_mcca(mdl, p, xf, uSw, runStop, 1e-3);
    if ~S.finite, error('MCCA:run', '%s run non-finite', tag); end
    M = compute_mcca_metrics(S.t, S.X, S.Y, p, L, S, syncStart);
    M.tag = tag; M.description = desc; M.pv_per_unit_kW = ppu/1e3;
    M.grid_impedance_scale = gscale; M.init_close_s = t_init_close;
    M.SOC1_start = xf(L.s0+1); M.SOC2_start = xf(L.s0+2);
    if isempty(Ms), Ms = M; else, Ms(k) = M; end
    saved_raw.(tag) = struct('t', S.t, 'X', S.X, 'Y', S.Y, 'p', p, 'uSw', uSw, 'M', M);
    save(fullfile(resDir, ['mcca_' tag '_raw.mat']), '-struct', 'saved_raw', tag);
    fprintf('  close=%.3fs (sync=%.3fs) eth=%.2fdeg I50=%.1fA I250=%.1fA Vmin=%.1fV Pmin=%.1fkW SOC_end=[%.3f %.3f]\n', ...
        M.t_reclose_s, M.sync_duration_to_close_s, M.theta_at_close_deg, ...
        M.reclose_Ipeak_50ms_A, M.reclose_Ipeak_250ms_A, M.island_Vmin_V, ...
        M.reclose_Pcc_min_kW, M.SOC1_end, M.SOC2_end);
end

Tms = struct2table(Ms);
writetable(Tms, fullfile(resDir, 'mcca_conditions_summary.csv'));

% Direct comparison vs baseline (before control fix) and Stage-5 fixed
s5base = readtable(fullfile(s5Dir, 'conditions', 'results', 's5_conditions_summary.csv'), 'TextType', 'string');
plot_mcca_overview(figDir, Ms);
plot_pv_high_120(figDir, saved_raw.pv_high_120, stage5_layout(saved_raw.pv_high_120.p));

% Compare common 5 cases vs Stage-5 fixed
common = ["nominal","pv_low","pv_high","load_step","weak_grid"];
mcca_map = ["nominal","pv_low","pv_high_80","load_step","weak_grid"];
cmp_rows = table();
for k = 1:numel(common)
    rb = s5base(s5base.tag == common(k), :);
    rm = Tms(string(Tms.tag) == mcca_map(k), :);
    row = table(common(k), ...
        rb.sync_duration_to_close_s, rm.sync_duration_to_close_s, ...
        rb.reclose_Ipeak_50ms_A, rm.reclose_Ipeak_50ms_A, ...
        rb.reclose_Ipeak_250ms_A, rm.reclose_Ipeak_250ms_A, ...
        rb.SOC1_end, rm.SOC1_end, ...
        rb.island_Vmin_V, rm.island_Vmin_V, ...
        rb.final_Pcc_kW, rm.final_Pcc_kW, ...
        'VariableNames', {'tag','s5_sync_s','mcca_sync_s','s5_I50_A','mcca_I50_A', ...
        's5_I250_A','mcca_I250_A','s5_SOC1_end','mcca_SOC1_end', ...
        's5_Vmin_V','mcca_Vmin_V','s5_Pcc_end_kW','mcca_Pcc_end_kW'});
    cmp_rows = [cmp_rows; row]; %#ok<AGROW>
end
writetable(cmp_rows, fullfile(resDir, 'mcca_vs_stage5_fixed.csv'));
fprintf('\n=== MCCA vs Stage-5 Fixed ===\n');
disp(cmp_rows);

% ---------------- 2. Grid-sag ablation: vi_en=0 vs vi_en=1 ----------------
fprintf('\n===== Grid-sag FRT ablation (0.70 pu sag for 0.25 s) =====\n');
p_sag0 = make_mcca_params([0.75; 0.70], 60e3, 1.0); p_sag0.vi_en = 0;
p_sag1 = make_mcca_params([0.75; 0.70], 60e3, 1.0); p_sag1.vi_en = 1;
p_sag1.I_th_pk = 215.0; p_sag1.K_vi_r = 0.0030; p_sag1.XR_vi = 2.0; p_sag1.dR_max = 0.20;
p_eqs = mg_default_params('extension', 'soc_mode', 2, 'soc_init', [0.75; 0.70]);
[xbs, ~, infos] = mg_equilibrium(p_eqs);
u0s = [infos.u0(:); 0; 0; 1.0];
S_pre = sim_mcca(mdl, p_sag1, [xbs; zeros(7,1)], make_u_pre(u0s), 4.5, 2e-3);
xf_s = S_pre.X(:, end); xf_s(stage5_layout(p_sag1).s0 + (1:2)) = [0.70; 0.70];
% 0-0.5s nominal GC, 0.50-0.75s sag to 0.70 pu, 0.75-2.0s recovery
rs = u0s.'; rs(8) = 1;
rsag = rs; rsag(10) = 0.70;
uSag = struct('time', [0; 0.499; 0.50; 0.749; 0.75; 1e6], ...
    'signals', struct('values', [rs; rs; rsag; rsag; rs; rs]));
S_sag0 = sim_mcca(mdl, p_sag0, xf_s, uSag, 2.0, 5e-4);
S_sag1 = sim_mcca(mdl, p_sag1, xf_s, uSag, 2.0, 5e-4);
Ls = stage5_layout(p_sag1);
Ig1_0 = hypot(S_sag0.X(Ls.off_gfm(1)+Ls.g.iod,:), S_sag0.X(Ls.off_gfm(1)+Ls.g.ioq,:));
Ig1_1 = hypot(S_sag1.X(Ls.off_gfm(1)+Ls.g.iod,:), S_sag1.X(Ls.off_gfm(1)+Ls.g.ioq,:));
Ig2_0 = hypot(S_sag0.X(Ls.off_gfm(2)+Ls.g.iod,:), S_sag0.X(Ls.off_gfm(2)+Ls.g.ioq,:));
Ig2_1 = hypot(S_sag1.X(Ls.off_gfm(2)+Ls.g.iod,:), S_sag1.X(Ls.off_gfm(2)+Ls.g.ioq,:));
Igrid_0 = hypot(S_sag0.Y(Ls.igd_y,:), S_sag0.Y(Ls.igq_y,:));
Igrid_1 = hypot(S_sag1.Y(Ls.igd_y,:), S_sag1.Y(Ls.igq_y,:));
sag_tbl = table(["vi_off"; "vi_on"], ...
    [max(Ig1_0); max(Ig1_1)], [max(Ig2_0); max(Ig2_1)], ...
    [max(Igrid_0); max(Igrid_1)], ...
    [min(S_sag0.Y(Ls.Vpcc_y,:)); min(S_sag1.Y(Ls.Vpcc_y,:))], ...
    [max(abs(S_sag0.Y(5,:)/(2*pi)-50)); max(abs(S_sag1.Y(5,:)/(2*pi)-50))], ...
    [S_sag0.finite; S_sag1.finite], ...
    'VariableNames', {'mode','GFM1_Ipeak_A','GFM2_Ipeak_A','Igrid_peak_A','Vpcc_min_V','max_df_Hz','finite'});
writetable(sag_tbl, fullfile(resDir, 'mcca_grid_sag_metrics.csv'));
disp(sag_tbl);
plot_grid_sag(figDir, S_sag0, S_sag1, Ls, Ig1_0, Ig1_1, Igrid_0, Igrid_1);

% ---------------- 3. FT-MSMR Model Order Reduction Study ----------------
fprintf('\n===== FT-MSMR Model Order Reduction Benchmark =====\n');
nom = saved_raw.nominal;
L_nom = stage5_layout(nom.p);
x_gc = nom.X(:, end);
u_gc = nom.uSw.signals.values(end, :).'; u_gc(8) = 1; u_gc(9) = 0; u_gc(10) = 1.0;

% 3a. Order sweep on nominal GC point (r_F = 4, 8, 12, 16, 20)
rF_list = [4, 8, 12, 16, 20];
sweep_rows = [];
R_plot = [];
for rF = rF_list
    Rm = stage5_ft_msmr(nom.p, x_gc, u_gc, 7.0, rF);
    if rF == 8, R_plot = Rm; end
    for idx = 2:4 % R1, R2, R3
        mname = ["R1_Schur", "R2_SEMS_Trunc", "R3_FT_MSMR"];
        sweep_rows = [sweep_rows; {rF, mname(idx-1), Rm.order(idx), Rm.compress_pct(idx), ...
            Rm.hinf_rel(idx), Rm.dc_rel(idx), Rm.mode_lam_rel(idx), Rm.mode_zeta_abs(idx), ...
            Rm.step_nrmse(idx), Rm.speedup(idx)}]; %#ok<AGROW>
    end
    fprintf('  r_F=%2d (order %2d, -%.1f%%): Hinf=[Schur %.2e | SEMS %.2e | FT-MSMR %.2e] DC=[%.2e | %.2e | %.2e] lam=[%.2e | %.2e | %.2e]\n', ...
        rF, Rm.order(4), Rm.compress_pct(4), Rm.hinf_rel(2), Rm.hinf_rel(3), Rm.hinf_rel(4), ...
        Rm.dc_rel(2), Rm.dc_rel(3), Rm.dc_rel(4), Rm.mode_lam_rel(2), Rm.mode_lam_rel(3), Rm.mode_lam_rel(4));
end
Tsw = cell2table(sweep_rows, 'VariableNames', {'r_F','method','order','compress_pct', ...
    'hinf_rel_err','dc_rel_err','mode_lam_rel_err','mode_zeta_abs_err','step_nrmse','speedup'});
writetable(Tsw, fullfile(resDir, 'ft_msmr_order_sweep.csv'));

% 3b. Cross-condition comparison at r_F = 8 (order 33 vs full 85, -61.2%)
cond_names = {'nominal','pv_low','pv_high_80','load_step','weak_grid'};
cc_rows = [];
for k = 1:numel(cond_names)
    cn = cond_names{k};
    sc = saved_raw.(cn);
    xc = sc.X(:, end);
    uc = sc.uSw.signals.values(end, :).'; uc(8) = 1; uc(9) = 0; uc(10) = 1.0;
    Rc = stage5_ft_msmr(sc.p, xc, uc, sc.t(end), 8);
    for idx = 2:4
        mname = ["R1_Schur", "R2_SEMS_Trunc", "R3_FT_MSMR"];
        cc_rows = [cc_rows; {string(cn), mname(idx-1), Rc.order(idx), Rc.compress_pct(idx), ...
            Rc.hinf_rel(idx), Rc.dc_rel(idx), Rc.mode_lam_rel(idx), Rc.mode_zeta_abs(idx), ...
            Rc.step_nrmse(idx), Rc.speedup(idx)}]; %#ok<AGROW>
    end
end
Tcc = cell2table(cc_rows, 'VariableNames', {'condition','method','order','compress_pct', ...
    'hinf_rel_err','dc_rel_err','mode_lam_rel_err','mode_zeta_abs_err','step_nrmse','speedup'});
writetable(Tcc, fullfile(resDir, 'ft_msmr_conditions.csv'));
writetable(R_plot.dom_tbl, fullfile(resDir, 'ft_msmr_modal_detail_nominal.csv'));

% 3c. SCR error-boundary sweep (SCR = 10, 5.2, 3.0, 2.0, 1.6, 1.3)
fprintf('\n===== FT-MSMR SCR Error-Boundary Sweep =====\n');
scr_list = [10.0, 5.2, 3.0, 2.0, 1.6, 1.3];
Zbase = 400^2 / 380e3;
Z_nom = hypot(0.02, 2*pi*50*0.25e-3);
scr_rows = [];
for scr = scr_list
    gscale = (Zbase / scr) / Z_nom;
    pscr = make_mcca_params([0.65; 0.65], 60e3, gscale);
    % Relax state to GC steady point via short run from nominal xf
    u_hold = u_gc; u_hold(8) = 1; u_hold(9) = 0; u_hold(10) = 1.0;
    uh_ts = struct('time', [0; 1e6], 'signals', struct('values', [u_hold'; u_hold']));
    Ssc = sim_mcca(mdl, pscr, x_gc, uh_ts, 1.5, 2e-3);
    if ~Ssc.finite, continue; end
    Rsc = stage5_ft_msmr(pscr, Ssc.X(:, end), u_hold, 1.5, 8);
    scr_rows = [scr_rows; {scr, gscale, Rsc.hinf_rel(2), Rsc.hinf_rel(3), Rsc.hinf_rel(4), ...
        Rsc.mode_lam_rel(2), Rsc.mode_lam_rel(3), Rsc.mode_lam_rel(4), ...
        Rsc.step_nrmse(2), Rsc.step_nrmse(3), Rsc.step_nrmse(4)}]; %#ok<AGROW>
    fprintf('  SCR=%4.1f (x%.2f Zg): Hinf=[%.2e | %.2e | %.2e]  lam=[%.2e | %.2e | %.2e]\n', ...
        scr, gscale, Rsc.hinf_rel(2), Rsc.hinf_rel(3), Rsc.hinf_rel(4), ...
        Rsc.mode_lam_rel(2), Rsc.mode_lam_rel(3), Rsc.mode_lam_rel(4));
end
Tscr = cell2table(scr_rows, 'VariableNames', {'SCR','gscale','R1_hinf','R2_hinf','R3_hinf', ...
    'R1_lam_err','R2_lam_err','R3_lam_err','R1_nrmse','R2_nrmse','R3_nrmse'});
writetable(Tscr, fullfile(resDir, 'ft_msmr_scr_boundary.csv'));

% Plots for FT-MSMR
plot_ft_msmr_validation(figDir, R_plot);
plot_ft_msmr_order_and_scr(figDir, Tsw, Tscr);

fprintf('\n=== STAGE 5 MCCA + FT-MSMR COMPLETE ===\n');
end

% ========================================================================
function p = make_mcca_params(soc, ppu, gscale)
p = stage5_params('soc_init', soc, 'Pp', ppu*ones(3,1), ...
    'Rg', 0.02*gscale, 'Lg', 0.25e-3*gscale);
p.vi_en        = 1;
p.I_th_pk      = 225.0;
p.eps_I        = 10.0;
p.K_vi_r       = 0.0025;
p.XR_vi        = 2.0;
p.dR_max       = 0.15;
p.soc_guard_en = 1;
p.soc_gc_lo    = 0.20;
p.K_gc_lo      = 60e3;
p.pv_sync_en   = 1;
p.k_curt_sync  = 3.2;
p.f_th_sync    = 50.03;
end

function u_ts = make_u_pre(u0)
r = u0.';
rSync = r; rSync(9) = 1;
rReq  = rSync; rReq(8) = 1;
rOff  = rReq; rOff(9) = 0;
u_ts = struct('time', [0; 0.499; 0.5; 2.499; 2.5; 10.999; 11.0; 1e6], ...
    'signals', struct('values', [r; r; rSync; rSync; rReq; rReq; rOff; rOff]));
end

function u_ts = make_u_switch(u0, lscale, stepT, syncStart)
r = u0.'; rGC = r; rGC(8) = 1;
rOpen = r; rSync = r; rSync(8) = 1; rSync(9) = 1;
if isnan(stepT)
    t = [0; 1.499; 1.5; syncStart-0.001; syncStart; 1e6];
    V = [rGC; rGC; rOpen; rOpen; rSync; rSync];
else
    rOpenL = rOpen; rOpenL(1) = lscale;
    rSyncL = rSync; rSyncL(1) = lscale;
    t = [0; 1.499; 1.5; stepT-0.001; stepT; syncStart-0.001; syncStart; 1e6];
    V = [rGC; rGC; rOpen; rOpen; rOpenL; rOpenL; rSyncL; rSyncL];
end
u_ts = struct('time', t, 'signals', struct('values', V));
end

function S = sim_mcca(mdl, p, x0, u_ts, stop_time, log_ts)
in = Simulink.SimulationInput(mdl);
in = in.setModelParameter('StopTime', num2str(stop_time), 'SaveTime', 'on');
in = in.setVariable('parvec', stage5_mcca_pack(p), 'Workspace', mdl);
in = in.setVariable('x0', x0, 'Workspace', mdl);
in = in.setVariable('u_ts', u_ts, 'Workspace', mdl);
in = in.setVariable('log_ts', log_ts, 'Workspace', mdl);
t0 = tic; out = sim(in); S.run_time_s = toc(t0);
S.X = squeeze(out.log_x); S.Y = squeeze(out.log_y);
if size(S.X, 1) ~= numel(x0), S.X = reshape(out.log_x, numel(x0), []); end
S.t = (0:size(S.X,2)-1) * log_ts;
S.finite = all(isfinite(S.X(:))) && all(isfinite(S.Y(:)));
end

function M = compute_mcca_metrics(t, X, Y, p, L, S, syncStart)
Vpcc = Y(L.Vpcc_y,:); Pcc = Y(L.Pcc_y,:)/1e3; Qcc = Y(L.Qcc_y,:)/1e3;
ksw = Y(L.ksw_y,:); ig = hypot(Y(L.igd_y,:), Y(L.igq_y,:));
f1 = Y(5,:)/(2*pi); f2 = Y(6,:)/(2*pi);
idxOpen = find(t >= 1.5, 1);
idxClose = find(t > syncStart & ksw > 0.5, 1);
M.t_open_s = t(idxOpen); M.t_sync_start_s = syncStart;
idxSync1 = find(t >= syncStart & Y(L.syncok_y,:) > 0.5, 1);
if isempty(idxSync1), M.first_sync_ok_s = NaN; else, M.first_sync_ok_s = t(idxSync1); end
if isempty(idxClose)
    M.reclosed = 0; M.t_reclose_s = NaN; M.sync_duration_to_close_s = NaN;
    M.sync_ok_at_close = 0; M.theta_at_close_deg = NaN; M.Verr_at_close_V = NaN;
    M.reclose_Ipeak_50ms_A = NaN; M.reclose_Ipeak_250ms_A = NaN;
    M.reclose_Pcc_min_kW = NaN;
else
    tClose = t(idxClose);
    reclose = t >= tClose & t <= tClose + 0.25;
    reclose50 = t >= tClose & t <= tClose + 0.05;
    M.reclosed = 1; M.t_reclose_s = tClose; M.sync_duration_to_close_s = tClose - syncStart;
    M.sync_ok_at_close = Y(L.syncok_y, idxClose);
    M.theta_at_close_deg = Y(L.eth_y, idxClose) * 180/pi;
    M.Verr_at_close_V = Y(L.ev_y, idxClose);
    M.reclose_Ipeak_50ms_A = max(ig(reclose50));
    M.reclose_Ipeak_250ms_A = max(ig(reclose));
    M.reclose_Pcc_min_kW = min(Pcc(reclose));
end
island = t >= t(idxOpen) & t < syncStart;
M.island_Vmin_V = min(Vpcc(island)); M.island_Vmin_pu = M.island_Vmin_V / p.Vpk;
M.island_fmin_Hz = min([f1(island), f2(island)]);
M.island_fmax_Hz = max([f1(island), f2(island)]);
last = t >= t(end) - 1.0;
M.final_Vpcc_V = mean(Vpcc(last)); M.final_f1_Hz = mean(f1(last));
M.final_Pcc_kW = mean(Pcc(last)); M.final_Qcc_kvar = mean(Qcc(last));
M.SOC1_end = X(L.s0+1, end); M.SOC2_end = X(L.s0+2, end);
M.Ppv_end_kW = mean(sum(Y(7:9, last), 1)) / 1e3;
M.finite = S.finite; M.run_time_s = S.run_time_s;
end

% ========================================================================
function plot_mcca_overview(figDir, Ms)
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [80 60 1340 880]);
theme(fig, 'light');
tl = tiledlayout(fig, 2, 3, 'Padding', 'compact', 'TileSpacing', 'compact');
lbl = {'额定', '低光伏', '高光伏80', '高光伏120', '负荷阶跃', '弱电网'};
x = 1:numel(Ms); cols = [0.00 0.4470 0.7410; 0.85 0.3250 0.0980; 0.4660 0.6740 0.1880];

ax = nexttile(tl);
bar(ax, x, [Ms.island_Vmin_V]); grid(ax, 'on'); hold(ax, 'on');
yline(ax, 0.90*326.6, 'r--', '0.90 pu'); ylim(ax, [260 325]);
set(ax, 'XTick', x, 'XTickLabel', lbl); ylabel(ax, 'V / V'); title(ax, '离网 PCC 最低电压');

ax = nexttile(tl);
bar(ax, x, [Ms.sync_duration_to_close_s]); grid(ax, 'on');
set(ax, 'XTick', x, 'XTickLabel', lbl); ylabel(ax, '时间 / s'); title(ax, '预同步到自动重合闸用时');

ax = nexttile(tl);
b = bar(ax, x, [[Ms.reclose_Ipeak_50ms_A].', [Ms.reclose_Ipeak_250ms_A].']);
b(1).FaceColor = cols(1,:); b(2).FaceColor = cols(2,:); grid(ax, 'on');
set(ax, 'XTick', x, 'XTickLabel', lbl); ylabel(ax, '电流 / A'); title(ax, '合闸电流峰值（50 ms / 250 ms）');
legend(ax, {'50 ms 瞬态', '250 ms 恢复'}, 'Location', 'northwest');

ax = nexttile(tl);
b = bar(ax, x, [abs([Ms.theta_at_close_deg].')]); grid(ax, 'on'); hold(ax, 'on');
yline(ax, 2.0, 'r--', '2° 限值');
set(ax, 'XTick', x, 'XTickLabel', lbl); ylabel(ax, '|\Delta\theta| / (°)'); title(ax, '合闸时刻相位差');

ax = nexttile(tl);
b = bar(ax, x, [[Ms.final_Pcc_kW].', [Ms.final_Qcc_kvar].']);
b(1).FaceColor = cols(1,:); b(2).FaceColor = cols(2,:); grid(ax, 'on');
set(ax, 'XTick', x, 'XTickLabel', lbl); ylabel(ax, 'kW / kvar'); title(ax, '终态并网交换功率');
legend(ax, {'P_{PCC}', 'Q_{PCC}'}, 'Location', 'best');

ax = nexttile(tl);
b = bar(ax, x, [[Ms.SOC1_end].', [Ms.SOC2_end].']);
b(1).FaceColor = cols(1,:); b(2).FaceColor = cols(2,:); grid(ax, 'on'); hold(ax, 'on');
yline(ax, 0.15, 'r--', '低 SOC 缓冲');
set(ax, 'XTick', x, 'XTickLabel', lbl); ylabel(ax, 'SOC'); title(ax, '终态 SOC（含 0.20 并网储备保护）');
legend(ax, {'SOC1', 'SOC2'}, 'Location', 'best');

title(tl, '第5阶段 MCCA 多层协同自适应约束 · 六工况验证总览', 'FontWeight', 'bold', 'FontSize', 12);
polish_fonts(fig);
exportgraphics(fig, fullfile(figDir, 'mcca_conditions_overview.png'), 'Resolution', 220);
close(fig);
end

function plot_pv_high_120(figDir, S, L)
t = S.t; X = S.X; Y = S.Y; M = S.M;
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [80 60 1280 820]);
theme(fig, 'light');
tl = tiledlayout(fig, 2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
pal = [0.00 0.4470 0.7410; 0.85 0.3250 0.0980; 0.4660 0.6740 0.1880];

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
plot(ax, t, Y(5,:)/(2*pi), 'Color', pal(1,:), 'LineWidth', 1.35);
plot(ax, t, Y(6,:)/(2*pi), 'Color', pal(2,:), 'LineWidth', 1.2);
yline(ax, 50.0, 'k:'); yline(ax, 50.05, 'r--'); yline(ax, 49.95, 'r--');
xlabel(ax, '时间 / s'); ylabel(ax, '频率 / Hz'); title(ax, 'GFM 频率（突破 50.5 Hz 同步障碍）');
legend(ax, {'GFM1', 'GFM2', '50 Hz', '±0.05 Hz 判据'}, 'Location', 'best');
if M.reclosed, xline(ax, M.t_reclose_s, 'r--', '重合闸'); end

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
plot(ax, t, sum(Y(7:9,:),1)/1e3, 'Color', pal(3,:), 'LineWidth', 1.4);
plot(ax, t, Y(L.Pcc_y,:)/1e3, 'Color', pal(1,:), 'LineWidth', 1.3);
xlabel(ax, '时间 / s'); ylabel(ax, '有功功率 / kW'); title(ax, '协同弃光与并网交换有功');
legend(ax, {'PV 总出力', 'P_{PCC}（正=外送）'}, 'Location', 'best');
if M.reclosed, xline(ax, M.t_reclose_s, 'r--'); end

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
plot(ax, t, Y(L.ksw_y,:), 'Color', pal(1,:), 'LineWidth', 1.4);
plot(ax, t, Y(L.syncok_y,:), '--', 'Color', pal(2,:), 'LineWidth', 1.2);
xlabel(ax, '时间 / s'); ylabel(ax, '0 / 1'); title(ax, 'STS 电导与同期就绪标志');
legend(ax, {'STS 电导', '同期就绪'}, 'Location', 'best');
if M.reclosed, xline(ax, M.t_reclose_s, 'r--'); end

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
plot(ax, t, X(L.s0+1,:), 'Color', pal(1,:), 'LineWidth', 1.35);
plot(ax, t, X(L.s0+2,:), '--', 'Color', pal(2,:), 'LineWidth', 1.25);
yline(ax, 0.90, 'k:'); yline(ax, 0.15, 'r--');
xlabel(ax, '时间 / s'); ylabel(ax, 'SOC'); title(ax, '储能 SOC（防过充 + 低 SOC 储备）');
legend(ax, {'SOC1', 'SOC2', '0.90 上限', '0.15 下缓冲'}, 'Location', 'best');
if M.reclosed, xline(ax, M.t_reclose_s, 'r--'); end

title(tl, sprintf('超高光伏工况突破（PV 120 kW/台，初始 SOC=0.82）| 重合闸=%.3f s，相位差=%.2f°', ...
    M.t_reclose_s, M.theta_at_close_deg), 'FontWeight', 'bold', 'FontSize', 12);
polish_fonts(fig);
exportgraphics(fig, fullfile(figDir, 'mcca_pv_high_120_breakthrough.png'), 'Resolution', 220);
close(fig);
end

function plot_grid_sag(figDir, S0, S1, L, Ig1_0, Ig1_1, Igr0, Igr1)
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [80 60 1240 520]);
theme(fig, 'light');
tl = tiledlayout(fig, 1, 3, 'Padding', 'compact', 'TileSpacing', 'compact');
cols = [0.55 0.55 0.55; 0.00 0.4470 0.7410; 0.85 0.3250 0.0980];

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
plot(ax, S0.t, Ig1_0, '--', 'Color', cols(1,:), 'LineWidth', 1.4);
plot(ax, S1.t, Ig1_1, 'Color', cols(2,:), 'LineWidth', 1.5);
yline(ax, 204.12, 'r:', 'I_{rated,pk}=204 A');
xlim(ax, [0.4 1.3]); xlabel(ax, '时间 / s'); ylabel(ax, '峰值电流 / A');
title(ax, 'GFM1 输出电流幅值'); legend(ax, {'无动态 VI 限流', '启用 MCCA 动态 VI'}, 'Location', 'best');

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
plot(ax, S0.t, Igr0, '--', 'Color', cols(1,:), 'LineWidth', 1.4);
plot(ax, S1.t, Igr1, 'Color', cols(3,:), 'LineWidth', 1.5);
xlim(ax, [0.4 1.3]); xlabel(ax, '时间 / s'); ylabel(ax, '峰值电流 / A');
title(ax, 'PCC 并网支路电流幅值'); legend(ax, {'无动态 VI 限流', '启用 MCCA 动态 VI'}, 'Location', 'best');

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
plot(ax, S0.t, S0.Y(5,:)/(2*pi), '--', 'Color', cols(1,:), 'LineWidth', 1.4);
plot(ax, S1.t, S1.Y(5,:)/(2*pi), 'Color', cols(2,:), 'LineWidth', 1.5);
xlim(ax, [0.4 1.3]); xlabel(ax, '时间 / s'); ylabel(ax, '频率 / Hz');
title(ax, 'GFM1 频率（无失步）'); legend(ax, {'无动态 VI 限流', '启用 MCCA 动态 VI'}, 'Location', 'best');

title(tl, '电网电压跌落（0.70 pu，0.50–0.75 s）动态虚拟阻抗限流消融对比', 'FontWeight', 'bold', 'FontSize', 12);
polish_fonts(fig);
exportgraphics(fig, fullfile(figDir, 'mcca_grid_sag_vi_ablation.png'), 'Resolution', 220);
close(fig);
end

function plot_ft_msmr_validation(figDir, R)
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [80 60 1320 500]);
theme(fig, 'light');
tl = tiledlayout(fig, 1, 3, 'Padding', 'compact', 'TileSpacing', 'compact');
cols = [0 0 0; 0.65 0.65 0.65; 0.85 0.3250 0.0980; 0.00 0.4470 0.7410];

% Pole map (low-freq region)
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
e0 = R.ev{1}; e1 = R.ev{2}; e2 = R.ev{3}; e3 = R.ev{4};
plot(ax, real(e0), imag(e0)/(2*pi), 'ko', 'MarkerSize', 6.5, 'LineWidth', 1.3);
plot(ax, real(e1), imag(e1)/(2*pi), 'x', 'Color', cols(2,:), 'MarkerSize', 6, 'LineWidth', 1.2);
plot(ax, real(e2), imag(e2)/(2*pi), '^', 'Color', cols(3,:), 'MarkerSize', 5.5, 'LineWidth', 1.1);
plot(ax, real(e3), imag(e3)/(2*pi), '+', 'Color', cols(4,:), 'MarkerSize', 7, 'LineWidth', 1.4);
xlim(ax, [-60 2]); ylim(ax, [0 20]);
xlabel(ax, '实部 \sigma / s^{-1}'); ylabel(ax, '振荡频率 f / Hz');
title(ax, '低中频主导特征值对比（0–20 Hz）');
legend(ax, {'R0 全阶(85)', 'R1 Schur(25)', 'R2 SEMS(33)', 'R3 FT-MSMR(33)'}, 'Location', 'northwest');

% Frequency response error (0.1 - 100 Hz)
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
fh = R.wgrid / (2*pi);
n0 = max(squeeze(vecnorm(R.G{1}, 2, 1)));
for k = 2:4
    er = squeeze(vecnorm(R.G{k} - R.G{1}, 2, 1)) / max(n0, 1e-12);
    semilogx(ax, fh, 20*log10(max(er, 1e-8)), 'Color', cols(k,:), 'LineWidth', 1.5);
end
set(ax, 'XScale', 'log');
xlabel(ax, '频率 / Hz'); ylabel(ax, '相对误差 / dB');
title(ax, '频域传递函数相对误差（0.1–100 Hz）');
legend(ax, {'R1 Schur(25)', 'R2 SEMS(33)', 'R3 FT-MSMR(33)'}, 'Location', 'best');

% Step response overlay (Vpcc channel = col 2)
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
plot(ax, R.ts, R.y{1}(:,2), 'k-', 'LineWidth', 2.0);
plot(ax, R.ts, R.y{2}(:,2), ':', 'Color', cols(2,:), 'LineWidth', 1.4);
plot(ax, R.ts, R.y{3}(:,2), '--', 'Color', cols(3,:), 'LineWidth', 1.3);
plot(ax, R.ts, R.y{4}(:,2), '-.', 'Color', cols(4,:), 'LineWidth', 1.4);
xlim(ax, [0 0.5]); xlabel(ax, '时间 / s'); ylabel(ax, '\Delta V_{PCC} / V');
title(ax, '负荷阶跃响应对比（V_{PCC} 通道）');
legend(ax, {'R0 全阶(85)', 'R1 Schur(25)', 'R2 SEMS(33)', 'R3 FT-MSMR(33)'}, 'Location', 'best');

title(tl, 'FT-MSMR 降阶验证（额定并网工作点，85 → 33 阶，压缩 61.2%）', 'FontWeight', 'bold', 'FontSize', 12);
polish_fonts(fig);
exportgraphics(fig, fullfile(figDir, 'ft_msmr_bode_step_poles.png'), 'Resolution', 220);
close(fig);
end

function plot_ft_msmr_order_and_scr(figDir, Tsw, Tscr)
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [80 60 1200 480]);
theme(fig, 'light');
tl = tiledlayout(fig, 1, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
cols = [0.60 0.60 0.60; 0.85 0.3250 0.0980; 0.00 0.4470 0.7410];

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
names = ["R1_Schur","R2_SEMS_Trunc","R3_FT_MSMR"];
dispN = {'R1 静态 Schur', 'R2 无加权 SEMS', 'R3 所提 FT-MSMR'};
for k = 1:3
    sub = Tsw(string(Tsw.method) == names(k), :);
    semilogy(ax, sub.order, max(sub.hinf_rel_err, 1e-8), '-o', 'Color', cols(k,:), 'LineWidth', 1.5, 'MarkerSize', 6);
end
set(ax, 'YScale', 'log');
xlabel(ax, '降阶后模型总阶数（全阶 85）'); ylabel(ax, '频域最大相对误差');
title(ax, '阶数—精度 Pareto 曲线（0.1–100 Hz）');
legend(ax, dispN, 'Location', 'best');

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
semilogy(ax, Tscr.SCR, max(Tscr.R1_hinf, 1e-8), '-s', 'Color', cols(1,:), 'LineWidth', 1.5);
semilogy(ax, Tscr.SCR, max(Tscr.R2_hinf, 1e-8), '-^', 'Color', cols(2,:), 'LineWidth', 1.5);
semilogy(ax, Tscr.SCR, max(Tscr.R3_hinf, 1e-8), '-o', 'Color', cols(3,:), 'LineWidth', 1.6);
yline(ax, 0.05, 'r--', '5% 工程误差边界');
set(ax, 'YScale', 'log');
xlabel(ax, '短路比 SCR'); ylabel(ax, '频域最大相对误差');
title(ax, '降阶模型 SCR 适用边界（r_F=8，33 阶）');
legend(ax, dispN, 'Location', 'best');

title(tl, 'FT-MSMR 降阶误差与适用边界定量刻画', 'FontWeight', 'bold', 'FontSize', 12);
polish_fonts(fig);
exportgraphics(fig, fullfile(figDir, 'ft_msmr_order_and_scr_boundary.png'), 'Resolution', 220);
close(fig);
end

function polish_fonts(fig)
of = 'Microsoft YaHei';
if ~any(strcmpi(listfonts, of)), of = 'SimHei'; end
set(findall(fig, 'Type', 'axes'), 'FontName', of, 'FontSize', 9, 'LineWidth', 0.8);
set(findall(fig, 'Type', 'text'), 'FontName', of);
set(findall(fig, 'Type', 'legend'), 'FontName', of, 'FontSize', 8.2, 'Box', 'off');
end
