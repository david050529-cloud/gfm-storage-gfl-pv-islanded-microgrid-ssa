function run_stage5()
%RUN_STAGE5  Build and validate the stage-5 grid-interface model.
%   One nominal sequence: grid-connected -> planned islanding ->
%   pre-synchronization -> automatic reconnection. No multi-condition sweep.

here = fileparts(mfilename('fullpath'));
modelRoot = fileparts(fileparts(here));
addpath(fullfile(modelRoot, 'analysis'), here);
modelsDir = fullfile(here, 'models');
resultsDir = fullfile(here, 'results');
figuresDir = fullfile(here, 'figures');
for d = {modelsDir, resultsDir, figuresDir}
    if ~isfolder(d{1}), mkdir(d{1}); end
end

p0 = mg_default_params('extension', 'soc_mode', 2, 'soc_init', [0.95; 0.90]);
[xb, ws, info] = mg_equilibrium(p0);
p = stage5_params('soc_init', [0.95; 0.90]);
L = stage5_layout(p);
u0 = [info.u0; 0; 0];
u0 = u0(:);

% ---------- 1) Grid-connected initialization from an islanded state ----------
uPre = make_u_pre(u0);
xIsland = [xb; zeros(7, 1)];
build_stage5_model(p, xIsland, uPre, 2e-3, 8.5, u0);
[pre] = sim_stage5(p, xIsland, uPre, 8.5, 2e-3);
Xp = pre.X; Yp = pre.Y; tp = pre.t;
if ~pre.finite, error('run_stage5:pre', 'Initialization run has non-finite values.'); end
xf = Xp(:, end);
save(fullfile(resultsDir, 'pretest_grid_state.mat'), 'xf', 'p', 'Xp', 'Yp', 'tp');
fprintf('[stage5] initialization: t=%.3f, Vpcc=%.2f, Pcc=%.2f kW, SOC=[%.4f %.4f]\n', ...
    tp(end), Yp(L.Vpcc_y, end), Yp(L.Pcc_y, end)/1e3, Xp(L.s0+1, end), Xp(L.s0+2, end));

% ---------- 2) Nominal switching sequence from the grid-connected state ----------
uSw = make_u_switch(u0);
build_stage5_model(p, xf, uSw, 1e-3, 11, u0);
S = sim_stage5(p, xf, uSw, 11, 1e-3);
X = S.X; Y = S.Y; t = S.t;
if ~S.finite, error('run_stage5:run', 'Switching run has non-finite values.'); end
fprintf('[stage5] switching run: Nt=%d, t_end=%.3f s, finite=%d\n', numel(t), t(end), S.finite);

% ---------- 3) Save data ----------
tag = 'stage5_nominal_switching';
save(fullfile(resultsDir, [tag '_raw.mat']), 'X', 'Y', 't', 'p', 'xf', 'uSw', 'uPre');
W = reconstruct_abc(X, t, p, p.ws);
write_waveforms(fullfile(resultsDir, [tag '_waveforms_abc.csv']), W);
M = compute_stage5_metrics(t, X, Y, p, L, S);
T = table(t(:), Y(L.Vpcc_y, :).', Y(L.Vg_y, :).', Y(5, :).'/(2*pi), Y(6, :).'/(2*pi), ...
    Y(L.Pcc_y, :).'/1e3, Y(L.Qcc_y, :).'/1e3, Y(L.eth_y, :).'*180/pi, ...
    Y(L.ev_y, :).', Y(L.ksw_y, :).', Y(L.syncok_y, :).', Y(L.igd_y, :).', ...
    Y(L.igq_y, :).', sum(Y(1:2, :), 1).'/1e3, sum(Y(7:9, :), 1).'/1e3, ...
    X(L.s0+1, :).', X(L.s0+2, :).', 'VariableNames', ...
    {'t_s', 'Vpcc_V', 'Vgrid_V', 'f_GFM1_Hz', 'f_GFM2_Hz', 'Pcc_kW', 'Qcc_kvar', ...
     'theta_err_deg', 'V_err_V', 'STS', 'sync_ok', 'Igrid_d_A', 'Igrid_q_A', ...
     'Pg_total_kW', 'Ppv_total_kW', 'SOC1', 'SOC2'});
writetable(T, fullfile(resultsDir, [tag '_timeseries.csv']));
writetable(struct2table(M), fullfile(resultsDir, [tag '_metrics.csv']));
save(fullfile(resultsDir, 'stage5_summary.mat'), 'M', 'p', 'L');

% ---------- 4) Figures ----------
plot_switching_response(figuresDir, tag, t, X, Y, p, L, M);
plot_waveforms(figuresDir, tag, t, W, Y, p, L);
plot_reclose_zoom(figuresDir, tag, t, X, Y, p, L, M);
fprintf('[stage5] complete: t_close=%.3f s, sync_ok=%d, eth=%.2f deg, ev=%.3f V\n', ...
    M.t_reclose_s, M.sync_ok_at_close, M.theta_at_close_deg, M.Verr_at_close_V);
fprintf('[stage5] islanding: Vmin=%.2f V (%.3f pu), fmax=%.4f Hz, t_settle=%.3f s\n', ...
    M.island_Vmin_V, M.island_Vmin_pu, M.island_fmax_Hz, M.island_settle_s);
fprintf('[stage5] reclose: Ipeak=%.1f A, Pcc_min=%.2f kW, Vmin=%.2f V\n', ...
    M.reclose_Ipeak_A, M.reclose_Pcc_min_kW, M.reclose_Vmin_V);
end

% ========================================================================
function u_ts = make_u_pre(u0)
r = u0.';
rSync = r; rSync(9) = 1;
rReq  = rSync; rReq(8) = 1;
rOff  = rReq; rOff(9) = 0;
u_ts = struct('time', [0; 0.499; 0.5; 4.499; 4.5; 5.399; 5.4; 1e6], ...
    'signals', struct('values', [r; r; rSync; rSync; rReq; rReq; rOff; rOff]));
end

function u_ts = make_u_switch(u0)
r = u0.';                % open, no pre-sync
rGC = r; rGC(8) = 1;     % closed, no pre-sync
rSync = r; rSync(9) = 1; % open, pre-sync on
rReq = rSync; rReq(8) = 1; % close request with pre-sync
rRel = rGC; rRel(9) = 0;   % closed, release pre-sync
t = [0; 1.499; 1.5; 2.999; 3.0; 6.999; 7.0; 8.199; 8.2; 1e6];
V = [rGC; rGC; r; r; rSync; rSync; rReq; rReq; rRel; rRel];
u_ts = struct('time', t, 'signals', struct('values', V));
end

function S = sim_stage5(p, x0, u_ts, stop_time, log_ts)
mdl = 's5_grid_interface_soc';
in = Simulink.SimulationInput(mdl);
in = in.setModelParameter('StopTime', num2str(stop_time), 'SaveTime', 'on');
in = in.setVariable('parvec', stage5_pack(p), 'Workspace', mdl);
in = in.setVariable('x0', x0, 'Workspace', mdl);
in = in.setVariable('u_ts', u_ts, 'Workspace', mdl);
in = in.setVariable('log_ts', log_ts, 'Workspace', mdl);
t0 = tic;
out = sim(in);
S.run_time_s = toc(t0);
S.X = squeeze(out.log_x);
S.Y = squeeze(out.log_y);
if size(S.X, 1) ~= numel(x0), S.X = reshape(out.log_x, numel(x0), []); end
S.t = (0:size(S.X, 2)-1) * log_ts;
S.finite = all(isfinite(S.X(:))) && all(isfinite(S.Y(:)));
end

% ========================================================================
function M = compute_stage5_metrics(t, X, Y, p, L, S)
dt = t(2) - t(1);
Vpcc = Y(L.Vpcc_y, :);
Vg = Y(L.Vg_y, :);
Pcc = Y(L.Pcc_y, :) / 1e3;
Qcc = Y(L.Qcc_y, :) / 1e3;
ksw = Y(L.ksw_y, :);
f1 = Y(5, :) / (2*pi);
f2 = Y(6, :) / (2*pi);
ig = hypot(Y(L.igd_y, :), Y(L.igq_y, :));

idxOpen = find(t >= 1.5, 1);
idxClose = find(t > 5 & ksw > 0.5, 1);
if isempty(idxClose), error('run_stage5:noclose', 'Reclosure did not occur.'); end
tOpen = t(idxOpen); tClose = t(idxClose);
island = t >= tOpen & t <= 3.0;
reclose = t >= tClose & t <= tClose + 0.25;
reclose50 = t >= tClose & t <= tClose + 0.05;
idxSync1 = find(t >= 3.0 & Y(L.syncok_y, :) > 0.5, 1);

M.t_open_s = tOpen;
M.t_reclose_s = tClose;
M.t_sync_start_s = 3.0;
if isempty(idxSync1), M.first_sync_ok_s = NaN; else, M.first_sync_ok_s = t(idxSync1); end
M.sync_duration_to_close_s = tClose - 3.0;
M.sync_ok_at_close = Y(L.syncok_y, idxClose);
M.theta_at_close_deg = Y(L.eth_y, idxClose) * 180/pi;
M.Verr_at_close_V = Y(L.ev_y, idxClose);
M.Vpcc_pre_island_V = Y(L.Vpcc_y, idxOpen-1);
M.Pcc_pre_island_kW = Pcc(idxOpen-1);
M.Qcc_pre_island_kvar = Qcc(idxOpen-1);
M.island_Vmin_V = min(Vpcc(island));
M.island_Vmax_V = max(Vpcc(island));
M.island_Vmin_pu = M.island_Vmin_V / p.Vpk;
M.island_fmin_Hz = min([f1(island), f2(island)]);
M.island_fmax_Hz = max([f1(island), f2(island)]);
Visl_end = mean(Vpcc(t >= 2.5 & t <= 3.0));
fisl_end = mean(f1(t >= 2.5 & t <= 3.0));
bandV = abs(Vpcc - Visl_end) <= 0.02 * Visl_end;
outV = find(~bandV & t >= tOpen & t <= 3.0, 1, 'last');
if isempty(outV), M.island_settle_s = 0;
else, M.island_settle_s = t(outV) + dt - tOpen; end
M.island_V_end_V = Visl_end;
M.island_f_end_Hz = fisl_end;
M.reclose_Ipeak_A = max(ig(reclose));
[M.reclose_Ipeak_250ms_A, idxPk250] = max(ig(reclose));
tRec = t(reclose); M.reclose_Ipeak_250ms_dt_s = tRec(idxPk250) - tClose;
[M.reclose_Ipeak_50ms_A, idxPk50] = max(ig(reclose50));
tRec50 = t(reclose50); M.reclose_Ipeak_50ms_dt_s = tRec50(idxPk50) - tClose;
M.reclose_Pcc_min_kW = min(Pcc(reclose));
M.reclose_Pcc_max_kW = max(Pcc(reclose));
M.reclose_Vmin_V = min(Vpcc(reclose));
M.reclose_Vmax_V = max(Vpcc(reclose));
last = t >= t(end) - 1.0;
M.final_Vpcc_V = mean(Vpcc(last));
M.final_Vpcc_pu = M.final_Vpcc_V / p.Vpk;
M.final_f1_Hz = mean(f1(last));
M.final_Pcc_kW = mean(Pcc(last));
M.final_Qcc_kvar = mean(Qcc(last));
M.final_ig_rms_A = sqrt(mean(ig(last).^2));
M.SOC1_end = X(L.s0+1, end);
M.SOC2_end = X(L.s0+2, end);
M.N = L.N;
M.n_samples = numel(t);
M.stop_time = t(end);
M.finite = S.finite;
M.run_time_s = S.run_time_s;
end

% ========================================================================
function W = reconstruct_abc(X, t, p, ws)
L = mg_layout(p); Nt = numel(t); th = ws * t;
W.t = t;
W.Vabc = zeros(p.NB, 3, Nt);
for b = 1:p.NB
    vb = L.b0 + 2*(b-1);
    W.Vabc(b, :, :) = reshape(dq_to_abc(X(vb+1, :), X(vb+2, :), th), 1, 3, []);
end
W.Igfm = zeros(p.m, 3, Nt);
for g = 1:p.m
    off = L.off_gfm(g); delta = X(off+L.g.delta, :);
    iod = X(off+L.g.iod, :); ioq = X(off+L.g.ioq, :);
    iocd = cos(delta).*iod - sin(delta).*ioq;
    iocq = sin(delta).*iod + cos(delta).*ioq;
    W.Igfm(g, :, :) = reshape(dq_to_abc(iocd, iocq, th), 1, 3, []);
end
W.Igfl = zeros(p.n, 3, Nt);
for j = 1:p.n
    off = L.off_gfl(j); delta = X(off+L.p.delta, :);
    iod = X(off+L.p.iod, :); ioq = X(off+L.p.ioq, :);
    iocd = cos(delta).*iod - sin(delta).*ioq;
    iocq = sin(delta).*iod + cos(delta).*ioq;
    W.Igfl(j, :, :) = reshape(dq_to_abc(iocd, iocq, th), 1, 3, []);
end
W.Iload = zeros(p.NB, 3, Nt);
for z = 1:p.NB
    off = L.r0 + 2*(z-1);
    W.Iload(z, :, :) = reshape(dq_to_abc(X(off+1, :), X(off+2, :), th), 1, 3, []);
end
end

function abc = dq_to_abc(d, q, th)
abc = zeros(3, numel(th));
for k = 1:3
    a = th - (k-1)*2*pi/3;
    abc(k, :) = d.*cos(a) - q.*sin(a);
end
end

function write_waveforms(path, W)
names = {'t_s'}; cols = {W.t(:)};
for b = 1:size(W.Vabc, 1)
    for ph = 1:3
        names{end+1} = sprintf('Vbus%d_%s_V', b, char('a'+ph-1)); %#ok<AGROW>
        cols{end+1} = squeeze(W.Vabc(b, ph, :)); %#ok<AGROW>
    end
end
for g = 1:size(W.Igfm, 1)
    for ph = 1:3
        names{end+1} = sprintf('Igfm%d_%s_A', g, char('a'+ph-1)); %#ok<AGROW>
        cols{end+1} = squeeze(W.Igfm(g, ph, :)); %#ok<AGROW>
    end
end
for j = 1:size(W.Igfl, 1)
    for ph = 1:3
        names{end+1} = sprintf('Igfl%d_%s_A', j, char('a'+ph-1)); %#ok<AGROW>
        cols{end+1} = squeeze(W.Igfl(j, ph, :)); %#ok<AGROW>
    end
end
for z = 1:size(W.Iload, 1)
    for ph = 1:3
        names{end+1} = sprintf('Iload%d_%s_A', z, char('a'+ph-1)); %#ok<AGROW>
        cols{end+1} = squeeze(W.Iload(z, ph, :)); %#ok<AGROW>
    end
end
T = table();
for k = 1:numel(names), T.(names{k}) = cols{k}; end
writetable(T, path);
end

% ========================================================================
function plot_switching_response(figdir, tag, t, X, Y, p, L, M)
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [80 60 1280 860]);
theme(fig, 'light');
tl = tiledlayout(fig, 3, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
pal = [0.00 0.4470 0.7410; 0.85 0.3250 0.0980; 0.4660 0.6740 0.1880];
ev = [M.t_open_s, M.t_sync_start_s, M.t_reclose_s, 8.2];
evl = {'open', 'sync on', 'reclose', 'sync off'};

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
plot(ax, t, Y(L.Vpcc_y, :), 'Color', pal(1, :), 'LineWidth', 1.3);
plot(ax, t, Y(L.Vg_y, :), 'k--', 'LineWidth', 1.0);
xlabel(ax, 'Time / s'); ylabel(ax, 'V / V'); title(ax, 'PCC and grid voltage');
legend(ax, {'PCC', 'grid'}, 'Location', 'best');
add_events(ax, ev, evl);

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
plot(ax, t, Y(5, :)/(2*pi), 'Color', pal(1, :), 'LineWidth', 1.3);
plot(ax, t, Y(6, :)/(2*pi), 'Color', pal(2, :), 'LineWidth', 1.2);
plot(ax, t, (p.wg_grid/(2*pi))*ones(size(t)), 'k:', 'LineWidth', 1.0);
xlabel(ax, 'Time / s'); ylabel(ax, 'f / Hz'); title(ax, 'GFM and grid frequency');
legend(ax, {'GFM1', 'GFM2', 'grid'}, 'Location', 'best');
add_events(ax, ev, evl);

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
plot(ax, t, Y(L.Pcc_y, :)/1e3, 'Color', pal(1, :), 'LineWidth', 1.2);
plot(ax, t, Y(L.Qcc_y, :)/1e3, 'Color', pal(2, :), 'LineWidth', 1.2);
xlabel(ax, 'Time / s'); ylabel(ax, 'P / kW, Q / kvar'); title(ax, 'Grid exchange power');
legend(ax, {'P_{PCC}', 'Q_{PCC}'}, 'Location', 'best');
add_events(ax, ev, evl);

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
plot(ax, t, Y(L.eth_y, :)*180/pi, 'Color', pal(1, :), 'LineWidth', 1.2);
plot(ax, t, Y(L.ev_y, :), 'Color', pal(2, :), 'LineWidth', 1.2);
xlabel(ax, 'Time / s'); ylabel(ax, '\Delta\theta / deg, \DeltaV / V');
title(ax, 'Pre-sync errors'); legend(ax, {'\theta_{grid}-\theta_{PCC}', 'V_{grid}-V_{PCC}'}, 'Location', 'best');
add_events(ax, ev, evl);

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
plot(ax, t, Y(L.ksw_y, :), 'Color', pal(1, :), 'LineWidth', 1.3);
plot(ax, t, Y(L.syncok_y, :), '--', 'Color', pal(3, :), 'LineWidth', 1.2);
xlabel(ax, 'Time / s'); ylabel(ax, '0/1'); title(ax, 'STS conductance and sync-ready');
legend(ax, {'STS conductance', 'sync ready'}, 'Location', 'best');
add_events(ax, ev, evl);

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
plot(ax, t, X(L.s0+1, :), 'Color', pal(1, :), 'LineWidth', 1.3);
plot(ax, t, X(L.s0+2, :), 'Color', pal(2, :), 'LineWidth', 1.3);
xlabel(ax, 'Time / s'); ylabel(ax, 'SOC'); title(ax, 'SOC trajectories');
legend(ax, {'SOC1', 'SOC2'}, 'Location', 'best');
add_events(ax, ev, evl);

title(tl, 'Stage 5 | grid interface and smooth switching | nominal case', 'FontWeight', 'bold');
exportgraphics(fig, fullfile(figdir, [tag '_switching_response.png']), 'Resolution', 200);
close(fig);
end

function add_events(ax, ev, evl)
yl = ylim(ax);
for k = 1:numel(ev)
    xline(ax, ev(k), '--', evl{k}, 'Color', [0.4 0.4 0.4], ...
        'HandleVisibility', 'off', 'LabelVerticalAlignment', 'bottom');
end
ylim(ax, yl);
end

function plot_waveforms(figdir, tag, t, W, Y, p, L)
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [80 60 1280 860]);
theme(fig, 'light');
tl = tiledlayout(fig, 2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
win = t >= t(end) - 0.10; tt = t(win);
col = [0.00 0.4470 0.7410; 0.85 0.3250 0.0980; 0.4660 0.6740 0.1880];

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
for ph = 1:3
    plot(ax, tt, squeeze(W.Vabc(1, ph, win)), 'Color', col(ph, :), 'LineWidth', 1.1);
end
xlabel(ax, 'Time / s'); ylabel(ax, 'Phase voltage / V');
title(ax, 'Bus1 three-phase voltage (last 0.1 s)');
legend(ax, {'v_a', 'v_b', 'v_c'}, 'Location', 'best');

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
for ph = 1:3
    plot(ax, tt, squeeze(W.Igfm(1, ph, win)), 'Color', col(ph, :), 'LineWidth', 1.1);
end
xlabel(ax, 'Time / s'); ylabel(ax, 'Phase current / A');
title(ax, 'GFM1 three-phase output current (last 0.1 s)');
legend(ax, {'i_a', 'i_b', 'i_c'}, 'Location', 'best');

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
for ph = 1:3
    plot(ax, tt, squeeze(W.Igfl(1, ph, win)), 'Color', col(ph, :), 'LineWidth', 1.1);
end
xlabel(ax, 'Time / s'); ylabel(ax, 'Phase current / A');
title(ax, 'GFL1 three-phase output current (last 0.1 s)');
legend(ax, {'i_a', 'i_b', 'i_c'}, 'Location', 'best');

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
pal = [0.00 0.4470 0.7410; 0.85 0.3250 0.0980; 0.4660 0.6740 0.1880; ...
       0.4940 0.1840 0.5560; 0.9290 0.6940 0.1250];
lg = {};
for g = 1:size(W.Igfm, 1)
    Ir = reshape(sqrt(mean(W.Igfm(g, :, :).^2, 2)), 1, []);
    plot(ax, t, Ir, 'Color', pal(g, :), 'LineWidth', 1.2); lg{end+1} = sprintf('GFM%d', g); %#ok<AGROW>
end
for j = 1:size(W.Igfl, 1)
    Ir = reshape(sqrt(mean(W.Igfl(j, :, :).^2, 2)), 1, []);
    plot(ax, t, Ir, '--', 'Color', pal(2+j, :), 'LineWidth', 1.2); lg{end+1} = sprintf('GFL%d', j); %#ok<AGROW>
end
xlabel(ax, 'Time / s'); ylabel(ax, 'Output current RMS / A');
title(ax, 'Unit output current RMS envelopes');
legend(ax, lg, 'Location', 'best', 'NumColumns', 2);
title(tl, 'Stage 5 | final grid-connected voltage and current waveforms', 'FontWeight', 'bold');
exportgraphics(fig, fullfile(figdir, [tag '_waveforms.png']), 'Resolution', 200);
close(fig);
end

function plot_reclose_zoom(figdir, tag, t, X, Y, p, L, M)
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [80 60 1100 720]);
theme(fig, 'light');
tl = tiledlayout(fig, 2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
win = t >= M.t_reclose_s - 0.05 & t <= M.t_reclose_s + 0.25;
tt = t(win);
V = Y(L.Vpcc_y, win); igd = Y(L.igd_y, win); igq = Y(L.igq_y, win);
ig = hypot(igd, igq);
P = Y(L.Pcc_y, win)/1e3; Q = Y(L.Qcc_y, win)/1e3;
col = [0.00 0.4470 0.7410; 0.85 0.3250 0.0980; 0.4660 0.6740 0.1880];

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
plot(ax, tt, V, 'Color', col(1, :), 'LineWidth', 1.4);
xlabel(ax, 'Time / s'); ylabel(ax, 'V_{PCC} / V'); title(ax, 'PCC voltage around reclosure');

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
plot(ax, tt, ig, 'Color', col(2, :), 'LineWidth', 1.4);
xlabel(ax, 'Time / s'); ylabel(ax, '|I_{grid}| / A'); title(ax, 'Grid current magnitude around reclosure');

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
plot(ax, tt, P, 'Color', col(1, :), 'LineWidth', 1.3);
plot(ax, tt, Q, 'Color', col(2, :), 'LineWidth', 1.3);
xlabel(ax, 'Time / s'); ylabel(ax, 'P / kW, Q / kvar'); title(ax, 'Grid exchange power around reclosure');
legend(ax, {'P_{PCC}', 'Q_{PCC}'}, 'Location', 'best');

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
plot(ax, tt, Y(L.ksw_y, win), 'Color', col(3, :), 'LineWidth', 1.4);
plot(ax, tt, Y(L.syncok_y, win), '--', 'Color', col(1, :), 'LineWidth', 1.2);
xlabel(ax, 'Time / s'); ylabel(ax, '0/1'); title(ax, 'STS conductance and sync-ready');
legend(ax, {'STS conductance', 'sync ready'}, 'Location', 'best');

title(tl, sprintf('Reclosure zoom | t = %.3f s', M.t_reclose_s), 'FontWeight', 'bold');
exportgraphics(fig, fullfile(figdir, [tag '_reclose_zoom.png']), 'Resolution', 200);
close(fig);
end
