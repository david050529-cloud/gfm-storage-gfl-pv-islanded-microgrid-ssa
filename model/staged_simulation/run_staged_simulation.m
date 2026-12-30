function run_staged_simulation(stages)
%RUN_STAGED_SIMULATION  Run the five-stage Simulink validation study.
%   run_staged_simulation()      runs stages 1-4
%   run_staged_simulation([1 2]) runs selected stages
%   run_staged_simulation(1:5)   runs all five stages
%
%   Stage 1: base 1 GFM + 1 GFL, +5% load step at t=2 s, 6 s.
%   Stage 2: extension 2 GFM + 3 GFL, +5% load step at t=2 s, 6 s.
%   Stage 3: extension, four conditions (nominal, low PV, high PV, load step).
%   Stage 4: extension with SOC control, same four conditions.
%   Stage 5: stage-4 model plus public-grid interface, STS and pre-sync,
%            one nominal grid-connected/islanding/reconnection sequence.
%
%   Models are copied from the existing base/extension directories into this
%   study directory; the originals are never modified. All simulations are
%   executed with Simulink.SimulationInput.

if nargin < 1 || isempty(stages), stages = 1:4; end
root = fileparts(mfilename('fullpath'));
modelRoot = fileparts(root);
analysisDir = fullfile(modelRoot, 'analysis');
addpath(analysisDir, fullfile(modelRoot, 'base-model'), fullfile(modelRoot, 'extension-model'));
addpath(fullfile(root, 'stage5_grid_interface'));
for s = stages(:).'
    switch s
        case 1, run_stage1(root);
        case 2, run_stage2(root);
        case 3, run_stage3(root);
        case 4, run_stage4(root);
        case 5, run_stage5();
        otherwise, error('run_staged_simulation:stage', 'Unknown stage %d', s);
    end
end
end

% ========================================================================
function run_stage1(root)
stageDir = fullfile(root, 'stage1_single_unit');
make_stage_dirs(stageDir);
src = fullfile(fileparts(root), 'base-model', 'base_version2_F1.slx');
dst = fullfile(stageDir, 'models', 's1_single_unit_base_F1.slx');
p = mg_default_params('base');
[x0, ws, info] = mg_equilibrium(p); p = info.p;
u0 = info.u0; u1 = u0; u1(1) = 1.05;
u_ts = struct('time', [0; 1.999; 2.0], 'signals', struct('values', [u0'; u0'; u1']));
cfg = struct('stage', 1, 'tag', 'base_nominal_step5', ...
    'title', 'Base 1 GFM + 1 GFL, nominal, +5% load step at 2 s', ...
    'condition', 'nominal', 'p', p, 'x0', x0, 'parvec', mg_pack(p), ...
    'ws', ws, 'u_ts', u_ts, 'u0', u0, 'stop_time', 6, 'log_ts', 1e-3, ...
    'step_time', 2.0);
mdl = copy_bake_model(src, dst, cfg);
M = run_case(mdl, cfg, stageDir);
save(fullfile(stageDir, 'results', 's1_summary.mat'), 'M');
fprintf('[stage 1] done: V=[%.3f %.3f] pu, f=[%.3f %.3f] Hz\n', ...
    M.V_min_pu, M.V_max_pu, M.f_min_Hz, M.f_max_Hz);
end

% ========================================================================
function run_stage2(root)
stageDir = fullfile(root, 'stage2_extension');
make_stage_dirs(stageDir);
src = fullfile(fileparts(root), 'extension-model', 'extension_2gfm_3gfl_F1.slx');
dst = fullfile(stageDir, 'models', 's2_extension_F1.slx');
p = mg_default_params('extension');
[x0, ws, info] = mg_equilibrium(p); p = info.p;
u0 = info.u0; u1 = u0; u1(1) = 1.05;
u_ts = struct('time', [0; 1.999; 2.0], 'signals', struct('values', [u0'; u0'; u1']));
cfg = struct('stage', 2, 'tag', 'ext_nominal_step5', ...
    'title', 'Extension 2 GFM + 3 GFL, nominal, +5% load step at 2 s', ...
    'condition', 'nominal', 'p', p, 'x0', x0, 'parvec', mg_pack(p), ...
    'ws', ws, 'u_ts', u_ts, 'u0', u0, 'stop_time', 6, 'log_ts', 1e-3, ...
    'step_time', 2.0);
mdl = copy_bake_model(src, dst, cfg);
M = run_case(mdl, cfg, stageDir);
save(fullfile(stageDir, 'results', 's2_summary.mat'), 'M');
fprintf('[stage 2] done: V=[%.3f %.3f] pu, f=[%.3f %.3f] Hz\n', ...
    M.V_min_pu, M.V_max_pu, M.f_min_Hz, M.f_max_Hz);
end

% ========================================================================
function run_stage3(root)
stageDir = fullfile(root, 'stage3_extension_conditions');
make_stage_dirs(stageDir);
src = fullfile(fileparts(root), 'extension-model', 'extension_2gfm_3gfl_F1.slx');
dst = fullfile(stageDir, 'models', 's3_extension_F1.slx');
defs = {
    'nominal',   'Nominal PV 60 kW/unit, nominal load',             60e3,  8,  NaN, 1.0
    'pv_low',    'Low PV 20 kW/unit, nominal load',                 20e3,  8,  NaN, 1.0
    'pv_high',   'High PV 120 kW/unit, nominal load, 60 s',        120e3, 60,  NaN, 1.0
    'load_step', 'Nominal PV, +10% load step at 2 s',                60e3,  8,  2.0, 1.10
    };
cfgs = build_case_cfgs(defs, 'extension', false);
mdl = copy_bake_model(src, dst, cfgs{1});
Ms = run_case(mdl, cfgs{1}, stageDir);
for k = 2:numel(cfgs)
    Ms(k) = run_case(mdl, cfgs{k}, stageDir);
end
T = struct2table(Ms);
writetable(T, fullfile(stageDir, 'results', 's3_summary.csv'));
save(fullfile(stageDir, 'results', 's3_summary.mat'), 'Ms', 'cfgs');
write_conditions(stageDir, cfgs, Ms);
plot_condition_overview(stageDir, Ms, false);
fprintf('[stage 3] done: cases=%d\n', numel(cfgs));
end

% ========================================================================
function run_stage4(root)
stageDir = fullfile(root, 'stage4_extension_soc');
make_stage_dirs(stageDir);
src = fullfile(fileparts(root), 'extension-model', 'extension_2gfm_3gfl_F1_soc.slx');
dst = fullfile(stageDir, 'models', 's4_extension_soc.slx');
defs = {
    'nominal',   'Nominal PV, asymmetric SOC [0.75 0.25]',          60e3,  8,  NaN, 1.0,  [0.75; 0.25]
    'pv_low',    'Low PV 20 kW/unit, SOC [0.85 0.65]',              20e3,  8,  NaN, 1.0,  [0.85; 0.65]
    'pv_high',   'High PV 120 kW/unit, high SOC [0.82 0.82], 60 s',120e3, 60,  NaN, 1.0,  [0.82; 0.82]
    'load_step', 'Nominal PV, +10% load step, SOC [0.80 0.35]',     60e3,  8,  2.0, 1.10, [0.80; 0.35]
    };
cfgs = build_case_cfgs(defs, 'extension', true);
mdl = copy_bake_model(src, dst, cfgs{1});
Ms = run_case(mdl, cfgs{1}, stageDir);
for k = 2:numel(cfgs)
    Ms(k) = run_case(mdl, cfgs{k}, stageDir);
end
T = struct2table(Ms);
writetable(T, fullfile(stageDir, 'results', 's4_summary.csv'));
save(fullfile(stageDir, 'results', 's4_summary.mat'), 'Ms', 'cfgs');
write_conditions(stageDir, cfgs, Ms);
plot_condition_overview(stageDir, Ms, true);
plot_soc_overview(stageDir, Ms);
plot_stage_comparison(root, stageDir, Ms);
fprintf('[stage 4] done: cases=%d\n', numel(cfgs));
end

% ========================================================================
function cfgs = build_case_cfgs(defs, kind, useSoc)
cfgs = cell(size(defs, 1), 1);
for k = 1:size(defs, 1)
    tag = defs{k, 1}; desc = defs{k, 2}; ppu = defs{k, 3};
    stop_time = defs{k, 4}; step_time = defs{k, 5}; lscale = defs{k, 6};
    p = mg_default_params(kind, 'Pp', ppu*ones(3, 1));
    soc = [NaN; NaN];
    if useSoc
        soc = defs{k, 7};
        p = mg_default_params(kind, 'Pp', ppu*ones(3, 1), ...
            'soc_mode', 2, 'soc_init', soc);
    end
    [x0, ws, info] = mg_equilibrium(p); p = info.p;
    u0 = info.u0;
    if isnan(step_time)
        u_ts = struct('time', [0; 1e6], 'signals', struct('values', [u0'; u0']));
    else
        u1 = u0; u1(1) = lscale;
        u_ts = struct('time', [0; step_time-1e-3; step_time], ...
            'signals', struct('values', [u0'; u0'; u1']));
    end
    cfgs{k} = struct('stage', 3 + double(useSoc), 'tag', tag, ...
        'title', desc, 'condition', tag, 'p', p, 'x0', x0, ...
        'parvec', mg_pack(p), 'ws', ws, 'u_ts', u_ts, 'u0', u0, ...
        'stop_time', stop_time, 'log_ts', 1e-3, 'step_time', step_time, ...
        'soc_init', soc, 'pv_per_unit_W', ppu, 'load_scale', lscale);
end
end

% ========================================================================
function mdl = copy_bake_model(src, dst, cfg)
%COPY_BAKE_MODEL Copy an existing SLX and bake its default case workspace.
if ~isfile(src), error('copy_bake_model:missing', 'Source model not found: %s', src); end
if ~isfolder(fileparts(dst)), mkdir(fileparts(dst)); end
[~, mdl] = fileparts(dst);
if bdIsLoaded(mdl), close_system(mdl, 0); end
copyfile(src, dst);
load_system(dst);
hws = get_param(mdl, 'ModelWorkspace');
hws.DataSource = 'Model File';
assignin(hws, 'parvec', cfg.parvec);
assignin(hws, 'x0', cfg.x0);
assignin(hws, 'u_ts', cfg.u_ts);
assignin(hws, 'log_ts', cfg.log_ts);
assignin(hws, 'u0', cfg.u0);
set_param(mdl, 'StopTime', num2str(cfg.stop_time));
save_system(mdl);
fprintf('[model] saved %s\n', dst);
end

% ========================================================================
function M = run_case(mdl, cfg, stageDir)
resdir = fullfile(stageDir, 'results');
figdir = fullfile(stageDir, 'figures');
filebase = sprintf('s%d_%s', cfg.stage, cfg.tag);
in = Simulink.SimulationInput(mdl);
in = in.setModelParameter('StopTime', num2str(cfg.stop_time), 'SaveTime', 'on');
in = in.setVariable('parvec', cfg.parvec, 'Workspace', mdl);
in = in.setVariable('x0', cfg.x0, 'Workspace', mdl);
in = in.setVariable('u_ts', cfg.u_ts, 'Workspace', mdl);
in = in.setVariable('log_ts', cfg.log_ts, 'Workspace', mdl);
run_start = tic;
out = sim(in);
run_time = toc(run_start);
[X, Y, t] = unpack_sim_out(out, numel(cfg.x0), cfg.log_ts);
finite_ok = all(isfinite(X(:))) && all(isfinite(Y(:)));
if ~finite_ok
    warning('run_case:nonfinite', '%s produced non-finite values.', filebase);
end
fprintf('[sim] %-32s N=%d Nt=%d t=%.3fs elapsed=%.1fs finite=%d\n', ...
    filebase, size(X, 1), size(X, 2), t(end), run_time, finite_ok);
p = cfg.p; parvec = cfg.parvec; x0 = cfg.x0; u_ts = cfg.u_ts;
ws = cfg.ws; stop_time = cfg.stop_time; log_ts = cfg.log_ts;
tag = cfg.tag;
save(fullfile(resdir, [filebase '_raw.mat']), 'X', 'Y', 't', 'p', 'parvec', ...
    'x0', 'u_ts', 'ws', 'stop_time', 'log_ts', 'tag');
save(fullfile(resdir, [filebase '_config.mat']), 'p', 'x0', 'parvec', 'u_ts', ...
    'ws', 'stop_time', 'log_ts', 'tag', 'cfg');

W = reconstruct_abc(X, t, p, ws);
write_waveforms(fullfile(resdir, [filebase '_waveforms_abc.csv']), W);
I_gfm_rms = reshape(squeeze(sqrt(mean(W.Igfm.^2, 2))), size(W.Igfm, 1), []);
I_gfl_rms = reshape(squeeze(sqrt(mean(W.Igfl.^2, 2))), size(W.Igfl, 1), []);
write_envelope(fullfile(resdir, [filebase '_envelope.csv']), t, Y, X, p, ...
    I_gfm_rms, I_gfl_rms);
M = compute_metrics(cfg, X, Y, t, run_time, finite_ok);
M.filebase = filebase;
M.mat_file = [filebase '_raw.mat'];
M.waveform_file = [filebase '_waveforms_abc.csv'];
M.envelope_file = [filebase '_envelope.csv'];
M.waveform_figure = [filebase '_waveforms.png'];
M.response_figure = [filebase '_response.png'];
writetable(struct2table(M), fullfile(resdir, [filebase '_metrics.csv']));
plot_waveforms(figdir, filebase, cfg, X, Y, t, W, I_gfm_rms, I_gfl_rms);
plot_response(figdir, filebase, cfg, X, Y, t, I_gfm_rms, I_gfl_rms);
end

% ========================================================================
function [X, Y, t] = unpack_sim_out(out, N, log_ts)
X = squeeze(out.log_x);
Y = squeeze(out.log_y);
if size(X, 1) ~= N && size(X, 2) == N, X = X.'; end
if size(X, 1) ~= N, X = reshape(out.log_x, N, []); end
ny = size(Y, 1);
if ny > size(Y, 2) && size(Y, 2) ~= 1, Y = Y.'; ny = size(Y, 1); end
if size(X, 2) ~= size(Y, 2)
    error('unpack_sim_out:size', 'X has %d samples, Y has %d samples.', ...
        size(X, 2), size(Y, 2));
end
t = (0:size(X, 2)-1) * log_ts;
end

% ========================================================================
function M = compute_metrics(cfg, X, Y, t, run_time, finite_ok)
p = cfg.p; L = mg_layout(p); yi = y_indices(p);
V = Y(yi.Vbus, :) / p.Vpk;
f = Y(yi.fbus, :);
fg = Y(yi.wg, :) / (2*pi);
m_t = t >= min(0.05, cfg.stop_time/10);
post = t >= max(0, cfg.stop_time - 1.0);
M.tag = cfg.tag;
M.stage = cfg.stage;
M.condition = cfg.condition;
M.title = cfg.title;
M.stop_time = cfg.stop_time;
M.log_ts = cfg.log_ts;
M.n_samples = size(X, 2);
M.t_end = t(end);
M.n_states = size(X, 1);
M.finite = finite_ok;
M.V_min_pu = min(V(:, m_t), [], 'all');
M.V_max_pu = max(V(:, m_t), [], 'all');
M.V_end_pu = mean(V(:, post), 'all');
M.f_min_Hz = min(fg(:, m_t), [], 'all');
M.f_max_Hz = max(fg(:, m_t), [], 'all');
M.f_end_Hz = mean(fg(:, post), 'all');
M.fbus_min_Hz = min(f(:, m_t), [], 'all');
M.fbus_max_Hz = max(f(:, m_t), [], 'all');
M.fbus_end_Hz = mean(f(:, post), 'all');
if isnan(cfg.step_time)
    pre = t >= min(0.05, cfg.stop_time/4) & t <= min(1.0, cfg.stop_time);
    M.V_pre_pu = mean(V(:, pre), 'all');
    M.V_post_pu = mean(V(:, post), 'all');
    M.f_pre_Hz = mean(fg(:, pre), 'all');
    M.f_post_Hz = mean(fg(:, post), 'all');
    M.fbus_pre_Hz = mean(f(:, pre), 'all');
    M.fbus_post_Hz = mean(f(:, post), 'all');
    M.V_step_min_pu = NaN;
    M.V_step_max_pu = NaN;
    M.f_step_min_Hz = NaN;
    M.f_step_max_Hz = NaN;
    M.fbus_step_min_Hz = NaN;
    M.fbus_step_max_Hz = NaN;
else
    pre = t >= max(0, cfg.step_time - 0.2) & t < cfg.step_time;
    step = t >= cfg.step_time;
    M.V_pre_pu = mean(V(:, pre), 'all');
    M.V_post_pu = mean(V(:, post), 'all');
    M.f_pre_Hz = mean(fg(:, pre), 'all');
    M.f_post_Hz = mean(fg(:, post), 'all');
    M.fbus_pre_Hz = mean(f(:, pre), 'all');
    M.fbus_post_Hz = mean(f(:, post), 'all');
    M.V_step_min_pu = min(V(:, step), [], 'all');
    M.V_step_max_pu = max(V(:, step), [], 'all');
    M.f_step_min_Hz = min(fg(:, step), [], 'all');
    M.f_step_max_Hz = max(fg(:, step), [], 'all');
    M.fbus_step_min_Hz = min(f(:, step), [], 'all');
    M.fbus_step_max_Hz = max(f(:, step), [], 'all');
end
Pg_tot = sum(Y(yi.Pg, :), 1) / 1e3;
Ppv = Y(yi.Ppv, :);
Ppv_tot = sum(Ppv, 1) / 1e3;
M.Pg_end_kW = mean(Pg_tot(post), 'all');
M.Ppv_end_kW = mean(Ppv_tot(post), 'all');
M.Ppv_avail_kW = sum(p.Pp) / 1e3;
M.Ppv_curtail_pct = max(0, 100 * (1 - M.Ppv_end_kW / M.Ppv_avail_kW));
Ig = hypot(X(L.off_gfm(1)+L.g.iod, :), X(L.off_gfm(1)+L.g.ioq, :)) / sqrt(2);
Ip = hypot(X(L.off_gfl(1)+L.p.iod, :), X(L.off_gfl(1)+L.p.ioq, :)) / sqrt(2);
M.I_gfm1_end_rms = mean(Ig(post), 'all');
M.I_gfl1_end_rms = mean(Ip(post), 'all');
if isfield(p, 'soc_mode') && p.soc_mode > 1.5 && L.nsoc >= 2
    s1 = X(L.s0+1, :); s2 = X(L.s0+2, :);
    M.SOC1_init = s1(1); M.SOC2_init = s2(1);
    M.SOC1_end = mean(s1(post), 'all'); M.SOC2_end = mean(s2(post), 'all');
    M.SOC_gap_init = abs(s1(1) - s2(1));
    M.SOC_gap_end = abs(M.SOC1_end - M.SOC2_end);
    M.SOC_gap_change = M.SOC_gap_end - M.SOC_gap_init;
    M.SOC1_final = s1(end); M.SOC2_final = s2(end);
    M.SOC_gap_final = abs(s1(end) - s2(end));
    M.SOC_gap_final_change = M.SOC_gap_final - M.SOC_gap_init;
else
    M.SOC1_init = NaN; M.SOC2_init = NaN;
    M.SOC1_end = NaN; M.SOC2_end = NaN;
    M.SOC_gap_init = NaN; M.SOC_gap_end = NaN; M.SOC_gap_change = NaN;
    M.SOC1_final = NaN; M.SOC2_final = NaN;
    M.SOC_gap_final = NaN; M.SOC_gap_final_change = NaN;
end
M.run_time_s = run_time;
end

% ========================================================================
function W = reconstruct_abc(X, t, p, ws)
%RECONSTRUCT_ABC Build balanced phase-a/b/c waveforms from common/local dq.
L = mg_layout(p); Nt = numel(t); th = ws * t;
W.t = t;
W.Vabc = zeros(p.NB, 3, Nt);
for b = 1:p.NB
    vb = L.b0 + 2*(b-1);
    W.Vabc(b, :, :) = reshape(dq_to_abc(X(vb+1, :), X(vb+2, :), th), 1, 3, []);
end
W.Igfm = zeros(p.m, 3, Nt);
for g = 1:p.m
    off = L.off_gfm(g);
    delta = X(off+L.g.delta, :);
    iod = X(off+L.g.iod, :); ioq = X(off+L.g.ioq, :);
    iocd = cos(delta).*iod - sin(delta).*ioq;
    iocq = sin(delta).*iod + cos(delta).*ioq;
    W.Igfm(g, :, :) = reshape(dq_to_abc(iocd, iocq, th), 1, 3, []);
end
W.Igfl = zeros(p.n, 3, Nt);
for j = 1:p.n
    off = L.off_gfl(j);
    delta = X(off+L.p.delta, :);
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

% ========================================================================
function write_waveforms(path, W)
names = {'t_s'};
cols = {W.t(:)};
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

function write_envelope(path, t, Y, X, p, Ig, Ip)
yi = y_indices(p); L = mg_layout(p);
T = table(t(:), 'VariableNames', {'t_s'});
for b = 1:p.NB
    T.(sprintf('Vbus%d_rms_V', b)) = Y(yi.Vbus(b), :).' / sqrt(2);
    T.(sprintf('fbus%d_Hz', b)) = Y(yi.fbus(b), :).';
end
for g = 1:p.m
    T.(sprintf('Pg%d_kW', g)) = Y(yi.Pg(g), :).' / 1e3;
    T.(sprintf('Qg%d_kvar', g)) = Y(yi.Qg(g), :).' / 1e3;
    T.(sprintf('I_gfm%d_rms_A', g)) = Ig(g, :).';
end
for j = 1:p.n
    T.(sprintf('Ppv%d_kW', j)) = Y(yi.Ppv(j), :).' / 1e3;
    T.(sprintf('Qpv%d_kvar', j)) = Y(yi.Qpv(j), :).' / 1e3;
    T.(sprintf('I_gfl%d_rms_A', j)) = Ip(j, :).';
end
if isfield(p, 'soc_mode') && p.soc_mode > 1.5 && L.nsoc >= 2
    T.('SOC1') = X(L.s0+1, :).';
    T.('SOC2') = X(L.s0+2, :).';
end
writetable(T, path);
end

% ========================================================================
function plot_waveforms(figdir, filebase, cfg, X, Y, t, W, Ig, Ip)
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [80 60 1280 860]);
theme(fig, 'light');
tl = tiledlayout(fig, 2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
win = t >= t(end) - 0.10;
tt = t(win);
col = [0.00 0.4470 0.7410; 0.85 0.3250 0.0980; 0.4660 0.6740 0.1880];

ax1 = nexttile(tl);
hold(ax1, 'on'); grid(ax1, 'on'); box(ax1, 'on');
for ph = 1:3
    plot(ax1, tt, squeeze(W.Vabc(1, ph, win)), 'Color', col(ph, :), 'LineWidth', 1.1);
end
xlabel(ax1, 'Time / s'); ylabel(ax1, 'Phase voltage / V');
title(ax1, 'Bus1 three-phase voltage (last 0.1 s)');
legend(ax1, {'v_a', 'v_b', 'v_c'}, 'Location', 'best');

ax2 = nexttile(tl);
hold(ax2, 'on'); grid(ax2, 'on'); box(ax2, 'on');
for ph = 1:3
    plot(ax2, tt, squeeze(W.Igfm(1, ph, win)), 'Color', col(ph, :), 'LineWidth', 1.1);
end
xlabel(ax2, 'Time / s'); ylabel(ax2, 'Phase current / A');
title(ax2, 'GFM1 three-phase output current (last 0.1 s)');
legend(ax2, {'i_a', 'i_b', 'i_c'}, 'Location', 'best');

ax3 = nexttile(tl);
hold(ax3, 'on'); grid(ax3, 'on'); box(ax3, 'on');
for ph = 1:3
    plot(ax3, tt, squeeze(W.Igfl(1, ph, win)), 'Color', col(ph, :), 'LineWidth', 1.1);
end
xlabel(ax3, 'Time / s'); ylabel(ax3, 'Phase current / A');
title(ax3, 'GFL1 (PV) three-phase output current (last 0.1 s)');
legend(ax3, {'i_a', 'i_b', 'i_c'}, 'Location', 'best');

ax4 = nexttile(tl);
hold(ax4, 'on'); grid(ax4, 'on'); box(ax4, 'on');
pal = [0.00 0.4470 0.7410; 0.85 0.3250 0.0980; 0.4660 0.6740 0.1880; ...
       0.4940 0.1840 0.5560; 0.9290 0.6940 0.1250; 0.3010 0.7450 0.9330];
lg = {};
for g = 1:size(Ig, 1)
    plot(ax4, t, Ig(g, :), 'Color', pal(g, :), 'LineWidth', 1.2);
    lg{end+1} = sprintf('GFM%d', g); %#ok<AGROW>
end
for j = 1:size(Ip, 1)
    plot(ax4, t, Ip(j, :), '--', 'Color', pal(2+j, :), 'LineWidth', 1.2);
    lg{end+1} = sprintf('GFL%d', j); %#ok<AGROW>
end
xlabel(ax4, 'Time / s'); ylabel(ax4, 'Output current RMS / A');
title(ax4, 'Unit output current RMS envelopes');
legend(ax4, lg, 'Location', 'best', 'NumColumns', 2);

title(tl, sprintf('%s | stage %d | voltage and current waveforms', ...
    strrep(cfg.tag, '_', ' '), cfg.stage), 'FontWeight', 'bold');
exportgraphics(fig, fullfile(figdir, [filebase '_waveforms.png']), 'Resolution', 200);
close(fig);
end

% ========================================================================
function plot_response(figdir, filebase, cfg, X, Y, t, Ig, Ip)
p = cfg.p; yi = y_indices(p); L = mg_layout(p);
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [80 60 1280 900]);
theme(fig, 'light');
has_soc = isfield(p, 'soc_mode') && p.soc_mode > 1.5 && L.nsoc >= 2;
if has_soc
    tl = tiledlayout(fig, 2, 3, 'Padding', 'compact', 'TileSpacing', 'compact');
else
    tl = tiledlayout(fig, 2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
end
pal = [0.00 0.4470 0.7410; 0.85 0.3250 0.0980; 0.4660 0.6740 0.1880; ...
       0.4940 0.1840 0.5560; 0.9290 0.6940 0.1250];
if has_soc
    ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    plot(ax, t, X(L.s0+1, :), 'LineWidth', 1.7, 'Color', pal(1, :));
    plot(ax, t, X(L.s0+2, :), 'LineWidth', 1.7, 'Color', pal(2, :));
    xlabel(ax, 'Time / s'); ylabel(ax, 'SOC');
    title(ax, 'SOC trajectories'); legend(ax, {'SOC1', 'SOC2'}, 'Location', 'best');
    ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    for g = 1:p.m
        plot(ax, t, Y(yi.Pg(g), :) / 1e3, 'LineWidth', 1.2, 'Color', pal(g, :));
    end
    xlabel(ax, 'Time / s'); ylabel(ax, 'P / kW'); title(ax, 'GFM active power');
    legend(ax, arrayfun(@(g) sprintf('GFM%d', g), 1:p.m, 'UniformOutput', false), ...
        'Location', 'best');
    ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    for j = 1:p.n
        plot(ax, t, Y(yi.Ppv(j), :) / 1e3, 'LineWidth', 1.2, 'Color', pal(j, :));
    end
    plot(ax, t, sum(Y(yi.Ppv, :), 1) / 1e3, 'k--', 'LineWidth', 1.0);
    xlabel(ax, 'Time / s'); ylabel(ax, 'P / kW'); title(ax, 'PV active power and total');
    lg = arrayfun(@(j) sprintf('PV%d', j), 1:p.n, 'UniformOutput', false);
    legend(ax, [lg, {'Total'}], 'Location', 'best', 'NumColumns', 2);
else
    ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    for g = 1:p.m
        plot(ax, t, Y(yi.Pg(g), :) / 1e3, 'LineWidth', 1.2, 'Color', pal(g, :));
    end
    plot(ax, t, sum(Y(yi.Ppv, :), 1) / 1e3, 'k--', 'LineWidth', 1.0);
    xlabel(ax, 'Time / s'); ylabel(ax, 'P / kW'); title(ax, 'GFM and total PV power');
    lg = arrayfun(@(g) sprintf('GFM%d', g), 1:p.m, 'UniformOutput', false);
    legend(ax, [lg, {'PV total'}], 'Location', 'best', 'NumColumns', 2);
end
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
for b = 1:p.NB
    plot(ax, t, Y(yi.Vbus(b), :) / sqrt(2), 'LineWidth', 1.2, 'Color', pal(b, :));
end
xlabel(ax, 'Time / s'); ylabel(ax, 'V_{rms} / V'); title(ax, 'Bus voltage RMS');
legend(ax, arrayfun(@(b) sprintf('Bus%d', b), 1:p.NB, 'UniformOutput', false), ...
    'Location', 'best');
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
for g = 1:p.m
    plot(ax, t, Y(yi.wg(g), :) / (2*pi), 'LineWidth', 1.2, 'Color', pal(g, :));
end
xlabel(ax, 'Time / s'); ylabel(ax, 'f / Hz'); title(ax, 'GFM equivalent frequency');
legend(ax, arrayfun(@(g) sprintf('GFM%d', g), 1:p.m, 'UniformOutput', false), ...
    'Location', 'best');
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
for g = 1:p.m
    plot(ax, t, Ig(g, :), 'LineWidth', 1.2, 'Color', pal(g, :));
end
for j = 1:p.n
    plot(ax, t, Ip(j, :), '--', 'LineWidth', 1.2, 'Color', pal(2+j, :));
end
xlabel(ax, 'Time / s'); ylabel(ax, 'I_{rms} / A'); title(ax, 'Unit output current RMS');
lg = [arrayfun(@(g) sprintf('GFM%d', g), 1:p.m, 'UniformOutput', false), ...
      arrayfun(@(j) sprintf('GFL%d', j), 1:p.n, 'UniformOutput', false)];
legend(ax, lg, 'Location', 'best', 'NumColumns', 2);
if ~isnan(cfg.step_time)
    for k = 1:numel(tl.Children)
        if isa(tl.Children(k), 'matlab.graphics.axis.Axes')
            xline(tl.Children(k), cfg.step_time, '--', 'Step', ...
                'Color', [0.35 0.35 0.35], 'HandleVisibility', 'off');
        end
    end
end
title(tl, sprintf('%s | stage %d | dynamic response', ...
    strrep(cfg.tag, '_', ' '), cfg.stage), 'FontWeight', 'bold');
exportgraphics(fig, fullfile(figdir, [filebase '_response.png']), 'Resolution', 200);
close(fig);
end

% ========================================================================
function plot_condition_overview(stageDir, Ms, hasSoc)
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [80 60 1200 820]);
theme(fig, 'light');
tl = tiledlayout(fig, 2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
tags = {Ms.tag};
x = 1:numel(Ms);
cols = [0.00 0.4470 0.7410; 0.85 0.3250 0.0980; 0.4660 0.6740 0.1880];
ax = nexttile(tl);
b = bar(ax, x, [[Ms.V_min_pu].', [Ms.V_max_pu].']);
b(1).FaceColor = cols(1, :); b(2).FaceColor = cols(2, :);
hold(ax, 'on'); grid(ax, 'on');
yline(ax, 0.90, 'k:', '0.90 pu', 'LabelHorizontalAlignment', 'left');
yline(ax, 1.10, 'k:', '1.10 pu', 'LabelHorizontalAlignment', 'left');
ylim(ax, [0.80 1.14]);
set(ax, 'XTick', x, 'XTickLabel', tags);
ylabel(ax, 'Voltage / pu'); title(ax, 'Bus voltage range');
legend(ax, {'V_{min}', 'V_{max}'}, 'Location', 'northwest');
ax = nexttile(tl);
b = bar(ax, x, [([Ms.f_min_Hz]-50).', ([Ms.f_max_Hz]-50).']);
b(1).FaceColor = cols(1, :); b(2).FaceColor = cols(2, :);
hold(ax, 'on'); grid(ax, 'on'); yline(ax, 0, 'k:');
set(ax, 'XTick', x, 'XTickLabel', tags);
ylabel(ax, '\Delta f / Hz'); title(ax, 'GFM frequency range');
legend(ax, {'f_{min}', 'f_{max}'}, 'Location', 'best');
ax = nexttile(tl);
b = bar(ax, x, [[Ms.Pg_end_kW].', [Ms.Ppv_end_kW].']);
b(1).FaceColor = cols(1, :); b(2).FaceColor = cols(2, :);
grid(ax, 'on'); set(ax, 'XTick', x, 'XTickLabel', tags);
ylabel(ax, 'Power / kW'); title(ax, 'End-of-run GFM and PV power');
legend(ax, {'GFM total', 'PV total'}, 'Location', 'best');
ax = nexttile(tl);
if hasSoc
    b = bar(ax, x, [[Ms.SOC_gap_init].', [Ms.SOC_gap_end].']);
    b(1).FaceColor = cols(1, :); b(2).FaceColor = cols(2, :);
    hold(ax, 'on'); grid(ax, 'on'); set(ax, 'XTick', x, 'XTickLabel', tags);
    ylabel(ax, 'SOC gap'); title(ax, 'SOC difference |SOC1-SOC2|');
    legend(ax, {'initial', 'final'}, 'Location', 'best');
else
    b = bar(ax, x, [Ms.I_gfm1_end_rms]);
    b.FaceColor = cols(1, :); grid(ax, 'on');
    set(ax, 'XTick', x, 'XTickLabel', tags);
    ylabel(ax, 'Current RMS / A'); title(ax, 'GFM1 end-of-run output current');
end
for k = 1:numel(tl.Children)
    if isa(tl.Children(k), 'matlab.graphics.axis.Axes')
        set(tl.Children(k), 'FontSize', 8, 'TickLabelInterpreter', 'none');
    end
end
title(tl, 'Extension model condition validation overview', 'FontWeight', 'bold');
exportgraphics(fig, fullfile(stageDir, 'figures', 'conditions_overview.png'), 'Resolution', 200);
close(fig);
end

function plot_soc_overview(stageDir, Ms)
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [80 60 1100 760]);
theme(fig, 'light');
tl = tiledlayout(fig, 2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
for k = 1:numel(Ms)
    d = load(fullfile(stageDir, 'results', Ms(k).mat_file), 'X', 't', 'p');
    L = mg_layout(d.p);
    ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    plot(ax, d.t, d.X(L.s0+1, :), 'LineWidth', 1.2, 'Color', [0.00 0.4470 0.7410]);
    plot(ax, d.t, d.X(L.s0+2, :), '--', 'LineWidth', 1.2, 'Color', [0.85 0.3250 0.0980]);
    xlabel(ax, 'Time / s'); ylabel(ax, 'SOC');
    title(ax, sprintf('%s (SOC=[%.3f %.3f])', strrep(Ms(k).tag, '_', ' '), ...
        d.X(L.s0+1, 1), d.X(L.s0+2, 1)));
    legend(ax, {'SOC1', 'SOC2'}, 'Location', 'best');
end
title(tl, 'SOC trajectories by operating condition', 'FontWeight', 'bold');
exportgraphics(fig, fullfile(stageDir, 'figures', 'soc_overview.png'), 'Resolution', 200);
close(fig);
end

function plot_stage_comparison(root, stageDir, Ms4)
p3 = fullfile(root, 'stage3_extension_conditions', 'results', 's3_summary.csv');
if ~isfile(p3), return; end
S3 = readtable(p3, 'TextType', 'string');
[has, loc] = ismember(string({Ms4.tag}), S3.tag);
if ~all(has), return; end
S3 = S3(loc, :);
tags = string({Ms4.tag});
T = table(tags.', ...
    S3.Pg_end_kW, [Ms4.Pg_end_kW].', [Ms4.Pg_end_kW].' - S3.Pg_end_kW, ...
    S3.Ppv_end_kW, [Ms4.Ppv_end_kW].', [Ms4.Ppv_end_kW].' - S3.Ppv_end_kW, ...
    S3.V_min_pu, [Ms4.V_min_pu].', [Ms4.V_min_pu].' - S3.V_min_pu, ...
    S3.V_max_pu, [Ms4.V_max_pu].', [Ms4.V_max_pu].' - S3.V_max_pu, ...
    S3.f_end_Hz, [Ms4.f_end_Hz].', [Ms4.f_end_Hz].' - S3.f_end_Hz, ...
    'VariableNames', {'tag', 's3_Pg_kW', 's4_Pg_kW', 'dPg_kW', ...
    's3_Ppv_kW', 's4_Ppv_kW', 'dPpv_kW', 's3_Vmin_pu', 's4_Vmin_pu', ...
    'dVmin_pu', 's3_Vmax_pu', 's4_Vmax_pu', 'dVmax_pu', ...
    's3_fend_Hz', 's4_fend_Hz', 'dfend_Hz'});
writetable(T, fullfile(stageDir, 'results', 'stage3_vs_stage4.csv'));
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [80 60 1200 820]);
theme(fig, 'light');
tl = tiledlayout(fig, 2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
x = 1:numel(tags);
cols = [0.55 0.60 0.65; 0.00 0.4470 0.7410; 0.85 0.3250 0.0980; 0.4660 0.6740 0.1880];
ax = nexttile(tl);
b = bar(ax, x, [S3.Pg_end_kW(:), [Ms4.Pg_end_kW].']);
b(1).FaceColor = cols(1, :); b(2).FaceColor = cols(2, :);
grid(ax, 'on'); set(ax, 'XTick', x, 'XTickLabel', tags);
ylabel(ax, 'P / kW'); title(ax, 'End-of-run total GFM active power');
legend(ax, {'stage 3: no SOC', 'stage 4: SOC control'}, 'Location', 'best');
ax = nexttile(tl);
b = bar(ax, x, [S3.Ppv_end_kW(:), [Ms4.Ppv_end_kW].']);
b(1).FaceColor = cols(1, :); b(2).FaceColor = cols(2, :);
grid(ax, 'on'); set(ax, 'XTick', x, 'XTickLabel', tags);
ylabel(ax, 'P / kW'); title(ax, 'End-of-run total PV active power');
legend(ax, {'stage 3: no SOC', 'stage 4: SOC control'}, 'Location', 'best');
ax = nexttile(tl);
b = bar(ax, x, [S3.V_min_pu(:), S3.V_max_pu(:), ...
    [Ms4.V_min_pu].', [Ms4.V_max_pu].']);
b(1).FaceColor = cols(1, :); b(2).FaceColor = cols(2, :);
b(3).FaceColor = cols(3, :); b(4).FaceColor = cols(4, :);
grid(ax, 'on'); set(ax, 'XTick', x, 'XTickLabel', tags); ylim(ax, [0.85 1.0]);
ylabel(ax, 'Voltage / pu'); title(ax, 'Bus voltage range');
legend(ax, {'s3 V_{min}', 's3 V_{max}', 's4 V_{min}', 's4 V_{max}'}, ...
    'Location', 'best', 'NumColumns', 2);
ax = nexttile(tl);
b = bar(ax, x, [S3.f_end_Hz(:)-50, [Ms4.f_end_Hz].'-50]);
b(1).FaceColor = cols(1, :); b(2).FaceColor = cols(2, :);
hold(ax, 'on'); grid(ax, 'on'); yline(ax, 0, 'k:');
set(ax, 'XTick', x, 'XTickLabel', tags);
ylabel(ax, '\Delta f / Hz'); title(ax, 'End-of-run GFM frequency deviation');
legend(ax, {'stage 3: no SOC', 'stage 4: SOC control'}, 'Location', 'best');
title(tl, 'Stage 3 vs stage 4 under identical PV/load conditions', 'FontWeight', 'bold');
for k = 1:numel(tl.Children)
    if isa(tl.Children(k), 'matlab.graphics.axis.Axes')
        set(tl.Children(k), 'TickLabelInterpreter', 'none');
    end
end
exportgraphics(fig, fullfile(stageDir, 'figures', 'stage3_vs_stage4.png'), 'Resolution', 200);
close(fig);
end

% ========================================================================
function write_conditions(stageDir, cfgs, Ms)
tags = strings(numel(cfgs), 1); desc = strings(numel(cfgs), 1);
pv = zeros(numel(cfgs), 1); ls = zeros(numel(cfgs), 1);
st = zeros(numel(cfgs), 1); sp = zeros(numel(cfgs), 1);
sm = zeros(numel(cfgs), 1); s1 = zeros(numel(cfgs), 1); s2 = zeros(numel(cfgs), 1);
for k = 1:numel(cfgs)
    cfg = cfgs{k};
    tags(k) = string(cfg.tag);
    desc(k) = string(cfg.title);
    pv(k) = cfg.pv_per_unit_W / 1e3;
    ls(k) = cfg.load_scale;
    st(k) = cfg.step_time;
    sp(k) = cfg.stop_time;
    sm(k) = cfg.p.soc_mode;
    s1(k) = cfg.soc_init(1);
    s2(k) = cfg.soc_init(2);
end
T = table(tags, desc, pv, ls, st, sp, sm, s1, s2, 'VariableNames', ...
    {'tag', 'description', 'pv_per_unit_kW', 'load_scale', 'step_time_s', ...
     'stop_time_s', 'soc_mode', 'soc1_init', 'soc2_init'});
writetable(T, fullfile(stageDir, 'results', 'conditions.csv'));
end

% ========================================================================
function yi = y_indices(p)
m = p.m; n = p.n; NB = p.NB;
yi.Pg = 1:m;
yi.Qg = m + (1:m);
yi.wg = 2*m + (1:m);
yi.Ppv = 3*m + (1:n);
yi.Qpv = 3*m + n + (1:n);
yi.wpl = 3*m + 2*n + (1:n);
yi.Vbus = 3*m + 3*n + (1:NB);
yi.fbus = 3*m + 3*n + NB + (1:NB);
yi.Prl = 3*m + 3*n + 2*NB + (1:NB);
yi.Qrl = 3*m + 3*n + 3*NB + (1:NB);
end

function make_stage_dirs(stageDir)
d = {'models', 'results', 'figures'};
for k = 1:numel(d)
    if ~isfolder(fullfile(stageDir, d{k})), mkdir(fullfile(stageDir, d{k})); end
end
end
