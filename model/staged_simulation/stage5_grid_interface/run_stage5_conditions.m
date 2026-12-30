function run_stage5_conditions()
%RUN_STAGE5_CONDITIONS  Stage-5 grid interface / switching under five conditions.
%   nominal, low PV, high PV (80 kW/unit), load step, weak grid.
%   Each condition runs one initialization and one switching sequence.

here = fileparts(mfilename('fullpath'));
modelRoot = fileparts(fileparts(here));
addpath(fullfile(modelRoot, 'analysis'), here);
outDir = fullfile(here, 'conditions');
resDir = fullfile(outDir, 'results');
figDir = fullfile(outDir, 'figures');
for d = {outDir, resDir, figDir}
    if ~isfolder(d{1}), mkdir(d{1}); end
end
mdl = 's5_grid_interface_soc';
if ~bdIsLoaded(mdl), load_system(mdl); end

% tag, description, PV per unit W, load scale, load-step time, SOC0, grid-scale,
% init stop, run stop, sync start
defs = {
    'nominal',   '额定工况，PV 60 kW/台，标称负荷',               60e3, 1.00, NaN, [0.99; 0.97], 1.0, 4.5, 7.0, 2.0
    'pv_low',    '低光伏工况，PV 20 kW/台',                       20e3, 1.00, NaN, [0.99; 0.97], 1.0, 4.5, 7.0, 2.0
    'pv_high',   '高光伏工况，PV 80 kW/台',                       80e3, 1.00, NaN, [0.82; 0.82], 1.0, 11.0, 12.0, 2.0
    'load_step', '负荷阶跃工况，2.0 s 时负荷增加 10%',            60e3, 1.10, 2.0, [0.99; 0.99], 1.0, 4.5, 7.5, 2.5
    'weak_grid', '弱电网工况，电网阻抗为基准的 2.6 倍',           60e3, 1.00, NaN, [0.99; 0.97], 2.6, 5.0, 7.5, 2.0
    };

Ms = [];
for k = 1:size(defs, 1)
    tag = defs{k, 1}; desc = defs{k, 2}; ppu = defs{k, 3};
    lscale = defs{k, 4}; stepT = defs{k, 5}; soc = defs{k, 6}; gscale = defs{k, 7};
    initStop = defs{k, 8}; runStop = defs{k, 9}; syncStart = defs{k, 10};
    p0 = mg_default_params('extension', 'soc_mode', 2, 'soc_init', soc, ...
        'Pp', ppu*ones(3,1));
    [xb, ws, info] = mg_equilibrium(p0);
    p = stage5_params('soc_init', soc, 'Pp', ppu*ones(3,1), ...
        'Rg', 0.02*gscale, 'Lg', 0.25e-3*gscale);
    L = stage5_layout(p);
    u0 = info.u0; u0 = [u0(:); 0; 0];
    fprintf('\n===== stage5 condition: %s =====\n', tag);

    % Initialization to a grid-connected steady state
    uPre = make_u_pre(u0);
    S0 = sim_stage5(mdl, p, [xb; zeros(7,1)], uPre, initStop, 2e-3);
    if ~S0.finite, error('run_stage5_conditions:init', '%s init non-finite', tag); end
    xf = S0.X(:, end);
    save(fullfile(resDir, ['init_' tag '.mat']), 'xf', 'p', 'S0');
    kc0 = find(S0.Y(L.ksw_y, :) > 0.5, 1);
    fprintf('  init close t=%.3f, SOC_end=[%.3f %.3f]\n', ...
        S0.t(kc0), S0.X(L.s0+1, end), S0.X(L.s0+2, end));

    % Switching sequence from the grid-connected state
    uSw = make_u_switch(u0, lscale, stepT, syncStart);
    S = sim_stage5(mdl, p, xf, uSw, runStop, 1e-3);
    if ~S.finite, error('run_stage5_conditions:run', '%s run non-finite', tag); end
    X = S.X; Y = S.Y; t = S.t;
    tagFile = ['s5c_' tag];
    save(fullfile(resDir, [tagFile '_raw.mat']), 'X', 'Y', 't', 'p', 'xf', ...
        'uSw', 'uPre');
    W = reconstruct_abc(X, t, p, p.ws);
    write_waveforms(fullfile(resDir, [tagFile '_waveforms_abc.csv']), W);
    M = compute_metrics(t, X, Y, p, L, S, syncStart);
    M.tag = tag; M.description = desc; M.pv_per_unit_kW = ppu/1e3;
    M.soc1_init = soc(1); M.soc2_init = soc(2);
    M.load_scale = lscale; M.load_step_time_s = stepT;
    M.grid_impedance_scale = gscale;
    M.init_close_s = S0.t(kc0);
    if isempty(Ms), Ms = M; else, Ms(k) = M; end
    T = table(t(:), Y(L.Vpcc_y,:).', Y(L.Vg_y,:).', Y(5,:).'/(2*pi), Y(6,:).'/(2*pi), ...
        Y(L.Pcc_y,:).'/1e3, Y(L.Qcc_y,:).'/1e3, Y(L.eth_y,:).'*180/pi, ...
        Y(L.ev_y,:).', Y(L.ksw_y,:).', Y(L.syncok_y,:).', Y(L.igd_y,:).', ...
        Y(L.igq_y,:).', sum(Y(1:2,:),1).'/1e3, sum(Y(7:9,:),1).'/1e3, ...
        X(L.s0+1,:).', X(L.s0+2,:).', 'VariableNames', ...
        {'t_s','Vpcc_V','Vgrid_V','f_GFM1_Hz','f_GFM2_Hz','Pcc_kW','Qcc_kvar', ...
         'theta_err_deg','V_err_V','STS','sync_ok','Igrid_d_A','Igrid_q_A', ...
         'Pg_total_kW','Ppv_total_kW','SOC1','SOC2'});
    writetable(T, fullfile(resDir, [tagFile '_timeseries.csv']));
    writetable(struct2table(M), fullfile(resDir, [tagFile '_metrics.csv']));
    plot_switching_response(figDir, tagFile, t, X, Y, p, L, M);
    plot_waveforms(figDir, tagFile, t, W, M);
    fprintf('  open=%.3f close=%.3f sync=%.3fs eth=%.2fdeg Ipeak=%.1fA Vmin=%.1f fmax=%.4f\n', ...
        M.t_open_s, M.t_reclose_s, M.sync_duration_to_close_s, ...
        M.theta_at_close_deg, M.reclose_Ipeak_A, M.island_Vmin_V, M.island_fmax_Hz);
end

T = struct2table(Ms);
writetable(T, fullfile(resDir, 's5_conditions_summary.csv'));
save(fullfile(resDir, 's5_conditions_summary.mat'), 'Ms');
plot_overview(figDir, Ms);
fprintf('\nStage-5 conditions complete: %d cases.\n', numel(Ms));
end

% ========================================================================
function u_ts = make_u_pre(u0)
% sync on at 0.5 s, close request at 3 s, auto-close when sync_ok, release at 11 s.
r = u0.';
rSync = r; rSync(9) = 1;
rReq  = rSync; rReq(8) = 1;
rOff  = rReq; rOff(9) = 0;
u_ts = struct('time', [0; 0.499; 0.5; 2.999; 3.0; 10.999; 11.0; 1e6], ...
    'signals', struct('values', [r; r; rSync; rSync; rReq; rReq; rOff; rOff]));
end

function u_ts = make_u_switch(u0, lscale, stepT, syncStart)
% 0-1.5 s grid connected; 1.5 s open; 3.0 s sync + close request;
% 12.2 s release sync; 13.2 s end.
r = u0.';
rGC = r; rGC(8) = 1;
rOpen = r;
rSync = r; rSync(9) = 1; rSync(8) = 1;
rRel = rGC;
if isnan(stepT)
    t = [0; 1.499; 1.5; syncStart-0.001; syncStart; 12.199; 12.2; 1e6];
    V = [rGC; rGC; rOpen; rOpen; rSync; rSync; rRel; rRel];
else
    t = [0; 1.499; 1.5; stepT-0.001; stepT; syncStart-0.001; syncStart; ...
         12.199; 12.2; 1e6];
    rOpenL = rOpen; rOpenL(1) = lscale;
    rSyncL = rSync; rSyncL(1) = lscale;
    rRelL  = rRel;  rRelL(1)  = lscale;
    V = [rGC; rGC; rOpen; rOpen; rOpenL; rOpenL; rSyncL; rSyncL; rRelL; rRelL];
end
u_ts = struct('time', t, 'signals', struct('values', V));
end

function S = sim_stage5(mdl, p, x0, u_ts, stop_time, log_ts)
in = Simulink.SimulationInput(mdl);
in = in.setModelParameter('StopTime', num2str(stop_time), 'SaveTime', 'on');
in = in.setVariable('parvec', stage5_pack(p), 'Workspace', mdl);
in = in.setVariable('x0', x0, 'Workspace', mdl);
in = in.setVariable('u_ts', u_ts, 'Workspace', mdl);
in = in.setVariable('log_ts', log_ts, 'Workspace', mdl);
t0 = tic; out = sim(in); S.run_time_s = toc(t0);
S.X = squeeze(out.log_x); S.Y = squeeze(out.log_y);
if size(S.X, 1) ~= numel(x0), S.X = reshape(out.log_x, numel(x0), []); end
S.t = (0:size(S.X,2)-1) * log_ts;
S.finite = all(isfinite(S.X(:))) && all(isfinite(S.Y(:)));
end

% ========================================================================
function M = compute_metrics(t, X, Y, p, L, S, syncStart)
dt = t(2)-t(1);
Vpcc = Y(L.Vpcc_y,:); Pcc = Y(L.Pcc_y,:)/1e3; Qcc = Y(L.Qcc_y,:)/1e3;
ksw = Y(L.ksw_y,:); ig = hypot(Y(L.igd_y,:), Y(L.igq_y,:));
f1 = Y(5,:)/(2*pi); f2 = Y(6,:)/(2*pi);
idxOpen = find(t >= 1.5, 1);
idxClose = find(t > syncStart & ksw > 0.5, 1);
if isempty(idxClose), error('compute_metrics:noclose', 'No reclosure found.'); end
tOpen = t(idxOpen); tClose = t(idxClose);
island = t >= tOpen & t <= syncStart;
presync = t >= syncStart & t <= tClose;
reclose = t >= tClose & t <= tClose + 0.25;
reclose50 = t >= tClose & t <= tClose + 0.05;
idxSync1 = find(t >= syncStart & Y(L.syncok_y,:) > 0.5, 1);
M.t_open_s = tOpen; M.t_reclose_s = tClose;
M.t_sync_start_s = syncStart;
if isempty(idxSync1), M.first_sync_ok_s = NaN; else, M.first_sync_ok_s = t(idxSync1); end
M.sync_duration_to_close_s = tClose - syncStart;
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
preWin = t >= (syncStart - 0.2) & t < syncStart;
M.island_V_end_V = mean(Vpcc(preWin));
M.island_f_end_Hz = mean(f1(preWin));
bandV = abs(Vpcc - M.island_V_end_V) <= 0.02 * M.island_V_end_V;
outV = find(~bandV & island, 1, 'last');
if isempty(outV), M.island_settle_s = 0; else, M.island_settle_s = t(outV)+dt-tOpen; end
M.presync_Vmin_V = min(Vpcc(presync));
M.presync_Vmax_V = max(Vpcc(presync));
M.presync_fmin_Hz = min([f1(presync), f2(presync)]);
M.presync_fmax_Hz = max([f1(presync), f2(presync)]);
M.reclose_Ipeak_A = max(ig(reclose));
[M.reclose_Ipeak_250ms_A, idxPk250] = max(ig(reclose));
tRec = t(reclose); M.reclose_Ipeak_250ms_dt_s = tRec(idxPk250) - tClose;
[M.reclose_Ipeak_50ms_A, idxPk50] = max(ig(reclose50));
tRec50 = t(reclose50); M.reclose_Ipeak_50ms_dt_s = tRec50(idxPk50) - tClose;
M.reclose_Pcc_min_kW = min(Pcc(reclose));
M.reclose_Pcc_max_kW = max(Pcc(reclose));
M.reclose_Vmin_V = min(Vpcc(reclose));
M.reclose_Vmax_V = max(Vpcc(reclose));
last = t >= t(end)-1.0;
M.final_Vpcc_V = mean(Vpcc(last));
M.final_Vpcc_pu = M.final_Vpcc_V / p.Vpk;
M.final_f1_Hz = mean(f1(last));
M.final_Pcc_kW = mean(Pcc(last));
M.final_Qcc_kvar = mean(Qcc(last));
M.final_ig_rms_A = sqrt(mean(ig(last).^2));
M.SOC1_end = X(L.s0+1, end); M.SOC2_end = X(L.s0+2, end);
M.N = L.N; M.n_samples = numel(t); M.stop_time = t(end);
M.finite = S.finite; M.run_time_s = S.run_time_s;
end

% ========================================================================
function W = reconstruct_abc(X, t, p, ws)
L = mg_layout(p); Nt = numel(t); th = ws*t;
W.t = t; W.Vabc = zeros(p.NB,3,Nt);
for b = 1:p.NB
    vb = L.b0 + 2*(b-1);
    W.Vabc(b,:,:) = reshape(dq_to_abc(X(vb+1,:), X(vb+2,:), th), 1,3,[]);
end
W.Igfm = zeros(p.m,3,Nt);
for g = 1:p.m
    off = L.off_gfm(g); delta = X(off+L.g.delta,:);
    iod = X(off+L.g.iod,:); ioq = X(off+L.g.ioq,:);
    iocd = cos(delta).*iod - sin(delta).*ioq;
    iocq = sin(delta).*iod + cos(delta).*ioq;
    W.Igfm(g,:,:) = reshape(dq_to_abc(iocd,iocq,th), 1,3,[]);
end
W.Igfl = zeros(p.n,3,Nt);
for j = 1:p.n
    off = L.off_gfl(j); delta = X(off+L.p.delta,:);
    iod = X(off+L.p.iod,:); ioq = X(off+L.p.ioq,:);
    iocd = cos(delta).*iod - sin(delta).*ioq;
    iocq = sin(delta).*iod + cos(delta).*ioq;
    W.Igfl(j,:,:) = reshape(dq_to_abc(iocd,iocq,th), 1,3,[]);
end
W.Iload = zeros(p.NB,3,Nt);
for z = 1:p.NB
    off = L.r0 + 2*(z-1);
    W.Iload(z,:,:) = reshape(dq_to_abc(X(off+1,:),X(off+2,:),th), 1,3,[]);
end
end

function abc = dq_to_abc(d, q, th)
abc = zeros(3, numel(th));
for k = 1:3
    a = th - (k-1)*2*pi/3;
    abc(k,:) = d.*cos(a) - q.*sin(a);
end
end

function write_waveforms(path, W)
names = {'t_s'}; cols = {W.t(:)};
for b = 1:size(W.Vabc,1)
    for ph = 1:3
        names{end+1} = sprintf('Vbus%d_%s_V', b, char('a'+ph-1)); %#ok<AGROW>
        cols{end+1} = squeeze(W.Vabc(b,ph,:)); %#ok<AGROW>
    end
end
for g = 1:size(W.Igfm,1)
    for ph = 1:3
        names{end+1} = sprintf('Igfm%d_%s_A', g, char('a'+ph-1)); %#ok<AGROW>
        cols{end+1} = squeeze(W.Igfm(g,ph,:)); %#ok<AGROW>
    end
end
for j = 1:size(W.Igfl,1)
    for ph = 1:3
        names{end+1} = sprintf('Igfl%d_%s_A', j, char('a'+ph-1)); %#ok<AGROW>
        cols{end+1} = squeeze(W.Igfl(j,ph,:)); %#ok<AGROW>
    end
end
for z = 1:size(W.Iload,1)
    for ph = 1:3
        names{end+1} = sprintf('Iload%d_%s_A', z, char('a'+ph-1)); %#ok<AGROW>
        cols{end+1} = squeeze(W.Iload(z,ph,:)); %#ok<AGROW>
    end
end
T = table();
for k = 1:numel(names), T.(names{k}) = cols{k}; end
writetable(T, path);
end

% ========================================================================
function plot_switching_response(figdir, tag, t, X, Y, p, L, M)
fig = figure('Visible','off','Color','w','Position',[80 60 1280 860]);
theme(fig,'light');
tl = tiledlayout(fig,3,2,'Padding','compact','TileSpacing','compact');
pal = [0.00 0.4470 0.7410; 0.85 0.3250 0.0980; 0.4660 0.6740 0.1880];
ev = [1.5, M.t_sync_start_s, M.t_reclose_s];
evl = {'open','sync+req','reclose'};
ax = nexttile(tl); hold(ax,'on'); grid(ax,'on'); box(ax,'on');
plot(ax,t,Y(L.Vpcc_y,:),'Color',pal(1,:),'LineWidth',1.2);
plot(ax,t,Y(L.Vg_y,:),'k--','LineWidth',1.0);
xlabel(ax,'Time / s'); ylabel(ax,'V / V'); title(ax,'PCC and grid voltage');
legend(ax,{'PCC','grid'},'Location','best'); add_events(ax,ev,evl);
ax = nexttile(tl); hold(ax,'on'); grid(ax,'on'); box(ax,'on');
plot(ax,t,Y(5,:)/(2*pi),'Color',pal(1,:),'LineWidth',1.2);
plot(ax,t,Y(6,:)/(2*pi),'Color',pal(2,:),'LineWidth',1.2);
plot(ax,t,(p.wg_grid/(2*pi))*ones(size(t)),'k:','LineWidth',1.0);
xlabel(ax,'Time / s'); ylabel(ax,'f / Hz'); title(ax,'GFM and grid frequency');
legend(ax,{'GFM1','GFM2','grid'},'Location','best'); add_events(ax,ev,evl);
ax = nexttile(tl); hold(ax,'on'); grid(ax,'on'); box(ax,'on');
plot(ax,t,Y(L.Pcc_y,:)/1e3,'Color',pal(1,:),'LineWidth',1.2);
plot(ax,t,Y(L.Qcc_y,:)/1e3,'Color',pal(2,:),'LineWidth',1.2);
xlabel(ax,'Time / s'); ylabel(ax,'P / kW, Q / kvar'); title(ax,'Grid exchange power');
legend(ax,{'P_{PCC}','Q_{PCC}'},'Location','best'); add_events(ax,ev,evl);
ax = nexttile(tl); hold(ax,'on'); grid(ax,'on'); box(ax,'on');
plot(ax,t,Y(L.eth_y,:)*180/pi,'Color',pal(1,:),'LineWidth',1.2);
plot(ax,t,Y(L.ev_y,:),'Color',pal(2,:),'LineWidth',1.2);
xlabel(ax,'Time / s'); ylabel(ax,'\Delta\theta / deg, \DeltaV / V');
title(ax,'Pre-sync errors');
legend(ax,{'\theta_{grid}-\theta_{PCC}','V_{grid}-V_{PCC}'},'Location','best');
add_events(ax,ev,evl);
ax = nexttile(tl); hold(ax,'on'); grid(ax,'on'); box(ax,'on');
plot(ax,t,Y(L.ksw_y,:),'Color',pal(1,:),'LineWidth',1.2);
plot(ax,t,Y(L.syncok_y,:),'--','Color',pal(3,:),'LineWidth',1.1);
xlabel(ax,'Time / s'); ylabel(ax,'0/1'); title(ax,'STS conductance and sync-ready');
legend(ax,{'STS','sync ready'},'Location','best'); add_events(ax,ev,evl);
ax = nexttile(tl); hold(ax,'on'); grid(ax,'on'); box(ax,'on');
plot(ax,t,X(L.s0+1,:),'Color',pal(1,:),'LineWidth',1.2);
plot(ax,t,X(L.s0+2,:),'Color',pal(2,:),'LineWidth',1.2);
xlabel(ax,'Time / s'); ylabel(ax,'SOC'); title(ax,'SOC trajectories');
legend(ax,{'SOC1','SOC2'},'Location','best'); add_events(ax,ev,evl);
title(tl,sprintf('Stage 5 conditions | %s | PV %.0f kW/unit',tag,M.pv_per_unit_kW),'FontWeight','bold');
exportgraphics(fig,fullfile(figdir,[tag '_switching_response.png']),'Resolution',180);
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

function plot_waveforms(figdir, tag, t, W, M)
fig = figure('Visible','off','Color','w','Position',[80 60 1280 860]);
theme(fig,'light');
tl = tiledlayout(fig,2,2,'Padding','compact','TileSpacing','compact');
win = t >= t(end)-0.10; tt = t(win);
col = [0.00 0.4470 0.7410; 0.85 0.3250 0.0980; 0.4660 0.6740 0.1880];
ax = nexttile(tl); hold(ax,'on'); grid(ax,'on'); box(ax,'on');
for ph=1:3, plot(ax,tt,squeeze(W.Vabc(1,ph,win)),'Color',col(ph,:),'LineWidth',1.1); end
xlabel(ax,'Time / s'); ylabel(ax,'Phase voltage / V'); title(ax,'Bus1 three-phase voltage');
legend(ax,{'v_a','v_b','v_c'},'Location','best');
ax = nexttile(tl); hold(ax,'on'); grid(ax,'on'); box(ax,'on');
for ph=1:3, plot(ax,tt,squeeze(W.Igfm(1,ph,win)),'Color',col(ph,:),'LineWidth',1.1); end
xlabel(ax,'Time / s'); ylabel(ax,'Phase current / A'); title(ax,'GFM1 three-phase current');
legend(ax,{'i_a','i_b','i_c'},'Location','best');
ax = nexttile(tl); hold(ax,'on'); grid(ax,'on'); box(ax,'on');
for ph=1:3, plot(ax,tt,squeeze(W.Igfl(1,ph,win)),'Color',col(ph,:),'LineWidth',1.1); end
xlabel(ax,'Time / s'); ylabel(ax,'Phase current / A'); title(ax,'GFL1 three-phase current');
legend(ax,{'i_a','i_b','i_c'},'Location','best');
ax = nexttile(tl); hold(ax,'on'); grid(ax,'on'); box(ax,'on');
pal = [0.00 0.4470 0.7410; 0.85 0.3250 0.0980; 0.4660 0.6740 0.1880; ...
       0.4940 0.1840 0.5560; 0.9290 0.6940 0.1250];
lg = {};
for g=1:size(W.Igfm,1)
    Ir = reshape(sqrt(mean(W.Igfm(g,:,:).^2,2)),1,[]);
    plot(ax,t,Ir,'Color',pal(g,:),'LineWidth',1.2); lg{end+1}=sprintf('GFM%d',g); %#ok<AGROW>
end
for j=1:size(W.Igfl,1)
    Ir = reshape(sqrt(mean(W.Igfl(j,:,:).^2,2)),1,[]);
    plot(ax,t,Ir,'--','Color',pal(2+j,:),'LineWidth',1.2); lg{end+1}=sprintf('GFL%d',j); %#ok<AGROW>
end
xlabel(ax,'Time / s'); ylabel(ax,'Output current RMS / A'); title(ax,'Current RMS envelopes');
legend(ax,lg,'Location','best','NumColumns',2);
title(tl,sprintf('Stage 5 conditions | %s | final voltage and current',tag),'FontWeight','bold');
exportgraphics(fig,fullfile(figdir,[tag '_waveforms.png']),'Resolution',180);
close(fig);
end

function plot_overview(figdir, Ms)
fig = figure('Visible','off','Color','w','Position',[80 60 1280 860]);
theme(fig,'light');
tl = tiledlayout(fig,2,3,'Padding','compact','TileSpacing','compact');
tags = {Ms.tag}; x = 1:numel(Ms);
cols = [0.00 0.4470 0.7410; 0.85 0.3250 0.0980; 0.4660 0.6740 0.1880];
ax = nexttile(tl);
b = bar(ax,x,[[Ms.Vpcc_pre_island_V].',[Ms.island_Vmin_V].',[Ms.final_Vpcc_V].']);
b(1).FaceColor=cols(1,:); b(2).FaceColor=cols(2,:); b(3).FaceColor=cols(3,:);
grid(ax,'on'); set(ax,'XTick',x,'XTickLabel',tags); ylabel(ax,'V / V'); title(ax,'PCC voltage');
legend(ax,{'pre-island','island min','final'},'Location','best');
ax = nexttile(tl);
b = bar(ax,x,[[Ms.island_fmax_Hz].'-50,[Ms.final_f1_Hz].'-50]);
b(1).FaceColor=cols(1,:); b(2).FaceColor=cols(2,:); hold(ax,'on'); grid(ax,'on'); yline(ax,0,'k:');
set(ax,'XTick',x,'XTickLabel',tags); ylabel(ax,'\Delta f / Hz'); title(ax,'GFM frequency');
legend(ax,{'island max','final'},'Location','best');
ax = nexttile(tl);
b = bar(ax,x,[Ms.sync_duration_to_close_s]); b.FaceColor=cols(1,:); grid(ax,'on');
set(ax,'XTick',x,'XTickLabel',tags); ylabel(ax,'Time / s'); title(ax,'Sync duration to reclosure');
ax = nexttile(tl);
b = bar(ax,x,[Ms.reclose_Ipeak_A]); b.FaceColor=cols(2,:); grid(ax,'on');
set(ax,'XTick',x,'XTickLabel',tags); ylabel(ax,'Current / A'); title(ax,'Reclosure current peak');
ax = nexttile(tl);
b = bar(ax,x,[[Ms.final_Pcc_kW].',[Ms.final_Qcc_kvar].']);
b(1).FaceColor=cols(1,:); b(2).FaceColor=cols(2,:); grid(ax,'on');
set(ax,'XTick',x,'XTickLabel',tags); ylabel(ax,'kW, kvar'); title(ax,'Final grid exchange');
legend(ax,{'P_{PCC}','Q_{PCC}'},'Location','best');
ax = nexttile(tl);
b = bar(ax,x,[[Ms.SOC1_end].',[Ms.SOC2_end].']);
b(1).FaceColor=cols(1,:); b(2).FaceColor=cols(2,:); grid(ax,'on');
set(ax,'XTick',x,'XTickLabel',tags); ylabel(ax,'SOC'); title(ax,'Final SOC');
legend(ax,{'SOC1','SOC2'},'Location','best');
title(tl,'Stage 5 multi-condition overview','FontWeight','bold');
exportgraphics(fig,fullfile(figdir,'conditions_overview.png'),'Resolution',180);
close(fig);
end
