function redraw_stage5_figures()
%REDRAW_STAGE5_FIGURES  Redraw stage-5 figures from saved raw data.
%   No simulation is run. Existing PNG files are replaced.

here = fileparts(mfilename('fullpath'));
modelRoot = fileparts(fileparts(here));
addpath(fullfile(modelRoot, 'analysis'), here);
figDir = fullfile(here, 'figures');
condDir = fullfile(here, 'conditions');
condFigDir = fullfile(condDir, 'figures');
condResDir = fullfile(condDir, 'results');

% ---------- Baseline long sequence ----------
d = load(fullfile(here, 'results', 'stage5_nominal_switching_raw.mat'));
sm = load(fullfile(here, 'results', 'stage5_summary.mat'), 'M');
M = sm.M;
L = stage5_layout(d.p);
plot_switching(figDir, 'stage5_nominal_switching_switching_response', ...
    d.t, d.X, d.Y, d.p, L, M, '第5阶段 · 额定长时序并离网切换');
plot_waveforms(figDir, 'stage5_nominal_switching_waveforms', d.t, d.X, d.p, ...
    '第5阶段 · 额定长时序终态电压与电流');
plot_reclose_zoom(figDir, 'stage5_nominal_switching_reclose_zoom', ...
    d.t, d.X, d.Y, d.p, L, M);

% ---------- Five conditions ----------
cm = load(fullfile(condResDir, 's5_conditions_summary.mat'), 'Ms');
Ms = cm.Ms;
for k = 1:numel(Ms)
    tag = Ms(k).tag;
    base = ['s5c_' tag];
    r = load(fullfile(condResDir, [base '_raw.mat']));
    Lc = stage5_layout(r.p);
    switch tag
        case 'nominal',   dispName = '额定工况';
        case 'pv_low',    dispName = '低光伏工况（PV 20 kW/台）';
        case 'pv_high',   dispName = '高光伏工况（PV 80 kW/台）';
        case 'load_step', dispName = '负荷阶跃工况（2.0 s 增加 10%）';
        case 'weak_grid', dispName = '弱电网工况（电网阻抗 2.6 倍）';
        otherwise,        dispName = tag;
    end
    plot_switching(condFigDir, [base '_switching_response'], ...
        r.t, r.X, r.Y, r.p, Lc, Ms(k), ['第5阶段 · ' dispName]);
    plot_waveforms(condFigDir, [base '_waveforms'], r.t, r.X, r.p, ...
        ['第5阶段 · ' dispName '终态电压与电流']);
end
plot_conditions_overview(condFigDir, Ms);
fprintf('Stage-5 figures redrawn: baseline 3, conditions 11, overview 1.\n');
end

% ========================================================================
function plot_switching(figdir, filebase, t, X, Y, p, L, M, mainTitle)
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [80 60 1340 930]);
theme(fig, 'light');
tl = tiledlayout(fig, 3, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
pal = [0.00 0.4470 0.7410; 0.85 0.3250 0.0980; 0.4660 0.6740 0.1880; ...
       0.4940 0.1840 0.5560];

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
plot(ax, t, Y(L.Vpcc_y, :), 'Color', pal(1, :), 'LineWidth', 1.35);
plot(ax, t, Y(L.Vg_y, :), '--', 'Color', [0.25 0.25 0.25], 'LineWidth', 1.0);
xlabel(ax, '时间 / s'); ylabel(ax, '电压 / V'); title(ax, 'PCC 与电网电压');
legend(ax, {'PCC', '电网'}, 'Location', 'southeast'); decorate(ax, M, true);

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
plot(ax, t, Y(5, :)/(2*pi), 'Color', pal(1, :), 'LineWidth', 1.3);
plot(ax, t, Y(6, :)/(2*pi), 'Color', pal(2, :), 'LineWidth', 1.2);
plot(ax, t, (p.wg_grid/(2*pi))*ones(size(t)), ':', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.0);
xlabel(ax, '时间 / s'); ylabel(ax, '频率 / Hz'); title(ax, 'GFM 与电网频率');
legend(ax, {'GFM1', 'GFM2', '电网'}, 'Location', 'best'); decorate(ax, M, true);

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
plot(ax, t, Y(L.Pcc_y, :)/1e3, 'Color', pal(1, :), 'LineWidth', 1.3);
plot(ax, t, Y(L.Qcc_y, :)/1e3, 'Color', pal(2, :), 'LineWidth', 1.3);
xlabel(ax, '时间 / s'); ylabel(ax, '功率 / kW，无功 / kvar'); title(ax, '并网交换功率');
legend(ax, {'P_{PCC}', 'Q_{PCC}'}, 'Location', 'best'); decorate(ax, M, true);

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
yyaxis(ax, 'left');
plot(ax, t, Y(L.eth_y, :)*180/pi, 'Color', pal(1, :), 'LineWidth', 1.25);
ylabel(ax, '相位差 / (°)'); ax.YColor = pal(1, :);
yyaxis(ax, 'right');
plot(ax, t, Y(L.ev_y, :), 'Color', pal(2, :), 'LineWidth', 1.25);
ylabel(ax, '电压差 / V'); ax.YColor = pal(2, :);
xlabel(ax, '时间 / s'); title(ax, '预同步误差');
legend(ax, {'\theta_{grid}-\theta_{PCC}', 'V_{grid}-V_{PCC}'}, 'Location', 'best');
xline(ax, M.t_reclose_s, '--', 'Color', [0.75 0.1 0.1], 'LineWidth', 1.0, 'HandleVisibility', 'off');

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
plot(ax, t, Y(L.ksw_y, :), 'Color', pal(1, :), 'LineWidth', 1.35);
syncFlag = Y(L.syncok_y, :);
syncFlag(Y(L.ksw_y, :) > 0.5) = NaN;
plot(ax, t, syncFlag, '--', 'Color', pal(3, :), 'LineWidth', 1.15);
xlabel(ax, '时间 / s'); ylabel(ax, '0 / 1'); title(ax, 'STS 电导与同期标志');
legend(ax, {'STS 电导', '同期就绪'}, 'Location', 'best'); decorate(ax, M, true);

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
plot(ax, t, X(L.s0+1, :), 'Color', pal(1, :), 'LineWidth', 1.3);
plot(ax, t, X(L.s0+2, :), 'Color', pal(2, :), 'LineWidth', 1.3);
xlabel(ax, '时间 / s'); ylabel(ax, 'SOC'); title(ax, '储能 SOC 轨迹');
legend(ax, {'SOC1', 'SOC2'}, 'Location', 'best'); decorate(ax, M, true);

title(tl, {mainTitle, '灰色阴影为孤岛区间，蓝色阴影为预同步区间，红色虚线为重合闸时刻'}, ...
    'FontWeight', 'bold', 'FontSize', 12);
polish_fonts(fig);
exportgraphics(fig, fullfile(figdir, [filebase '.png']), 'Resolution', 240);
close(fig);
end

function decorate(ax, M, shade)
yl = ylim(ax);
if shade
    patch(ax, [1.5 M.t_reclose_s M.t_reclose_s 1.5], [yl(1) yl(1) yl(2) yl(2)], ...
        [0.55 0.55 0.55], 'FaceAlpha', 0.06, 'EdgeColor', 'none', ...
        'HandleVisibility', 'off');
    patch(ax, [M.t_sync_start_s M.t_reclose_s M.t_reclose_s M.t_sync_start_s], ...
        [yl(1) yl(1) yl(2) yl(2)], [0.20 0.45 0.75], 'FaceAlpha', 0.08, ...
        'EdgeColor', 'none', 'HandleVisibility', 'off');
end
xline(ax, M.t_reclose_s, '--', 'Color', [0.75 0.1 0.1], 'LineWidth', 1.0, ...
    'HandleVisibility', 'off');
ylim(ax, yl);
end

% ========================================================================
function plot_waveforms(figdir, filebase, t, X, p, mainTitle)
W = reconstruct_abc(X, t, p, p.ws);
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [80 60 1300 880]);
theme(fig, 'light');
tl = tiledlayout(fig, 2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
win = t >= t(end)-0.10; tt = t(win);
col = [0.00 0.4470 0.7410; 0.85 0.3250 0.0980; 0.4660 0.6740 0.1880];

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
for ph = 1:3
    plot(ax, tt, squeeze(W.Vabc(1, ph, win)), 'Color', col(ph, :), 'LineWidth', 1.1);
end
xlabel(ax, '时间 / s'); ylabel(ax, '相电压 / V'); title(ax, 'Bus1 三相电压（末 0.1 s）');
legend(ax, {'v_a', 'v_b', 'v_c'}, 'Location', 'best');

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
for ph = 1:3
    plot(ax, tt, squeeze(W.Igfm(1, ph, win)), 'Color', col(ph, :), 'LineWidth', 1.1);
end
xlabel(ax, '时间 / s'); ylabel(ax, '相电流 / A'); title(ax, 'GFM1 三相输出电流（末 0.1 s）');
legend(ax, {'i_a', 'i_b', 'i_c'}, 'Location', 'best');

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
for ph = 1:3
    plot(ax, tt, squeeze(W.Igfl(1, ph, win)), 'Color', col(ph, :), 'LineWidth', 1.1);
end
xlabel(ax, '时间 / s'); ylabel(ax, '相电流 / A'); title(ax, 'GFL1 三相输出电流（末 0.1 s）');
legend(ax, {'i_a', 'i_b', 'i_c'}, 'Location', 'best');

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
pal = [0.00 0.4470 0.7410; 0.85 0.3250 0.0980; 0.4660 0.6740 0.1880; ...
       0.4940 0.1840 0.5560; 0.9290 0.6940 0.1250];
lg = {};
for g = 1:size(W.Igfm, 1)
    Ir = reshape(sqrt(mean(W.Igfm(g, :, :).^2, 2)), 1, []);
    plot(ax, t, Ir, 'Color', pal(g, :), 'LineWidth', 1.2);
    lg{end+1} = sprintf('GFM%d', g); %#ok<AGROW>
end
for j = 1:size(W.Igfl, 1)
    Ir = reshape(sqrt(mean(W.Igfl(j, :, :).^2, 2)), 1, []);
    plot(ax, t, Ir, '--', 'Color', pal(2+j, :), 'LineWidth', 1.2);
    lg{end+1} = sprintf('GFL%d', j); %#ok<AGROW>
end
xlabel(ax, '时间 / s'); ylabel(ax, '输出电流有效值 / A'); title(ax, '各变流器输出电流有效值');
legend(ax, lg, 'Location', 'best', 'NumColumns', 2);
title(tl, mainTitle, 'FontWeight', 'bold', 'FontSize', 12);
polish_fonts(fig);
exportgraphics(fig, fullfile(figdir, [filebase '.png']), 'Resolution', 240);
close(fig);
end

% ========================================================================
function plot_reclose_zoom(figdir, filebase, t, X, Y, p, L, M)
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [80 60 1160 760]);
theme(fig, 'light');
tl = tiledlayout(fig, 2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
win = t >= M.t_reclose_s - 0.05 & t <= M.t_reclose_s + 0.25;
tt = t(win);
col = [0.00 0.4470 0.7410; 0.85 0.3250 0.0980; 0.4660 0.6740 0.1880];

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
plot(ax, tt, Y(L.Vpcc_y, win), 'Color', col(1, :), 'LineWidth', 1.45);
xlim(ax, [M.t_reclose_s - 0.05, M.t_reclose_s + 0.25]);
xlabel(ax, '时间 / s'); ylabel(ax, 'PCC 电压 / V'); title(ax, '重合闸附近 PCC 电压');

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
ig = hypot(Y(L.igd_y, win), Y(L.igq_y, win));
plot(ax, tt, ig, 'Color', col(2, :), 'LineWidth', 1.45);
xlim(ax, [M.t_reclose_s - 0.05, M.t_reclose_s + 0.25]);
xlabel(ax, '时间 / s'); ylabel(ax, '并网电流幅值 / A'); title(ax, '重合闸附近并网电流');

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
plot(ax, tt, Y(L.Pcc_y, win)/1e3, 'Color', col(1, :), 'LineWidth', 1.3);
plot(ax, tt, Y(L.Qcc_y, win)/1e3, 'Color', col(2, :), 'LineWidth', 1.3);
xlim(ax, [M.t_reclose_s - 0.05, M.t_reclose_s + 0.25]);
xlabel(ax, '时间 / s'); ylabel(ax, '功率 / kW，无功 / kvar'); title(ax, '重合闸附近并网交换功率');
legend(ax, {'P_{PCC}', 'Q_{PCC}'}, 'Location', 'best');

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
plot(ax, tt, Y(L.ksw_y, win), 'Color', col(3, :), 'LineWidth', 1.45);
plot(ax, tt, Y(L.syncok_y, win), '--', 'Color', col(1, :), 'LineWidth', 1.2);
xlim(ax, [M.t_reclose_s - 0.05, M.t_reclose_s + 0.25]);
xlabel(ax, '时间 / s'); ylabel(ax, '0 / 1'); title(ax, 'STS 电导与同期标志');
legend(ax, {'STS 电导', '同期就绪'}, 'Location', 'best');
title(tl, sprintf('重合闸局部放大（重合闸时刻 %.3f s）', M.t_reclose_s), ...
    'FontWeight', 'bold', 'FontSize', 12);
polish_fonts(fig);
exportgraphics(fig, fullfile(figdir, [filebase '.png']), 'Resolution', 240);
close(fig);
end

% ========================================================================
function plot_conditions_overview(figdir, Ms)
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [80 60 1340 900]);
theme(fig, 'light');
tl = tiledlayout(fig, 2, 3, 'Padding', 'compact', 'TileSpacing', 'compact');
titles = {'额定', '低光伏', '高光伏', '负荷阶跃', '弱电网'};
if numel(Ms) ~= numel(titles)
    titles = arrayfun(@(m) m.tag, Ms, 'UniformOutput', false);
end
x = 1:numel(Ms); cols = [0.00 0.4470 0.7410; 0.85 0.3250 0.0980; 0.4660 0.6740 0.1880];

ax = nexttile(tl);
b = bar(ax, x, [[Ms.Vpcc_pre_island_V].', [Ms.island_Vmin_V].', [Ms.final_Vpcc_V].']);
b(1).FaceColor = cols(1, :); b(2).FaceColor = cols(2, :); b(3).FaceColor = cols(3, :);
grid(ax, 'on'); set(ax, 'XTick', x, 'XTickLabel', titles);
ylabel(ax, '电压 / V'); title(ax, 'PCC 电压'); ylim(ax, [0 420]);
legend(ax, {'分闸前', '离网最低', '终态'}, 'Location', 'north', 'Orientation', 'horizontal');

ax = nexttile(tl);
b = bar(ax, x, [[Ms.island_fmax_Hz].'-50, [Ms.final_f1_Hz].'-50]);
b(1).FaceColor = cols(1, :); b(2).FaceColor = cols(2, :);
hold(ax, 'on'); grid(ax, 'on'); yline(ax, 0, ':', 'Color', [0.3 0.3 0.3]);
set(ax, 'XTick', x, 'XTickLabel', titles);
ylabel(ax, '频率偏差 / Hz'); title(ax, 'GFM 频率'); ylim(ax, [-0.02 0.32]);
legend(ax, {'离网最高', '终态'}, 'Location', 'north', 'Orientation', 'horizontal');

ax = nexttile(tl);
b = bar(ax, x, [Ms.sync_duration_to_close_s]); b.FaceColor = cols(1, :); grid(ax, 'on');
set(ax, 'XTick', x, 'XTickLabel', titles);
ylabel(ax, '时间 / s'); title(ax, '预同步到重合闸用时');

ax = nexttile(tl);
b = bar(ax, x, [Ms.reclose_Ipeak_A]); b.FaceColor = cols(2, :); grid(ax, 'on');
set(ax, 'XTick', x, 'XTickLabel', titles);
ylabel(ax, '电流 / A'); title(ax, '重合闸电流峰值');

ax = nexttile(tl);
b = bar(ax, x, [[Ms.final_Pcc_kW].', [Ms.final_Qcc_kvar].']);
b(1).FaceColor = cols(1, :); b(2).FaceColor = cols(2, :); grid(ax, 'on');
set(ax, 'XTick', x, 'XTickLabel', titles); ylabel(ax, '功率 / kW，无功 / kvar');
title(ax, '终态并网交换功率'); ylim(ax, [-110 100]);
legend(ax, {'P_{PCC}', 'Q_{PCC}'}, 'Location', 'north', 'Orientation', 'horizontal');

ax = nexttile(tl);
b = bar(ax, x, [[Ms.SOC1_end].', [Ms.SOC2_end].']);
b(1).FaceColor = cols(1, :); b(2).FaceColor = cols(2, :); grid(ax, 'on');
set(ax, 'XTick', x, 'XTickLabel', titles); ylabel(ax, 'SOC');
title(ax, '终态 SOC'); ylim(ax, [0 0.75]);
legend(ax, {'SOC1', 'SOC2'}, 'Location', 'north', 'Orientation', 'horizontal');

title(tl, '第5阶段 · 五种工况并离网验证结果', 'FontWeight', 'bold', 'FontSize', 12);
polish_fonts(fig);
exportgraphics(fig, fullfile(figdir, 'conditions_overview.png'), 'Resolution', 240);
close(fig);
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

function polish_fonts(fig)
of = 'Microsoft YaHei';
if ~any(strcmpi(listfonts, of)), of = 'SimHei'; end
axesList = findall(fig, 'Type', 'axes');
set(axesList, 'FontName', of, 'FontSize', 9, 'LineWidth', 0.8, ...
    'TickLabelInterpreter', 'none');
textList = findall(fig, 'Type', 'text');
set(textList, 'FontName', of);
lg = findall(fig, 'Type', 'legend');
set(lg, 'FontName', of, 'FontSize', 8.5, 'Box', 'off');
end
