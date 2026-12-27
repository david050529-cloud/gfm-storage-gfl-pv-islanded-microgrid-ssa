function run_baseline_analysis()
%RUN_BASELINE_ANALYSIS  P0–P4 基准：F0/F1/F2/F3 平衡点、Jacobian 校核、全阶模态与参与因子。
%   输出 results/baseline_results.mat, baseline_summary.csv, modes_*.csv，以及 Pareto 图。
here = fileparts(mfilename('fullpath'));
resdir = fullfile(here,'results');
figdir = fullfile(here,'figures');
if ~isfolder(resdir), mkdir(resdir); end
if ~isfolder(figdir), mkdir(figdir); end

cfg = {
  'base_F0','base',struct('eps_wh',0,'eps_d',0,'eps_dc',0);
  'base_F1','base',struct('eps_wh',1,'eps_d',0,'eps_dc',0);
  'base_F2','base',struct('eps_wh',1,'eps_d',1,'eps_dc',0);
  'base_F3','base',struct('eps_wh',1,'eps_d',1,'eps_dc',1);
  'ext_F0','extension',struct('eps_wh',0,'eps_d',0,'eps_dc',0);
  'ext_F1','extension',struct('eps_wh',1,'eps_d',0,'eps_dc',0);
  'ext_F2','extension',struct('eps_wh',1,'eps_d',1,'eps_dc',0);
  'ext_F3','extension',struct('eps_wh',1,'eps_d',1,'eps_dc',1);
};
res = struct();
rows = {};
for k = 1:size(cfg,1)
    tag = cfg{k,1}; kind = cfg{k,2}; ov = cfg{k,3};
    p = mg_default_params(kind); fn = fieldnames(ov);
    for q = 1:numel(fn), p.(fn{q}) = ov.(fn{q}); end
    [x0, ws, info] = mg_equilibrium(p);
    p = info.p;
    R = mg_eigs(p, x0);
    [Acs, ~] = mg_jacobian(p, x0, info.u0, 'cs');
    Acd = mg_jacobian(p, x0, info.u0, 'central');
    L = mg_layout(p); D = diag(L.scale);
    relF = norm(D\Acs*D - D\Acd*D, 'fro') / norm(D\Acs*D, 'fro');
    res.(tag) = struct('p',p,'x0',x0,'info',info,'R',R,'jac_relF',relF);
    y = info.y0;
    rows(end+1,:) = {tag, R.N, ws/(2*pi), info.residual_inf, real(R.lam(R.ig)), relF, ...
        R.alpha, R.zeta_min, R.zeta_min_freq, R.npos, R.nstab};
    fprintf('%-8s N=%3d f0=%.5f res=%.1e alpha=%8.3f zeta_min=%.4f@%.1fHz npos=%d jacRel=%.1e\n', ...
        tag, R.N, ws/(2*pi), info.residual_inf, R.alpha, R.zeta_min, R.zeta_min_freq, R.npos, relF);

    % 全模态表
    T = table();
    for i = 1:R.N
        [~,ord] = sort(R.pf(:,i),'descend');
        dom = R.labels{ord(1)};
        s2 = sprintf('%s:%.3f', R.labels{ord(2)}, R.pf(ord(2),i));
        s3 = sprintf('%s:%.3f', R.labels{ord(3)}, R.pf(ord(3),i));
        T = [T; table(i, real(R.lam(i)), imag(R.lam(i)), R.freq(i), R.zeta(i), ...
            R.isgauge(i), {dom}, {s2}, {s3}, 'VariableNames', ...
            {'idx','real','imag','freq_Hz','zeta','is_gauge','dominant_state','second_state','third_state'})]; %#ok<AGROW>
    end
    writetable(T, fullfile(resdir, sprintf('modes_%s.csv',tag)));
end
Tsum = cell2table(rows, 'VariableNames', ...
    {'case','N','f0_Hz','residual_inf','gauge_zero','jac_relF','alpha','zeta_min','zeta_min_freq_Hz','n_unstable','is_stable'});
writetable(Tsum, fullfile(resdir,'baseline_summary.csv'));
save(fullfile(resdir,'baseline_results.mat'), 'res', 'cfg');

% ---------- 特征值分布图 ----------
draw_polemap(res.base_F1, 'base F1 (29 阶)', fullfile(figdir,'fig_polemap_base_F1.png'), 900);
draw_polemap(res.base_F2, 'base F2 (33 阶)', fullfile(figdir,'fig_polemap_base_F2.png'), 900);
draw_polemap(res.ext_F1,  '扩展 F1 (76 阶)', fullfile(figdir,'fig_polemap_ext_F1.png'), 900);
draw_polemap(res.ext_F2,  '扩展 F2 (86 阶)', fullfile(figdir,'fig_polemap_ext_F2.png'), 900);

% ---------- 参与因子图：base F1 两个低频模式 ----------
draw_participation(res.base_F1, fullfile(figdir,'fig_participation_base_F1.png'));

% ---------- 扩展 F1 弱阻尼模式参与因子 ----------
draw_participation(res.ext_F1, fullfile(figdir,'fig_participation_ext_F1.png'));

fprintf('baseline analysis done.\n');
end

function draw_polemap(r, ttl, fname, ylimz)
R = r.R;
lam = R.lam(~R.isgauge);
figure('Visible','off','Color','w','Position',[80 60 1000 720]);
tl = tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
ax1 = nexttile; hold(ax1,'on'); box(ax1,'on');
plot(ax1, real(lam), imag(lam), 'o', 'MarkerSize', 5, 'MarkerEdgeColor', [0.1 0.3 0.75]);
xline(ax1, 0, 'k--'); yline(ax1, 0, 'k--');
xlim(ax1, [min(-20, min(real(lam))-20), max(5, min(20,max(real(lam))+2))]);
ylim(ax1, [-ylimz ylimz]);
xlabel(ax1,'Re(\lambda)  [1/s]'); ylabel(ax1,'Im(\lambda)  [rad/s]');
title(ax1,'全部非零模态'); grid(ax1,'on');
style_axes(ax1);
ax2 = nexttile; hold(ax2,'on'); box(ax2,'on');
plot(ax2, real(lam), imag(lam), 'o', 'MarkerSize', 5, 'MarkerEdgeColor', [0.1 0.3 0.75]);
xline(ax2, 0, 'k--'); yline(ax2, 0, 'k--');
xlim(ax2, [min(-15, min(real(lam))-15), max(3, min(10,max(real(lam))+1))]);
ylim(ax2, [-600 600]);
xlabel(ax2,'Re(\lambda)  [1/s]'); ylabel(ax2,'Im(\lambda)  [rad/s]');
title(ax2,'低频段放大 (|Im|<600 rad/s)'); grid(ax2,'on');
style_axes(ax2);
sgtitle(tl, ttl, 'Color','k');
exportgraphics(gcf, fname, 'Resolution', 180);
close(gcf);
end

function draw_participation(r, fname)
R = r.R;
% 选取三个代表模态：
%  (1) f<100Hz 中 zeta 最小的振荡模态
%  (2) f<20Hz 中 GFL 参与最多的模态（PLL 同步类）
%  (3) f<20Hz 中 GFM 参与最多的模态（构网同步/摇摆类）
idx = find(~R.isgauge & R.freq>0.5 & R.freq<100);
[~,iz] = min(R.zeta(idx)); i1 = idx(iz);
cand = idx(R.freq(idx)<20);
isGFL = strncmp(R.labels,'GFL',3); isGFM = strncmp(R.labels,'GFM',3);
sFL = sum(R.pf(isGFL,cand),1); [~,i2] = max(sFL);
sFM = sum(R.pf(isGFM,cand),1); [~,i3] = max(sFM);
i2 = cand(i2); i3 = cand(i3);
modes = unique([i1 i2 i3]);
figure('Visible','off','Color','w','Position',[80 60 1100 1000]);
for m = 1:numel(modes)
    i = modes(m);
    [~,ord] = sort(R.pf(:,i),'descend'); top = ord(1:min(10,numel(ord)));
    subplot(numel(modes),1,m);
    barh(1:numel(top), R.pf(top,i), 0.65, 'FaceColor',[0.2 0.45 0.75]);
    set(gca,'YTick',1:numel(top),'YTickLabel',R.labels(top),'YDir','reverse');
    xlabel('参与因子 p_{ki}'); title(sprintf('\\lambda = %.2f %+.2fj, f = %.2f Hz, \\zeta = %.3f', ...
        real(R.lam(i)), imag(R.lam(i)), R.freq(i), R.zeta(i)));
    grid on; xlim([0 max(R.pf(top,i))*1.15]);
    style_axes(gca);
end
sgtitle('代表模态参与因子（前 10 个状态）','Color','k');
exportgraphics(gcf, fname, 'Resolution', 180);
close(gcf);
end

function style_axes(ax)
set(ax,'Color','w','XColor','k','YColor','k','GridColor',[0.75 0.75 0.75], ...
    'GridAlpha',0.6,'FontName','Microsoft YaHei','FontSize',9);
ax.Title.Color = 'k'; ax.XLabel.Color = 'k'; ax.YLabel.Color = 'k';
end
