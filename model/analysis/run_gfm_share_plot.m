function run_gfm_share_plot()
%RUN_GFM_SHARE_PLOT  重算 GFM 占比下边界并绘制图（使用 sweep_gfm_share.csv）。
here = fileparts(mfilename('fullpath'));
resdir = fullfile(here,'results'); figdir = fullfile(here,'figures');
Te = readtable(fullfile(resdir,'sweep_gfm_share.csv'), 'TextType','string');

[lo,hi] = deal(200,500);
for it = 1:40
    Sm = sqrt(lo*hi); rr = mg_probe(set_sg(mg_default_params('base'), Sm), false, 0);
    if rr.ok && rr.npos == 0 && rr.alpha < 0, hi = Sm; else, lo = Sm; end
end
Sg_cr_base = sqrt(lo*hi); etab = Sg_cr_base/(Sg_cr_base+60e3);
[lo,hi] = deal(15e3,20e3);
for it = 1:40
    Sm = sqrt(lo*hi); rr = mg_probe(set_sg(mg_default_params('extension'), Sm), false, 0);
    if rr.ok && rr.npos == 0 && rr.alpha < 0, hi = Sm; else, lo = Sm; end
end
Sg_cr_ext = sqrt(lo*hi); etae = 2*Sg_cr_ext/(2*Sg_cr_ext+3*60e3);
Tb2 = table(["base";"extension"], ["lower";"lower"], [Sg_cr_base;Sg_cr_ext]/1e3, [etab;etae], ...
    'VariableNames', {'kind','boundary','Sg_critical_kVA','eta_critical'});
writetable(Tb2, fullfile(resdir,'gfm_share_boundaries.csv'));
fprintf('eta_low(base)=%.5f @Sg=%.3f kVA; eta_low(ext)=%.5f @Sg=%.3f kVA\n', ...
    etab, Sg_cr_base/1e3, etae, Sg_cr_ext/1e3);

fig = figure('Visible','off','Color','w','Position',[80 60 1000 620]);
ax = axes; hold(ax,'on'); box(ax,'on');
for kind = {'base','extension'}
    ix = string(Te.kind) == string(kind{1}) & ~isnan(Te.alpha);
    plot(ax, Te.eta_GFM(ix), Te.alpha(ix), '-o','LineWidth',1.2,'MarkerSize',4,'DisplayName',kind{1});
end
yline(ax, 0, 'k--');
plot(ax, etab, 0, 'p','MarkerSize',12,'MarkerFaceColor',[0.85 0.2 0.2],'MarkerEdgeColor','k','DisplayName','base 下边界');
plot(ax, etae, 0, 's','MarkerSize',11,'MarkerFaceColor',[0.95 0.6 0.1],'MarkerEdgeColor','k','DisplayName','扩展 下边界');
xlabel(ax,'\eta_{GFM} = \Sigma S_{GFM}/(\Sigma S_{GFM}+\Sigma S_{GFL})');
ylabel(ax,'\alpha  [1/s]'); title(ax,'GFM 容量占比扫描：小占比失稳、稳定窗与趋近 1 时裕度衰减');
legend(ax,'Location','southeast'); grid(ax,'on');
style_axes(ax);
exportgraphics(fig, fullfile(figdir,'fig_gfm_share_sweep.png'), 'Resolution', 180); close(fig);
end

function p = set_sg(p, Sg)
p.Sg = Sg; p.M = 2*p.Hg*Sg/p.w0; p.m_droop = 0.01*p.w0/Sg; p.n_q = 0.02*p.Vpk/Sg;
end

function style_axes(ax)
set(ax,'Color','w','XColor','k','YColor','k','GridColor',[0.75 0.75 0.75], ...
    'GridAlpha',0.6,'FontName','Microsoft YaHei','FontSize',9);
ax.Title.Color = 'k'; ax.XLabel.Color = 'k'; ax.YLabel.Color = 'k';
end
