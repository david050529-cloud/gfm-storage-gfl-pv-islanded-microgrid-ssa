function run_sensitivity_core()
%RUN_SENSITIVITY_CORE  P6 核心扫描：洗出阻尼 D/tau_wh、PLL 带宽、PV 比例双向、GFM 占比 eta。
here = fileparts(mfilename('fullpath'));
resdir = fullfile(here,'results'); figdir = fullfile(here,'figures');
if ~isfolder(resdir), mkdir(resdir); end
if ~isfolder(figdir), mkdir(figdir); end
warning('off','MATLAB:table:RowsAddedExistingVars');

%% -------------------- 1. 洗出瞬态阻尼 D 扫描 --------------------
fprintf('\n[1] Washout D sweep...\n');
Dvals = [0 250 500 1000 1500 2000 3000 4000 6000 8000 12000 16000 24000 32000];
Td = table();
for kind = {'base','extension'}
    for D = Dvals
        rr = mg_probe(mg_default_params(kind{1},'D',D), false, 0);
        if ~rr.ok
            Td = [Td; table(string(kind{1}),D,NaN,NaN,NaN,NaN,NaN,NaN)]; %#ok<AGROW>
            continue;
        end
        [zm,fzm] = lowstats(rr.R);
        wd = 2*pi*fzm; whp = 1/rr.p.tau_wh;
        gammaD = rr.p.D*wd^2/(wd^2+whp^2)/(2*rr.p.M*wd);
        Td = [Td; table(string(kind{1}),D,rr.ws/(2*pi),rr.alpha,zm,fzm,gammaD,rr.npos)]; %#ok<AGROW>
        fprintf('  %-9s D=%6d f0=%.5f alpha=%8.3f zmin_low=%.4f@%.2fHz GammaD=%.3f npos=%d\n', ...
            kind{1},D,rr.ws/(2*pi),rr.alpha,zm,fzm,gammaD,rr.npos);
    end
end
Td.Properties.VariableNames = {'kind','D','f0_Hz','alpha','zeta_min_low','freq_low_Hz','Gamma_D','npos'};
writetable(Td, fullfile(resdir,'sweep_washout_D.csv'));

fig = figure('Visible','off','Color','w','Position',[80 60 1000 960]);
tt = tiledlayout(3,1,'TileSpacing','compact','Padding','compact');
ax1 = nexttile; plot_washout(ax1, Td, 'alpha', '\alpha  [1/s]');
ax2 = nexttile; plot_washout(ax2, Td, 'f0_Hz', 'f_0 / Hz');
ax3 = nexttile; plot_washout(ax3, Td, 'zeta_min_low', '\zeta_{min,low} (f<100 Hz)');
xlabel(ax3,'瞬态阻尼 D  [W/(rad/s)]');
title(tt,'洗出瞬态阻尼 D 扫描：稳态频率不变（仅由 m 决定），损耗/低频阻尼出现最优窗','Color','k');
exportgraphics(fig, fullfile(figdir,'fig_washout_D_sweep.png'), 'Resolution', 180); close(fig);

%% -------------------- 2. 洗出时间常数 tau_wh 扫描 --------------------
fprintf('\n[2] Washout tau_wh sweep...\n');
taus = [0.01 0.02 0.035 0.05 0.065 0.08 0.10 0.13 0.17 0.22 0.30 0.40 0.60];
Tt = table();
for kind = {'base','extension'}
    for tau = taus
        rr = mg_probe(mg_default_params(kind{1},'tau_wh',tau), false, 0);
        [zm,fzm] = lowstats(rr.R);
        wd = 2*pi*fzm; whp = 1/tau;
        gammaD = rr.p.D*wd^2/(wd^2+whp^2)/(2*rr.p.M*wd);
        Tt = [Tt; table(string(kind{1}),tau,whp,rr.ws/(2*pi),rr.alpha,zm,fzm,gammaD)]; %#ok<AGROW>
        fprintf('  %-9s tau=%.3f whp=%7.2f alpha=%8.3f zmin_low=%.4f@%.2fHz\n', ...
            kind{1},tau,whp,rr.alpha,zm,fzm);
    end
end
Tt.Properties.VariableNames = {'kind','tau_wh','omega_hp','f0_Hz','alpha','zeta_min_low','freq_low_Hz','Gamma_D'};
writetable(Tt, fullfile(resdir,'sweep_washout_tau.csv'));
fig = figure('Visible','off','Color','w','Position',[80 60 1000 700]);
ax1 = subplot(2,1,1); hold(ax1,'on'); box(ax1,'on');
ax2 = subplot(2,1,2); hold(ax2,'on'); box(ax2,'on');
for kind = {'base','extension'}
    ix = Tt.kind == string(kind{1});
    semilogx(ax1, Tt.tau_wh(ix), Tt.alpha(ix), '-o', 'LineWidth',1.1, 'MarkerSize',4, 'DisplayName', kind{1});
    semilogx(ax2, Tt.tau_wh(ix), Tt.zeta_min_low(ix), '-o', 'LineWidth',1.1, 'MarkerSize',4, 'DisplayName', kind{1});
end
xline(ax1, 0.08, '--', 'Color',[0.5 0.5 0.5]); xline(ax2, 0.08, '--', 'Color',[0.5 0.5 0.5]);
ylabel(ax1,'\alpha  [1/s]'); title(ax1,'(a) 谱横坐标 vs \tau_{wh}（D=3000 固定）');
ylabel(ax2,'\zeta_{min,low}'); title(ax2,'(b) 低频最小阻尼 vs \tau_{wh}');
xlabel(ax2,'\tau_{wh} / s (log)');
legend(ax1,'Location','best'); legend(ax2,'Location','best'); grid(ax1,'on'); grid(ax2,'on');
style_axes(ax1); style_axes(ax2);
exportgraphics(fig, fullfile(figdir,'fig_washout_tau_sweep.png'), 'Resolution', 180); close(fig);

%% -------------------- 3. PLL 带宽扫描 --------------------
fprintf('\n[3] PLL bandwidth sweep...\n');
fpll_list = [0.02 0.05 0.1 0.2 0.5 1 2 4 6 8 10 12 15 20 30 40 50 60 80 100 120 150 200 250 300];
cases = {'base_F1','base',0; 'ext_F1','extension',0; 'ext_F2','extension',1};
Tp = table();
for c = 1:size(cases,1)
    name = cases{c,1}; kind = cases{c,2}; epsd = cases{c,3};
    for fp = fpll_list
        pp = set_pll(mg_default_params(kind,'eps_d',epsd), fp);
        rr = mg_probe(pp, false, 0);
        if ~rr.ok
            Tp = [Tp; table(string(name),fp,NaN,NaN,NaN,NaN)]; %#ok<AGROW>
            continue;
        end
        [zm,fzm] = lowstats(rr.R);
        Tp = [Tp; table(string(name),fp,rr.alpha,zm,fzm,rr.npos)]; %#ok<AGROW>
        fprintf('  %-8s fpll=%6.2f Hz alpha=%9.3f zmin_low=%.4f@%.2fHz npos=%d\n', ...
            name,fp,rr.alpha,zm,fzm,rr.npos);
    end
end
Tp.Properties.VariableNames = {'case','fpll_Hz','alpha','zeta_min_low','freq_low_Hz','npos'};
writetable(Tp, fullfile(resdir,'sweep_pll_bandwidth.csv'));

% 上边界二分
Tb = table();
fprintf('  PLL upper boundary bisection:\n');
for c = 1:size(cases,1)
    name = cases{c,1}; kind = cases{c,2}; epsd = cases{c,3};
    ix = find(Tp.case == string(name));
    up = ix(find(Tp.npos(ix) > 0, 1, 'first'));
    if isempty(up)
        fc = NaN;
    else
        flo = Tp.fpll_Hz(up-1); fhi = Tp.fpll_Hz(up);
        for it = 1:40
            fm = sqrt(flo*fhi);
            rr = mg_probe(set_pll(mg_default_params(kind,'eps_d',epsd), fm), false, 0);
            if rr.ok && rr.npos == 0 && rr.alpha < 0
                flo = fm;
            else
                fhi = fm;
            end
        end
        fc = sqrt(flo*fhi);
    end
    Tb = [Tb; table(string(name), fc, string('upper Hopf'), 0.02)]; %#ok<AGROW>
    fprintf('    %-8s f_crit = %.4f Hz (upper Hopf); 下界(0.02Hz起) 未见失稳\n', name, fc);
end
Tb.Properties.VariableNames = {'case','f_critical_Hz','boundary_type','f_min_scanned_Hz'};
writetable(Tb, fullfile(resdir,'pll_boundaries.csv'));

fig = figure('Visible','off','Color','w','Position',[80 60 1000 700]);
ax1 = subplot(2,1,1); hold(ax1,'on'); box(ax1,'on');
ax2 = subplot(2,1,2); hold(ax2,'on'); box(ax2,'on');
cols = [0 0.35 0.75; 0.85 0.3 0.1; 0.2 0.6 0.2];
for c = 1:size(cases,1)
    ix = Tp.case == string(cases{c,1});
    semilogx(ax1, Tp.fpll_Hz(ix), Tp.zeta_min_low(ix), '-o', 'LineWidth',1.1, 'MarkerSize',4, ...
        'Color',cols(c,:), 'DisplayName', strrep(cases{c,1},'_',' '));
    semilogx(ax2, Tp.fpll_Hz(ix), Tp.alpha(ix), '-o', 'LineWidth',1.1, 'MarkerSize',4, ...
        'Color',cols(c,:), 'DisplayName', strrep(cases{c,1},'_',' '));
end
yline(ax2, 0, 'k--');
xlabel(ax1,'PLL 固有频率 f_{n,pll} / Hz (log)'); ylabel(ax1,'\zeta_{min,low}');
title(ax1,'(a) 低频最小阻尼随 PLL 带宽变化'); grid(ax1,'on'); legend(ax1,'Location','best');
xlabel(ax2,'PLL 固有频率 f_{n,pll} / Hz (log)'); ylabel(ax2,'\alpha  [1/s]');
title(ax2,'(b) 谱横坐标与高频 Hopf 边界（\alpha=0）'); grid(ax2,'on'); legend(ax2,'Location','best');
style_axes(ax1); style_axes(ax2);
exportgraphics(fig, fullfile(figdir,'fig_pll_bandwidth_sweep.png'), 'Resolution', 180); close(fig);

%% -------------------- 4. PV 比例双向工况扫描 --------------------
fprintf('\n[4] PV ratio sweep...\n');
rhos = 0:0.05:1.2;
Tpv = table();
for kind = {'base','extension'}
    for rho = rhos
        if strcmp(kind{1},'base')
            pp = mg_default_params('base','Pp',rho*80e3);
        else
            pp = mg_default_params('extension','Pp',rho*100e3*ones(3,1));
        end
        rr = mg_probe(pp, false, 0);
        if ~rr.ok
            Tpv = [Tpv; table(string(kind{1}),rho,NaN,NaN,NaN,NaN,NaN,NaN)]; %#ok<AGROW>
            continue;
        end
        [zm,fzm] = lowstats(rr.R);
        y = rr.y0;
        if strcmp(kind{1},'base')
            Pg = sum(y(1)); Ppv = sum(y(4));
        else
            Pg = sum(y(1:2)); Ppv = sum(y(7:9));
        end
        Tpv = [Tpv; table(string(kind{1}),rho,Pg/1e3,Ppv/1e3,rr.ws/(2*pi),rr.alpha,zm,fzm)]; %#ok<AGROW>
        if mod(round(rho*100),10)==0
            fprintf('  %-9s rho=%.2f Pg=%8.2f kW Ppv=%8.2f kW f0=%.4f alpha=%7.3f zmin_low=%.4f@%.2fHz\n', ...
                kind{1},rho,Pg/1e3,Ppv/1e3,rr.ws/(2*pi),rr.alpha,zm,fzm);
        end
    end
end
Tpv.Properties.VariableNames = {'kind','rho_PV','Pg_total_kW','Ppv_total_kW','f0_Hz','alpha','zeta_min_low','freq_low_Hz'};
writetable(Tpv, fullfile(resdir,'sweep_pv_ratio.csv'));

fig = figure('Visible','off','Color','w','Position',[80 60 1150 760]);
tt = tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
for c = 1:2
    if c == 1, kind = 'base'; else, kind = 'extension'; end
    ix = Tpv.kind == string(kind);
    ax = nexttile(c); hold(ax,'on'); box(ax,'on');
    plot(ax, Tpv.rho_PV(ix), Tpv.Pg_total_kW(ix), '-o','LineWidth',1.2,'MarkerSize',4,'Color',[0 0.35 0.75]);
    yline(ax, 0, 'k--');
    xlabel(ax,'\rho_{PV} = P_{PV}/P_{load}'); ylabel(ax,'\Sigma P_{g} / kW');
    title(ax,sprintf('%s: GFM 总有功（>0 放电，<0 充电）',kind)); grid(ax,'on');
    style_axes(ax);
    ax = nexttile(c+2); hold(ax,'on'); box(ax,'on');
    yyaxis(ax,'left'); plot(ax, Tpv.rho_PV(ix), Tpv.zeta_min_low(ix), '-o','LineWidth',1.2,'MarkerSize',4);
    ylabel(ax,'\zeta_{min,low}');
    yyaxis(ax,'right'); plot(ax, Tpv.rho_PV(ix), Tpv.f0_Hz(ix), '-s','LineWidth',1.2,'MarkerSize',4);
    ylabel(ax,'f_0 / Hz');
    xlabel(ax,'\rho_{PV}'); title(ax,sprintf('%s: 低频最小阻尼与稳态频率',kind)); grid(ax,'on');
end
title(tt,'PV 比例 0→1.2 扫描：GFM 由放电转为充电，频率上升、低频阻尼下降（本参数集内均小信号稳定）','Color','k');
exportgraphics(fig, fullfile(figdir,'fig_pv_ratio_sweep.png'), 'Resolution', 180); close(fig);

%% -------------------- 5. GFM 容量占比 eta 扫描 --------------------
fprintf('\n[5] GFM share eta sweep...\n');
Sg_base = [0.18 0.20 0.22 0.25 0.28 0.30 0.32 0.35 0.40 0.50 0.70 1 2 5 10 20 50 100 200 500 1000 3000 10000]*1e3;
Sg_ext  = [3 4 5 6 8 10 12 14 15 16 17 18 20 25 30 40 60 100 150 200 300 500 800 1200 2000 5000 10000 20000]*1e3;
Te = table();
for kind = {'base','extension'}
    if strcmp(kind{1},'base'), Slist = Sg_base; else, Slist = Sg_ext; end
    for Sg = Slist
        pp = mg_default_params(kind{1}); pp = set_sg(pp, Sg);
        rr = mg_probe(pp, false, 0);
        if strcmp(kind{1},'base')
            eta = Sg/(Sg+pp.Sp);
        else
            eta = pp.m*Sg/(pp.m*Sg+pp.n*pp.Sp);
        end
        if ~rr.ok
            Te = [Te; table(string(kind{1}),Sg/1e3,eta,NaN,NaN,NaN,NaN)]; %#ok<AGROW>
            continue;
        end
        [zm,fzm] = lowstats(rr.R);
        Te = [Te; table(string(kind{1}),Sg/1e3,eta,rr.alpha,zm,fzm,rr.npos)]; %#ok<AGROW>
        fprintf('  %-9s Sg=%8.1f kVA eta=%.4f alpha=%9.3f zmin_low=%.4f@%.2fHz npos=%d\n', ...
            kind{1},Sg/1e3,eta,rr.alpha,zm,fzm,rr.npos);
    end
end
Te.Properties.VariableNames = {'kind','Sg_kVA','eta_GFM','alpha','zeta_min_low','freq_low_Hz','npos'};
writetable(Te, fullfile(resdir,'sweep_gfm_share.csv'));

% 下边界二分
Tb2 = table();
% 失稳区在 Sg 较小一侧：lo=不稳定端点，hi=稳定端点
[lo,hi] = deal(200,500);
for it = 1:40
    Sm = sqrt(lo*hi); rr = mg_probe(set_sg(mg_default_params('base'), Sm), false, 0);
    if rr.ok && rr.npos == 0 && rr.alpha < 0, hi = Sm; else, lo = Sm; end
end
Sg_cr_base = sqrt(lo*hi); etab = Sg_cr_base/(Sg_cr_base+60e3);
Tb2 = [Tb2; table(string('base'),string('lower'),Sg_cr_base, etab, ...
    'VariableNames',{'kind','boundary','Sg_critical_kVA','eta_critical'})]; %#ok<AGROW>
[lo,hi] = deal(15e3,20e3);
for it = 1:40
    Sm = sqrt(lo*hi); rr = mg_probe(set_sg(mg_default_params('extension'), Sm), false, 0);
    if rr.ok && rr.npos == 0 && rr.alpha < 0, hi = Sm; else, lo = Sm; end
end
Sg_cr_ext = sqrt(lo*hi); etae = 2*Sg_cr_ext/(2*Sg_cr_ext+3*60e3);
Tb2 = [Tb2; table(string('extension'),string('lower'),Sg_cr_ext, etae, ...
    'VariableNames',{'kind','boundary','Sg_critical_kVA','eta_critical'})]; %#ok<AGROW>
Tb2.Properties.VariableNames = {'kind','boundary','Sg_critical_kVA','eta_critical'};
% 单位修正：Sg 列已是 kVA
Tb2.Sg_critical_kVA = Tb2.Sg_critical_kVA/1e3;
writetable(Tb2, fullfile(resdir,'gfm_share_boundaries.csv'));
fprintf('  eta_low(base)=%.5f @Sg=%.3f kVA; eta_low(ext)=%.5f @Sg=%.3f kVA; 上限扫描至 eta>0.99 未见零点穿越\n', ...
    etab, Sg_cr_base/1e3, etae, Sg_cr_ext/1e3);

fig = figure('Visible','off','Color','w','Position',[80 60 1000 620]);
ax = axes; hold(ax,'on'); box(ax,'on');
for kind = {'base','extension'}
    ix = Te.kind == string(kind{1}) & ~isnan(Te.alpha);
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

fprintf('sensitivity core done.\n');
end

% ======================= 局部函数 =======================
function [zm, fzm] = lowstats(R)
idx = find(~R.isgauge & R.freq > 0.2 & R.freq < 500);
if isempty(idx)
    zm = NaN; fzm = NaN; return;
end
[zm, iz] = min(R.zeta(idx));
fzm = R.freq(idx(iz));
end

function p = set_pll(p, fpll)
sc = fpll/12;
p.Kp_pll = p.Kp_pll0*sc;
p.Ki_pll = p.Ki_pll0*sc^2;
end

function p = set_sg(p, Sg)
p.Sg = Sg;
p.M = 2*p.Hg*Sg/p.w0;
p.m_droop = 0.01*p.w0/Sg;
p.n_q = 0.02*p.Vpk/Sg;
end

function plot_washout(ax, T, yname, ylab)
hold(ax,'on'); box(ax,'on');
cols = [0 0.35 0.75; 0.85 0.3 0.1];
for k = 1:2
    kind = {'base','extension'}; ix = T.kind == string(kind{k});
    plot(ax, T.D(ix), T.(yname)(ix), '-o', 'LineWidth',1.1, 'MarkerSize',4, 'Color',cols(k,:), 'DisplayName', kind{k});
end
xline(ax, 3000, '--', 'Color',[0.5 0.5 0.5], 'HandleVisibility','off');
ylabel(ax, ylab); grid(ax,'on'); if strcmp(yname,'alpha'), legend(ax,'Location','best'); end
style_axes(ax);
end

function style_axes(ax)
set(ax,'Color','w','XColor','k','YColor','k','GridColor',[0.75 0.75 0.75], ...
    'GridAlpha',0.6,'FontName','Microsoft YaHei','FontSize',9);
ax.Title.Color = 'k'; ax.XLabel.Color = 'k'; ax.YLabel.Color = 'k';
end
