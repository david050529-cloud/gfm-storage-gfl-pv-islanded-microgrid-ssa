function run_p7_optimization()
%RUN_P7_OPTIMIZATION  P7.5：双层协同优化结果汇总、多工况前后对比、稳定域边界对比、优化参数表。
here = fileparts(mfilename('fullpath'));
resdir = fullfile(here,'results'); figdir = fullfile(here,'figures');
rd = fullfile(resdir,'p7_opt_ext_robust2.mat'); ld = fullfile(resdir,'p7_opt_ext.mat');
if ~isfile(rd), error('缺少 %s，请先运行鲁棒 patternsearch 优化', rd); end
Rr = load(rd); zrob = Rr.zrob2; Jrob = Rr.Jrob2; ir = Rr.ir2;
if isfile(ld), Rl = load(ld); zloc = Rl.zopt; Jloc = Rl.Jopt; il = Rl.info; else, zloc=nan(1,9); Jloc=NaN; il=[]; end

p0 = mg_default_params('extension');
th0 = [p0.M,p0.D,p0.tau_wh,p0.Rv,p0.Lv,p0.Kp_pll,p0.Ki_pll,p0.Kpvg,p0.Kpig];
throb = th0 .* exp(zrob); thloc = th0 .* exp(zloc);
Trp = table(["M_Ws2_per_rad";"D_W_per_rad_s";"tau_wh_s";"Rv_Ohm";"Lv_H";"Kp_pll";"Ki_pll";"Kpvg";"Kpig"], ...
    th0(:), thloc(:), throb(:), exp(zrob(:)), ...
    'VariableNames',{'parameter','baseline','local_opt','robust_opt','robust_multiplier'});
writetable(Trp, fullfile(resdir,'p7_opt_parameters.csv'));
fprintf('Optimized (robust) J=%.4f (local J=%.4f, baseline J=%.4f)\n', Jrob, Jloc, mg_cosim_objective(zeros(1,9)));
disp(Trp);

conds = {'nominal_F1','nominal_F2','PV0.2_F1','PV1.2_F1','CPL1_F1','CPL1_F2','loweta18_F1','loweta20_F1','loweta25_F1','PV1.2_CPL1_F1'};
rowsC = {};
for c = 1:numel(conds)
    cond = conds{c};
    [pb, tag] = cond_params(cond);
    for variant = {'baseline','optimized'}
        if strcmp(variant{1},'baseline'), p = pb; else, p = mg_apply_z(pb, zrob); end
        rr = mg_probe(p,false,0);
        if ~rr.ok
            rowsC(end+1,:) = {string(cond),string(variant{1}),NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN}; %#ok<AGROW>
            continue;
        end
        R = rr.R; idx = find(~R.isgauge & R.freq>0.2 & R.freq<500); [zm,iz] = min(R.zeta(idx));
        y = rr.y0; m=p.m; n=p.n; NB=p.NB; Vbus = y(3*m+3*n+(1:NB));
        rowsC(end+1,:) = {string(cond),string(variant{1}),R.N,rr.ws/(2*pi),min(Vbus),max(Vbus),rr.alpha,zm,R.freq(idx(iz)),rr.npos}; %#ok<AGROW>
        if strcmp(variant{1},'baseline')
            fprintf('%-14s base : alpha=%8.2f zlow=%.4f@%6.2fHz f0=%.4f Vmin=%.1f npos=%d\n',cond,rr.alpha,zm,R.freq(idx(iz)),rr.ws/(2*pi),min(Vbus),rr.npos);
        else
            fprintf('%-14s optim: alpha=%8.2f zlow=%.4f@%6.2fHz f0=%.4f Vmin=%.1f npos=%d\n',cond,rr.alpha,zm,R.freq(idx(iz)),rr.ws/(2*pi),min(Vbus),rr.npos);
        end
    end
end
Tc = cell2table(rowsC,'VariableNames',{'condition','variant','N','f0_Hz','Vbus_min','Vbus_max','alpha','zeta_min_low','freq_low_Hz','npos'});
writetable(Tc, fullfile(resdir,'p7_opt_condition_comparison.csv'));

% 条形图对比 zeta_low
base = Tc(strcmp(Tc.variant,'baseline'),:); opt = Tc(strcmp(Tc.variant,'optimized'),:);
fig = figure('Visible','off','Color','w','Position',[80 60 1150 650]);
ax = axes; hold(ax,'on'); box(ax,'on');
x = 1:height(base);
bar(ax, x-0.18, base.zeta_min_low, 0.34, 'FaceColor',[0.55 0.6 0.68], 'DisplayName','baseline');
bar(ax, x+0.18, opt.zeta_min_low, 0.34, 'FaceColor',[0.15 0.55 0.35], 'DisplayName','robust optimized');
set(ax,'XTick',x,'XTickLabel',strrep(base.condition,'_',' '),'XTickLabelRotation',30);
ylabel(ax,'\zeta_{min,low}'); title(ax,'P7.5 鲁棒协同优化前后：各典型工况低频最小阻尼');
legend(ax,'Location','northeast'); grid(ax,'on'); style_axes(ax);
exportgraphics(fig, fullfile(figdir,'fig_p7_opt_zeta_comparison.png'), 'Resolution', 180); close(fig);

fig = figure('Visible','off','Color','w','Position',[80 60 1150 650]);
ax = axes; hold(ax,'on'); box(ax,'on');
bar(ax, x-0.18, -base.alpha, 0.34, 'FaceColor',[0.55 0.6 0.68], 'DisplayName','baseline');
bar(ax, x+0.18, -opt.alpha, 0.34, 'FaceColor',[0.15 0.45 0.75], 'DisplayName','robust optimized');
set(ax,'XTick',x,'XTickLabel',strrep(base.condition,'_',' '),'XTickLabelRotation',30);
ylabel(ax,'\alpha_{margin} = -\alpha  [1/s]'); title(ax,'P7.5 鲁棒协同优化前后：谱裕度对比（越大越好）');
legend(ax,'Location','northeast'); grid(ax,'on'); style_axes(ax);
exportgraphics(fig, fullfile(figdir,'fig_p7_opt_alpha_comparison.png'), 'Resolution', 180); close(fig);

% ---------- 稳定域边界：GFM 占比下界、PLL 上界 ----------
fprintf('\nOptimized stability domain boundaries:\n');
% GFM 占比下界（Sg 从 0.3k 到 30k，搜 routh-like full alpha=0）
lo=0.3e3; hi=30e3;
if alpha_opt_sg(lo,zrob) > 0 && alpha_opt_sg(hi,zrob) < 0
    for it=1:20, mid=sqrt(lo*hi); if alpha_opt_sg(mid,zrob)<0, hi=mid; else, lo=mid; end; end
    Sg_cr_opt=sqrt(lo*hi);
else
    Sg_cr_opt=NaN;
end
eta_cr_opt = 2*Sg_cr_opt/(2*Sg_cr_opt+3*60e3);
Sg_cr_base = 0.489760011004452; % placeholder for base? we need base F1 value not extension; separate
eta_cr_base_ext = 0.1516266186859; Sg_cr_base_ext = 16.0853652204331e3;
fprintf('  extension GFM-share lower: baseline Sg=%.3f kVA eta=%.5f -> optimized Sg=%.3f kVA eta=%.5f\n', ...
    Sg_cr_base_ext/1e3, eta_cr_base_ext, Sg_cr_opt/1e3, eta_cr_opt);
% PLL 上界（fpll 从 30 到 400，alpha_opt_pll 变号）
lo=30; hi=400;
if alpha_opt_pll(lo,zrob) < 0 && alpha_opt_pll(hi,zrob) > 0
    for it=1:20, mid=sqrt(lo*hi); if alpha_opt_pll(mid,zrob)<0, lo=mid; else, hi=mid; end; end
    fpll_cr_opt=sqrt(lo*hi);
else
    fpll_cr_opt=NaN;
end
fprintf('  extension PLL upper: baseline 139.324 Hz -> optimized %.3f Hz\n', fpll_cr_opt);
Tb = table(string({'GFM_share_lower_ext';'PLL_upper_ext'}), [Sg_cr_base_ext/1e3; 139.324191114615], ...
    [eta_cr_base_ext; NaN], [Sg_cr_opt/1e3; NaN], [eta_cr_opt; NaN], [NaN; fpll_cr_opt], ...
    'VariableNames',{'boundary','baseline_value','baseline_eta','optimized_value','optimized_eta','optimized_fpll_Hz'});
writetable(Tb, fullfile(resdir,'p7_opt_boundaries.csv'));

fprintf('P7 optimization summary done.\n');
end

function [pb, tag] = cond_params(cond)
pb = mg_default_params('extension');
switch cond
    case 'nominal_F1'
    case 'nominal_F2'
        pb.eps_d = 1;
    case 'PV0.2_F1'
        pb.Pp = 0.2*100e3*ones(3,1);
    case 'PV1.2_F1'
        pb.Pp = 1.2*100e3*ones(3,1);
    case 'CPL1_F1'
        pb = mg_default_params('extension','lambda',ones(3,1));
    case 'CPL1_F2'
        pb = mg_default_params('extension','lambda',ones(3,1),'eps_d',1);
    case 'loweta18_F1'
        pb = set_sg_ext(pb,18e3);
    case 'loweta20_F1'
        pb = set_sg_ext(pb,20e3);
    case 'loweta25_F1'
        pb = set_sg_ext(pb,25e3);
    case 'PV1.2_CPL1_F1'
        pb = mg_default_params('extension','lambda',ones(3,1),'Pp',1.2*100e3*ones(3,1));
    otherwise
        error('未知条件 %s',cond);
end
tag = cond;
end

function p = set_sg_ext(p, Sg)
p.Sg = Sg; p.M = 2*p.Hg*Sg/p.w0; p.m_droop = 0.01*p.w0/Sg; p.n_q = 0.02*p.Vpk/Sg;
end

function a = alpha_opt_sg(Sg, z)
p = set_sg_ext(mg_default_params('extension'), Sg); p = mg_apply_z(p, z);
rr = mg_probe(p,false,0);
if rr.ok, a = rr.alpha; else, a = 1e3; end
end

function a = alpha_opt_pll(f, z)
p = mg_default_params('extension'); sc = f/12; p.Kp_pll = p.Kp_pll0*sc; p.Ki_pll = p.Ki_pll0*sc^2;
p = mg_apply_z(p, z);
rr = mg_probe(p,false,0);
if rr.ok, a = rr.alpha; else, a = 1e3; end
end

function style_axes(ax)
set(ax,'Color','w','XColor','k','YColor','k','GridColor',[0.75 0.75 0.75], ...
    'GridAlpha',0.6,'FontName','Microsoft YaHei','FontSize',9);
ax.Title.Color = 'k'; ax.XLabel.Color = 'k'; ax.YLabel.Color = 'k';
end
