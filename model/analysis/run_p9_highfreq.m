function run_p9_highfreq()
%RUN_P9_HIGHFREQ  问题报告 1/4：优化后高频/全频段审计、临界延时、电容电流有源阻尼扫掠。
%   输出：results/p9_highfreq_audit.csv, p9_active_damping_sweep.csv,
%          p9_td_scan.csv, p9_td_critical.csv 及对应图。
here=fileparts(mfilename('fullpath')); resdir=fullfile(here,'results'); figdir=fullfile(here,'figures');
if ~exist(resdir,'dir'), mkdir(resdir); end
if ~exist(figdir,'dir'), mkdir(figdir); end
R2=load(fullfile(resdir,'p7_opt_ext_robust2.mat'),'zrob2');
R3=load(fullfile(resdir,'p7_opt_ext_robust3.mat'),'zrob3','k_ad','vset');
%% ---------- 1. 全频段/高频审计（baseline、旧鲁棒2、新鲁棒3；F1/F2） ----------
rowsA={}; models={'baseline','old_robust2','new_robust3'};
for m=1:numel(models)
    for ed=[0 1]
        p=make_case(models{m},ed,R2,R3);
        rr=mg_probe(p,false,0); if ~rr.ok, rowsA(end+1,:)={string(models{m}),1+ed,NaN(1,12)}; continue; end
        [al,zlo,flo,zhi,fhi,zLCL,fLCL,npos,z1455,f1455]=audit(rr);
        rowsA(end+1,:)={string(models{m}),1+ed,al,zlo,flo,zhi,fhi,zLCL,fLCL,z1455,f1455,npos,rr.ws/(2*pi),min(rr.y0(3*p.m+3*p.n+(1:p.NB)))};
    end
end
Ta=cell2table(rowsA,'VariableNames',{'model','F_layer','alpha','zeta_min_low','freq_low_Hz', ...
    'zeta_min_high_gt500','freq_high_Hz','zeta_min_LCL_1_3kHz','freq_LCL_Hz','zeta_weak_13_17kHz','freq_weak_Hz', ...
    'npos','f0_Hz','Vbus_min_V'});
writetable(Ta,fullfile(resdir,'p9_highfreq_audit.csv')); disp(Ta);
%% ---------- 2. 有源阻尼 k_ad 扫掠（baseline extension F1/F2） ----------
klist=[0 0.5 1 1.5 2 2.5 3 3.5 4 5 6 8 12];
rowsD={};
for ed=[0 1]
    for kad=klist
        p=mg_default_params('extension','eps_d',ed); p.k_ad=kad;
        rr=mg_probe(p,false,0); if ~rr.ok, rowsD(end+1,:)={1+ed,kad,NaN(1,14)}; continue; end
        R=rr.R; zlow=min(R.zeta(~R.isgauge & R.freq>0.2 & R.freq<500));
        [zLCL,fLCL,zhi,fhi]=min_bands(R);
        % 与基准 1455.6 Hz 最接近的模态（±250 Hz）
        i145=find(~R.isgauge & imag(R.lam)>0 & abs(R.freq-1455.6)<250);
        if isempty(i145), z1455=NaN; f1455=NaN; else, [z1455,jj]=min(R.zeta(i145)); f1455=R.freq(i145(jj)); end
        rowsD(end+1,:)={1+ed,kad,rr.alpha,zlow,zLCL,fLCL,zhi,fhi,z1455,f1455,rr.npos, ...
            rr.ws/(2*pi),min(rr.y0(3*p.m+3*p.n+(1:p.NB))),min(R.zeta(~R.isgauge))}; %#ok<AGROW>
    end
end
Td=cell2table(rowsD,'VariableNames',{'F_layer','k_ad_Ohm','alpha','zeta_min_low','zeta_min_LCL_1_3kHz','freq_LCL_Hz', ...
    'zeta_min_high_gt500','freq_high_Hz','zeta_mode_near_1455Hz','freq_mode_near_1455Hz','npos','f0_Hz','Vbus_min_V','zeta_min_all'});
writetable(Td,fullfile(resdir,'p9_active_damping_sweep.csv')); disp(Td);
fig=figure('Visible','off','Color','w','Position',[80 60 950 580]); ax=axes; hold(ax,'on'); box(ax,'on');
for ed=[0 1]
    ix=Td.F_layer==1+ed;
    plot(ax,Td.k_ad_Ohm(ix),Td.zeta_min_LCL_1_3kHz(ix),'-o','LineWidth',1.2,'MarkerSize',4,'DisplayName',sprintf('F%d: LCL 1-3 kHz',1+ed));
    plot(ax,Td.k_ad_Ohm(ix),Td.zeta_min_low(ix),'--s','LineWidth',1.0,'MarkerSize',4,'DisplayName',sprintf('F%d: low band <500 Hz',1+ed));
end
yline(ax,0.05,'k:'); xline(ax,2,'k--'); xlabel(ax,'k_{ad} / \Omega'); ylabel(ax,'\zeta_{min}');
title(ax,'电容电流比例有源阻尼扫掠（扩展 F1/F2）：高频阻尼 vs 低频阻尼'); legend(ax,'Location','best'); grid(ax,'on'); style_axes(ax);
exportgraphics(fig,fullfile(figdir,'fig_p9_active_damping.png'),'Resolution',180); close(fig);
%% ---------- 3. Td 临界扫描（一阶 Padé，eps_d=1；对 F1 参数组同样适用） ----------
Tdlist=[75 100 125 150 175 200 225 250 300 400 500 600 700 1000 1500 2000]*1e-6;
rowsS={}; rowsC={}; cases={'baseline','old_robust2','new_robust3'};
for m=1:numel(cases)
    p0=make_case(cases{m},1,R2,R3);
    for td=Tdlist
        p=p0; p.Td=td; rr=mg_probe(p,false,0);
        if rr.ok
            R=rr.R; zlo=min(R.zeta(~R.isgauge & R.freq>0.2 & R.freq<500)); [zLCL,fLCL,zhi,fhi]=min_bands(R);
            rowsS(end+1,:)={string(cases{m}),td*1e6,rr.alpha,rr.npos,zlo,zLCL,fLCL,zhi,fhi}; %#ok<AGROW>
        end
    end
    % 二分求首个 alpha=0 穿越（从 5us 到 2ms）
    lo=5e-6; hi=2e-3; rlo=mg_probe(setfield(p0,'Td',lo),false,0); rhi=mg_probe(setfield(p0,'Td',hi),false,0);
    if rlo.ok && rlo.alpha<0 && rhi.ok && rhi.alpha>0
        for it=1:24
            mid=sqrt(lo*hi); rm=mg_probe(setfield(p0,'Td',mid),false,0);
            if rm.ok && rm.alpha<0, lo=mid; else, hi=mid; end
        end
        tdc=sqrt(lo*hi);
    else
        tdc=NaN;
    end
    if isfinite(tdc)
        rr=mg_probe(setfield(p0,'Td',tdc),false,0); R=rr.R;
        [zLCL,fLCL,zhi,fhi]=min_bands(R);
        rowsC(end+1,:)={string(cases{m}),tdc*1e6,tdc/150e-6,rr.alpha,rr.npos, ...
            min(R.zeta(~R.isgauge & R.freq>0.2 & R.freq<500)),zLCL,fLCL,zhi,fhi}; %#ok<AGROW>
    else
        rowsC(end+1,:)={string(cases{m}),NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN}; %#ok<AGROW>
    end
    fprintf('[Td] %-12s Td_crit = %.2f us (%.2fx 150us)\n',cases{m},tdc*1e6,tdc/150e-6);
end
Ts=cell2table(rowsS,'VariableNames',{'model','Td_us','alpha','npos','zeta_min_low','zeta_min_LCL_1_3kHz','freq_LCL_Hz','zeta_min_high_gt500','freq_high_Hz'});
writetable(Ts,fullfile(resdir,'p9_td_scan.csv'));
Tc=cell2table(rowsC,'VariableNames',{'model','Td_critical_us','ratio_to_150us','alpha_near_crit','npos_near_crit', ...
    'zeta_min_low','zeta_min_LCL_1_3kHz','freq_LCL_Hz','zeta_min_high_gt500','freq_high_Hz'});
writetable(Tc,fullfile(resdir,'p9_td_critical.csv')); disp(Tc);
fig=figure('Visible','off','Color','w','Position',[80 60 950 560]); ax=axes; hold(ax,'on'); box(ax,'on');
for m=1:numel(cases)
    ix=Ts.model==string(cases{m}); plot(ax,Ts.Td_us(ix),Ts.alpha(ix),'-o','LineWidth',1.1,'MarkerSize',3,'DisplayName',strrep(cases{m},'_',' '));
end
xline(ax,150,'k--'); xlabel(ax,'T_d / \mus'); ylabel(ax,'\alpha  [1/s]'); title(ax,'一阶 Padé 延时扫描：基线 vs 旧/新鲁棒优化（扩展 F1/F2 参数组）');
legend(ax,'Location','best'); grid(ax,'on'); style_axes(ax); exportgraphics(fig,fullfile(figdir,'fig_p9_td_margin.png'),'Resolution',180); close(fig);
end

function p=make_case(name,ed,R2,R3)
p=mg_default_params('extension','eps_d',ed);
switch name
    case 'baseline'
    case 'old_robust2'
        p=mg_apply_z(p,R2.zrob2);
    case 'new_robust3'
        p.k_ad=R3.k_ad; p.Vpk=R3.vset*p.Vpk; p=mg_apply_z(p,R3.zrob3);
    otherwise
        error('unknown case');
end
end

function [al,zlo,flo,zhi,fhi,zLCL,fLCL,npos,z1455,f1455]=audit(rr)
R=rr.R; al=rr.alpha; npos=rr.npos;
ix=~R.isgauge & R.freq>0.2 & R.freq<500; [zlo,j]=min(R.zeta(ix)); fi=find(ix); flo=R.freq(fi(j));
[zLCL,fLCL,zhi,fhi]=min_bands(R);
i145=find(~R.isgauge & imag(R.lam)>0 & abs(R.freq-1455.6)<250);
if isempty(i145), z1455=NaN; f1455=NaN; else, [z1455,jj]=min(R.zeta(i145)); f1455=R.freq(i145(jj)); end
end

function [zLCL,fLCL,zhi,fhi]=min_bands(R)
ix=~R.isgauge & R.freq>=1000 & R.freq<=3000 & R.zeta<0.95; [zLCL,j]=min(R.zeta(ix)); fi=find(ix); fLCL=R.freq(fi(j));
ix=~R.isgauge & R.freq>500 & R.zeta<0.95; [zhi,j]=min(R.zeta(ix)); fi=find(ix); fhi=R.freq(fi(j));
end

function style_axes(ax)
set(ax,'Color','w','XColor','k','YColor','k','GridColor',[0.75 0.75 0.75],'GridAlpha',0.6,'FontName','Microsoft YaHei','FontSize',9);
end
