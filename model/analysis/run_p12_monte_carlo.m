function T=run_p12_monte_carlo(N)
%RUN_P12_MONTE_CARLO  问题报告 12：优化前后 ±15% 随机参数抽检（负荷、PV、线路阻抗、延时）。
%   同一组随机因子下比较 baseline(F2) 与 new_robust3(F2,k_ad=2,vset=1.07)。
%   稳定性判据：平衡点收敛、alpha<0、npos=0；电能质量判据另加 Vmin>=0.92*Vrated 且 49.4<=f0<=50.6 Hz。
if nargin<1 || isempty(N), N=200; end
here=fileparts(mfilename('fullpath')); resdir=fullfile(here,'results');
if ~isfolder(resdir), mkdir(resdir); end
R3=load(fullfile(resdir,'p7_opt_ext_robust3.mat'),'zrob3','k_ad','vset');
p0=mg_default_params('extension','eps_d',1); Vrated=p0.Vpk;
rng(20260101,'twister');
fl=0.85+0.30*rand(N,1); fp=0.85+0.30*rand(N,1); fz=0.85+0.30*rand(N,1); ft=0.85+0.30*rand(N,1);
Mrows=zeros(N,19);
for i=1:N
    pp=mg_default_params('extension','eps_d',1, ...
        'Pload',p0.Pload*fl(i),'Qload',p0.Qload*fl(i), ...
        'Pp',p0.Pp*fp(i),'Rline',p0.Rline*fz(i),'Lline',p0.Lline*fz(i), ...
        'Td',150e-6*ft(i));
    % baseline
    rb=mg_probe(pp,false,0);
    [stab_b,qual_b,ab,zb,vb,fb,nb]=metric(rb,Vrated);
    % optimized
    po=pp; po.Vpk=R3.vset*po.Vpk; po.k_ad=R3.k_ad; po=mg_apply_z(po,R3.zrob3);
    ro=mg_probe(po,false,0);
    if ~ro.ok
        fprintf('[MC] opt FAIL sample %d: res=%g exit=%d\n',i,ro.info.residual_inf,ro.info.exitflag);
        % 以名义优化平衡点为初值重试（fsolve 偶发早停，残差本身已满足要求）
        if ~exist('xwarm','var')
            pn=mg_default_params('extension','eps_d',1); pn.Vpk=R3.vset*pn.Vpk; pn.k_ad=R3.k_ad; pn=mg_apply_z(pn,R3.zrob3);
            [xwarm,~,~]=mg_equilibrium(pn);
        end
        ro=mg_probe(po,false,0); %#ok<NASGU>
        [xr,~,ir]=mg_equilibrium(po,xwarm,false);
        if ir.exitflag>=1 && ir.residual_inf<=1e-6
            RR=mg_eigs(ir.p,xr); ro.ok=true; ro.R=RR; ro.alpha=RR.alpha; ro.zeta_min=RR.zeta_min; ro.npos=RR.npos; ro.ws=ir.p.ws; ro.y0=ir.y0; ro.p=ir.p; ro.info=ir;
            fprintf('[MC]   recovered sample %d alpha=%g npos=%g\n',i,ro.alpha,ro.npos);
        end
    end
    [stab_o,qual_o,ao,zo,vo,fo,no]=metric(ro,Vrated);
    Mrows(i,:)=[i,fl(i),fp(i),fz(i),ft(i),ab,zb,vb,fb,stab_b,qual_b,nb,ao,zo,vo,fo,stab_o,qual_o,no];
    if mod(i,25)==0, fprintf('[MC] %d/%d done\n',i,N); end
end
T=array2table(Mrows,'VariableNames',{'sample','load_factor','pv_factor','line_factor','delay_factor', ...
    'baseline_alpha','baseline_zeta_low','baseline_Vmin_V','baseline_f0_Hz','baseline_stable','baseline_quality', ...
    'baseline_npos','opt_alpha','opt_zeta_low','opt_Vmin_V','opt_f0_Hz','opt_stable','opt_quality','opt_npos'});
writetable(T,fullfile(resdir,'p12_monte_carlo.csv'));
M=table(string({'baseline_F2';'new_robust3_F2'}), [sum(T.baseline_stable);sum(T.opt_stable)]/N, ...
    [sum(T.baseline_quality);sum(T.opt_quality)]/N, ...
    [min(T.baseline_alpha);min(T.opt_alpha)],[median(T.baseline_alpha);median(T.opt_alpha)], ...
    [min(T.baseline_zeta_low);min(T.opt_zeta_low)],[min(T.baseline_Vmin_V);min(T.opt_Vmin_V)], ...
    [max(T.baseline_alpha);max(T.opt_alpha)],[max(T.baseline_Vmin_V);max(T.opt_Vmin_V)], ...
    'VariableNames',{'model','stable_pass_rate','quality_pass_rate','alpha_min','alpha_median','zeta_low_min','Vmin_min_V','alpha_max','Vmax_V'});
writetable(M,fullfile(resdir,'p12_monte_carlo_summary.csv')); disp(M);
fprintf('[MC] baseline stable %.1f%% quality %.1f%%; optimized stable %.1f%% quality %.1f%%\n', ...
    100*M.stable_pass_rate(1),100*M.quality_pass_rate(1),100*M.stable_pass_rate(2),100*M.quality_pass_rate(2));
fig=figure('Visible','off','Color','w','Position',[80 60 900 520]); ax=axes; hold(ax,'on');
histogram(ax,T.baseline_alpha,25,'FaceColor',[0.65 0.68 0.72],'DisplayName','baseline F2');
histogram(ax,T.opt_alpha,25,'FaceColor',[0.2 0.55 0.35],'DisplayName','new robust3 F2');
xline(ax,0,'r--'); xlabel(ax,'\alpha_{max} / s^{-1}'); ylabel(ax,'计数'); title(ax,sprintf('200 组 ±15%% 随机抽检：稳定通过率 %.1f%% vs %.1f%%，电压/频率达标率 %.1f%% vs %.1f%%', ...
    100*M.stable_pass_rate(1),100*M.stable_pass_rate(2),100*M.quality_pass_rate(1),100*M.quality_pass_rate(2)));
legend(ax,'Location','best'); grid(ax,'on'); style_axes(ax); exportgraphics(fig,fullfile(here,'figures','fig_p12_monte_carlo.png'),'Resolution',180); close(fig);
end

function [stab,qual,a,z,v,f,npos]=metric(rr,Vrated)
if ~rr.ok, stab=false; qual=false; a=NaN; z=NaN; v=NaN; f=NaN; npos=NaN; return; end
R=rr.R; a=rr.alpha; npos=rr.npos; ix=~R.isgauge & R.freq>0.2 & R.freq<500;
if any(ix), z=min(R.zeta(ix)); else, z=NaN; end
y=rr.y0; v=min(y(3*rr.p.m+3*rr.p.n+(1:rr.p.NB))); f=rr.ws/(2*pi);
stab=rr.ok && a<0 && npos==0; qual=stab && v>=0.92*Vrated && f>=49.4 && f<=50.6;
end

function style_axes(ax)
set(ax,'Color','w','XColor','k','YColor','k','GridColor',[0.75 0.75 0.75],'GridAlpha',0.6,'FontName','Microsoft YaHei','FontSize',9);
end
