function T = run_p14_monte_carlo(N)
%RUN_P14_MONTE_CARLO  zrob4 F2 ±15% 蒙特卡洛抽检（负荷/PV/线路阻抗/延时）。
%   质量判据：Vmin>=0.925*Vrated 且 Vmax<=1.05*Vrated 且 49.4<=f0<=50.6 Hz。
if nargin<1 || isempty(N), N=200; end
here=fileparts(mfilename('fullpath')); resdir=fullfile(here,'results');
R4=load(fullfile(resdir,'p7_opt_ext_robust4.mat'),'zrob9','k_ad','vset');
p0=mg_default_params('extension','eps_d',1); Vrated=p0.Vpk;
% 名义优化平衡点作 warm start
pn=mg_default_params('extension','eps_d',1); pn.Vpk=R4.vset*pn.Vpk; pn.k_ad=R4.k_ad; pn=mg_apply_z(pn,R4.zrob9);
[xwarm,~,~]=mg_equilibrium(pn);
rng(20260101,'twister');
fl=0.85+0.30*rand(N,1); fp=0.85+0.30*rand(N,1); fz=0.85+0.30*rand(N,1); ft=0.85+0.30*rand(N,1);
rows=zeros(N,13);
for i=1:N
    pp=mg_default_params('extension','eps_d',1, ...
        'Pload',p0.Pload*fl(i),'Qload',p0.Qload*fl(i), ...
        'Pp',p0.Pp*fp(i),'Rline',p0.Rline*fz(i),'Lline',p0.Lline*fz(i), ...
        'Td',150e-6*ft(i));
    po=pp; po.Vpk=R4.vset*po.Vpk; po.k_ad=R4.k_ad; po=mg_apply_z(po,R4.zrob9);
    ro=mg_probe(po,false,0); first_ok=ro.ok;
    if ~ro.ok
        [xr,~,ir]=mg_equilibrium(po,xwarm,false);
        if ir.exitflag>=1 && ir.residual_inf<=1e-6
            RR=mg_eigs(ir.p,xr);
            ro=struct('ok',true,'R',RR,'alpha',RR.alpha,'zeta_min',RR.zeta_min,'npos',RR.npos,'ws',ir.p.ws,'y0',ir.y0,'p',ir.p,'info',ir);
        end
    end
    [stab,qual,a,z,vmin,vmax,f,npos]=metric(ro,Vrated);
    rows(i,:)=[i,fl(i),fp(i),fz(i),ft(i),a,z,vmin,vmax,f,stab,qual,double(first_ok)];
    if mod(i,25)==0, fprintf('[MC4] %d/%d\n',i,N); end
end
T=array2table(rows,'VariableNames',{'sample','load_factor','pv_factor','line_factor','delay_factor', ...
    'alpha','zeta_low','Vmin_V','Vmax_V','f0_Hz','stable','quality','first_solve_ok'});
writetable(T,fullfile(resdir,'p14_monte_carlo.csv'));
S=table(string({'zrob4_F2'}), sum(T.stable)/N, sum(T.quality)/N, sum(T.first_solve_ok)/N, ...
    min(T.alpha),median(T.alpha),min(T.zeta_low),min(T.Vmin_V),max(T.Vmax_V),min(T.f0_Hz),max(T.f0_Hz), ...
    'VariableNames',{'model','stable_pass_rate','quality_pass_rate','first_solve_rate','alpha_min','alpha_median','zeta_low_min','Vmin_min_V','Vmax_max_V','f0_min_Hz','f0_max_Hz'});
writetable(S,fullfile(resdir,'p14_monte_carlo_summary.csv')); disp(S);
fprintf('[MC4] stable %.1f%% quality %.1f%% first_solve %.1f%%\n',100*S.stable_pass_rate,100*S.quality_pass_rate,100*S.first_solve_rate);
end

function [stab,qual,a,z,vmin,vmax,f,npos]=metric(rr,Vrated)
if ~rr.ok, stab=false; qual=false; a=NaN; z=NaN; vmin=NaN; vmax=NaN; f=NaN; npos=NaN; return; end
R=rr.R; a=rr.alpha; npos=rr.npos; ix=~R.isgauge & R.freq>0.2 & R.freq<500;
if any(ix), z=min(R.zeta(ix)); else, z=NaN; end
y=rr.y0; m=rr.p.m; n=rr.p.n; NB=rr.p.NB; V=y(3*m+3*n+(1:NB));
vmin=min(V); vmax=max(V); f=rr.ws/(2*pi);
stab=rr.ok && a<0 && npos==0;
qual=stab && vmin>=0.925*Vrated && vmax<=1.05*Vrated && f>=49.4 && f<=50.6;
end
