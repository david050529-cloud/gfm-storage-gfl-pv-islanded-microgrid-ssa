function run_p9_opt_summary()
%RUN_P9_OPT_SUMMARY  改进版鲁棒优化（zrob3）参数、工况对比与稳定域边界汇总。
here=fileparts(mfilename('fullpath')); resdir=fullfile(here,'results'); figdir=fullfile(here,'figures');
R3=load(fullfile(resdir,'p7_opt_ext_robust3.mat')); R2=load(fullfile(resdir,'p7_opt_ext_robust2.mat'),'zrob2');
p0=mg_default_params('extension'); th0=[p0.M,p0.D,p0.tau_wh,p0.Rv,p0.Lv,p0.Kp_pll,p0.Ki_pll,p0.Kpvg,p0.Kpig];
th2=th0.*exp(R2.zrob2(:).'); th3=th0.*exp(R3.zrob3(:).');
Tr=table(["M_Ws2_per_rad";"D_W_per_rad_s";"tau_wh_s";"Rv_Ohm";"Lv_H";"Kp_pll";"Ki_pll";"Kpvg";"Kpig"], ...
    th0(:),th2(:),th3(:),exp(R2.zrob2(:)),exp(R3.zrob3(:)),'VariableNames',{'parameter','baseline','old_robust2','new_robust3','mult_old','mult_new'});
writetable(Tr,fullfile(resdir,'p9_opt_parameters.csv')); disp(Tr);
fprintf('new robust3 also fixes k_ad=%.2f Ohm, vset=%.2f; Jrob3=%.4f\n',R3.k_ad,R3.vset,R3.Jrob3);
% 工况对比
conds={'nominal_F1','nominal_F2','PV0.2_F1','PV1.2_F1','CPL1_F1','CPL1_F2','loweta18_F1','loweta20_F1','loweta25_F1','PV1.2_CPL1_F1','PLL120_F1'};
rows={};
for c=1:numel(conds)
    for variant={'baseline','old_robust2','new_robust3'}
        p=case_params(conds{c});
        if strcmp(variant{1},'old_robust2'), p=mg_apply_z(p,R2.zrob2);
        elseif strcmp(variant{1},'new_robust3'), p.Vpk=R3.vset*p.Vpk; p.k_ad=R3.k_ad; p=mg_apply_z(p,R3.zrob3); end
        rr=mg_probe(p,false,0);
        if ~rr.ok, rows(end+1,:)={string(conds{c}),string(variant{1}),NaN(1,12)}; continue; end
        R=rr.R; ix=~R.isgauge & R.freq>0.2 & R.freq<500; [zlow,j]=min(R.zeta(ix)); fi=find(ix); flo=R.freq(fi(j));
        ixL=~R.isgauge & R.freq>=1000 & R.freq<=3000 & R.zeta<0.95; [zL,jL]=min(R.zeta(ixL)); fi=find(ixL); fL=R.freq(fi(jL));
        ixh=~R.isgauge & R.freq>500 & R.zeta<0.95; [zh,jh]=min(R.zeta(ixh)); fi=find(ixh); fh=R.freq(fi(jh));
        V=min(rr.y0(3*p.m+3*p.n+(1:p.NB)));
        rows(end+1,:)={string(conds{c}),string(variant{1}),rr.alpha,zlow,flo,zh,fh,zL,fL,V,V/326.599449,NaN,rr.ws/(2*pi),rr.npos}; %#ok<AGROW>
    end
end
Tc=cell2table(rows,'VariableNames',{'condition','variant','alpha','zeta_low','freq_low_Hz','zeta_high_gt500','freq_high_Hz','zeta_LCL_1_3kHz','freq_LCL_Hz','Vmin_V','Vmin_over_rated','dummy','f0_Hz','npos'});
Tc.dummy=[];
writetable(Tc,fullfile(resdir,'p9_opt_conditions.csv')); disp(Tc(Tc.condition=="nominal_F1"|Tc.condition=="PV0.2_F1"|Tc.condition=="CPL1_F2"|Tc.condition=="PV1.2_CPL1_F1",:));
% 稳定域边界（新 robust3）
[~,Sgcr]=bisect_sg(R3);
% PLL 上界：从 300Hz 向下找失稳到恢复
[~,fpllcr]=bisect_pll(R3);
Tb=table(["GFM_share_lower";"PLL_upper"], [16.08536530817;139.324191114615], [1.913929; NaN], [Sgcr/1e3; NaN], [R3.k_ad; R3.k_ad], [NaN; fpllcr], ...
    'VariableNames',{'boundary','baseline_value','old_bisect_value','new_robust3_value','k_ad','new_robust3_fpll_Hz'});
writetable(Tb,fullfile(resdir,'p9_opt_boundaries.csv')); disp(Tb);
fprintf('new robust3 boundaries: GFM share lower Sg=%.3f kVA eta=%.5f; PLL upper=%.2f Hz\n',Sgcr/1e3,2*Sgcr/(2*Sgcr+180e3),fpllcr);
end

function p=case_params(cond)
p=mg_default_params('extension');
switch cond
    case 'nominal_F1'
    case 'nominal_F2', p.eps_d=1;
    case 'PV0.2_F1', p.Pp=0.2*100e3*ones(3,1);
    case 'PV1.2_F1', p.Pp=1.2*100e3*ones(3,1);
    case 'CPL1_F1', p=mg_default_params('extension','lambda',ones(3,1));
    case 'CPL1_F2', p=mg_default_params('extension','lambda',ones(3,1),'eps_d',1);
    case 'loweta18_F1', p=mg_set_sg(p,18e3);
    case 'loweta20_F1', p=mg_set_sg(p,20e3);
    case 'loweta25_F1', p=mg_set_sg(p,25e3);
    case 'PV1.2_CPL1_F1', p=mg_default_params('extension','lambda',ones(3,1),'Pp',1.2*100e3*ones(3,1));
    case 'PLL120_F1', p.Kp_pll=p.Kp_pll0*10; p.Ki_pll=p.Ki_pll0*100;
    otherwise, error('cond');
end
end

function [eta,Sgcr]=bisect_sg(R3)
lo=0.3e3; hi=30e3; rlo=alpha_sg(lo,R3); rhi=alpha_sg(hi,R3);
if isnan(rlo)||isnan(rhi)||~(rlo>0&&rhi<0), lo=0.5e3; hi=100e3; rlo=alpha_sg(lo,R3); rhi=alpha_sg(hi,R3); end
if isnan(rlo)||isnan(rhi)||~(rlo>0&&rhi<0), eta=NaN; Sgcr=NaN; return; end
for it=1:26
    mid=sqrt(lo*hi); rm=alpha_sg(mid,R3);
    if ~isnan(rm)&&rm<0, hi=mid; else, lo=mid; end
end
Sgcr=sqrt(lo*hi); eta=2*Sgcr/(2*Sgcr+180e3);
end
function a=alpha_sg(Sg,R3)
p=mg_set_sg(mg_default_params('extension'),Sg); p.Vpk=R3.vset*p.Vpk; p.k_ad=R3.k_ad; p=mg_apply_z(p,R3.zrob3);
rr=mg_probe(p,false,0); if rr.ok, a=rr.alpha; else, a=NaN; end
end
function [eta,fcr]=bisect_pll(R3)
lo=100; hi=400; alo=alpha_pll(lo,R3); ahi=alpha_pll(hi,R3);
if isnan(alo)||isnan(ahi)||~(alo<0&&ahi>0), lo=50; hi=300; alo=alpha_pll(lo,R3); ahi=alpha_pll(hi,R3); end
if isnan(alo)||isnan(ahi)||~(alo<0&&ahi>0), eta=NaN; fcr=NaN; return; end
for it=1:26
    mid=sqrt(lo*hi); am=alpha_pll(mid,R3);
    if ~isnan(am)&&am<0, lo=mid; else, hi=mid; end
end
fcr=sqrt(lo*hi); eta=fcr;
end
function a=alpha_pll(f,R3)
p=mg_default_params('extension'); sc=f/12; p.Kp_pll=p.Kp_pll0*sc; p.Ki_pll=p.Ki_pll0*sc^2; p.Vpk=R3.vset*p.Vpk; p.k_ad=R3.k_ad; p=mg_apply_z(p,R3.zrob3);
rr=mg_probe(p,false,0); if rr.ok, a=rr.alpha; else, a=NaN; end
end
