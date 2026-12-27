function run_p11_p1_checks()
%RUN_P11_P1_CHECKS  问题报告 5/6：灵敏度按 |dζ/dlnp| 排序；GNC 绕数符号与 P=0 显式校验。
here=fileparts(mfilename('fullpath')); resdir=fullfile(here,'results');
if ~isfolder(resdir), mkdir(resdir); end
%% ---- 5) 灵敏度排序 ----
Ts=readtable(fullfile(resdir,'p6_sensitivity.csv'),'TextType','string');
Ts.rank=zeros(height(Ts),1);
for kd=["base","extension"]
    ix=find(Ts.model==kd); sub=Ts(ix,:); [~,ord]=sort(abs(sub.dzetaLow_dlnp),'descend');
    Ts.rank(ix(ord))=(1:numel(ord))';
end
Tsr=sortrows(Ts,{'model','rank'},{'ascend','ascend'});
writetable(Tsr,fullfile(resdir,'p6_sensitivity_ranked.csv'));
fprintf('\n[P1-5] Extension F1 dzeta_min_low/dlnp ranking by |value|:\n');
sub=Tsr(Tsr.model=="extension",:); disp(sub(1:10,{'parameter','dzetaLow_dlnp','rank'}));
%% ---- 6) GNC 符号与开环 P=0 校验 ----
rows={};
% (a) base 标称稳定
p=mg_default_params('base'); [x0,ws,info]=mg_equilibrium(p); S=mg_p5_build(info.p,x0,info.u0);
rr=mg_probe(info.p,false,0);
rows=add_case(rows,'base_nominal',S,rr);
% (b) base PLL=300Hz 不稳定
p=mg_default_params('base'); sc=300/12; p.Kp_pll=p.Kp_pll0*sc; p.Ki_pll=p.Ki_pll0*sc^2;
[x0,ws,info]=mg_equilibrium(p); S=mg_p5_build(info.p,x0,info.u0); rr=mg_probe(info.p,false,0);
rows=add_case(rows,'base_pll300',S,rr);
% (c) extension 标称
p=mg_default_params('extension'); [x0,ws,info]=mg_equilibrium(p); S=mg_p5_build(info.p,x0,info.u0);
rr=mg_probe(info.p,false,0); rows=add_case(rows,'extension_nominal',S,rr);
T=cell2table(rows,'VariableNames',{'case','W_corr','P_source_RHP','P_gfl_RHP','P_openloop_RHP','Z_from_PminusW','Z_expected_npos_full','match'});
writetable(T,fullfile(resdir,'p11_gnc_openloop_check.csv')); disp(T);
end

function rows=add_case(rows,name,S,rr)
[Wc,detv,w]=mg_p5_winding(S,'corr');
P_src=sum(real(eig(S.As_corr))>0);
P_gfl=0; for j=1:numel(S.gfl), P_gfl=P_gfl+sum(real(eig(S.gfl(j).A))>0); end
P=P_src+P_gfl; Z=P-Wc; Zfull=rr.npos;
rows(end+1,:)={string(name),Wc,P_src,P_gfl,P,Z,Zfull,abs(Z-Zfull)<0.5}; %#ok<AGROW>
fprintf('[P1-6] %-17s W=%.2f P_src=%d P_gfl=%d -> Z=P-W=%.2f; full eigen npos=%d\n',name,Wc,P_src,P_gfl,Z,Zfull);
end
