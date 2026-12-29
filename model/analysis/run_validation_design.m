function run_validation_design()
%RUN_VALIDATION_DESIGN  按《验证工况设计方案》执行 A/B/C/D1-D3/E1-E2 仿真。
here=fileparts(mfilename('fullpath')); resdir=fullfile(here,'results'); figdir=fullfile(here,'figures');
if ~isfolder(resdir), mkdir(resdir); end
if ~isfolder(figdir), mkdir(figdir); end
%% ---------------- A: base F1 PV 占比 ----------------
rowsA={};
for rho=[0.2 0.5 0.8 1.2]
    p=mg_default_params('base','Pp',rho*80e3);
    [x0,ws,info]=mg_equilibrium(p); R=mg_eigs(info.p,x0); y=info.y0;
    ix=~R.isgauge & R.freq>0.2 & R.freq<500; [zl,j]=min(R.zeta(ix)); fi=find(ix);
    rowsA(end+1,:)={sprintf('A%d',find(abs([0.2 0.5 0.8 1.2]-rho)<1e-12)),rho,rho*80,y(1)/1e3,y(2)/1e3,y(7),ws/(2*pi),R.alpha,zl,R.freq(fi(j)),info.residual_inf}; %#ok<AGROW>
end
TA=cell2table(rowsA,'VariableNames',{'case_id','rho_PV','Ppv_kW','Pg_kW','Qg_kvar','Vbus_V','f0_Hz','alpha','zeta_low','freq_low_Hz','residual'}); writetable(TA,fullfile(resdir,'validation_design_A.csv')); disp(TA);
%% ---------------- B: base D/F0 ----------------
rowsB={};
for Dv=[1000 3000 6000 12000]
    p=mg_default_params('base','D',Dv); [x0,ws,info]=mg_equilibrium(p); R=mg_eigs(info.p,x0); ix=~R.isgauge & R.freq>0.2 & R.freq<500; zl=min(R.zeta(ix));
    rowsB(end+1,:)={sprintf('B_%d',Dv),Dv,1,ws/(2*pi),R.alpha,zl}; %#ok<AGROW>
end
p=mg_default_params('base','eps_wh',0,'D',3000); [x0,ws,info]=mg_equilibrium(p); R=mg_eigs(info.p,x0); ix=~R.isgauge & R.freq>0.2 & R.freq<500; rowsB(end+1,:)={'B4_F0',3000,0,ws/(2*pi),R.alpha,min(R.zeta(ix))};
TB=cell2table(rowsB,'VariableNames',{'case_id','D','washout_on','f0_Hz','alpha','zeta_low'}); writetable(TB,fullfile(resdir,'validation_design_B.csv')); disp(TB);
%% ---------------- C: 时域 + Prony ----------------
Cdefs={'C1',0.5,3000; 'C2',1.2,3000; 'C3',0.5,6000};
rowsC={}; Cdata=struct();
for k=1:size(Cdefs,1)
    tag=Cdefs{k,1}; rho=Cdefs{k,2}; Dv=Cdefs{k,3};
    p=mg_default_params('base','Pp',rho*80e3,'D',Dv); [x0,ws,info]=mg_equilibrium(p); p=info.p; u0=info.u0;
    R=mg_eigs(p,x0); ix=~R.isgauge & R.freq>0.2 & R.freq<500; [ze,je]=min(R.zeta(ix)); fi=find(ix); fe=R.freq(fi(je));
    u1=u0; u1(1)=1.002; tstep=0.05; log_ts=2e-4;
    ut=timeseries([u0';u0';u1'],[0;tstep-1e-6;tstep]);
    S=mg_sim_run('base_version2_F1',p,x0,ut,1.2,log_ts); Cdata.(tag)=S;
    t=S.t; sig=S.Y(1,:)-S.Y(1,end); i0=find(t>=0.06,1); sig=sig(i0:5:end); sig=sig-sig(end); Ts=log_ts*5;
    [nb,den]=prony(sig,10,10); rr=roots(den); pc=log(rr)/Ts;
    cand=pc(imag(pc)>1e-6 & abs(imag(pc))/(2*pi)<100); fq=abs(imag(cand))/(2*pi); [~,ic]=min(abs(fq-fe)); ph=cand(ic);
    f_id=abs(imag(ph))/(2*pi); z_id=-real(ph)/abs(ph);
    rowsC(end+1,:)={tag,rho,Dv,fe,ze,real(R.lam(fi(je))),f_id,z_id,real(ph),abs(f_id-fe)/fe,abs(z_id-ze),S.Y(8,end),S.Y(1,end)/1e3}; %#ok<AGROW>
end
TC=cell2table(rowsC,'VariableNames',{'case_id','rho_PV','D','f_eig_Hz','zeta_eig','sigma_eig','f_prony_Hz','zeta_prony','sigma_prony','freq_rel_err','zeta_abs_err','f_final_Hz','Pg_final_kW'}); writetable(TC,fullfile(resdir,'validation_design_C.csv')); disp(TC);
fig=figure('Visible','off','Color','w','Position',[80 60 1000 760]);
ax1=subplot(2,1,1); hold(ax1,'on'); box(ax1,'on');
ax2=subplot(2,1,2); hold(ax2,'on'); box(ax2,'on');
for k=1:size(Cdefs,1)
    tag=Cdefs{k,1}; S=Cdata.(tag);
    plot(ax1,S.t,(S.Y(8,:)-mean(S.Y(8,1:50)))*1e3,'LineWidth',1.1,'DisplayName',tag);
    plot(ax2,S.t,(S.Y(1,:)-mean(S.Y(1,1:50)))/1e3,'LineWidth',1.1,'DisplayName',tag);
end
xlabel(ax1,'t / s'); ylabel(ax1,'\Delta f_{bus} / mHz'); title(ax1,'A/B/C 组：同一 +0.2% 负荷阶跃下母线频率响应'); legend(ax1,'Location','best'); grid(ax1,'on');
xlabel(ax2,'t / s'); ylabel(ax2,'\Delta P_g / kW'); title(ax2,'GFM 有功增量'); legend(ax2,'Location','best'); grid(ax2,'on');
exportgraphics(fig,fullfile(figdir,'fig_validation_design_C.png'),'Resolution',180); close(fig);
%% ---------------- D1: 扩展 F1 PV 占比 ----------------
rowsD1={};
for rho=[0.2 0.6 1.2]
    p=mg_default_params('extension','Pp',rho*100e3*ones(3,1)); % 与 run_sensitivity_core 口径一致：单台基准 100 kW
    rr=mg_probe(p,false,0); R=rr.R;
    ix=~R.isgauge & R.freq>0.2 & R.freq<500; [zl,j]=min(R.zeta(ix)); fi=find(ix);
    ixd=~R.isgauge & R.freq>1.5 & R.freq<5 & imag(R.lam)>0; [~,jd]=min(abs(R.freq(ixd)-2.776)); fd=find(ixd); id=fd(jd);
    ixc=~R.isgauge & R.freq>20 & R.freq<35 & imag(R.lam)>0; [zc,jc]=min(R.zeta(ixc)); fc=find(ixc); ic=fc(jc);
    rowsD1(end+1,:)={rho,rr.alpha,zl,R.freq(fi(j)),R.freq(id),R.zeta(id),R.freq(ic),R.zeta(ic),min(rr.y0(3*rr.p.m+3*rr.p.n+(1:rr.p.NB)))/rr.p.Vpk}; %#ok<AGROW>
end
TD1=cell2table(rowsD1,'VariableNames',{'rho_PV','alpha','zeta_low','freq_low_Hz','f_diff_Hz','zeta_diff','f_common_Hz','zeta_common','Vmin_pu'}); writetable(TD1,fullfile(resdir,'validation_design_D1.csv')); disp(TD1);
%% ---------------- D2: 弱网 + 低占比 ----------------
rowsD2={};
for k=[1.0 1.5 2.0]
    pe=mg_default_params('extension','Rline',[0.05;0.08]*k,'Lline',[0.4e-3;0.6e-3]*k);
    for Sg=[18e3 20e3]
        rr=mg_probe(mg_set_sg(pe,Sg),false,0);
        if rr.ok, V=min(rr.y0(3*rr.p.m+3*rr.p.n+(1:rr.p.NB))); f0=rr.ws/(2*pi);
            mask=rr.alpha<0 && rr.npos==0 && f0>=49 && f0<=51 && V>=0.90*rr.p.Vpk;
            rowsD2(end+1,:)={k,Sg/1e3,rr.alpha,rr.npos,f0,V/rr.p.Vpk,double(mask)}; %#ok<AGROW>
        else, rowsD2(end+1,:)={k,Sg/1e3,NaN,NaN,NaN,NaN,0}; end
    end
end
TD2=cell2table(rowsD2,'VariableNames',{'line_scale_k','Sg_kVA','alpha','npos','f0_Hz','Vmin_pu','physical_mask'}); writetable(TD2,fullfile(resdir,'validation_design_D2.csv')); disp(TD2);
%% ---------------- D3: 组合应力 baseline vs zrob4 ----------------
R4=load(fullfile(resdir,'p7_opt_ext_robust4.mat'),'zrob9','k_ad','vset');
rowsD3={};
for c=1:3
    if c==1, p0=mg_default_params('extension','lambda',ones(3,1)); tag='CPL1_F1';
    elseif c==2, p0=mg_default_params('extension','lambda',ones(3,1),'Pp',1.2*100e3*ones(3,1)); tag='PV1.2_CPL1_F1';
    else, p0=mg_default_params('extension','lambda',ones(3,1),'eps_d',1); tag='CPL1_F2'; end
    rb=mg_probe(p0,false,0); rowsD3(end+1,:)={tag,'baseline',rb.alpha,rb.npos,min(rb.R.zeta(~rb.R.isgauge & rb.R.freq>0.2 & rb.R.freq<500)),min(rb.R.zeta(~rb.R.isgauge & rb.R.freq>500 & rb.R.zeta<0.95)),rb.ws/(2*pi)}; %#ok<AGROW>
    p4=p0; p4.Vpk=R4.vset*p4.Vpk; p4.k_ad=R4.k_ad; p4=mg_apply_z(p4,R4.zrob9); r4=mg_probe(p4,false,0);
    rowsD3(end+1,:)={tag,'zrob4',r4.alpha,r4.npos,min(r4.R.zeta(~r4.R.isgauge & r4.R.freq>0.2 & r4.R.freq<500)),min(r4.R.zeta(~r4.R.isgauge & r4.R.freq>500 & r4.R.zeta<0.95)),r4.ws/(2*pi)}; %#ok<AGROW>
end
TD3=cell2table(rowsD3,'VariableNames',{'case_id','variant','alpha','npos','zeta_low','zeta_high','f0_Hz'}); writetable(TD3,fullfile(resdir,'validation_design_D3.csv')); disp(TD3);
%% ---------------- E1/E2 F 层 ----------------
rowsE={};
p=mg_default_params('extension','soc_mode',1,'soc_init',[0.15;0.75]); rr=mg_probe(p,false,0);
[e1d,e1c]=mode_pick(rr.R);
rowsE(end+1,:)={'E1_soc_low_F',rr.alpha,min(rr.R.zeta(~rr.R.isgauge & rr.R.freq>0.2 & rr.R.freq<500)),rr.ws/(2*pi),e1c(2),e1d(2)}; %#ok<AGROW>
for kc=[0.5 1.25 2.0]
    p=mg_default_params('extension','soc_mode',1,'soc_init',[0.88;0.88],'Pp',1.2*100e3*ones(3,1),'k_curt',kc); rr=mg_probe(p,false,0);
    [e2d,e2c]=mode_pick(rr.R);
    rowsE(end+1,:)={sprintf('E2_soc_high_kcurt_%.2f',kc),rr.alpha,min(rr.R.zeta(~rr.R.isgauge & rr.R.freq>0.2 & rr.R.freq<500)),rr.ws/(2*pi),e2c(2),e2d(2)}; %#ok<AGROW>
end
TE=cell2table(rowsE,'VariableNames',{'case_id','alpha','zeta_low','f0_Hz','zeta_common','zeta_diff'}); writetable(TE,fullfile(resdir,'validation_design_E_linear.csv')); disp(TE);
end

function [dm,cm] = mode_pick(R)
% 返回差模（1.5-5Hz）与共模（20-35Hz）候选的 [freq, zeta]
ixd=~R.isgauge & R.freq>1.5 & R.freq<5 & imag(R.lam)>0; [~,jd]=min(abs(R.freq(ixd)-2.776)); fd=find(ixd); id=fd(jd);
ixc=~R.isgauge & R.freq>20 & R.freq<35 & imag(R.lam)>0; [~,jc]=min(abs(R.freq(ixc)-27.2)); fc=find(ixc); ic=fc(jc);
dm=[R.freq(id),R.zeta(id)]; cm=[R.freq(ic),R.zeta(ic)];
end
