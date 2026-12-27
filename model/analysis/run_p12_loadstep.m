function T=run_p12_loadstep()
%RUN_P12_LOADSTEP  问题报告 1：基线 F1 与改进鲁棒优化 F1 的 10% 负荷阶跃时域对比。
here=fileparts(mfilename('fullpath')); resdir=fullfile(here,'results'); figdir=fullfile(here,'figures');
R3=load(fullfile(resdir,'p7_opt_ext_robust3.mat'),'zrob3','k_ad','vset');
p0=mg_default_params('extension'); [xb,~,ib]=mg_equilibrium(p0); pb=ib.p; ub=ib.u0;
p1=mg_default_params('extension'); p1.Vpk=R3.vset*p1.Vpk; p1.k_ad=R3.k_ad; p1=mg_apply_z(p1,R3.zrob3);
[x1,~,i1]=mg_equilibrium(p1); p1=i1.p; u1=i1.u0;
tstep=0.05; stopT=3.0; log_ts=2e-4; dLoad=0.10;
ub1=ub; ub1(1)=1+dLoad; u11=u1; u11(1)=1+dLoad;
tb=timeseries([ub';ub';ub1'],[0;tstep-1e-6;tstep]);
t1=timeseries([u1';u1';u11'],[0;tstep-1e-6;tstep]);
if ~bdIsLoaded('extension_2gfm_3gfl_F1'), load_system(fullfile(here,'..','extension-model','extension_2gfm_3gfl_F1.slx')); end
if ~bdIsLoaded('extension_2gfm_3gfl_F1_opt'), load_system(fullfile(here,'..','extension-model','extension_2gfm_3gfl_F1_opt.slx')); end
fprintf('[loadstep] sim baseline extension F1...\n'); SB=mg_sim_run('extension_2gfm_3gfl_F1',pb,xb,tb,stopT,log_ts);
fprintf('[loadstep] sim optimized F1...\n'); SO=mg_sim_run('extension_2gfm_3gfl_F1_opt',p1,x1,t1,stopT,log_ts);
% y 通道顺序：[Pg(m); Qg(m); wg(m); Ppv(n); ...]；扩展 m=2 时 wg1 在第 2m+1=5 行
fb=SB.Y(2*pb.m+1,:)'/(2*pi); fo=SO.Y(2*p1.m+1,:)'/(2*pi); t=SB.t(:);
fbpre=mean(fb(t<tstep-1e-9)); fopre=mean(fo(t<tstep-1e-9));
[dropB,nadirB,rcfB,tnaB,trB,ssB]=metrics(t,fb,tstep,fbpre);
[dropO,nadirO,rcfO,tnaO,trO,ssO]=metrics(t,fo,tstep,fopre);
T=table(["baseline_extension_F1";"optimized_extension_F1"], [dropB*1e3;dropO*1e3], [nadirB;nadirO], [rcfB;rcfO], [tnaB;tnaO], [trB;trO], [ssB;ssO], ...
    'VariableNames',{'model','freq_drop_mHz','freq_nadir_Hz','max_RoCoF_Hz_per_s','t_nadir_s','recovery_10pct_s','final_f_Hz'});
writetable(T,fullfile(resdir,'p12_loadstep_metrics.csv')); disp(T);
save(fullfile(resdir,'p12_loadstep_data.mat'),'t','fb','fo','tstep','dropB','dropO','rcfB','rcfO','trB','trO','-v7.3');
fig=figure('Visible','off','Color','w','Position',[80 60 1000 600]);
ax=axes; plot(ax,t,(fb-fbpre)*1e3,'b-','LineWidth',1.2,'DisplayName','baseline extension F1'); hold(ax,'on');
plot(ax,t,(fo-fopre)*1e3,'r-','LineWidth',1.2,'DisplayName','improved robust F1\_opt');
xline(ax,tstep,'k--'); grid(ax,'on'); xlabel(ax,'t / s'); ylabel(ax,'\Delta f_{GFM} / mHz'); xlim(ax,[0 1.0]);
title(ax,'10% 负荷阶跃：基线 vs 改进鲁棒优化（频率最低点/RoCoF/恢复时间）'); legend(ax,'Location','best'); style_axes(ax);
exportgraphics(fig,fullfile(figdir,'fig_p12_loadstep.png'),'Resolution',180); close(fig);
end

function [drop,nadir,rcf,tnadir,trec,fss]=metrics(t,f,tstep,fpre)
post=t>=tstep; fpost=f(post); tpost=t(post);
[nadir,im]=min(fpost); tnadir=tpost(im); drop=fpre-nadir;
rcf=max(abs(gradient(f,t))); % Hz/s over full run; pre-step zero
% 最终稳态取末 0.2s 均值
fss=mean(f(t>=t(end)-0.2));
band=max(abs(fss-fpre)*0.10,2e-4); % 至少0.2mHz
out=abs(fpost-fss)>band; if any(out), ilast=find(out,1,'last'); if ilast<numel(tpost), trec=tpost(ilast+1)-tstep; else, trec=NaN; end; else, trec=0; end
end

function style_axes(ax)
set(ax,'Color','w','XColor','k','YColor','k','GridColor',[0.75 0.75 0.75],'GridAlpha',0.6,'FontName','Microsoft YaHei','FontSize',9);
end
