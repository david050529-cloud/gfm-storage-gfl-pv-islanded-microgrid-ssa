function T = run_p10_E2_improved()
%RUN_P10_E2_IMPROVED  问题报告 3：E2-lite 长预稳态 + 3% 负荷阶跃 + 开关周期同步平均 + Prony。
%   采用 GFM 内频率信号（对 PWM 纹波不敏感）做 34.87 Hz 模态辨识，并与 E1a F1 解析特征值比较。
%   原始开关波形：0.70 s 前稳态，0.70 s 时负荷导纳 +3%；开关周期 100 us 箱形移动平均。
here = fileparts(mfilename('fullpath')); resdir = fullfile(here,'results'); figdir = fullfile(here,'figures');
mdl = 'base_version2_E2_lite'; log_ts = 1e-5; tStep = 0.70; stopT = 1.30; dLoad = 0.03;
p = mg_default_params('base'); p.e2_mode = 0; [x0,ws,info] = mg_equilibrium(p); p = info.p; p.e2_mode = 1;
u0 = info.u0; u1 = u0; u1(1) = 1+dLoad;
rs = fullfile(resdir,'p9_E2_step_raw.mat'); rb = fullfile(resdir,'p9_E2_base_raw.mat');
if isfile(rs) && isfile(rb)
    S1 = load(rs,'SE'); S2 = load(rb,'SB'); SE = S1.SE; SB = S2.SB;
else
    if ~bdIsLoaded(mdl), load_system(fullfile(here,'..','base-model',[mdl '.slx'])); end
    tf = timeseries([u0';u0';u1'],[0;tStep-1e-5;tStep]); SE = mg_sim_run(mdl,p,x0,tf,stopT,log_ts);
    SB = mg_sim_run(mdl,p,x0,timeseries([u0';u0'],[0;stopT]),stopT,log_ts);
    % 原始开关级波形较大（约 75 MB/个），不写入仓库；仅本次运行内存使用。
end
Nw = 10; avg = @(y) mean(reshape(y(1:floor(numel(y)/Nw)*Nw),Nw,[]),1);
ta = (0:size(avg(SE.Y(1,:)),2)-1)*Nw*log_ts;
Pgs = avg(SE.Y(1,:)); Pgb = avg(SB.Y(1,:));
fs = avg(SE.Y(3,:))/(2*pi); fb = avg(SB.Y(3,:))/(2*pi);
dP = Pgs - Pgb; df = fs - fb;
% 原始开关纹波与阶跃信号
mPre = SE.t>=0.60 & SE.t<0.69; mPost = SE.t>=1.20 & SE.t<1.30;
rip_raw = max(SE.Y(1,mPost))-min(SE.Y(1,mPost));
Pg_inc = mean(Pgs(ta>=1.20 & ta<1.30))-mean(Pgb(ta>=1.20 & ta<1.30));
fprintf('[E2+] raw Pg ripple ptp %.1f W; averaged Pg increment (step-base) %.1f W (%.1f%% of ripple) -> SNR比值 %.3f\n', ...
    rip_raw,Pg_inc,100*Pg_inc/rip_raw,Pg_inc/rip_raw);
% Prony: 频带 [12,100] Hz，窗 0.74-1.20 s，16 阶
Fs = 1/(Nw*log_ts); [b,a] = butter(4,[12 100]/(Fs/2)); y = filtfilt(b,a,df);
[fi,zi,si] = id_mode(y,ta,0.74,1.20,16);
% E1a F1 参考
rb1 = mg_probe(mg_default_params('base'),false,0); R = rb1.R;
ix = find(~R.isgauge & R.freq>30 & R.freq<45); [~,jj] = min(abs(R.freq(ix)-34.871)); ii = ix(jj);
fe = R.freq(ii); ze = R.zeta(ii); se = real(R.lam(ii));
% 与 E1a F1 的 3% 负荷阶跃响应（平均后频率）比较相关性
F1raw = fullfile(resdir,'p9_E2_coreF1_raw.mat');
if isfile(F1raw), L = load(F1raw,'SF','SFB'); SF = L.SF; SFB = L.SFB;
else
    p1 = mg_default_params('base'); [x1,~,i1] = mg_equilibrium(p1); p1 = i1.p;
    SF = mg_sim_run('base_version2_F1',p1,x1,timeseries([u0';u0';u1'],[0;tStep-1e-5;tStep]),stopT,log_ts);
    SFB = mg_sim_run('base_version2_F1',p1,x1,timeseries([u0';u0'],[0;stopT]),stopT,log_ts);
    % 同上：F1 原始波形不落盘，需要时脚本自动重跑（约 5 s）。
end
wF = avg(SF.Y(3,:))/(2*pi) - avg(SFB.Y(3,:))/(2*pi);
[b2,a2] = butter(4,200/(Fs/2)); mask = ta>=0.705 & ta<=1.25;
corrf = corr(filtfilt(b2,a2,df(mask))',filtfilt(b2,a2,wF(mask))');
% 阶跃前后静态频差（平均法的 step-base）
dOmStep = (mean(fs(ta>=1.20 & ta<1.30))-mean(fs(ta>=0.60 & ta<0.69))) - ...
          (mean(fb(ta>=1.20 & ta<1.30))-mean(fb(ta>=0.60 & ta<0.69)));
T = table(fi,zi,si,fe,ze,se,abs(fi-fe)/fe,abs(zi-ze),corrf,rip_raw,Pg_inc,100*Pg_inc/rip_raw, ...
    dOmStep, tStep, dLoad, 'VariableNames',{'f_ident_Hz','zeta_ident','sigma_ident','f_eig_Hz','zeta_eig', ...
    'sigma_eig','freq_rel_err','zeta_abs_err','freq_corr_vs_F1','Pg_ripple_step_W','Pg_step_increment_W', ...
    'signal_to_ripple_pct','static_freq_drop_Hz','pre_time_s','load_step_fraction'});
writetable(T,fullfile(resdir,'p10_E2_improved.csv')); disp(T);
fprintf('[E2+] Prony: f=%.3f Hz z=%.4f sigma=%.2f | F1 eig f=%.3f z=%.4f sigma=%.2f | fErr=%.2f%% |zErr|=%.4f corr(freq,E1a F1)=%.6f\n', ...
    fi,zi,si,fe,ze,se,100*abs(fi-fe)/fe,abs(zi-ze),corrf);
% 敏感性表（透明报告模型阶次/窗起点影响）
rows={}; for t0=[0.72 0.74 0.76]
    for ord=[14 16 18 20]
        [fq,zq,sq]=id_mode(y,ta,t0,1.20,ord);
        rows(end+1,:)={t0,ord,fq,zq,sq}; %#ok<AGROW>
    end
end
Ts=cell2table(rows,'VariableNames',{'window_start_s','prony_order','f_Hz','zeta','sigma'}); writetable(Ts,fullfile(resdir,'p10_E2_prony_sensitivity.csv'));
% 图
fig=figure('Visible','off','Color','w','Position',[80 60 1050 700]);
ax1=subplot(2,1,1); mm=SE.t>=0.68 & SE.t<=0.90; plot(ax1,SE.t(mm),SE.Y(1,mm)/1e3,'Color',[0.65 0.7 0.78],'LineWidth',0.5); hold(ax1,'on');
plot(ax1,ta(ta>=0.68 & ta<=0.90),Pgs(ta>=0.68 & ta<=0.90)/1e3,'r-','LineWidth',1.3);
ylabel(ax1,'P_g / kW'); title(ax1,'E2-lite：0.70 s 起 +3% 负荷；灰=开关瞬时，红=100 \mus 开关周期同步平均');
legend(ax1,'瞬时 P_g','周期同步平均','Location','southeast'); grid(ax1,'on'); style_axes(ax1);
ax2=subplot(2,1,2); plot(ax2,ta,(df)*1e3,'b-','LineWidth',1.0); hold(ax2,'on'); plot(ax2,ta,wF*1e3,'r--','LineWidth',1.0);
xlim(ax2,[0.68 1.10]); xlabel(ax2,'t / s'); ylabel(ax2,'\Delta f_{GFM} / mHz'); grid(ax2,'on');
legend(ax2,'E2-lite (100 \mus avg)','E1a F1 core','Location','best');
title(ax2,sprintf('100 \\mus 平均后频率与 E1a F1 平均模型相关 %.5f；Prony f=%.2f Hz, \\zeta=%.3f（解析 %.2f, %.3f）',corrf,fi,zi,fe,ze));
style_axes(ax2); exportgraphics(fig,fullfile(figdir,'fig_p10_E2_improved.png'),'Resolution',180); close(fig);
end

function [fh,zh,sh]=id_mode(yf,ta,t0,tend,ord)
i0=find(ta>=t0,1); i1=find(ta<=tend,1,'last'); x=yf(i0:10:i1); Ts=1e-3; x=detrend(x(:)).'; x=x/max(abs(x));
[nb,den]=prony(x,ord,ord); pc=log(roots(den))/Ts;
cand=pc(imag(pc)>1e-8 & abs(imag(pc))/(2*pi)>25 & abs(imag(pc))/(2*pi)<55);
if isempty(cand), fh=NaN; zh=NaN; sh=NaN; return; end
if isfinite(34.87), [~,q]=min(abs(abs(imag(cand))/(2*pi)-34.87)); end
ph=cand(q); fh=abs(imag(ph))/(2*pi); zh=-real(ph)/abs(ph); sh=real(ph);
end

function style_axes(ax)
set(ax,'Color','w','XColor','k','YColor','k','GridColor',[0.75 0.75 0.75],'GridAlpha',0.6,'FontName','Microsoft YaHei','FontSize',9);
end
