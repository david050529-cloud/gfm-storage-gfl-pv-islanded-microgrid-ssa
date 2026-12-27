function run_p8_layers()
%RUN_P8_LAYERS  P8：F0–F3 误差矩阵、E1a 多工况 Prony、E2-lite 开关级演示、最小必要建模深度。
here = fileparts(mfilename('fullpath'));
resdir = fullfile(here,'results'); figdir = fullfile(here,'figures');
log_ts = 2e-4; stopT = 1.2; tStep = 0.05; dLoad = 0.002;

%% ============ 1. F0–F3 相对 F1 参考的误差矩阵（频段） ============
fprintf('\n[P8-1] F0-F3 error matrix vs F1 reference...\n');
variants = {'base_F0','base_version2_F0',0,0,0; 'base_F1','base_version2_F1',1,0,0; ...
            'base_F2','base_version2_F2',1,1,0; 'base_F3','base_version2_F3',1,1,1};
lam = cell(1,4); Rstore = cell(1,4); pstore = cell(1,4); xstore = cell(1,4); istore = cell(1,4);
for k = 1:4
    pp = mg_default_params('base','eps_wh',variants{k,3},'eps_d',variants{k,4},'eps_dc',variants{k,5});
    [x0,ws,info] = mg_equilibrium(pp); pp = info.p;
    RR = mg_eigs(pp,x0);
    lam{k} = RR.lam(~RR.isgauge); Rstore{k}=RR; pstore{k}=pp; xstore{k}=x0; istore{k}=info;
end
bands = {'low_lt20Hz',0,20; 'mid_20_200Hz',20,200; 'high_gt200Hz',200,inf};
rowsE = {};
alpha_ref = Rstore{2}.alpha;
rowsT = {};
for k = 1:4
    % 目标模态：25–45Hz 内与 F1 的 34.87Hz GFM 电压/电流环模态最接近者
    cand = find(abs(imag(lam{k}))>1e-9 & abs(imag(lam{k}))/(2*pi)>25 & abs(imag(lam{k}))/(2*pi)<45 & imag(lam{k})>0);
    f = abs(imag(lam{k}(cand)))/(2*pi);
    [~,it] = min(abs(f - 34.8710));
    zt = lam{k}(cand(it));
    rowsT(end+1,:) = {string(variants{k,1}), abs(imag(zt))/(2*pi), -real(zt)/abs(zt), real(zt), max(real(lam{k})), alpha_ref}; %#ok<AGROW>
end
Tt = cell2table(rowsT,'VariableNames',{'model','freq_Hz','zeta','sigma','alpha_model','alpha_ref'});
writetable(Tt, fullfile(resdir,'p8_target_mode_F0_F3.csv'));
fprintf('Target GFM mode (25-45 Hz) across layers:\n'); disp(Tt);

for k = 1:4
    for b = 1:3
        [fe,ze,rl] = mg_p5_eigerr(lam{2}, lam{k}, bands{b,2}, bands{b,3}, 0.95);
        rowsE(end+1,:) = {string(variants{k,1}), string(bands{b,1}), numel(fe), ...
            max(fe,[],'omitnan'), median(fe,'omitnan'), max(ze,[],'omitnan'), median(ze,'omitnan'), max(rl,[],'omitnan'), median(rl,'omitnan'), ...
            alpha_ref, max(real(lam{k})), abs(max(real(lam{k}))-alpha_ref)/abs(alpha_ref)}; %#ok<AGROW>
    end
end
Te = cell2table(rowsE,'VariableNames',{'model','band','n_modes','freq_rel_err_max','freq_rel_err_median','zeta_abs_err_max','zeta_abs_err_median','lam_rel_err_max','lam_rel_err_median','alpha_ref','alpha_model','alpha_rel_err'});
writetable(Te, fullfile(resdir,'p8_layers_error_matrix.csv'));
disp(Te);

%% ============ 2. E1a 各层自身 Prony：F0–F3 ============
fprintf('\n[P8-2] E1a Prony identification for F0-F3 (same +0.2%% load step)...\n');
rowsP = {};
for k = 1:4
    tag = variants{k,1}; mdl = variants{k,2}; pp = pstore{k}; x0 = xstore{k}; info = istore{k};
    u0 = info.u0; u1 = u0; u1(1) = 1+dLoad;
    ut = timeseries([u0';u0';u1'], [0; tStep-1e-6; tStep]);
    tic; Ssim = mg_sim_run(mdl, pp, x0, ut, stopT, log_ts); toc
    RR = Rstore{k};
    % 期望 GFM 电压/电流环模态 30–45 Hz
    expidx = find(~RR.isgauge & RR.freq>25 & RR.freq<45); [~,ii] = min(abs(RR.freq(expidx)-35)); expidx = expidx(ii);
    [fh,zh,sh] = prony_pg(Ssim.Y(1,:), Ssim.t, 0.06, RR.freq(expidx));
    rowsP(end+1,:) = {string(tag), fh, zh, sh, RR.freq(expidx), RR.zeta(expidx), real(RR.lam(expidx)), ...
        abs(fh-RR.freq(expidx))/RR.freq(expidx), abs(zh-RR.zeta(expidx))}; %#ok<AGROW>
    fprintf('  %-8s Prony f=%.3f Hz z=%.4f sigma=%.2f | eig f=%.3f Hz z=%.4f | fErr=%.2f%% zErr=%.4f\n', ...
        tag, fh, zh, sh, RR.freq(expidx), RR.zeta(expidx), abs(fh-RR.freq(expidx))/RR.freq(expidx), abs(zh-RR.zeta(expidx)));
end
Tp = cell2table(rowsP,'VariableNames',{'model','f_ident_Hz','zeta_ident','sigma_ident','f_eig_Hz','zeta_eig','sigma_eig','freq_rel_err','zeta_abs_err'});
writetable(Tp, fullfile(resdir,'p8_layers_prony_F0_F3.csv'));

%% ============ 3. E1a F1 多扰动/多工况 Prony ============
fprintf('\n[P8-3] Multi-condition Prony on E1a F1...\n');
p1 = pstore{2}; x1 = xstore{2}; i1 = istore{2}; R1 = Rstore{2};
rowsM = {};
% (a) 负荷 +0.2%
u0 = i1.u0; u1 = u0; u1(1) = 1+dLoad;
ut = timeseries([u0';u0';u1'], [0;tStep-1e-6;tStep]); Ssim = mg_sim_run('base_version2_F1',p1,x1,ut,stopT,log_ts);
[fh,zh,sh] = prony_pg(Ssim.Y(1,:),Ssim.t,0.06,35);
PgShiftF1 = Ssim.Y(1,end) - i1.y0(1);
rowsM(end+1,:) = {string('load_step_nominal'), fh,zh,sh, 34.8710,0.2608}; %#ok<AGROW>
fprintf('  %-22s f=%.3f z=%.4f\n','load_step_nominal',fh,zh);
% (b) PV 功率 +0.1%（u(2) 1→1.001）
u1 = u0; u1(2) = 1.001;
ut = timeseries([u0';u0';u1'], [0;tStep-1e-6;tStep]); Ssim = mg_sim_run('base_version2_F1',p1,x1,ut,stopT,log_ts);
[fh,zh,sh] = prony_pg(Ssim.Y(1,:),Ssim.t,0.06,35);
rowsM(end+1,:) = {string('pv_step_0p1pct'), fh,zh,sh, 34.8710,0.2608}; %#ok<AGROW>
fprintf('  %-22s f=%.3f z=%.4f\n','pv_step_0p1pct',fh,zh);
% (c) GFM P0 +0.2%（u(3) 加 80 W）
u1 = u0; u1(3) = 80;
ut = timeseries([u0';u0';u1'], [0;tStep-1e-6;tStep]); Ssim = mg_sim_run('base_version2_F1',p1,x1,ut,stopT,log_ts);
[fh,zh,sh] = prony_pg(Ssim.Y(1,:),Ssim.t,0.06,35);
rowsM(end+1,:) = {string('P0_step_80W'), fh,zh,sh, 34.8710,0.2608}; %#ok<AGROW>
fprintf('  %-22s f=%.3f z=%.4f\n','P0_step_80W',fh,zh);
% (d) 充电工况 rho=1.2 负荷阶跃
pPV = mg_default_params('base','Pp',1.2*80e3); [xPV,~,iPV] = mg_equilibrium(pPV); pPV = iPV.p;
u0p = iPV.u0; u1p = u0p; u1p(1)=1+dLoad;
ut = timeseries([u0p';u0p';u1p'], [0;tStep-1e-6;tStep]); Ssim = mg_sim_run('base_version2_F1',pPV,xPV,ut,stopT,log_ts);
RRp = mg_eigs(pPV,xPV); ix = find(~RRp.isgauge & RRp.freq>25 & RRp.freq<45); [~,ii]=min(abs(RRp.freq(ix)-35)); ix=ix(ii);
[fh,zh,sh] = prony_pg(Ssim.Y(1,:),Ssim.t,0.06,RRp.freq(ix));
rowsM(end+1,:) = {string('load_step_rho1.2'), fh,zh,sh, RRp.freq(ix),RRp.zeta(ix)}; %#ok<AGROW>
fprintf('  %-22s f=%.3f z=%.4f (eig %.3f/%.4f)\n','load_step_rho1.2',fh,zh,RRp.freq(ix),RRp.zeta(ix));
% (e) F2 标称负荷阶跃
p2 = pstore{3}; x2 = xstore{3}; i2 = istore{3}; R2 = Rstore{3};
u0 = i2.u0; u1 = u0; u1(1)=1+dLoad;
ut = timeseries([u0';u0';u1'], [0;tStep-1e-6;tStep]); Ssim = mg_sim_run('base_version2_F2',p2,x2,ut,stopT,log_ts);
ix = find(~R2.isgauge & R2.freq>25 & R2.freq<45); [~,ii]=min(abs(R2.freq(ix)-35)); ix=ix(ii);
[fh,zh,sh] = prony_pg(Ssim.Y(1,:),Ssim.t,0.06,R2.freq(ix));
rowsM(end+1,:) = {string('load_step_F2_nominal'), fh,zh,sh, R2.freq(ix),R2.zeta(ix)}; %#ok<AGROW>
fprintf('  %-22s f=%.3f z=%.4f (eig %.3f/%.4f)\n','load_step_F2_nominal',fh,zh,R2.freq(ix),R2.zeta(ix));
Tm = cell2table(rowsM,'VariableNames',{'condition','f_ident_Hz','zeta_ident','sigma_ident','f_eig_Hz','zeta_eig'});
writetable(Tm, fullfile(resdir,'p8_prony_multicondition.csv'));

%% ============ 4. E2-lite 开关级：小扰动平均值/纹波 ============
fprintf('\n[P8-4] E2-lite switching model small load step...\n');
% 从工作区/重新构建读取 E2 参数
if ~exist('pE2','var')
    outE2 = build_simulink_model('base', struct('name','base_version2_E2_lite','eps_d',0,'e2_mode',1,'stop_time','0.05','fixed_step',2e-6,'log_ts',1e-5,'quiet',true));
    pE2 = outE2.p; xE2 = outE2.x0;
end
u0 = [1;1;0;0]; u1 = u0; u1(1) = 1+dLoad;
tsE = timeseries([u0';u0';u1'], [0; 0.099999; 0.10]);
tic; SE2step = mg_sim_run('base_version2_E2_lite', pE2, xE2, tsE, 0.35, 2e-5); toc
tic; SE2base = mg_sim_run('base_version2_E2_lite', pE2, xE2, timeseries([u0';u0'],[0;1]), 0.35, 2e-5); toc
fprintf('E2-lite: finite=%d; Pg ripple last10ms: step %.1f W / base %.1f W; Vbus ripple last10ms step %.2f V / base %.2f V\n', ...
    all(isfinite(SE2step.Y(:))), max(SE2step.Y(1,end-500:end))-min(SE2step.Y(1,end-500:end)), ...
    max(SE2base.Y(1,end-500:end))-min(SE2base.Y(1,end-500:end)), ...
    max(SE2step.Y(7,end-500:end))-min(SE2step.Y(7,end-500:end)), max(SE2base.Y(7,end-500:end))-min(SE2base.Y(7,end-500:end)));
% 用载波周期滑动平均看工频/慢变量均值；比较阶跃前后 GFM omega 均值变化
PgAvgS = movmean(SE2step.Y(1,:),5); PgAvgB = movmean(SE2base.Y(1,:),5);
preS = mean(SE2step.Y(3,1:2000))/(2*pi); postS = mean(SE2step.Y(3,end-2000:end))/(2*pi);
preB = mean(SE2base.Y(3,1:2000))/(2*pi); postB = mean(SE2base.Y(3,end-2000:end))/(2*pi);
dOmegaStep = (postS-preS)*1e3; dOmegaBase = (postB-preB)*1e3;
fprintf('E2 omega_g mean: step %.6f->%.6f Hz (delta %.3f mHz); base %.6f->%.6f (drift %.3f mHz)\n', ...
    preS, postS, dOmegaStep, preB, postB, dOmegaBase);
PgShift = mean(PgAvgS(end-500:end))-mean(PgAvgS(1:2000));
PgShiftB = mean(PgAvgB(end-500:end))-mean(PgAvgB(1:2000));
fprintf('E2 Pg mean shift (step run) %.1f W; base drift %.1f W; F1 predicted +%.1f W\n', PgShift, PgShiftB, PgShiftF1);
% 保存 E2 性能指标
TE2 = table(dOmegaStep, dOmegaBase, ...
    max(SE2step.Y(1,end-500:end))-min(SE2step.Y(1,end-500:end)), ...
    max(SE2base.Y(1,end-500:end))-min(SE2base.Y(1,end-500:end)), ...
    max(SE2step.Y(7,end-500:end))-min(SE2step.Y(7,end-500:end)), ...
    PgShift, PgShiftB, PgShiftF1, 'VariableNames', {'dOmegaStep_mHz','dOmegaBase_drift_mHz','Pg_ripple_step_W','Pg_ripple_base_W','Vbus_ripple_V','Pg_shift_step_W','Pg_shift_base_drift_W','Pg_shift_F1_pred_W'});
writetable(TE2, fullfile(resdir,'p8_E2_lite_metrics.csv'));
tE = SE2step.t; Pg_step = SE2step.Y(1,:); Pg_base = SE2base.Y(1,:);
omega_step = SE2step.Y(3,:); omega_base = SE2base.Y(3,:); Vbus_step = SE2step.Y(7,:);
save(fullfile(resdir,'p8_E2_lite_data.mat'),'TE2','tE','Pg_step','Pg_base','omega_step','omega_base','Vbus_step','-v7.3');

% E2 波形图（截取 0.1–0.25 s；原始与载波平均）
fig = figure('Visible','off','Color','w','Position',[80 60 1050 680]);
t = SE2step.t; mask = t>=0.10 & t<=0.25;
ax1 = subplot(2,1,1); plot(ax1, t(mask), SE2step.Y(1,mask)/1e3, 'LineWidth',0.8); hold(ax1,'on');
plot(ax1, t(mask), PgAvgS(mask)/1e3, 'r-', 'LineWidth',1.3);
ylabel(ax1,'P_g / kW'); title(ax1,'E2-lite（10 kHz SPWM 理想开关，V_{dc}=800 V）：+0.2% 负荷阶跃后 Pg（蓝：瞬时；红：载波周期平均）');
grid(ax1,'on'); legend(ax1,'瞬时 P_g','载波周期平均','Location','northeast'); style_axes(ax1);
ax2 = subplot(2,1,2); plot(ax2, t(mask), (SE2step.Y(3,mask)/(2*pi)-50)*1e3, 'LineWidth',1.1);
xlabel(ax2,'t / s'); ylabel(ax2,'f_{GFM}-50 / mHz'); title(ax2,'GFM 内频率（阶跃后静态下降 ≈0.688 mHz，与 F1/F2 一致）'); grid(ax2,'on'); style_axes(ax2);
exportgraphics(fig, fullfile(figdir,'fig_p8_E2_lite_step.png'), 'Resolution', 180); close(fig);

fprintf('P8 layers done.\n');
end

function [fh, zh, sh] = prony_pg(y1, t, t0, fexp)
sig = y1 - y1(end);
i0 = find(t >= t0, 1);
sig = sig(i0:5:end); sig = sig - sig(end); Ts = (t(2)-t(1))*5;
[nb,den] = prony(sig, 10, 10);
pc = log(roots(den))/Ts;
cand = pc(imag(pc) > 1e-6 & abs(imag(pc))/(2*pi) < 100);
if isempty(cand), fh=NaN; zh=NaN; sh=NaN; return; end
[~,ic] = min(abs(abs(imag(cand))/(2*pi) - fexp));
ph = cand(ic); fh = abs(imag(ph))/(2*pi); zh = -real(ph)/abs(ph); sh = real(ph);
end

function style_axes(ax)
set(ax,'Color','w','XColor','k','YColor','k','GridColor',[0.75 0.75 0.75], ...
    'GridAlpha',0.6,'FontName','Microsoft YaHei','FontSize',9);
ax.Title.Color = 'k'; ax.XLabel.Color = 'k'; ax.YLabel.Color = 'k';
end
