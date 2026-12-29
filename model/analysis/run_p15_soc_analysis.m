function run_p15_soc_analysis()
%RUN_P15_SOC_ANALYSIS  SOC 分层控制 E 层时域验证（gfm_gfl_soc_zrob4.md §2.3）。
%   S1：SOC1(0)=0.75, SOC2(0)=0.25，标称负荷，8 s（10 s 窗口会触及 SOC 0.05 硬下限）。
%   S2：SOC1(0)=SOC2(0)=0.82，PV1.2，60 s（观察 SOC 渐近逼近 0.90、充电电流归零）。
%   模型：extension_2gfm_3gfl_F1_soc.slx（78 阶 = 76 电气 + 2 SOC）。
here = fileparts(mfilename('fullpath')); resdir = fullfile(here,'results'); figdir = fullfile(here,'figures');
if ~isfolder(resdir), mkdir(resdir); end
if ~isfolder(figdir), mkdir(figdir); end
mdl = 'extension_2gfm_3gfl_F1_soc';
% 若模型不存在则构建
if ~isfile(fullfile(here,'..','extension-model',[mdl '.slx']))
    build_simulink_model('extension',struct('name',mdl,'folder',fullfile(here,'..','extension-model'), ...
        'eps_wh',1,'eps_d',0,'eps_dc',0,'soc_mode',2,'soc_init',[0.5;0.5], ...
        'stop_time','10','fixed_step',2e-5,'log_ts',0.01,'quiet',true));
end
% ---------------- S1 ----------------
p1 = mg_default_params('extension','soc_mode',2,'soc_init',[0.75;0.25]);
[x01,ws1,info1] = mg_equilibrium(p1); par1 = mg_pack(info1.p);
in = Simulink.SimulationInput(mdl);
in = in.setVariable('x0',x01,'Workspace',mdl);
in = in.setVariable('parvec',par1,'Workspace',mdl);
in = in.setModelParameter('StopTime','8');
out1 = sim(in);
[X1,Y1,t1] = unpack_log(out1,numel(x01),27);
writematrix([t1, X1(end-1,:).', X1(end,:).', Y1(1,:).', Y1(2,:).', Y1(19,:).', Y1(20,:).', Y1(21,:).'], ...
    fullfile(resdir,'p15_soc_S1_timeseries.csv'));
save(fullfile(resdir,'p15_soc_S1.mat'),'X1','Y1','t1','x01','par1','p1');
metrics = struct();
metrics.S1_soc1_end = X1(end-1,end); metrics.S1_soc2_end = X1(end,end);
metrics.S1_gap0 = 0.50; metrics.S1_gap_end = X1(end-1,end)-X1(end,end);
metrics.S1_Vmin = min(Y1(16:18,:),[],'all'); metrics.S1_Vmax = max(Y1(16:18,:),[],'all');
metrics.S1_fmin = min(Y1(19:21,:),[],'all'); metrics.S1_fmax = max(Y1(19:21,:),[],'all');
fprintf('[SOC S1] SOC=[%.4f %.4f] gap %.3f->%.3f Pg1=%.2f kW Pg2=%.2f kW V[%.1f %.1f] f[%.4f %.4f]\n', ...
    metrics.S1_soc1_end,metrics.S1_soc2_end,metrics.S1_gap0,metrics.S1_gap_end, ...
    Y1(1,end)/1e3,Y1(2,end)/1e3,metrics.S1_Vmin,metrics.S1_Vmax,metrics.S1_fmin,metrics.S1_fmax);
% ---------------- S2 ----------------
p2 = mg_default_params('extension','soc_mode',2,'soc_init',[0.82;0.82], ...
    'Pp',1.2*100e3*ones(3,1));
[x02,ws2,info2] = mg_equilibrium(p2); par2 = mg_pack(info2.p);
in = Simulink.SimulationInput(mdl);
in = in.setVariable('x0',x02,'Workspace',mdl);
in = in.setVariable('parvec',par2,'Workspace',mdl);
in = in.setModelParameter('StopTime','60');
out2 = sim(in);
[X2,Y2,t2] = unpack_log(out2,numel(x02),27);
writematrix([t2, X2(end-1,:).', X2(end,:).', Y2(1,:).', Y2(2,:).', Y2(7,:).', Y2(8,:).', Y2(9,:).', Y2(19,:).', Y2(20,:).', Y2(21,:).'], ...
    fullfile(resdir,'p15_soc_S2_timeseries.csv'));
save(fullfile(resdir,'p15_soc_S2.mat'),'X2','Y2','t2','x02','par2','p2');
metrics.S2_soc1_end = X2(end-1,end); metrics.S2_soc2_end = X2(end,end);
metrics.S2_Vmin = min(Y2(16:18,:),[],'all'); metrics.S2_Vmax = max(Y2(16:18,:),[],'all');
metrics.S2_fmin = min(Y2(19:21,:),[],'all'); metrics.S2_fmax = max(Y2(19:21,:),[],'all');
metrics.S2_Pg_end = Y2(1,end); metrics.S2_Ppv_end = sum(Y2(7:9,end));
fprintf('[SOC S2] SOC=[%.4f %.4f] Pg=%.2f kW Ppv_tot=%.2f kW V[%.1f %.1f] Vpu_max=%.4f f[%.4f %.4f]\n', ...
    metrics.S2_soc1_end,metrics.S2_soc2_end,Y2(1,end)/1e3,sum(Y2(7:9,end))/1e3, ...
    metrics.S2_Vmin,metrics.S2_Vmax,metrics.S2_Vmax/326.6,metrics.S2_fmin,metrics.S2_fmax);
save(fullfile(resdir,'p15_soc_metrics.mat'),'metrics');
% ---------------- figures ----------------
fig = figure('Visible','off','Color','w','Position',[80 60 900 360]);
ax1 = subplot(1,2,1); plot(ax1,t1,X1(end-1,:),'-','LineWidth',1.2); hold(ax1,'on'); plot(ax1,t1,X1(end,:),'--','LineWidth',1.2);
xlabel(ax1,'t / s'); ylabel(ax1,'SOC'); title(ax1,'S1 非对称 SOC 均衡'); legend(ax1,'SOC_1','SOC_2','Location','best'); grid(ax1,'on');
ax2 = subplot(1,2,2); plot(ax2,t1,Y1(1,:)/1e3,'-','LineWidth',1.2); hold(ax2,'on'); plot(ax2,t1,Y1(2,:)/1e3,'--','LineWidth',1.2);
xlabel(ax2,'t / s'); ylabel(ax2,'P_g / kW'); title(ax2,'S1 GFM 有功再分配'); legend(ax2,'GFM1','GFM2','Location','best'); grid(ax2,'on');
exportgraphics(fig,fullfile(figdir,'fig_p15_soc_S1.png'),'Resolution',180); close(fig);
fig = figure('Visible','off','Color','w','Position',[80 60 900 360]);
ax1 = subplot(1,2,1); plot(ax1,t2,X2(end-1,:),'-','LineWidth',1.2); hold(ax1,'on'); plot(ax1,t2,X2(end,:),'--','LineWidth',1.2);
xlabel(ax1,'t / s'); ylabel(ax1,'SOC'); title(ax1,'S2 高 SOC 防过充'); legend(ax1,'SOC_1','SOC_2','Location','best'); grid(ax1,'on');
ax2 = subplot(1,2,2); plot(ax2,t2,Y2(19,:),'-','LineWidth',1.2);
xlabel(ax2,'t / s'); ylabel(ax2,'f_{bus,1} / Hz'); title(ax2,'S2 过频弃光响应'); grid(ax2,'on');
exportgraphics(fig,fullfile(figdir,'fig_p15_soc_S2.png'),'Resolution',180); close(fig);
end

function [X,Y,t] = unpack_log(out,N,ny)
X = squeeze(out.log_x);
if size(X,1) ~= N, X = reshape(out.log_x,N,[]); end
Y = squeeze(out.log_y);
if size(Y,1) ~= ny, Y = reshape(out.log_y,ny,[]); end
t = out.tout(:);
if numel(t) ~= size(X,2)
    t = linspace(0,t(end),size(X,2)).';
end
end
