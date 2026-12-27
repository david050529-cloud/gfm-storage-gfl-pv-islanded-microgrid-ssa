function run_simulink_validation()
%RUN_SIMULINK_VALIDATION  P8/E1a：平均值 Simulink 模型与 F 层一致性、小扰动辨识、F0–F3 对照、PV 双向工况。
here = fileparts(mfilename('fullpath'));
resdir = fullfile(here,'results'); figdir = fullfile(here,'figures');
log_ts = 2e-4; stopT = 1.2; tStep = 0.05; dLoad = 0.002;

fprintf('\n================ A. base F1: Simulink vs 线性化模型 ================\n');
p = mg_default_params('base'); [x0, ws, info] = mg_equilibrium(p); p = info.p; u0 = info.u0;
u1 = u0; u1(1) = 1 + dLoad;
ut = timeseries([u0'; u0'; u1'], [0; tStep-1e-6; tStep]);
tic; S1 = mg_sim_run('base_version2_F1', p, x0, ut, stopT, log_ts); toc
lin = mg_lin_model(p, x0, u0);
sys = ss(lin.A, lin.B, lin.C, lin.D);
t = S1.t; du = zeros(numel(t), numel(u0)); du(t >= tStep,1) = dLoad;
[y_lin, ~, x_lin] = lsim(sys, du, t); y_lin = y_lin.'; x_lin = x_lin.';
mask = t >= tStep;
dyS = S1.Y - info.y0;
yT = {'Pg','Qg','wg','Ppv','Qpv','wpl','Vbus','fbus','Prl','Qrl'};
ny = lin.ny;
metrics = table();
for k = 1:ny
    e = dyS(k,mask) - y_lin(k,mask); s = dyS(k,mask);
    if norm(s) > 0
        rel = norm(e)/norm(s); mx = max(abs(e));
    else
        rel = 0; mx = 0;
    end
    metrics = [metrics; table(string(yT{k}), rel, mx)]; %#ok<AGROW>
end
metrics.Properties.VariableNames = {'output','rel_error','max_abs_error'};
writetable(metrics, fullfile(resdir,'validation_linear_vs_sim_baseF1.csv'));
all_rel = norm(dyS(:,mask) - y_lin(:,mask),'fro')/norm(dyS(:,mask),'fro');
xdev = S1.X(:,mask) - x0;
x_rel = norm(xdev - x_lin(:,mask),'fro')/norm(xdev,'fro');
drift = max(abs(S1.X(:,1) - x0));
fprintf('Simulink F1 vs linear: all-y rel=%.4g, state rel=%.4g, initial drift vs x0=%.3g, final rel err x=%.4g\n', ...
    all_rel, x_rel, drift, norm(S1.X(:,end)-x0-x_lin(:,end))/max(norm(xdev(:,end)),realmin));
% 保存几项关键指标到 baseline_validation.csv
T = table({string('base_F1')}, all_rel, x_rel, drift, ...
    'VariableNames', {'case','sim_vs_lin_y_relF','sim_vs_lin_x_relF','x_drift_end'});
writetable(T, fullfile(resdir,'validation_summary.csv'));

% 图：base F1 Simulink vs 线性化
fig = figure('Visible','off','Color','w','Position',[80 60 1000 700]);
ax1 = subplot(2,1,1); hold(ax1,'on'); box(ax1,'on');
plot(ax1, t, (S1.Y(1,:)-info.y0(1))/1e3, 'LineWidth',1.1, 'DisplayName','Simulink F1 (非线性平均值)');
plot(ax1, t, y_lin(1,:)/1e3, '--', 'LineWidth',1.1, 'DisplayName','全阶线性化 A,B,C,D');
xline(ax1, tStep, ':', 'Color',[0.4 0.4 0.4], 'HandleVisibility','off');
xlabel(ax1,'t / s'); ylabel(ax1,'\Delta P_{g} / kW'); title(ax1,'(a) GFM 输出有功小扰动响应（负荷导纳 +0.2%）');
legend(ax1,'Location','northeast'); grid(ax1,'on'); xlim(ax1,[0 stopT]);
ax2 = subplot(2,1,2); hold(ax2,'on'); box(ax2,'on');
plot(ax2, t, (S1.Y(8,:)-info.y0(8))*1e3, 'LineWidth',1.1, 'DisplayName','Simulink F1');
plot(ax2, t, y_lin(8,:)*1e3, '--', 'LineWidth',1.1, 'DisplayName','线性化模型');
xlabel(ax2,'t / s'); ylabel(ax2,'\Delta f_{bus} / mHz'); title(ax2,'(b) 母线频率小扰动响应');
legend(ax2,'Location','northeast'); grid(ax2,'on'); xlim(ax2,[0 stopT]);
style_axes(ax1); style_axes(ax2);
exportgraphics(fig, fullfile(figdir,'fig_simulink_vs_linear_baseF1.png'), 'Resolution', 180); close(fig);

fprintf('\n--- C1: Prony 辨识（Simulink F1, Pg 小扰动）---\n');
sig = S1.Y(1,:) - S1.Y(1,end); i0 = find(t >= 0.06,1);
sig = sig(i0:5:end); sig = sig - sig(end); Ts = log_ts*5;
[nb, den] = prony(sig, 10, 10);
rr = roots(den); pc = log(rr)/Ts;
cand = pc(imag(pc) > 1e-6 & abs(imag(pc))/(2*pi) < 100);
[~,ic] = min(abs(abs(imag(cand))/(2*pi) - 34.87)); ph = cand(ic);
R = mg_eigs(p, x0); idx = find(~R.isgauge & abs(R.freq - 34.87) < 1);
[~,im] = min(abs(real(R.lam(idx)) + 59.19)); if isempty(im), im = 1; end
it = idx(im);
Tid = table(abs(imag(ph))/(2*pi), -real(ph)/abs(ph), real(ph), ...
    R.freq(it), R.zeta(it), real(R.lam(it)), ...
    abs(abs(imag(ph))/(2*pi)-R.freq(it))/R.freq(it), abs(-real(ph)/abs(ph)-R.zeta(it)), ...
    'VariableNames', {'f_ident_Hz','zeta_ident','sigma_ident','f_eig_Hz','zeta_eig','sigma_eig','freq_rel_err','zeta_abs_err'});
writetable(Tid, fullfile(resdir,'identification_baseF1.csv'));
fprintf('Prony: f=%.3f Hz, zeta=%.4f, sigma=%.2f | eigen: f=%.3f Hz, zeta=%.4f, sigma=%.2f | err f=%.2f%%, zeta=%.4f\n', ...
    Tid.f_ident_Hz, Tid.zeta_ident, Tid.sigma_ident, Tid.f_eig_Hz, Tid.zeta_eig, Tid.sigma_eig, ...
    100*Tid.freq_rel_err, Tid.zeta_abs_err);

fprintf('\n================ B. base F0/F1/F2/F3 小扰动对照 ================\n');
variants = {'base_F0','base_version2_F0',0,0,0; 'base_F1','base_version2_F1',1,0,0; ...
            'base_F2','base_version2_F2',1,1,0; 'base_F3','base_version2_F3',1,1,1};
Tv = table(); Ystore = struct();
for k = 1:size(variants,1)
    tag = variants{k,1}; mdl = variants{k,2};
    pp = mg_default_params('base','eps_wh',variants{k,3},'eps_d',variants{k,4},'eps_dc',variants{k,5});
    [xp, wsp, infp] = mg_equilibrium(pp); pp = infp.p; up0 = infp.u0; up1 = up0; up1(1) = 1+dLoad;
    utp = timeseries([up0'; up0'; up1'], [0; tStep-1e-6; tStep]);
    if k == 2
        Sp = S1; pp_used = p; infp_used = info;
    else
        tic; Sp = mg_sim_run(mdl, pp, xp, utp, stopT, log_ts); toc
    end
    f_end = mean(Sp.Y(8,end-50:end));
    f0 = wsp/(2*pi);
    Pg_end = mean(Sp.Y(1,end-50:end))/1e3;
    dfpk = (max(Sp.Y(8,:))-min(Sp.Y(8,:)))*1e3;
    Tv = [Tv; table(string(tag), size(Sp.X,1), f0, f_end, (f_end-f0)*1e3, Pg_end, dfpk)]; %#ok<AGROW>
    Ystore.(tag) = Sp;
    fprintf('%s: N=%d f0=%.5f -> f_end=%.5f Hz (df=%+.3f mHz), Pg_end=%.3f kW, f peak-to-peak=%.3f mHz\n', ...
        tag, size(Sp.X,1), f0, f_end, (f_end-f0)*1e3, Pg_end, dfpk);
end
Tv.Properties.VariableNames = {'variant','N','f0_Hz','f_final_Hz','delta_f_mHz','Pg_final_kW','f_ptp_mHz'};
writetable(Tv, fullfile(resdir,'validation_F0_F3_base.csv'));
% 叠加图
fig = figure('Visible','off','Color','w','Position',[80 60 1000 760]);
ax1 = subplot(2,1,1); hold(ax1,'on'); box(ax1,'on');
str = {'-','--','-.',':'};
for k = 1:size(variants,1)
    tag = variants{k,1}; Sp = Ystore.(tag);
    f0 = Tv.f0_Hz(k);
    plot(ax1, Sp.t, (Sp.Y(8,:)-f0)*1e3, str{k}, 'LineWidth',1.1, 'DisplayName', strrep(tag,'_',' '));
end
xlabel(ax1,'t / s'); ylabel(ax1,'\Delta f_{bus} / mHz'); title(ax1,'(a) F0–F3 频率小扰动响应（同一 +0.2% 负荷导纳阶跃）');
legend(ax1,'Location','northeast'); grid(ax1,'on'); xlim(ax1,[0 stopT]);
ax2 = subplot(2,1,2); hold(ax2,'on'); box(ax2,'on');
for k = 1:size(variants,1)
    tag = variants{k,1}; Sp = Ystore.(tag);
    plot(ax2, Sp.t, (Sp.Y(1,:)-Sp.Y(1,1))/1e3, str{k}, 'LineWidth',1.1, 'DisplayName', strrep(tag,'_',' '));
end
xlabel(ax2,'t / s'); ylabel(ax2,'\Delta P_{g} / kW'); title(ax2,'(b) GFM 有功增量（各变体自身稳态为基准）');
legend(ax2,'Location','northeast'); grid(ax2,'on'); xlim(ax2,[0 stopT]);
style_axes(ax1); style_axes(ax2);
exportgraphics(fig, fullfile(figdir,'fig_F0_F3_base_step.png'), 'Resolution', 180); close(fig);

fprintf('\n================ C. base F1: PV 比例双向工况 EMT ================\n');
rhos = [0.2 0.5 1.0 1.2];
Tc = table(); Yc = struct(); linC = struct();
for k = 1:numel(rhos)
    rho = rhos(k);
    if abs(rho-0.5) < 1e-12
        Sq = S1; infq = info; pq = p; xq = x0; wq = ws;
    else
        pq0 = mg_default_params('base', 'Pp', rho*80e3);
        [xq, wq, infq] = mg_equilibrium(pq0); pq = infq.p;
        uq1 = infq.u0; uq1(1) = 1+dLoad;
        utq = timeseries([infq.u0'; infq.u0'; uq1'], [0; tStep-1e-6; tStep]);
        tic; Sq = mg_sim_run('base_version2_F1', pq, xq, utq, stopT, log_ts); toc
    end
    lq = mg_lin_model(pq, xq, infq.u0);
    Rq = mg_eigs(pq, xq);
    Pgq = infq.y0(1); Ppvq = infq.y0(4);
    Tc = [Tc; table(rho, Pgq/1e3, Ppvq/1e3, wq/(2*pi), Rq.alpha, mean(Sq.Y(8,end-50:end)), ...
        (mean(Sq.Y(8,end-50:end))-wq/(2*pi))*1e3)]; %#ok<AGROW>
    Yc.(sprintf('rho%d',round(100*rho))) = Sq;
    fprintf('rho=%.1f: Pg0=%8.2f kW, Ppv0=%7.2f kW, alpha=%8.3f, f0=%.4f -> f_end=%.4f Hz\n', ...
        rho, Pgq/1e3, Ppvq/1e3, Rq.alpha, wq/(2*pi), mean(Sq.Y(8,end-50:end)));
end
Tc.Properties.VariableNames = {'rho_PV','Pg0_kW','Ppv0_kW','f0_Hz','alpha_F1','f_final_Hz','delta_f_mHz'};
writetable(Tc, fullfile(resdir,'validation_PV_bidirectional_baseF1.csv'));
fig = figure('Visible','off','Color','w','Position',[80 60 1000 520]);
ax = axes; hold(ax,'on'); box(ax,'on');
leg = {};
for k = 1:numel(rhos)
    rho = rhos(k); Sq = Yc.(sprintf('rho%d',round(100*rho)));
    plot(ax, Sq.t, (Sq.Y(8,:)-Tc.f0_Hz(k))*1e3, 'LineWidth',1.1);
    leg{end+1} = sprintf('\\rho_{PV}=%.1f, P_{g}=%.1f kW', rho, Tc.Pg0_kW(k)); %#ok<AGROW>
end
xlabel(ax,'t / s'); ylabel(ax,'\Delta f_{bus} / mHz');
title(ax,'base F1：PV 比例扫描（储能放电 → 浮充/充电）小扰动 EMT');
legend(ax, leg, 'Location','northeast'); grid(ax,'on'); xlim(ax,[0 stopT]);
style_axes(ax);
exportgraphics(fig, fullfile(figdir,'fig_PV_bidirectional_baseF1.png'), 'Resolution', 180); close(fig);

fprintf('\n================ D. 扩展 F1/F2 Simulink 验证 ================\n');
Te = table();
for k = 1:2
    pp = mg_default_params('extension','eps_d',k-1);
    [xp, wsp, infp] = mg_equilibrium(pp); pp = infp.p; up0 = infp.u0;
    up1 = up0; up1(1) = 1+dLoad;
    utp = timeseries([up0'; up0'; up1'], [0; tStep-1e-6; tStep]);
    mdl = sprintf('extension_2gfm_3gfl_F%d', k);
    tic; Sp = mg_sim_run(mdl, pp, xp, utp, stopT, log_ts); toc
    drift = max(abs(Sp.X(:,1) - xp));
    % 与线性化 F1 模型比较（只在 F1 上做严格对比）
    if k == 1
        lin_e = mg_lin_model(pp, xp, up0);
        syse = ss(lin_e.A, lin_e.B, lin_e.C, lin_e.D);
        due = zeros(numel(t), numel(up0)); due(t >= tStep,1) = dLoad;
        [yle, ~, xle] = lsim(syse, due, t); yle = yle.'; xle = xle.';
        dySe = Sp.Y - infp.y0; maske = t >= tStep;
        rel_e = norm(dySe(:,maske) - yle(:,maske),'fro')/norm(dySe(:,maske),'fro');
        xrel_e = norm((Sp.X(:,maske)-xp) - xle(:,maske),'fro')/norm(Sp.X(:,maske)-xp,'fro');
        fprintf('扩展 F1 vs 线性化: all-y rel=%.4g, state rel=%.4g\n', rel_e, xrel_e);
    else
        rel_e = NaN; xrel_e = NaN;
    end
    Te = [Te; table(string(sprintf('ext_F%d',k)), size(Sp.X,1), infp.y0(19), mean(Sp.Y(19,end-50:end)), ...
        (mean(Sp.Y(19,end-50:end))-infp.y0(19))*1e3, rel_e, xrel_e, drift)]; %#ok<AGROW>
    if k == 1, Se1 = Sp; elseif k == 2, Se2 = Sp; end
    fprintf('扩展 F%d: N=%d, f0=%.5f, f_end(Bus1)=%.5f Hz, drift=%.3g\n', k, size(Sp.X,1), ...
        infp.y0(19), mean(Sp.Y(19,end-50:end)), drift);
end
Te.Properties.VariableNames = {'variant','N','f0_Hz','f_bus1_final_Hz','delta_f_mHz','sim_vs_lin_y_relF','sim_vs_lin_x_relF','x_drift_end'};
writetable(Te, fullfile(resdir,'validation_extension.csv'));
% 扩展 F1/F2 对照图（GFM 总有功、母线1频率）
fig = figure('Visible','off','Color','w','Position',[80 60 1000 740]);
ax1 = subplot(2,1,1); hold(ax1,'on'); box(ax1,'on');
plot(ax1, Se1.t, (Se1.Y(1,:)+Se1.Y(2,:)-(Se1.Y(1,1)+Se1.Y(2,1)))/1e3, 'LineWidth',1.1, 'DisplayName','扩展 F1');
plot(ax1, Se2.t, (Se2.Y(1,:)+Se2.Y(2,:)-(Se2.Y(1,1)+Se2.Y(2,1)))/1e3, '--', 'LineWidth',1.1, 'DisplayName','扩展 F2');
xlabel(ax1,'t / s'); ylabel(ax1,'\Delta(P_{g1}+P_{g2}) / kW'); title(ax1,'(a) 两台 GFM 总有功小扰动响应');
legend(ax1,'Location','northeast'); grid(ax1,'on'); xlim(ax1,[0 stopT]);
ax2 = subplot(2,1,2); hold(ax2,'on'); box(ax2,'on');
i_fb1 = 3*2 + 3*3 + 3; % 2 GFMs + 3 GFLs (P,Q,w) + buses? 这里直接用 y 长度推算
% y = [Pg(2);Qg(2);wg(2);Ppv(3);Qpv(3);wpl(3);Vbus(3);fbus(3);Prl(3);Qrl(3)]
i_fb1 = 2+2+2+3+3+3+3+1;
plot(ax2, Se1.t, (Se1.Y(i_fb1,:)-mean(Se1.Y(i_fb1,1:50)))*1e3, 'LineWidth',1.1, 'DisplayName','扩展 F1');
plot(ax2, Se2.t, (Se2.Y(i_fb1,:)-mean(Se2.Y(i_fb1,1:50)))*1e3, '--', 'LineWidth',1.1, 'DisplayName','扩展 F2');
xlabel(ax2,'t / s'); ylabel(ax2,'\Delta f_{bus1} / mHz'); title(ax2,'(b) 母线 1 频率小扰动响应');
legend(ax2,'Location','northeast'); grid(ax2,'on'); xlim(ax2,[0 stopT]);
style_axes(ax1); style_axes(ax2);
exportgraphics(fig, fullfile(figdir,'fig_extension_F1_F2_step.png'), 'Resolution', 180); close(fig);
save(fullfile(resdir,'simulink_validation_data.mat'),'Tv','Tc','Te','Tid','metrics','-v7.3');
fprintf('simulink validation done.\n');
end

function style_axes(ax)
set(ax,'Color','w','XColor','k','YColor','k','GridColor',[0.75 0.75 0.75], ...
    'GridAlpha',0.6,'FontName','Microsoft YaHei','FontSize',9);
ax.Title.Color = 'k'; ax.XLabel.Color = 'k'; ax.YLabel.Color = 'k';
end
