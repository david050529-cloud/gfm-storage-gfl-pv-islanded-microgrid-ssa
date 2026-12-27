function run_sensitivity_extra()
%RUN_SENSITIVITY_EXTRA  P6 扩展扫描：CPL、线路阻抗、虚拟阻抗、数字延时、电感解耦开关、PV×CPL 二维。
here = fileparts(mfilename('fullpath'));
resdir = fullfile(here,'results'); figdir = fullfile(here,'figures');

%% -------------------- 1. CPL 比例扫描 --------------------
fprintf('\n[1] CPL ratio sweep...\n');
lams = 0:0.05:1;
rowsC = {};
for kind = {'base','extension'}
    for lam = lams
        if strcmp(kind{1},'base')
            pp = mg_default_params('base','lambda',lam);
        else
            pp = mg_default_params('extension','lambda',lam*ones(3,1));
        end
        rr = mg_probe(pp,false,0);
        if ~rr.ok
            rowsC(end+1,:) = {string(kind{1}),lam,NaN,NaN,NaN,NaN,NaN}; %#ok<AGROW>
            continue;
        end
        [zm,fzm] = lowstats(rr.R);
        rowsC(end+1,:) = {string(kind{1}),lam,rr.R.N,rr.alpha,zm,fzm,rr.npos}; %#ok<AGROW>
        if mod(round(lam*100),10)==0
            fprintf('  %-9s lam=%.2f N=%d alpha=%8.3f zmin_low=%.4f@%.2fHz npos=%d\n', ...
                kind{1},lam,rr.R.N,rr.alpha,zm,fzm,rr.npos);
        end
    end
end
Tc = cell2table(rowsC,'VariableNames',{'kind','lambda_CPL','N','alpha','zeta_min_low','freq_low_Hz','npos'});
writetable(Tc, fullfile(resdir,'sweep_cpl_ratio.csv'));

fig = figure('Visible','off','Color','w','Position',[80 60 1000 700]);
ax1 = subplot(2,1,1); hold(ax1,'on'); box(ax1,'on');
ax2 = subplot(2,1,2); hold(ax2,'on'); box(ax2,'on');
for kind = {'base','extension'}
    ix = Tc.kind == string(kind{1});
    plot(ax1, Tc.lambda_CPL(ix), Tc.alpha(ix), '-o','LineWidth',1.1,'MarkerSize',4,'DisplayName',kind{1});
    plot(ax2, Tc.lambda_CPL(ix), Tc.zeta_min_low(ix), '-o','LineWidth',1.1,'MarkerSize',4,'DisplayName',kind{1});
end
xlabel(ax1,'\lambda_{CPL}'); ylabel(ax1,'\alpha [1/s]'); title(ax1,'(a) 谱横坐标 vs CPL 比例（τ_L=5 ms）'); grid(ax1,'on'); legend(ax1,'Location','best');
xlabel(ax2,'\lambda_{CPL}'); ylabel(ax2,'\zeta_{min,low}'); title(ax2,'(b) 低频最小阻尼 vs CPL 比例（无新失稳边界，但高占比阻尼下降）'); grid(ax2,'on'); legend(ax2,'Location','best');
style_axes(ax1); style_axes(ax2);
exportgraphics(fig, fullfile(figdir,'fig_cpl_ratio_sweep.png'), 'Resolution', 180); close(fig);

%% -------------------- 2. PV × CPL 二维（base F1） --------------------
fprintf('\n[2] PV x CPL 2D sweep (base F1)...\n');
rhos2 = [0.4 0.6 0.8 1.0 1.2];
lams2 = [0 0.25 0.5 0.75 0.9 1.0];
A2 = nan(numel(lams2), numel(rhos2)); Z2 = A2; Np2 = A2; rows2 = {};
for i = 1:numel(lams2)
    for j = 1:numel(rhos2)
        pp = mg_default_params('base','lambda',lams2(i),'Pp',rhos2(j)*80e3);
        rr = mg_probe(pp,false,0);
        if ~rr.ok, continue; end
        [zm,fzm] = lowstats(rr.R);
        A2(i,j) = rr.alpha; Z2(i,j) = zm; Np2(i,j) = rr.npos;
        rows2(end+1,:) = {lams2(i), rhos2(j), rr.alpha, zm, fzm, rr.npos}; %#ok<AGROW>
    end
end
T2 = cell2table(rows2,'VariableNames',{'lambda_CPL','rho_PV','alpha','zeta_min_low','freq_low_Hz','npos'});
writetable(T2, fullfile(resdir,'sweep_pv_cpl_2d.csv'));
fprintf('  2D alpha max=%.3f (all stable? %d), zeta_min_low range [%.3f %.3f]\n', max(A2(:)), all(Np2(:)==0), min(Z2(:)), max(Z2(:)));
fig = figure('Visible','off','Color','w','Position',[80 60 860 620]);
imagesc(rhos2, lams2, Z2); axis xy; colorbar; colormap(parula);
xlabel('\rho_{PV}'); ylabel('\lambda_{CPL}'); title('base F1: PV×CPL 二维谱上的低频最小阻尼 \zeta_{min,low}');
set(gca,'Color','w','XColor','k','YColor','k','FontName','Microsoft YaHei','FontSize',9);
exportgraphics(fig, fullfile(figdir,'fig_pv_cpl_2d_heatmap.png'), 'Resolution', 180); close(fig);

%% -------------------- 3. 线路阻抗与 R/X 扫描（扩展 F1） --------------------
fprintf('\n[3] Line impedance / R-X sweep (extension F1)...\n');
rowsL = {};
ks = [0.1 0.15 0.2 0.3 0.5 0.75 1 1.25 1.5 1.75 2 2.5 3 4 5 6 8];
for k = ks
    pp = mg_default_params('extension','Rline',[0.05;0.08]*k,'Lline',[0.4e-3;0.6e-3]*k);
    rr = mg_probe(pp,false,0);
    if ~rr.ok, continue; end
    [zm,fzm] = lowstats(rr.R);
    rowsL(end+1,:) = {string('Z_scale'),k,rr.alpha,zm,fzm,rr.ws/(2*pi),rr.npos}; %#ok<AGROW>
    fprintf('  k=%.2f alpha=%8.3f zmin_low=%.4f@%.2fHz npos=%d\n',k,rr.alpha,zm,fzm,rr.npos);
end
rk = [0.1 0.2 0.35 0.5 0.75 1 1.5 2 3 5 8 12];
for k = rk
    pp = mg_default_params('extension','Rline',[0.05;0.08]*k,'Lline',[0.4e-3;0.6e-3]);
    rr = mg_probe(pp,false,0);
    if ~rr.ok, continue; end
    [zm,fzm] = lowstats(rr.R);
    rowsL(end+1,:) = {string('R_scale'),k,rr.alpha,zm,fzm,rr.ws/(2*pi),rr.npos}; %#ok<AGROW>
    fprintf('  Rscale=%.2f alpha=%8.3f zmin_low=%.4f@%.2fHz npos=%d\n',k,rr.alpha,zm,fzm,rr.npos);
end
Tl = cell2table(rowsL,'VariableNames',{'sweepType','scale','alpha','zeta_min_low','freq_low_Hz','f0_Hz','npos'});
writetable(Tl, fullfile(resdir,'sweep_line_impedance.csv'));
fig = figure('Visible','off','Color','w','Position',[80 60 1000 700]);
ax1 = subplot(2,1,1); hold(ax1,'on'); box(ax1,'on');
ax2 = subplot(2,1,2); hold(ax2,'on'); box(ax2,'on');
for st = {'Z_scale','R_scale'}
    ix = Tl.sweepType == string(st{1});
    plot(ax1, Tl.scale(ix), Tl.alpha(ix), '-o','LineWidth',1.1,'MarkerSize',4,'DisplayName',st{1});
    plot(ax2, Tl.scale(ix), Tl.zeta_min_low(ix), '-o','LineWidth',1.1,'MarkerSize',4,'DisplayName',st{1});
end
xline(ax1, 1, '--', 'Color',[0.5 0.5 0.5]); xline(ax2, 1, '--', 'Color',[0.5 0.5 0.5]);
xlabel(ax1,'阻抗缩放系数 (Z\_scale: R,L 同乘; R\_scale: 仅 R)'); ylabel(ax1,'\alpha [1/s]');
title(ax1,'(a) 扩展 F1 线路阻抗/RX 比扫描'); grid(ax1,'on'); legend(ax1,'Location','best');
xlabel(ax2,'阻抗缩放系数'); ylabel(ax2,'\zeta_{min,low}'); title(ax2,'(b) 低频最小阻尼');
grid(ax2,'on'); legend(ax2,'Location','best');
style_axes(ax1); style_axes(ax2);
exportgraphics(fig, fullfile(figdir,'fig_line_impedance_sweep.png'), 'Resolution', 180); close(fig);

%% -------------------- 4. 虚拟阻抗 Lv / Rv 扫描（base F1） --------------------
fprintf('\n[4] Virtual impedance sweep (base F1)...\n');
rowsV = {};
Lvs = [0 0.05 0.1 0.2 0.4 0.6 0.8 1.2 1.6 2.4];
for Lv = Lvs
    pp = mg_default_params('base','Lv',Lv*1e-3);
    rr = mg_probe(pp,false,0);
    if ~rr.ok, continue; end
    [zm,fzm] = lowstats(rr.R);
    rowsV(end+1,:) = {string('Lv_mH'),Lv,rr.alpha,zm,fzm,rr.ws/(2*pi),rr.npos}; %#ok<AGROW>
end
Rvs = [0 0.005 0.01 0.02 0.05 0.1 0.2 0.35 0.5 0.8];
for Rv = Rvs
    pp = mg_default_params('base','Rv',Rv);
    rr = mg_probe(pp,false,0);
    if ~rr.ok, continue; end
    [zm,fzm] = lowstats(rr.R);
    rowsV(end+1,:) = {string('Rv_Ohm'),Rv,rr.alpha,zm,fzm,rr.ws/(2*pi),rr.npos}; %#ok<AGROW>
end
Tv = cell2table(rowsV,'VariableNames',{'sweepType','value','alpha','zeta_min_low','freq_low_Hz','f0_Hz','npos'});
writetable(Tv, fullfile(resdir,'sweep_virtual_impedance.csv'));
fig = figure('Visible','off','Color','w','Position',[80 60 1000 700]);
ax1 = subplot(2,1,1); hold(ax1,'on'); box(ax1,'on');
ax2 = subplot(2,1,2); hold(ax2,'on'); box(ax2,'on');
ix = Tv.sweepType == "Lv_mH";
plot(ax1, Tv.value(ix), Tv.zeta_min_low(ix), '-o','LineWidth',1.1,'MarkerSize',4);
plot(ax2, Tv.value(ix), (Tv.f0_Hz(ix)-50)*1e3, '-o','LineWidth',1.1,'MarkerSize',4);
xlabel(ax1,'虚拟电感 L_v / mH  (R_v=0.01\Omega)'); ylabel(ax1,'\zeta_{min,low}'); title(ax1,'(a) 虚拟电感增大 → 低频最小阻尼上升'); grid(ax1,'on');
xlabel(ax2,'虚拟电感 L_v / mH'); ylabel(ax2,'\Delta f_0 / mHz'); title(ax2,'(b) 稳态频率偏移'); grid(ax2,'on');
style_axes(ax1); style_axes(ax2);
exportgraphics(fig, fullfile(figdir,'fig_virtual_impedance_Lv.png'), 'Resolution', 180); close(fig);

%% -------------------- 5. 数字延时 Td 扫描 --------------------
fprintf('\n[5] Digital delay Td sweep (F2)...\n');
Tds = [10 25 50 75 100 125 150 200 250 300 400 500 600 750 1000];
rowsD = {};
for kind = {'base','extension'}
    for Td = Tds
        pp = mg_default_params(kind{1},'eps_d',1,'Td',Td*1e-6);
        rr = mg_probe(pp,false,0);
        if ~rr.ok
            rowsD(end+1,:) = {string(kind{1}),Td,NaN,NaN,NaN,NaN,NaN,NaN}; %#ok<AGROW>
            continue;
        end
        [zm,fzm] = lowstats(rr.R);
        [za,ia] = min(rr.R.zeta(~rr.R.isgauge & abs(imag(rr.R.lam))>1e-9));
        rowsD(end+1,:) = {string(kind{1}),Td,rr.alpha,zm,fzm,za,rr.zeta_min_freq,rr.npos}; %#ok<AGROW>
        if any(Td==[10 150 300 500 1000])
            fprintf('  %-9s Td=%4d us alpha=%8.3f zmin_low=%.4f@%.2fHz zmin_all=%.4f@%.1fHz npos=%d\n', ...
                kind{1},Td,rr.alpha,zm,fzm,za,rr.zeta_min_freq,rr.npos);
        end
    end
end
Tdly = cell2table(rowsD,'VariableNames',{'kind','Td_us','alpha','zeta_min_low','freq_low_Hz','zeta_min_all','freq_min_all_Hz','npos'});
writetable(Tdly, fullfile(resdir,'sweep_delay_Td.csv'));
fig = figure('Visible','off','Color','w','Position',[80 60 1000 700]);
ax1 = subplot(2,1,1); hold(ax1,'on'); box(ax1,'on');
ax2 = subplot(2,1,2); hold(ax2,'on'); box(ax2,'on');
for kind = {'base','extension'}
    ix = Tdly.kind == string(kind{1});
    plot(ax1, Tdly.Td_us(ix), Tdly.zeta_min_low(ix), '-o','LineWidth',1.1,'MarkerSize',4,'DisplayName',kind{1});
    plot(ax2, Tdly.Td_us(ix), Tdly.zeta_min_all(ix), '-o','LineWidth',1.1,'MarkerSize',4,'DisplayName',kind{1});
end
xline(ax1, 150, '--', 'Color',[0.5 0.5 0.5]); xline(ax2, 150, '--', 'Color',[0.5 0.5 0.5]);
xlabel(ax1,'一阶 Padé 总延时 T_d / \mus'); ylabel(ax1,'\zeta_{min,low}'); title(ax1,'(a) 低频段最小阻尼 vs T_d'); grid(ax1,'on'); legend(ax1,'Location','best');
xlabel(ax2,'T_d / \mus'); ylabel(ax2,'\zeta_{min,all}'); title(ax2,'(b) 全部振荡模态最小阻尼（含 LCL 谐振）'); grid(ax2,'on'); legend(ax2,'Location','best');
style_axes(ax1); style_axes(ax2);
exportgraphics(fig, fullfile(figdir,'fig_delay_Td_sweep.png'), 'Resolution', 180); close(fig);

%% -------------------- 6. 电感交叉解耦开关对照 --------------------
fprintf('\n[6] Inductor decoupling switch...\n');
rowsG = {};
for kind = {'base','extension'}
    for epsd = [0 1]
        for gdec = [0 1]
            pp = mg_default_params(kind{1},'eps_d',epsd,'gamma_dec',gdec);
            rr = mg_probe(pp,false,0);
            if ~rr.ok
                rowsG(end+1,:) = {string(kind{1}),epsd,gdec,NaN,NaN,NaN,NaN}; %#ok<AGROW>
                continue;
            end
            [zm,fzm] = lowstats(rr.R);
            rowsG(end+1,:) = {string(kind{1}),epsd,gdec,rr.alpha,zm,fzm,rr.npos}; %#ok<AGROW>
            fprintf('  %-9s F%d gamma_dec=%d: alpha=%9.3f zmin_low=%.4f@%.2fHz npos=%d\n', ...
                kind{1},1+epsd,gdec,rr.alpha,zm,fzm,rr.npos);
        end
    end
end
Tg = cell2table(rowsG,'VariableNames',{'kind','eps_d','gamma_dec','alpha','zeta_min_low','freq_low_Hz','npos'});
writetable(Tg, fullfile(resdir,'gamma_decoupling_effect.csv'));
fprintf('sensitivity extra done.\n');
end

function [zm, fzm] = lowstats(R)
idx = find(~R.isgauge & R.freq > 0.2 & R.freq < 500);
if isempty(idx), zm = NaN; fzm = NaN; return; end
[zm, iz] = min(R.zeta(idx));
fzm = R.freq(idx(iz));
end

function style_axes(ax)
set(ax,'Color','w','XColor','k','YColor','k','GridColor',[0.75 0.75 0.75], ...
    'GridAlpha',0.6,'FontName','Microsoft YaHei','FontSize',9);
ax.Title.Color = 'k'; ax.XLabel.Color = 'k'; ax.YLabel.Color = 'k';
end
