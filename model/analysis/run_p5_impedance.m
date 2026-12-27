function run_p5_impedance()
%RUN_P5_IMPEDANCE  P5：频率–电流修正孤岛阻抗、Y_w、增广 GNC、传统法对照、解耦适用域。
here = fileparts(mfilename('fullpath'));
resdir = fullfile(here,'results'); figdir = fullfile(here,'figures');
if ~isfolder(resdir), mkdir(resdir); end
if ~isfolder(figdir), mkdir(figdir); end

rowsBand = {}; rowsVal = {}; rowsFreq = {};
fprintf('\n================ P5: 端口 Y_w / 修正阻抗 / GNC ================\n');
S_base = [];
for c = 1:2
    if c==1, kind='base'; else, kind='extension'; end
    p = mg_default_params(kind); [x0,ws,info] = mg_equilibrium(p); p = info.p;
    tic; S = mg_p5_build(p,x0,info.u0); toc
    R = mg_eigs(p,x0); lf = R.lam(~R.isgauge);
    lc = eig(S.A_corr); lt = eig(S.A_trad);
    corr_dist = max(min(abs(lc(:)-lf(:).'),[],2));
    [Wc,~] = mg_p5_winding(S,'corr'); [Wt,~] = mg_p5_winding(S,'trad');
    rowsVal(end+1,:) = {string(kind), S.dim.N, S.dim.ns, numel(S.gfl), corr_dist, Wc, Wt, ...
        R.alpha, max(real(lt)), max(real(lc)), S.check.input_map_err, info.residual_inf};
    fprintf('%-9s N=%d ns=%d corr-vs-full maxdist=%.2e Wcorr=%.2f Wtrad=%.2f | alpha full=%.3f trad=%.3f corr=%.3f\n', ...
        kind, S.dim.N, S.dim.ns, corr_dist, Wc, Wt, R.alpha, max(real(lt)), max(real(lc)));

    bands = {'low_lt20Hz',0,20; 'mid_20_200Hz',20,200; 'high_gt200Hz',200,inf};
    for b = 1:size(bands,1)
        [fe,ze,rl] = mg_p5_eigerr(lf, lt, bands{b,2}, bands{b,3}, 0.95);
        ok = ~isnan(ze);
        rowsBand(end+1,:) = {string(kind), string(bands{b,1}), numel(fe), ...
            max(fe,[],'omitnan'), median(fe,'omitnan'), ...
            max(ze,[],'omitnan'), median(ze,'omitnan'), max(rl,[],'omitnan'), median(rl,'omitnan'), ...
            sum(~ok)};
        fprintf('   band %-14s n=%2d freqErr max=%.3g med=%.3g | zetaErr max=%.3g | |dlam|/|lam| max=%.3g (real-match %d)\n', ...
            bands{b,1}, numel(fe), max(fe,[],'omitnan'), median(fe,'omitnan'), max(ze,[],'omitnan'), max(rl,[],'omitnan'), sum(~ok));
    end

    % 频率响应数据（第一台 GFL 的 Y_w 以及源阻抗/灵敏度函数）
    w = logspace(-1, 5, 260);
    magYw_d = zeros(size(w)); magYw_q = magYw_d; angYw_d = magYw_d; angYw_q = magYw_d;
    magYv11 = magYw_d; magZ11 = magYw_d; magH = magYw_d;
    for k = 1:numel(w)
        T = mg_p5_tf(S, 1i*w(k));
        magYw_d(k) = abs(T.Yw(1)); magYw_q(k) = abs(T.Yw(2));
        angYw_d(k) = angle(T.Yw(1))*180/pi; angYw_q(k) = angle(T.Yw(2))*180/pi;
        magYv11(k) = abs(T.Yv(1,1)); magZ11(k) = abs(T.Z(1,1)); magH(k) = abs(T.H(1));
        rowsFreq(end+1,:) = {string(kind), w(k), w(k)/(2*pi), magYw_d(k), angYw_d(k), magYw_q(k), angYw_q(k), ...
            magYv11(k), magZ11(k), magH(k)}; %#ok<AGROW>
    end
    % 图：Y_w 频率响应
    fig = figure('Visible','off','Color','w','Position',[80 60 1000 700]);
    ax1 = subplot(2,1,1); semilogx(ax1, w, 20*log10(magYw_d), '-', 'LineWidth',1.2); hold(ax1,'on');
    semilogx(ax1, w, 20*log10(magYw_q), '--', 'LineWidth',1.2);
    semilogx(ax1, w, 20*log10(magYv11), ':', 'LineWidth',1.5);
    ylabel(ax1,'幅值 / dB (A/V 或 A/(rad/s))'); title(ax1, sprintf('%s：第一台 GFL 的 Y_\\omega 与 Y_v(1,1) 幅频', kind));
    legend(ax1, '|Y_\omega,d|','|Y_\omega,q|','|Y_v,dd|','Location','best'); grid(ax1,'on');
    ax2 = subplot(2,1,2); semilogx(ax2, w, angYw_d, '-', 'LineWidth',1.2); hold(ax2,'on');
    semilogx(ax2, w, angYw_q, '--', 'LineWidth',1.2);
    xlabel(ax2,'\omega / (rad/s)'); ylabel(ax2,'相角 / deg'); title(ax2,'Y_\omega 相频'); grid(ax2,'on');
    legend(ax2,'\angle Y_\omega,d','\angle Y_\omega,q','Location','best');
    style_axes(ax1); style_axes(ax2);
    exportgraphics(fig, fullfile(figdir, sprintf('fig_p5_yomega_%s.png',kind)), 'Resolution', 180); close(fig);

    if c==1, S_base = S; end
    % save model for possible external inspection
    save(fullfile(resdir, sprintf('p5_components_%s.mat',kind)), 'S');
end
Tv = cell2table(rowsVal,'VariableNames',{'model','N','ns_source','n_GFL','corr_vs_full_maxdist','winding_corr','winding_trad','alpha_full','alpha_trad','alpha_corr','input_map_err','eq_residual'});
writetable(Tv, fullfile(resdir,'p5_validation.csv'));
Tb = cell2table(rowsBand,'VariableNames',{'model','band','n_modes','freq_rel_err_max','freq_rel_err_median','zeta_abs_err_max','zeta_abs_err_median','lam_rel_err_max','lam_rel_err_median','real_matched_modes'});
writetable(Tb, fullfile(resdir,'p5_eigen_error_bands.csv'));
Tf = cell2table(rowsFreq,'VariableNames',{'model','omega_rad_s','freq_Hz','abs_Yw_d','angle_Yw_d_deg','abs_Yw_q','angle_Yw_q_deg','abs_Yv_dd','abs_Zs_dd','abs_Hs'});
writetable(Tf, fullfile(resdir,'p5_frequency_response.csv'));

% ---------- 广义 Nyquist（基准：稳定工况 vs PLL=300Hz 不稳定工况）----------
p = mg_default_params('base'); [x0,ws,info] = mg_equilibrium(p); p = info.p;
Sgood = mg_p5_build(p,x0,info.u0);
p2 = mg_default_params('base'); sc = 300/12; p2.Kp_pll = p2.Kp_pll0*sc; p2.Ki_pll = p2.Ki_pll0*sc^2;
[x2,w2,inf2] = mg_equilibrium(p2); Sbad = mg_p5_build(inf2.p,x2,inf2.u0);
wq = logspace(-2,5,1500);
Egood = gnyq_sweep(Sgood,wq); Ebad = gnyq_sweep(Sbad,wq);
fig = figure('Visible','off','Color','w','Position',[80 60 1100 520]);
ax1 = subplot(1,2,1); plot_loci(ax1, Egood); title(ax1, '基准（稳定）：W_{corr}=0');
ax2 = subplot(1,2,2); plot_loci(ax2, Ebad); title(ax2, sprintf('PLL=300 Hz（不稳定）：W_{corr}=-2'));
style_axes(ax1); style_axes(ax2);
exportgraphics(fig, fullfile(figdir,'fig_p5_gnyquist_base.png'), 'Resolution', 180); close(fig);
% 保存 GNC 数据
save(fullfile(resdir,'p5_gnyquist_data.mat'),'Egood','Ebad','wq');

% ---------- 临界边界对照：全阶 vs 传统 vs 修正 ----------
rowsBnd = {};
% PLL 上边界（base F1）
for kk = {'base','extension'}
    kind = kk{1};
    if strcmp(kind,'base'), flo=200; fhi=300; else, flo=100; fhi=160; end
    [~,~] = deal(0);
    fullc = nan;
    if strcmp(kind,'base'), fullc = 275.394832251522; else, fullc = 139.324191114615; end
    fc_trad = bisect_pll_trad(kind, flo, fhi);
    rowsBnd(end+1,:) = {string(sprintf('PLL_upper_%s_F1',kind)), string('fpll_Hz'), fullc, fc_trad, ...
        (fc_trad-fullc)/fullc, fullc}; %#ok<AGROW>
    fprintf('PLL upper boundary %-9s: full/corr=%.4f Hz, trad=%.4f Hz, rel diff=%.3f%%\n', ...
        kind, fullc, fc_trad, 100*(fc_trad-fullc)/fullc);
end
% GFM 占比下边界（扩展）：全阶已知 0.1516266；传统法另求
Sg_trad = bisect_sg_trad(0.5e3, 2.0e3);
eta_trad = 2*Sg_trad/(2*Sg_trad+3*60e3);
Sg_full = 16.0853652204331e3; eta_full = 2*Sg_full/(2*Sg_full+180e3);
rowsBnd(end+1,:) = {string('GFM_share_lower_extension'), string('eta_GFM'), eta_full, eta_trad, ...
    (eta_trad-eta_full)/eta_full, eta_full}; %#ok<AGROW>
fprintf('GFM share lower boundary extension: full/corr eta=%.5f (Sg=%.3f kVA), trad eta=%.5f (Sg=%.3f kVA)\n', ...
    eta_full, Sg_full/1e3, eta_trad, Sg_trad/1e3);
Tbn = cell2table(rowsBnd,'VariableNames',{'scenario','quantity','critical_full_corrected','critical_traditional','rel_err_trad','critical_corrected'});
writetable(Tbn, fullfile(resdir,'p5_boundary_comparison.csv'));

% ---------- 解耦适用域：扩展模型 η_GFM × 线路阻抗缩放（模态耦合指标 rho） ----------
fprintf('\nP5 decoupling applicability domain (extension: Sg x line-scale, modal coupling index rho)...\n');
SgList = [12 14 16 18 20 25 30 40 60 100 200 500]*1e3;
kList  = [0.5 0.75 1 1.5 2 3];
nS = numel(SgList); nK = numel(kList);
RhoPLL = nan(nS,nK); RhoGFM = RhoPLL; RhoAll = RhoPLL; ValidPLL = false(nS,nK); ValidGFM = false(nS,nK);
rowsMap = {}; rho_tol = 0.10;
for i = 1:nS
    for j = 1:nK
        pp = mg_default_params('extension','Rline',[0.05;0.08]*kList(j),'Lline',[0.4e-3;0.6e-3]*kList(j));
        pp = set_sg_ext(pp, SgList(i));
        rr = mg_probe(pp,false,0);
        if ~rr.ok, continue; end
        R = rr.R; L = mg_layout(rr.p); rho = mg_coupling_index(R, rr.p);
        f = R.freq; z = R.zeta;
        sel = find(~R.isgauge & imag(R.lam)>1e-9 & f>0.5 & f<60 & z<0.9);
        gflidx = rr.p.m*L.Lg + (1:rr.p.n*L.Lp);
        gflshare = sum(R.pf(gflidx,:),1).';
        isPLL = gflshare > 0.5;  isGFM = ~isPLL;
        rP = max(rho(sel(isPLL(sel))));  if isempty(rP), rP = 0; end
        rG = max(rho(sel(isGFM(sel))));  if isempty(rG), rG = 0; end
        rA = max(rho(sel));              if isempty(rA), rA = 0; end
        RhoPLL(i,j)=rP; RhoGFM(i,j)=rG; RhoAll(i,j)=rA;
        ValidPLL(i,j) = rP < rho_tol; ValidGFM(i,j) = rG < rho_tol;
        eta = 2*SgList(i)/(2*SgList(i)+3*60e3);
        rowsMap(end+1,:) = {SgList(i)/1e3, eta, kList(j), rr.alpha, rP, rG, rA, ...
            numel(sel), numel(sel(isPLL(sel))), numel(sel(isGFM(sel))), ValidPLL(i,j), ValidGFM(i,j)}; %#ok<AGROW>
    end
    fprintf('  Sg=%6.1f kVA done (PLL-valid %d/%d, GFM-valid %d/%d)\n', SgList(i)/1e3, sum(ValidPLL(i,:)), nK, sum(ValidGFM(i,:)), nK);
end
Tm = cell2table(rowsMap,'VariableNames',{'Sg_kVA','eta_GFM','line_scale','alpha_full','max_rho_GFLlocal','max_rho_GFMclass','max_rho_all','n_weak_modes','n_GFLlocal','n_GFMclass','valid_GFLlocal','valid_GFMclass'});
writetable(Tm, fullfile(resdir,'p5_decoupling_domain.csv'));
fprintf('  rho tol=%.2f; default (Sg=100,k=1): max_rho_GFLlocal=%.3f, max_rho_GFMclass=%.3f\n', ...
    rho_tol, RhoPLL(SgList==100e3,kList==1), RhoGFM(SgList==100e3,kList==1));

fig = figure('Visible','off','Color','w','Position',[80 60 1100 460]);
ax1 = subplot(1,2,1);
imagesc(kList, SgList/1e3, RhoPLL); axis xy; colorbar; colormap(ax1, parula);
xlabel('线路阻抗缩放 k'); ylabel('S_g / kVA'); title(sprintf('(a) GFL 本地 PLL 类模态 max \\rho（阈值 %.2f）',rho_tol));
set(ax1,'Color','w','XColor','k','YColor','k','FontName','Microsoft YaHei');
ax2 = subplot(1,2,2);
imagesc(kList, SgList/1e3, RhoGFM); axis xy; colorbar; colormap(ax2, parula);
xlabel('线路阻抗缩放 k'); ylabel('S_g / kVA'); title('(b) GFM 控制类模态 max \rho');
set(ax2,'Color','w','XColor','k','YColor','k','FontName','Microsoft YaHei');
exportgraphics(fig, fullfile(figdir,'fig_p5_decoupling_domain.png'), 'Resolution', 180); close(fig);

fprintf('P5 done.\n');
end

% ======================= 局部函数 =======================
function Efull = gnyq_sweep(S, w)
n2 = 2*numel(S.gfl);
E = zeros(numel(w), n2); prev = [];
for k = 1:numel(w)
    T = mg_p5_tf(S, 1i*w(k)); v = eig(T.Lcorr).';
    if ~isempty(prev) && n2 == 2
        if abs(v(1)-prev(1))+abs(v(2)-prev(2)) > abs(v(2)-prev(1))+abs(v(1)-prev(2))
            v = v([2 1]);
        end
    end
    E(k,:) = v; prev = v;
end
% 负频率为共轭：从 -w_end 到 -w_min 再到 +w_min..+w_end
Efull = [conj(flipud(E)); E];
end

function plot_loci(ax, Efull)
hold(ax,'on'); box(ax,'on');
for br = 1:size(Efull,2)
    plot(ax, real(Efull(:,br)), imag(Efull(:,br)), 'LineWidth', 1.0);
end
plot(ax, 1, 0, 'k+', 'MarkerSize', 12, 'LineWidth', 1.3);
grid(ax,'on'); xlabel(ax,'Re\{\lambda(L_{corr})\}'); ylabel(ax,'Im\{\lambda(L_{corr})\}');
xlim(ax,[-1.0 2.5]); ylim(ax,[-1.6 1.6]);
title(ax, '修正返回比特征轨迹（+\ 为临界点 1）');
end

function p = set_pll(p, f)
sc = f/12; p.Kp_pll = p.Kp_pll0*sc; p.Ki_pll = p.Ki_pll0*sc^2;
end

function fc = bisect_pll_trad(kind, flo, fhi)
for it = 1:38
    fm = sqrt(flo*fhi);
    p = set_pll(mg_default_params(kind), fm);
    [x0,~,info] = mg_equilibrium(p);
    if info.exitflag < 1 || info.residual_inf > 1e-6
        fhi = fm; continue;
    end
    S = mg_p5_build(info.p, x0, info.u0);
    at = max(real(eig(S.A_trad)));
    if at < 0, flo = fm; else, fhi = fm; end
end
fc = sqrt(flo*fhi);
end

function p = set_sg_ext(p, Sg)
p.Sg = Sg; p.M = 2*p.Hg*Sg/p.w0; p.m_droop = 0.01*p.w0/Sg; p.n_q = 0.02*p.Vpk/Sg;
end

function Sg = bisect_sg_trad(loU, hiS)
% loU 不稳定端、hiS 稳定端（按 α_trad 实测）
for it = 1:40
    Sm = sqrt(loU*hiS);
    p = set_sg_ext(mg_default_params('extension'), Sm);
    rr = mg_probe(p,false,0);
    if ~rr.ok, hiS = Sm; continue; end
    S = mg_p5_build(rr.p, rr.x0, rr.info.u0);
    at = max(real(eig(S.A_trad)));
    if at < 0, hiS = Sm; else, loU = Sm; end
end
Sg = sqrt(loU*hiS);
end

function style_axes(ax)
set(ax,'Color','w','XColor','k','YColor','k','GridColor',[0.75 0.75 0.75], ...
    'GridAlpha',0.6,'FontName','Microsoft YaHei','FontSize',9);
ax.Title.Color = 'k'; ax.XLabel.Color = 'k'; ax.YLabel.Color = 'k';
end
