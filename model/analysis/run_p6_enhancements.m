function run_p6_enhancements()
%RUN_P6_ENHANCEMENTS  P6 完善：灵敏度排序、PLL/GFM 边界二维延拓、工程裕度、虚拟阻抗二维图。
here = fileparts(mfilename('fullpath'));
resdir = fullfile(here,'results'); figdir = fullfile(here,'figures');

%% ================= 1. 特征值/裕度灵敏度（重新求平衡点） =================
fprintf('\n[P6-1] Sensitivity ranking (re-solve equilibrium at p*(1±2%%))...\n');
params = {'M','D','tau_wh','Kp_pll','Ki_pll','Kpip','Kiip','Kpvg','Kivg','Kpig','Kiig', ...
          'n_q','Rv','Lv','R1','R2','Pp','P0'};
rowsS = {};
for kind = {'base','extension'}
    kd = kind{1};
    plist = params;
    if strcmp(kd,'extension'), plist = [plist, {'Sg','Rline','Lline'}]; end
    p0 = mg_default_params(kd); rr0 = mg_probe(p0,false,0);
    z0 = lowz(rr0.R); a0 = rr0.alpha;
    idx0 = find(~rr0.R.isgauge & rr0.R.freq>0.2 & rr0.R.freq<500);
    [~,iz] = min(rr0.R.zeta(idx0)); i0 = idx0(iz); lam0 = rr0.R.lam(i0);
    delta = 0.02; dln = log((1+delta)/(1-delta));
    for q = 1:numel(plist)
        nm = plist{q};
        rp = mg_probe(mg_modify_param(p0,nm,+delta),false,0);
        rm = mg_probe(mg_modify_param(p0,nm,-delta),false,0);
        if ~rp.ok || ~rm.ok
            rowsS(end+1,:) = {string(kd),string(nm),a0,NaN,NaN,NaN,z0,NaN,NaN,NaN,NaN,NaN,NaN}; %#ok<AGROW>
            continue;
        end
        ap = rp.alpha; am = rm.alpha; zp = lowz(rp.R); zm = lowz(rm.R);
        [~,jp] = min(abs(rp.R.lam(~rp.R.isgauge) - lam0));
        [~,jm] = min(abs(rm.R.lam(~rm.R.isgauge) - lam0));
        lp = rp.R.lam(~rp.R.isgauge); lp = lp(jp);
        lm = rm.R.lam(~rm.R.isgauge); lm = lm(jm);
        dlam = (lp - lm)/dln;
        rowsS(end+1,:) = {string(kd),string(nm),a0,(ap-am)/dln, ap, am, z0,(zp-zm)/dln,zp,zm,real(dlam),imag(dlam),imag(dlam)/(2*pi)}; %#ok<AGROW>
        fprintf('  %-9s %-8s dAlpha/dlnp=%+9.3f dZeta/dlnp=%+8.4f dReLam=%+9.3f dImLam=%+9.3f\n', ...
            kd,nm,(ap-am)/dln,(zp-zm)/dln,real(dlam),imag(dlam));
    end
end
Ts = cell2table(rowsS,'VariableNames',{'model','parameter','alpha0','dalpha_dlnp','alpha_plus','alpha_minus', ...
    'zeta_low0','dzetaLow_dlnp','zeta_plus','zeta_minus','dlam_real','dlam_imag','dfreq_Hz_perPU'});
writetable(Ts, fullfile(resdir,'p6_sensitivity.csv'));

% tornado 图：各模型按 |dzetaLow/dlnp| 取前 10，和 |dalpha/dlnp| 取前 10
fig = figure('Visible','off','Color','w','Position',[80 60 1000 900]);
for c = 1:2
    if c==1, kd='base'; else, kd='extension'; end
    sub = Ts(strcmp(Ts.model,kd),:);
    subZ = sortrows(sub,'dzetaLow_dlnp','ComparisonMethod','abs');
    subZ = subZ(max(1,end-9):end,:);
    subA = sortrows(sub,'dalpha_dlnp','ComparisonMethod','abs');
    subA = subA(max(1,end-9):end,:);
    ax = subplot(2,2,(c-1)*2+1); barh(ax, subZ.dzetaLow_dlnp, 'FaceColor',[0.2 0.45 0.75]);
    set(ax,'YTick',1:height(subZ),'YTickLabel',cellstr(subZ.parameter)); title(ax,sprintf('%s: d\\zeta_{min,low}/d ln p (top 10)',kd));
    xlabel(ax,'灵敏度'); grid(ax,'on'); style_axes(ax);
    ax = subplot(2,2,(c-1)*2+2); barh(ax, subA.dalpha_dlnp, 'FaceColor',[0.85 0.45 0.15]);
    set(ax,'YTick',1:height(subA),'YTickLabel',cellstr(subA.parameter)); title(ax,sprintf('%s: d\\alpha/d ln p (top 10)',kd));
    xlabel(ax,'灵敏度 [1/s per ln p]'); grid(ax,'on'); style_axes(ax);
end
exportgraphics(fig, fullfile(figdir,'fig_p6_sensitivity.png'), 'Resolution', 180); close(fig);

%% ================= 2. PLL 上边界随线路阻抗延拓（扩展 F1） =================
fprintf('\n[P6-2] PLL upper Hopf boundary vs line impedance (extension F1)...\n');
kP = [0.25 0.5 0.75 1 1.5 2 3];
rowsP = {};
for k = kP
    pb = mg_default_params('extension','Rline',[0.05;0.08]*k,'Lline',[0.4e-3;0.6e-3]*k);
    rrlo = mg_probe(set_pll(pb,0.02),false,0);
    low_stable = rrlo.ok && rrlo.alpha < 0;
    % 上边界：先找不稳定 bracket
    hi = 25;
    rr = mg_probe(set_pll(pb,hi),false,0);
    while rr.ok && rr.alpha < 0 && hi < 1200
        hi = hi*1.5;
        rr = mg_probe(set_pll(pb,hi),false,0);
    end
    if rr.ok && rr.alpha >= 0
        lo = hi/1.5;
        for it = 1:18
            mid = sqrt(lo*hi);
            rrm = mg_probe(set_pll(pb,mid),false,0);
            if rrm.ok && rrm.alpha < 0, lo = mid; else, hi = mid; end
        end
        fup = sqrt(lo*hi);
    else
        fup = NaN;
    end
    rowsP(end+1,:) = {k, fup, low_stable, 0.02}; %#ok<AGROW>
    fprintf('  k=%.2f: fpll_upper=%.3f Hz, low-side(0.02Hz) stable=%d\n',k,fup,low_stable);
end
Tp = cell2table(rowsP,'VariableNames',{'line_scale','fpll_upper_Hz','low_side_stable_at_002Hz','f_low_scanned_Hz'});
writetable(Tp, fullfile(resdir,'p6_pll_boundary_vs_line.csv'));

%% ================= 3. GFM 占比下边界随线路阻抗延拓（扩展 F1） =================
fprintf('\n[P6-3] GFM share lower boundary vs line impedance (extension F1)...\n');
kE = [0.25 0.5 0.75 1 1.5 2 3];
SgScan = [0.1 0.2 0.5 1 2 4 8 12 16 20 30 40 60 80 100]*1e3;
rowsE = {};
for k = kE
    pe = mg_default_params('extension','Rline',[0.05;0.08]*k,'Lline',[0.4e-3;0.6e-3]*k);
    loU = NaN; hiS = NaN;
    for q = 1:numel(SgScan)
        rr = mg_probe(set_sg(pe,SgScan(q)),false,0);
        if rr.ok && rr.alpha < 0
            hiS = SgScan(q); break;
        else
            loU = SgScan(q);
        end
    end
    if isnan(loU) || isnan(hiS)
        Sgcr = NaN; eta = NaN;
    else
        for it = 1:16
            mid = sqrt(loU*hiS);
            rr = mg_probe(set_sg(pe,mid),false,0);
            if rr.ok && rr.alpha < 0, hiS = mid; else, loU = mid; end
        end
        Sgcr = sqrt(loU*hiS); eta = 2*Sgcr/(2*Sgcr+3*60e3);
    end
    rowsE(end+1,:) = {k, Sgcr/1e3, eta}; %#ok<AGROW>
    fprintf('  k=%.2f: Sg_cr=%.3f kVA, eta_low=%.5f\n',k,Sgcr/1e3,eta);
end
Te = cell2table(rowsE,'VariableNames',{'line_scale','Sg_critical_kVA','eta_low'});
writetable(Te, fullfile(resdir,'p6_gfm_share_boundary_vs_line.csv'));

%% ================= 4. 工程裕度边界（α=-1 s^-1） =================
fprintf('\n[P6-4] Engineering margin boundaries (alpha=-1)...\n');
rowsM = {};
for kind = {'base','extension'}
    kd = kind{1};
    % PLL 低带宽侧 alpha=-1（α 随 fpll 减小而趋近 0）
    flo = 0.02; fhi = 1.0;
    for it = 1:24
        mid = sqrt(flo*fhi);
        rr = mg_probe(set_pll(mg_default_params(kd),mid),false,0);
        if rr.ok && rr.alpha < -1, fhi = mid; else, flo = mid; end
    end
    feng = sqrt(flo*fhi);
    rowsM(end+1,:) = {string(kd),string('PLL_low_alpha_minus1_Hz'),feng,string('engineering margin; not a Hopf crossing')}; %#ok<AGROW>
    rowsM(end+1,:) = {string(kd),string('PLL_low_Hopf'),NaN,string('not found: stable down to 0.02 Hz, alpha->0-')}; %#ok<AGROW>
    fprintf('  %-9s PLL low-side alpha=-1 at fpll=%.4f Hz (engineering margin, no Hopf)\n',kd,feng);
end
% 扩展 GFM 高占比侧 alpha=-1（工程裕度；严格上界未穿越）
lo = 100e3; hi = 2e7;
for it = 1:24
    mid = sqrt(lo*hi);
    rr = mg_probe(set_sg(mg_default_params('extension'),mid),false,0);
    if rr.ok && rr.alpha < -1, lo = mid; else, hi = mid; end
end
SgEng = sqrt(lo*hi); etaEng = 2*SgEng/(2*SgEng+180e3);
rowsM(end+1,:) = {string('extension'),string('GFM_high_alpha_minus1'),etaEng,string(sprintf('engineering margin at Sg=%.1f kVA; no strict Hopf upper bound',SgEng/1e3))}; %#ok<AGROW>
fprintf('  extension GFM high-side alpha=-1 at Sg=%.1f kVA, eta=%.4f (engineering margin; no strict upper Hopf)\n',SgEng/1e3,etaEng);
Tm = cell2table(rowsM,'VariableNames',{'model','boundary','value','note'});
writetable(Tm, fullfile(resdir,'p6_margin_boundaries.csv'));

%% ================= 5. 虚拟阻抗 (Lv,Rv) 二维图（base F1） =================
fprintf('\n[P6-5] Virtual impedance Lv x Rv map (base F1)...\n');
Lvs = [0 0.05 0.1 0.2 0.4 0.7 1.0 1.5]*1e-3;
Rvs = [0 0.01 0.02 0.05 0.1 0.2];
Zmap = nan(numel(Rvs),numel(Lvs)); rowsZ = {};
for i = 1:numel(Rvs)
    for j = 1:numel(Lvs)
        pz = mg_default_params('base','Lv',Lvs(j),'Rv',Rvs(i));
        rr = mg_probe(pz,false,0);
        if ~rr.ok, continue; end
        zm = lowz(rr.R); Zmap(i,j) = zm;
        rowsZ(end+1,:) = {Rvs(i),Lvs(j)*1e3,rr.alpha,zm,rr.ws/(2*pi)}; %#ok<AGROW>
    end
end
Tz = cell2table(rowsZ,'VariableNames',{'Rv_Ohm','Lv_mH','alpha','zeta_min_low','f0_Hz'});
writetable(Tz, fullfile(resdir,'p6_Lv_Rv_map.csv'));
fig = figure('Visible','off','Color','w','Position',[80 60 820 580]);
imagesc(Lvs*1e3, Rvs, Zmap); axis xy; colorbar; colormap(parula);
xlabel('L_v / mH'); ylabel('R_v / \Omega'); title('base F1：\zeta_{min,low} 的 (L_v,R_v) 二维分布');
set(gca,'Color','w','XColor','k','YColor','k','FontName','Microsoft YaHei','FontSize',9);
exportgraphics(fig, fullfile(figdir,'fig_p6_Lv_Rv_map.png'), 'Resolution', 180); close(fig);

fprintf('P6 enhancements done.\n');
end

% ======================= 局部函数 =======================
function z = lowz(R)
idx = find(~R.isgauge & R.freq > 0.2 & R.freq < 500);
if isempty(idx), z = NaN; return; end
z = min(R.zeta(idx));
end

function p = set_pll(p, f)
sc = f/12; p.Kp_pll = p.Kp_pll0*sc; p.Ki_pll = p.Ki_pll0*sc^2;
end

function p = set_sg(p, Sg)
p.Sg = Sg; p.M = 2*p.Hg*Sg/p.w0; p.m_droop = 0.01*p.w0/Sg; p.n_q = 0.02*p.Vpk/Sg;
end

function style_axes(ax)
set(ax,'Color','w','XColor','k','YColor','k','GridColor',[0.75 0.75 0.75], ...
    'GridAlpha',0.6,'FontName','Microsoft YaHei','FontSize',9);
ax.Title.Color = 'k'; ax.XLabel.Color = 'k'; ax.YLabel.Color = 'k';
end
