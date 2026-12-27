function run_p7_reduction()
%RUN_P7_REDUCTION  P7：Schur 降阶、Routh-Hurwitz、共模/差模、SEMS-like 两子系统等效。
here = fileparts(mfilename('fullpath'));
resdir = fullfile(here,'results'); figdir = fullfile(here,'figures');
fprintf('\n================ P7: Schur / Routh / CM-DM / SEMS ================\n');

%% ---------- A. 基准 F1 Schur 降阶（r=4）----------
p = mg_default_params('base'); [x0,ws,info] = mg_equilibrium(p); p = info.p;
R = mg_eigs(p,x0); S5 = mg_p5_build(p,x0,info.u0);
retain = {'GFM1.omega','GFM1.xwh','GFL1.delta','GFL1.xi_pll'};
out = mg_schur_reduce(R,S5,retain);
% 匹配全阶最慢 4 个非规范模态
lf = R.lam(~R.isgauge); [~,ord] = sort(real(lf),'descend'); target = lf(ord(1:4));
ev = out.ev; [~,ordr] = sort(real(ev),'descend'); evs = ev(ordr);
rowsR = {};
for k = 1:4
    l = target(k); lr = evs(k);
    f_l = abs(imag(l))/(2*pi); f_r = abs(imag(lr))/(2*pi);
    z_l = -real(l)/abs(l); z_r = -real(lr)/abs(lr);
    rowsR(end+1,:) = {k, real(l), imag(l), real(lr), imag(lr), f_l, f_r, ...
        abs(f_r-f_l)/max(f_l,1e-9), abs(z_r-z_l), abs(lr-l)/abs(l)}; %#ok<AGROW>
end
Tr = cell2table(rowsR,'VariableNames',{'mode','full_real','full_imag','red_real','red_imag','full_freq_Hz','red_freq_Hz','freq_rel_err','zeta_abs_err','lam_rel_err'});
writetable(Tr, fullfile(resdir,'p7_schur_base.csv'));
fprintf('Schur r=4 retained: %s\n', strjoin(retain,', '));
fprintf('  maxRe_ff=%.2f (fast block stable)\n', out.maxRe_ff);
for k=1:4, fprintf('  full %+8.2f%+8.2fj -> red %+8.2f%+8.2fj | df/f=%.2e dzeta=%.2e\n', ...
        Tr.full_real(k),Tr.full_imag(k),Tr.red_real(k),Tr.red_imag(k),Tr.freq_rel_err(k),Tr.zeta_abs_err(k)); end

%% ---------- B. 四阶 Routh-Hurwitz 显式判据 ----------
% 特征多项式 s^4 + a3 s^3 + a2 s^2 + a1 s + a0
coef = poly(out.Ar); a3=coef(2); a2=coef(3); a1=coef(4); a0=coef(5);
D2 = a3*a2 - a1;
D3 = a3*a2*a1 - a1^2 - a3^2*a0;
D4 = a0*D3;   % Hurwitz determinant Δ4 = a0*Δ3
% Routh 表第一列
rc = [1; a3; D2/a3; (D2*a1 - a3^2*a0)/D2; a0];
conditions = [a3>0, a2>0, a1>0, a0>0, D2>0, D3>0, all(rc>0)];
Trt = table(a3,a2,a1,a0,D2,D3,D4, conditions(1),conditions(2),conditions(3),conditions(4),conditions(5),conditions(6),conditions(7), ...
    'VariableNames',{'a3','a2','a1','a0','Delta2_a3a2_minus_a1','Delta3','Delta4','a3_pos','a2_pos','a1_pos','a0_pos','D2_pos','D3_pos','routh_all_pos'});
writetable(Trt, fullfile(resdir,'p7_routh_base.csv'));
fprintf('Routh: a3=%.4g a2=%.4g a1=%.4g a0=%.4g\n  D2=%.4g D3=%.4g ; all Hurwitz/Routh pass=%d ; maxRe(red)=%.3f\n', ...
    a3,a2,a1,a0,D2,D3,conditions(7),max(real(out.ev)));
fprintf('Routh first column: %s\n', mat2str(rc,5));

% B2. 约简模型 vs 全阶在 PLL 带宽扫描上的稳定性分类
fpList = [0.5 2 6 12 30 60 100 200 275 300];
rowsRp = {};
for fp = fpList
    pp = mg_default_params('base'); sc = fp/12; pp.Kp_pll=pp.Kp_pll0*sc; pp.Ki_pll=pp.Ki_pll0*sc^2;
    rr = mg_probe(pp,false,0);
    if ~rr.ok, continue; end
    S5p = mg_p5_build(rr.p, rr.x0, rr.info.u0);
    outp = mg_schur_reduce(rr.R, S5p, retain);
    c = poly(outp.Ar); b3=c(2); b2=c(3); b1=c(4); b0=c(5);
    d2 = b3*b2 - b1; d3 = b3*b2*b1 - b1^2 - b3^2*b0;
    redStable = (d2>0) && (d3>0) && (b3>0) && (b2>0) && (b1>0) && (b0>0);
    rowsRp(end+1,:) = {fp, rr.alpha, ~(rr.alpha>=0), max(real(outp.ev)), redStable}; %#ok<AGROW>
end
Trp = cell2table(rowsRp,'VariableNames',{'fpll_Hz','alpha_full','full_stable','maxRe_reduced','routh_stable'});
writetable(Trp, fullfile(resdir,'p7_reduced_vs_full_pll.csv'));
fprintf('Reduced Routh vs full along PLL sweep: agree %d/%d\n', sum(Trp.full_stable==Trp.routh_stable), height(Trp));
for k=1:height(Trp), if Trp.full_stable(k)~=Trp.routh_stable(k)
    fprintf('   mismatch fpll=%.1f: full alpha=%.2f, reduced maxRe=%.2f, routh=%d\n',Trp.fpll_Hz(k),Trp.alpha_full(k),Trp.maxRe_reduced(k),Trp.routh_stable(k)); end; end

% B3. GFM 占比下边界：全阶 vs r=4 Routh 预测
Sg_lo=0.30e3; Sg_hi=0.70e3;  % 全阶在此区间内由不稳定→稳定，r=4 是否也如此？
lo=0.30e3; hi=0.70e3;
for it=1:20, mid=sqrt(lo*hi); if routh_pass_base(mid), hi=mid; else, lo=mid; end; end
Sg_red = sqrt(lo*hi); eta_red = Sg_red/(Sg_red+60e3);
fprintf('Reduced Routh GFM-share lower boundary: Sg=%.3f kVA (eta=%.4f) vs full 0.490 kVA (eta=0.00810)\n',Sg_red/1e3,eta_red);
Tb = table(Sg_red/1e3, eta_red, 0.489760011004452, 0.00809657718786376, ...
    'VariableNames',{'Sg_low_routh_kVA','eta_low_routh','Sg_low_full_kVA','eta_low_full'});
writetable(Tb, fullfile(resdir,'p7_routh_boundary_base.csv'));

%% ---------- C. 扩展模型：共模/差模分解 ----------
pe = mg_default_params('extension'); [xe,we,ie] = mg_equilibrium(pe); pe = ie.p;
Re = mg_eigs(pe,xe); Le = mg_layout(pe); Lg = Le.Lg;
b1 = 1:Lg; b2 = Lg+(1:Lg);
f = Re.freq; z = Re.zeta;
sel = find(~Re.isgauge & imag(Re.lam)>1e-9 & f>0.5 & f<60 & z<0.95);
rowsCM = {};
for ii = sel(:)'
    v1 = Re.V(b1,ii); v2 = Re.V(b2,ii); den = norm(v1)^2 + norm(v2)^2;
    coh = 2*abs(v1'*v2)/den;
    Pcm = norm(v1+v2)^2/(2*den); Pdm = norm(v1-v2)^2/(2*den);
    % GFL 参与率
    gflidx = pe.m*Le.Lg + (1:pe.n*Le.Lp);
    gshare = sum(Re.pf(gflidx,ii));
    if gshare > 0.5
        cls = "GFL 本地（GFM 分量弱）";
    elseif Pcm > 0.75
        cls = "共同模(CM)";
    elseif Pdm > 0.75
        cls = "差模(DM)";
    else
        cls = "混合";
    end
    rowsCM(end+1,:) = {f(ii), real(Re.lam(ii)), z(ii), coh, Pcm, Pdm, gshare, cls}; %#ok<AGROW>
end
Tcm = cell2table(rowsCM,'VariableNames',{'freq_Hz','real','zeta','gfm_coherence','P_common','P_diff','GFL_participation','mode_class'});
writetable(Tcm, fullfile(resdir,'p7_common_diff_extension.csv'));
fprintf('\nCommon/Differential (extension, GFM1/GFM2 同型状态对):\n');
for k=1:height(Tcm)
    fprintf('  f=%6.2f Hz z=%.3f Pcm=%.3f Pdm=%.3f GFLpart=%.2f -> %s\n',Tcm.freq_Hz(k),Tcm.zeta(k),Tcm.P_common(k),Tcm.P_diff(k),Tcm.GFL_participation(k),Tcm.mode_class(k));
end

%% ---------- D. SEMS-like 两子系统等效（扩展）----------
Se = mg_p5_build(pe,xe,ie.u0); lfE = Re.lam(~Re.isgauge);
combos = [8 7; 12 7; 16 7; 24 8; 28 8; 40 8; 44 8; 45 8];
rowsS = {};
for c = 1:size(combos,1)
    rs = combos(c,1); rg = combos(c,2);
    try
        os = mg_sems_reduce(Se, rs, rg);
        [fe,ze,rl] = mg_p5_eigerr(lfE, os.ev, 0.5, 60, 0.9);
        rowsS(end+1,:) = {rs, rg, os.order, max(real(os.ev)), max(fe,[],'omitnan'), max(ze,[],'omitnan'), max(rl,[],'omitnan')}; %#ok<AGROW>
        fprintf('  SEMS rs=%2d rg=%d order=%2d maxRe=%.2f freqErr=%.3g zetaErr=%.3g\n',rs,rg,os.order,max(real(os.ev)),max(fe,[],'omitnan'),max(ze,[],'omitnan'));
    catch ME
        rowsS(end+1,:) = {rs, rg, NaN, NaN, NaN, NaN, NaN}; %#ok<AGROW>
    end
end
Ts = cell2table(rowsS,'VariableNames',{'source_order_rs','gfl_order_each_rg','closed_loop_order','maxRe','max_freq_rel_err','max_zeta_abs_err','max_lam_rel_err'});
writetable(Ts, fullfile(resdir,'p7_sems_extension.csv'));
fprintf('SEMS-like two-block equivalent test done (source full order 45; GFL local minimal 8).\n');
fprintf('P7 reduction done.\n');
end

function ok = routh_pass_base(Sg)
pp = mg_default_params('base'); pp.Sg = Sg;
pp.M = 2*pp.Hg*Sg/pp.w0; pp.m_droop = 0.01*pp.w0/Sg; pp.n_q = 0.02*pp.Vpk/Sg;
rr = mg_probe(pp,false,0); ok = false;
if ~rr.ok, return; end
S5q = mg_p5_build(rr.p,rr.x0,rr.info.u0);
oq = mg_schur_reduce(rr.R, S5q, {'GFM1.omega','GFM1.xwh','GFL1.delta','GFL1.xi_pll'});
cc = poly(oq.Ar); q3=cc(2); q2=cc(3); q1=cc(4); q0=cc(5);
ok = (q3>0)&&(q2>0)&&(q1>0)&&(q0>0)&&(q3*q2-q1>0)&&(q3*q2*q1-q1^2-q3^2*q0>0);
end
