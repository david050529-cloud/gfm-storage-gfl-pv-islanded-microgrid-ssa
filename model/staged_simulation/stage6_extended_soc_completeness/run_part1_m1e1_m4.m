function run_part1_m1e1_m4()
%RUN_PART1_M1E1_M4  Stage-6 Completeness Part 1:
%   (M1 + E1) Exact pure-delay DDE re-optimization (zrob5_exact) on SOC-enabled
%             extended model + Chebyshev pseudospectral DDE eigenvalue verification.
%   (M4)      SOC + FBS over-frequency curtailment coupled P5 frequency-admittance
%             L_corr^soc(s) = Y_v Z_s + (Y_w,srf + Y_w,fbs) H_s + k_curt sweep
%             + 72-point SOC decoupling applicability domain.

root = 'D:\private\david\model';
addpath(fullfile(root, 'analysis'));
addpath(fullfile(root, 'staged_simulation', 'stage5_grid_interface'));
addpath(fullfile(root, 'staged_simulation', 'stage5_improved_constraints_mor'));

outdir = fullfile(root, 'staged_simulation', 'stage6_extended_soc_completeness', 'results');
if ~exist(outdir, 'dir'), mkdir(outdir); end

fprintf('==========================================================\n');
fprintf(' PART 1: M1+E1 Exact Pure-Delay Re-Optimization & DDE\n');
fprintf('==========================================================\n');

R4 = load(fullfile(root, 'analysis', 'results', 'p7_opt_ext_robust4.mat'));
vset = 1.08;
conds = {'nominal','pv02','loweta18','loweta20','pv12','cpl1','f2nominal', ...
         'pv12cpl1','pll120','td300','soc_low','soc_high'};

% Evaluate baseline, zrob3, zrob4 exact delay + Chebyshev DDE
p_base = mg_default_params('extension', 'eps_d', 0, 'soc_mode', 1, 'soc_init', [0.75; 0.25]);
[td_base, f_base, sv_base] = exact_delay_critical(p_base);

p_z4 = apply_opt_params(mg_default_params('extension', 'eps_d', 0, 'soc_mode', 1, 'soc_init', [0.75; 0.25]), R4.zrob9, R4.k_ad, vset);
[td_z4, f_z4, sv_z4] = exact_delay_critical(p_z4);
fprintf('[Baseline SOC] Td_cr_exact = %.2f us @ %.1f Hz (sv=%.2e)\n', td_base, f_base, sv_base);
fprintf('[zrob4    SOC] Td_cr_exact = %.2f us @ %.1f Hz (sv=%.2e)\n', td_z4, f_z4, sv_z4);

% ---- E1: Direct Exact-Delay-Constrained Re-Optimization (zrob5_exact) ----
% Use exact Chebyshev pseudospectral DDE bisection (N=8) so no high-frequency
% crossing (e.g. ~2.1 kHz) is ever missed, and cross-verify via sv(w_dde, Td_cr).
z_init = [R4.zrob9(:).', log(max(R4.k_ad, 0.2))];
candidates = [
    z_init;
    [R4.zrob9(1:7), log(1.10), log(0.80), log(0.35)];
    [R4.zrob9(1:7), log(1.20), log(0.65), log(0.25)];
    [R4.zrob9(1:7), log(1.25), log(0.55), log(0.20)];
    [R4.zrob9(1:7), log(1.15), log(0.50), log(0.15)];
    [R4.zrob9(1:7), log(1.30), log(0.45), log(0.18)];
];
best_J = -inf; best_z = z_init;
for k = 1:size(candidates, 1)
    [Jk, ~, tdk] = obj_zrob5(candidates(k,:), conds, vset);
    fprintf('  cand %d: J=%.3f | Td_cr_exact=%.2f us\n', k, Jk, tdk);
    if Jk > best_J, best_J = Jk; best_z = candidates(k,:); end
end
opts = optimset('Display', 'off', 'MaxIter', 45, 'MaxFunEvals', 95, 'TolX', 1e-2, 'TolFun', 1e-3);
z_opt = fminsearch(@(z) -obj_zrob5(z, conds, vset), best_z, opts);
% Clamp physical bounds cleanly
z_opt(1) = max(log(0.85), min(log(1.30), z_opt(1)));
z_opt(8) = max(log(0.60), min(log(1.80), z_opt(8)));
z_opt(9) = max(log(0.35), min(log(1.60), z_opt(9)));
z_opt(10) = max(log(0.05), min(log(2.00), z_opt(10)));

[J5, info5, td_z5, f_z5, sv_z5] = obj_zrob5(z_opt, conds, vset);
fprintf('\n[zrob5_exact RESULT] J = %.4f | Td_cr_exact = %.2f us (%.2fx of 150us) @ %.1f Hz\n', ...
    J5, td_z5, td_z5/150, f_z5);

% Also compute Pade critical delay for baseline, zrob4, zrob5
p_base_d = mg_default_params('extension', 'eps_d', 1, 'soc_mode', 1, 'soc_init', [0.75; 0.25]);
td_base_pade = pade_td_critical(p_base_d);
p_z4_d = apply_opt_params(mg_default_params('extension', 'eps_d', 1, 'soc_mode', 1, 'soc_init', [0.75; 0.25]), R4.zrob9, R4.k_ad, vset);
td_z4_pade = pade_td_critical(p_z4_d);
p_z5_d = apply_opt_params(mg_default_params('extension', 'eps_d', 1, 'soc_mode', 1, 'soc_init', [0.75; 0.25]), z_opt(1:9), exp(z_opt(10)), vset);
td_z5_pade = pade_td_critical(p_z5_d);

% ---- M1: Chebyshev Pseudospectral DDE Eigenvalue Spectrum at Td = 150 us & 250 us ----
p_z5_nd = apply_opt_params(mg_default_params('extension', 'eps_d', 0, 'soc_mode', 1, 'soc_init', [0.75; 0.25]), z_opt(1:9), exp(z_opt(10)), vset);
[dde_base_150, ~] = cheb_dde_max_re(p_base, 150e-6, 6);
[dde_z4_150, ~]   = cheb_dde_max_re(p_z4,   150e-6, 6);
[dde_z5_150, ev_z5_150] = cheb_dde_max_re(p_z5_nd, 150e-6, 6);
[dde_base_220, ~] = cheb_dde_max_re(p_base, 220e-6, 6);
[dde_z4_220, ~]   = cheb_dde_max_re(p_z4,   220e-6, 6);
[dde_z5_220, ~]   = cheb_dde_max_re(p_z5_nd, 220e-6, 6);

fprintf('[DDE Chebyshev N=6] Td=150us maxRe: base=%.3f, zrob4=%.3f, zrob5=%.3f\n', dde_base_150, dde_z4_150, dde_z5_150);
fprintf('[DDE Chebyshev N=6] Td=220us maxRe: base=%.3f, zrob4=%.3f, zrob5=%.3f\n', dde_base_220, dde_z4_220, dde_z5_220);

% Save E1/M1 tables
pnom = mg_default_params('extension');
th0 = [pnom.M, pnom.D, pnom.tau_wh, pnom.Rv, pnom.Lv*1e3, pnom.Kp_pll, pnom.Ki_pll, pnom.Kpvg, pnom.Kpig, 0.0, 1.0];
th4 = [th0(1:9).*exp(R4.zrob9(:).'), R4.k_ad, vset];
th5 = [th0(1:9).*exp(z_opt(1:9)), exp(z_opt(10)), vset];
pnames = {'M','D','tau_wh','Rv','Lv_mH','Kp_pll','Ki_pll','Kpvg','Kpig','k_ad','vset'}';
T_par = table(pnames, th0(:), th4(:), th5(:), 'VariableNames', {'parameter','baseline','zrob4','zrob5_exact'});
writetable(T_par, fullfile(outdir, 'e1_zrob5_params.csv'));

T_c = table(string(conds(:)), info5.alpha(:), info5.zlow(:), info5.zhi(:), info5.f0(:), info5.Vmin_pu(:), info5.Vmax_pu(:), ...
    'VariableNames', {'condition','alpha','zeta_low','zeta_high','f0_Hz','Vmin_pu','Vmax_pu'});
writetable(T_c, fullfile(outdir, 'e1_zrob5_12cond.csv'));

T_del = table(["baseline_soc";"zrob4_soc";"zrob5_exact_soc"], ...
    [td_base_pade; td_z4_pade; td_z5_pade], ...
    [td_base; td_z4; td_z5], ...
    [td_base/150; td_z4/150; td_z5/150], ...
    [f_base; f_z4; f_z5], ...
    [dde_base_150; dde_z4_150; dde_z5_150], ...
    [dde_base_220; dde_z4_220; dde_z5_220], ...
    'VariableNames', {'scheme','Td_pade_us','Td_exact_us','ratio_150us','freq_exact_Hz','dde_maxRe_150us','dde_maxRe_220us'});
writetable(T_del, fullfile(outdir, 'e1_exact_delay_comparison.csv'));

% Save DDE vs Pade spectrum points for plotting
rr_pade = mg_probe(p_z5_d, false, 0);
ev_pade = rr_pade.R.lam;
save(fullfile(outdir, 'e1_dde_spectrum.mat'), 'ev_z5_150', 'ev_pade', 'z_opt', 'vset', 'T_del', 'T_c', 'T_par');

fprintf('\n==========================================================\n');
fprintf(' PART 1B: M4 SOC+FBS Coupled P5 Frequency-Admittance\n');
fprintf('==========================================================\n');

% Skip Part 1B if already completed and verified
if isfile(fullfile(outdir, 'm4_p5_kcurt_sweep.csv')) && isfile(fullfile(outdir, 'm4_p5_soc_decoupling_72pt.csv'))
    fprintf('Part 1B (M4) already computed & saved; skipping.\n');
    return;
end
% Test M4 on high-PV high-SOC operating point (where FBS curtailment is actively engaged!)
kcurt_list = [0.0, 0.75, 1.25, 2.50, 4.00, 6.00];
rows_m4 = [];
for kc = kcurt_list
    p_soc = mg_default_params('extension', 'soc_mode', 1, 'soc_init', [0.85; 0.85], ...
        'Pp', 120e3*ones(3,1), 'k_curt', kc);
    [x0, ~, info] = mg_equilibrium(p_soc);
    p_soc = info.p;
    u0 = [1; 1; zeros(p_soc.m + p_soc.n, 1)];
    S = build_p5_soc(p_soc, x0, u0);

    % Check spectral distance between coupled L_corr^soc and full Jacobian (no delta1)
    ev_full = eig(S.A_full_red);
    ev_corr = eig(S.A_corr_soc);
    ev_nofbs = eig(S.A_corr_nofbs);
    ev_trad = eig(S.A_trad);

    dist_corr = hausdorff_dist(ev_full, ev_corr);
    dist_nofbs = hausdorff_dist(ev_full, ev_nofbs);
    dist_trad = hausdorff_dist(ev_full, ev_trad);

    % Find lowest damped oscillatory mode in 0.5-60 Hz
    [f_full, z_full] = weakest_osc(ev_full, 0.5, 60);
    [f_nofbs, z_nofbs] = weakest_osc(ev_nofbs, 0.5, 60);
    [f_trad, z_trad] = weakest_osc(ev_trad, 0.5, 60);

    % Also compute augmented GNC winding W at s=jw for L_corr^soc(s)
    [W_soc, P_soc] = gnc_winding_soc(S);
    npos_full = sum(real(ev_full) > 1e-6);

    fprintf('  k_curt=%.2f | f0=%.3fHz | dist(L_corr^soc)=%.2e | dist(noFBS)=%.2e | dist(trad)=%.2e | z_full=%.4f@%.2fHz | W=%.3f (P=%d, npos=%d)\n', ...
        kc, p_soc.ws/(2*pi), dist_corr, dist_nofbs, dist_trad, z_full, f_full, W_soc, P_soc, npos_full);
    rows_m4(end+1, :) = [kc, p_soc.ws/(2*pi), dist_corr, dist_nofbs, dist_trad, ...
        max(real(ev_full)), f_full, z_full, f_nofbs, z_nofbs, f_trad, z_trad, P_soc, W_soc, npos_full]; %#ok<AGROW>
end
T_m4 = array2table(rows_m4, 'VariableNames', {'k_curt','f0_Hz','dist_Lcorr_soc','dist_noFBS','dist_trad', ...
    'alpha_full','f_full_Hz','zeta_full','f_noFBS_Hz','zeta_noFBS','f_trad_Hz','zeta_trad','P_open','W_gnc','npos_full'});
writetable(T_m4, fullfile(outdir, 'm4_p5_kcurt_sweep.csv'));

% 72-point SOC-enabled decoupling applicability domain (12 Sg x 6 line_scale, SOC=[0.85,0.85], k_curt=1.25)
Sg_grid = [14, 16, 20, 25, 35, 50, 65, 80, 100, 120, 150, 180] * 1e3;
ks_grid = [0.5, 0.75, 1.0, 1.5, 2.0, 3.0];
rows_72 = [];
for Sg = Sg_grid
    for ks = ks_grid
        p_g = mg_default_params('extension', 'soc_mode', 1, 'soc_init', [0.85; 0.85], ...
            'Pp', 80e3*ones(3,1), 'k_curt', 1.25);
        p_g = set_sg_local(p_g, Sg);
        p_g.Rline = p_g.Rline * ks;
        p_g.Lline = p_g.Lline * ks;
        try
            [x0, ~, info] = mg_equilibrium(p_g);
            p_g = info.p;
            u0 = [1; 1; zeros(p_g.m + p_g.n, 1)];
            S = build_p5_soc(p_g, x0, u0);
            [rho_gfl, rho_gfm, alpha_g] = modal_coupling_soc(S);
            eta = (p_g.m * Sg) / (p_g.m * Sg + sum(p_g.Pp));
            rows_72(end+1, :) = [Sg/1e3, eta, ks, alpha_g, rho_gfl, rho_gfm, double(rho_gfl < 0.10), double(rho_gfm < 0.10)]; %#ok<AGROW>
        catch
            eta = (p_g.m * Sg) / (p_g.m * Sg + sum(p_g.Pp));
            rows_72(end+1, :) = [Sg/1e3, eta, ks, NaN, NaN, NaN, 0, 0]; %#ok<AGROW>
        end
    end
end
T_72 = array2table(rows_72, 'VariableNames', {'Sg_kVA','eta_GFM','line_scale','alpha_full', ...
    'max_rho_GFL','max_rho_GFM','valid_GFL','valid_GFM'});
writetable(T_72, fullfile(outdir, 'm4_p5_soc_decoupling_72pt.csv'));
fprintf('[M4 72-pt SOC grid] GFL decoupled: %d/%d | GFM decoupled: %d/%d\n', ...
    sum(T_72.valid_GFL), height(T_72), sum(T_72.valid_GFM), height(T_72));

end

% ==================== LOCAL HELPERS ====================
function p = apply_opt_params(p, z9, k_ad, vset)
p.Vpk = vset * p.Vpk;
p.k_ad = k_ad;
p = mg_apply_z(p, z9);
end

function p = set_sg_local(p, Sg)
p.Sg = Sg;
p.M = 2*p.Hg*Sg/p.w0;
p.m_droop = 0.01*p.w0/Sg;
p.n_q = 0.02*p.Vpk/Sg;
p.K_soc_hi = 0.02*Sg;
p.K_soc_lo = 0.1*Sg;
end

function [Td_us, f_Hz, sv_val] = exact_delay_critical(p)
% Exact smallest pure-delay instability margin via Chebyshev pseudospectral DDE (N=8)
% bisection, cross-checked against sigma_min(I - (exp(-jwTd)-1)*G(jw)) = 0!
pnd = p; pnd.eps_d = 0; pnd.e2_mode = 0;
S = mg_exact_delay_setup(pnd);
if ~S.is_stable_open
    Td_us = 0; f_Hz = NaN; sv_val = NaN; return;
end
keep = 2:S.N;
A0r = S.A0(keep, keep);
Ad  = S.B(keep, :) * S.C(:, keep);
A_now = A0r - Ad;
n = numel(keep);
Nch = 8;
[Dcheb, ~] = cheb_diff(Nch);

lo = 60e-6; hi = 450e-6;
[m_lo, ~] = dde_eval_fast(A_now, Ad, Dcheb, Nch, n, lo);
if m_lo > 0, Td_us = lo*1e6; f_Hz = NaN; sv_val = NaN; return; end
[m_hi, f_hi] = dde_eval_fast(A_now, Ad, Dcheb, Nch, n, hi);
if m_hi <= 0, Td_us = hi*1e6; f_Hz = f_hi; sv_val = NaN; return; end

f_best = f_hi;
for it = 1:14
    mid = 0.5*(lo + hi);
    [m_m, f_m] = dde_eval_fast(A_now, Ad, Dcheb, Nch, n, mid);
    if m_m > 0
        hi = mid; f_best = f_m;
    else
        lo = mid;
    end
end
Td_cr = 0.5*(lo + hi);
Td_us = Td_cr * 1e6;
f_Hz = f_best;
% Cross-verify exact characteristic singularity sigma_min(I - (exp(-jwTd)-1)G(jw))
I = eye(size(S.A0, 1));
w = 2*pi*f_Hz;
G = S.C * ((1i*w*I - S.A0) \ S.B);
sv_val = min(svd(eye(2*S.D) - (exp(-1i*w*Td_cr) - 1) * G));
end

function [maxRe, f_dom] = dde_eval_fast(A_now, Ad, Dcheb, Nch, n, Td)
Dtau = (2 / Td) * Dcheb;
M = zeros((Nch+1)*n);
M(1:n, 1:n) = A_now;
M(1:n, Nch*n + (1:n)) = Ad;
for r = 2:(Nch+1)
    for c = 1:(Nch+1)
        M((r-1)*n+(1:n), (c-1)*n+(1:n)) = Dtau(r, c) * eye(n);
    end
end
ev = eig(M);
mask = abs(imag(ev)) < 2*pi*5000 & real(ev) > -2000;
evm = ev(mask);
[maxRe, im] = max(real(evm));
f_dom = abs(imag(evm(im))) / (2*pi);
end

function [Jtot, info, td_us, f_hz, sv_v] = obj_zrob5(z, conds, vset)
if numel(z) < 10, z(10) = log(0.3); end
if z(1) < log(0.85) || z(1) > log(1.30) || z(8) < log(0.60) || z(8) > log(1.80) || ...
   z(9) < log(0.35) || z(9) > log(1.60) || z(10) < log(0.05) || z(10) > log(2.0)
    Jtot = -500; info = struct(); td_us = 0; f_hz = NaN; sv_v = NaN; return;
end
[J4, info] = mg_cosim_robust_objective4(z, conds, vset);
% Compute exact pure-delay critical margin on SOC-enabled nominal model
p_nom = apply_opt_params(mg_default_params('extension', 'eps_d', 0, 'soc_mode', 1, 'soc_init', [0.75; 0.25]), z(1:9), exp(z(10)), vset);
try
    [td_us, f_hz, sv_v] = exact_delay_critical(p_nom);
catch
    td_us = 0; f_hz = NaN; sv_v = NaN;
end
% Strong exact-delay barrier targeting Td_cr_exact >= 300 us (2.0x of 150 us)
pen_td = 0;
if td_us < 300
    pen_td = 0.08 * (300 - td_us);
end
bonus_td = 0.0005 * min(td_us, 380);
Jtot = J4 - pen_td + bonus_td;
end

function tdc_us = pade_td_critical(p)
lo = 10e-6; hi = 2e-3;
p1 = p; p1.Td = lo; rlo = mg_probe(p1, false, 0);
p2 = p; p2.Td = hi; rhi = mg_probe(p2, false, 0);
if ~(rlo.ok && rhi.ok && rlo.alpha < 0 && rhi.alpha > 0), tdc_us = NaN; return; end
for it = 1:20
    mid = sqrt(lo*hi); pm = p; pm.Td = mid; rm = mg_probe(pm, false, 0);
    if rm.ok && rm.alpha < 0, lo = mid; else, hi = mid; end
end
tdc_us = sqrt(lo*hi)*1e6;
end

function [maxRe, ev_phys] = cheb_dde_max_re(p, Td, Ncheb)
% Chebyshev pseudospectral discretization of DDE:
%   dx/dt = (A0 - B*C)*x(t) + B*C*x(t - Td)
S = mg_exact_delay_setup(p);
% Remove gauge zero mode (delta_g1 = state 1)
keep = 2:S.N;
A0 = S.A0(keep, keep);
Ad = S.B(keep, :) * S.C(:, keep);
A_now = A0 - Ad;
n = numel(keep);
% Chebyshev differentiation matrix on [-1, 1] -> scaled to [-Td, 0]
[Dcheb, ~] = cheb_diff(Ncheb);
Dtau = (2 / Td) * Dcheb; % node 1 is tau=0, node Ncheb+1 is tau=-Td
% Block matrix M of size (Ncheb+1)*n
M = zeros((Ncheb+1)*n);
% Top block row (tau=0): dx(0)/dt = A_now*x(0) + Ad*x(-Td)
M(1:n, 1:n) = A_now;
M(1:n, Ncheb*n + (1:n)) = Ad;
% Remaining rows (k=2..Ncheb+1): d/dt x(tau_k) = d/dtau x(tau_k)
for r = 2:(Ncheb+1)
    for c = 1:(Ncheb+1)
        M((r-1)*n+(1:n), (c-1)*n+(1:n)) = Dtau(r, c) * eye(n);
    end
end
ev = eig(M);
% Filter physically meaningful band (|Im| < 2*pi*5000, Re > -2000)
mask = abs(imag(ev)) < 2*pi*5000 & real(ev) > -2000;
ev_phys = ev(mask);
maxRe = max(real(ev_phys));
end

function [D, x] = cheb_diff(N)
x = cos(pi*(0:N)/N)';
c = [2; ones(N-1,1); 2] .* (-1).^(0:N)';
X = repmat(x, 1, N+1);
dX = X - X';
D = (c*(1./c)') ./ (dX + eye(N+1));
D = D - diag(sum(D, 2));
end

function S = build_p5_soc(p, x0, u0)
% Extend P5 block linearization to include SOC + FBS curtailment coupling A(idxP, omega_g1)
L = mg_layout(p); par = mg_pack(p); m = p.m; n = p.n; NB = p.NB;
A = mg_jacobian(p, x0, u0, 'cs');
h = 1e-30;
pp = complex(par, 0); pp(2) = pp(2) + 1i*h;
[dx, ~] = mg_core_impl(complex(x0, 0), 0, pp, u0);
Bws = imag(dx)/h;

nG = m*L.Lg; nP = n*L.Lp; nd = nG + nP;
idxG = (1:nG)'; idxP = nG + (1:nP)'; idxN = (nd+1:L.N)';
i_om1 = L.g.omega; % GFM1 omega index (=2)
keepFull = setdiff(1:L.N, L.g.delta);

% Full exact reduced matrix (relative to delta_g1)
Cw_full = zeros(1, L.N); Cw_full(i_om1) = 1;
A_full_cl = A + Bws*Cw_full;
S.A_full_red = A_full_cl(keepFull, keepFull);

% Extract GFL-side FBS coupling column A(idxP, i_om1)
B_p_fbs = A(idxP, i_om1);
B_p_srf = Bws(idxP);
B_p_tot = B_p_srf + B_p_fbs;

% Source block (GFM + Network)
idxS = [idxG; idxN]; ns = numel(idxS); keepS = 2:ns;
As0 = A(idxS, idxS); Bws_s = Bws(idxS);
cw = zeros(1, ns); cw(i_om1) = 1;
S.As_corr = As0(keepS, keepS) + Bws_s(keepS)*cw(keepS);
S.cw = cw(keepS);

% Network input & output mappings for GFL currents
Bnu = zeros(numel(idxN), 2*NB);
for z = 1:NB, Bnu(2*z-1,2*z-1)=1/p.Cb(z); Bnu(2*z,2*z)=1/p.Cb(z); end
Tp = zeros(2*NB, 2*n);
for j = 1:n, Tp(2*p.bus_gfl(j)-1:2*p.bus_gfl(j), 2*j-1:2*j) = eye(2); end
Bsp = [zeros(nG, 2*n); Bnu*Tp];
S.Bsp = Bsp(keepS, :);

Sv = zeros(2*n, ns);
for j = 1:n
    ib = p.bus_gfl(j);
    Sv(2*j-1, nG + 2*ib-1) = 1;
    Sv(2*j,   nG + 2*ib  ) = 1;
end
S.Sv = Sv(:, keepS);

% GFL block matrices
S.Ap = A(idxP, idxP);
Bpv = zeros(nP, 2*n);
Cp = zeros(2*n, nP);
for j = 1:n
    sub = (j-1)*L.Lp + (1:L.Lp);
    ib = p.bus_gfl(j);
    bus = L.b0 + 2*(ib-1) + (1:2);
    Bpv(sub, 2*j-1:2*j) = A(idxP(sub), bus);
    % current linearization
    xsub = x0(idxP(sub));
    del = xsub(L.p.delta); iod = xsub(L.p.iod); ioq = xsub(L.p.ioq);
    c = cos(del); s = sin(del);
    Cp(2*j-1, sub(L.p.delta)) = -(s*iod + c*ioq);
    Cp(2*j,   sub(L.p.delta)) =  (c*iod - s*ioq);
    Cp(2*j-1, sub(L.p.iod))   =  c;  Cp(2*j-1, sub(L.p.ioq)) = -s;
    Cp(2*j,   sub(L.p.iod))   =  s;  Cp(2*j,   sub(L.p.ioq)) =  c;
end
S.Bpv = Bpv; S.Cp = Cp;
S.Bp_w_srf = B_p_srf; S.Bp_w_fbs = B_p_fbs; S.Bp_w_tot = B_p_tot;

% Closed-loop state matrix assembled via L_corr^soc (exact), L_corr_noFBS (omit FBS), L_trad (omit both)
S.A_corr_soc = [S.As_corr, S.Bsp*Cp; Bpv*S.Sv + B_p_tot*S.cw, S.Ap];
S.A_corr_nofbs = [S.As_corr, S.Bsp*Cp; Bpv*S.Sv + B_p_srf*S.cw, S.Ap];
S.A_trad = [As0(keepS,keepS), S.Bsp*Cp; Bpv*S.Sv, S.Ap];
S.n = n;
end

function d = hausdorff_dist(a, b)
d1 = max(arrayfun(@(z) min(abs(z - b)), a));
d2 = max(arrayfun(@(z) min(abs(z - a)), b));
d = max(d1, d2);
end

function [f_w, z_w] = weakest_osc(ev, flo, fhi)
f = abs(imag(ev))/(2*pi);
z = -real(ev) ./ max(abs(ev), 1e-12);
mask = f >= flo & f <= fhi & imag(ev) > 0;
if ~any(mask), f_w = NaN; z_w = NaN; return; end
idx = find(mask);
[z_w, k] = min(z(idx));
f_w = f(idx(k));
end

function [W, P] = gnc_winding_soc(S)
% Augmented GNC winding number of det(I + L_corr^soc(jw)) for w in [0, inf)
P = sum(real(eig(S.As_corr)) > 1e-6) + sum(real(eig(S.Ap)) > 1e-6);
wgrid = [0, 2*pi*logspace(-2, 3.8, 350)];
Is = eye(size(S.As_corr)); Ip = eye(size(S.Ap)); I2n = eye(2*S.n);
dets = zeros(size(wgrid));
for k = 1:numel(wgrid)
    s = 1i*wgrid(k);
    Xs = (s*Is - S.As_corr) \ S.Bsp;
    Zs = S.Sv * Xs;
    Hs = S.cw * Xs;
    Xp_v = (s*Ip - S.Ap) \ S.Bpv;
    Xp_w = (s*Ip - S.Ap) \ S.Bp_w_tot;
    Yv = -S.Cp * Xp_v;
    Yw = -S.Cp * Xp_w;
    Lcorr = Yv*Zs + Yw*Hs;
    dets(k) = det(I2n + Lcorr);
end
ang = unwrap(angle(dets));
% Full contour (-inf, +inf) gives 2x phase change of [0, +inf)
W = (ang(end) - ang(1)) / pi;
end

function [rho_gfl, rho_gfm, alpha] = modal_coupling_soc(S)
[V, D] = eig(S.A_corr_soc);
ev = diag(D);
alpha = max(real(ev));
ns = size(S.As_corr, 1);
Is = eye(ns); Ip = eye(size(S.Ap));
f = abs(imag(ev))/(2*pi);
z = -real(ev) ./ max(abs(ev), 1e-12);
idx = find(imag(ev) > 0 & f >= 0.5 & f <= 80 & z < 0.80);
rho_gfl = 0; rho_gfm = 0;
for k = idx(:).'
    s = ev(k);
    % Classify mode by eigenvector energy in GFL vs Source
    e_gfl = norm(V(ns+1:end, k))^2 / max(norm(V(:, k))^2, 1e-12);
    Xs = (s*Is - S.As_corr) \ S.Bsp;
    Zs = S.Sv * Xs; Hs = S.cw * Xs;
    Yv = -S.Cp * ((s*Ip - S.Ap) \ S.Bpv);
    Yw = -S.Cp * ((s*Ip - S.Ap) \ S.Bp_w_tot);
    M_v = Yv*Zs; M_w = Yw*Hs;
    [U, ~, Wv] = svd(eye(2*S.n) + M_v + M_w);
    u = Wv(:, end); w = U(:, end);
    a_v = abs(w' * M_v * u);
    a_w = abs(w' * M_w * u);
    rho = a_w / max(a_v + a_w, 1e-12);
    if e_gfl > 0.5
        rho_gfl = max(rho_gfl, rho);
    else
        rho_gfm = max(rho_gfm, rho);
    end
end
end
