function R = stage5_ft_msmr(p, x_eq, u_eq, t_eq, r_F)
%STAGE5_FT_MSMR  Compare 4 model-order-reduction strategies on 85-state Stage-5 MCCA model.
%   R0: Full 85-state linearized Jacobian (exact reference)
%   R1: Static Schur complement (eliminate all fast states F, keep slow+interface S)
%   R2: Unweighted SEMS-like balanced truncation (balred Truncate on fast block F)
%   R3: Proposed FT-MSMR (Three-zone time-scale + frequency-weighted SPA balanced residual)
%       Zone S (exact physical retention): GFM swing/power/washout, GFL PLL, SOC,
%              grid tie current, STS conductance, pre-sync PI/filters (25 states GC).
%       Zone F (reduced with MatchDCGain + [0.2, 60] Hz weighting): LCL, inner PI, lines, loads (60 states).

if nargin < 5 || isempty(r_F), r_F = 8; end
L = stage5_layout(p);
par = stage5_mcca_pack(p);
N = L.N;
assert(numel(x_eq) == N, 'State dimension mismatch.');

% Linearize full 85-state system with central finite differences
A = zeros(N, N);
h = 1e-6;
for j = 1:N
    dx = zeros(N, 1); dx(j) = h * max(1, abs(x_eq(j)));
    fp = mg_core_stage5_mcca(x_eq + dx, t_eq, par, u_eq);
    fm = mg_core_stage5_mcca(x_eq - dx, t_eq, par, u_eq);
    A(:, j) = (fp - fm) / (2*dx(j));
end

% Also compute numerical input/output matrices for freq-response (load step u(1) -> Vpcc, f1, Pcc)
hu = 1e-5;
u_p = u_eq; u_p(1) = u_eq(1) + hu;
u_m = u_eq; u_m(1) = u_eq(1) - hu;
B = (mg_core_stage5_mcca(x_eq, t_eq, par, u_p) - mg_core_stage5_mcca(x_eq, t_eq, par, u_m)) / (2*hu);
% Output y_sel = [f_GFM1(Hz), Vpcc(V), Pcc(kW)]
C = zeros(3, N);
for j = 1:N
    dx = zeros(N, 1); dx(j) = h * max(1, abs(x_eq(j)));
    [~, yp] = mg_core_stage5_mcca(x_eq + dx, t_eq, par, u_eq);
    [~, ym] = mg_core_stage5_mcca(x_eq - dx, t_eq, par, u_eq);
    dy = (yp - ym) / (2*dx(j));
    C(1, j) = dy(5) / (2*pi);
    C(2, j) = dy(L.Vpcc_y);
    C(3, j) = dy(L.Pcc_y) / 1e3;
end
[~, yp] = mg_core_stage5_mcca(x_eq, t_eq, par, u_p);
[~, ym] = mg_core_stage5_mcca(x_eq, t_eq, par, u_m);
D = [ (yp(5)-ym(5))/(2*pi); yp(L.Vpcc_y)-ym(L.Vpcc_y); (yp(L.Pcc_y)-ym(L.Pcc_y))/1e3 ] / (2*hu);

% Diagonal similarity scaling for numerical conditioning
sc = max(abs(x_eq), 1.0);
As = diag(1./sc) * A * diag(sc);
Bs = B ./ sc;
Cs = C * diag(sc);

% Zone S: physically retained slow + grid-interface states (25 states)
S = [];
for g = 1:p.m
    off = L.off_gfm(g);
    S = [S, off + (1:5)]; %#ok<AGROW>  delta, omega, Pf, Qf, xwh
end
for j = 1:p.n
    off = L.off_gfl(j);
    S = [S, off + (1:2)]; %#ok<AGROW>  delta, xi_pll
end
S = [S, L.s0 + (1:p.m), L.ig_d, L.ig_q, L.ksw, L.xth, L.dw, L.xv, L.dv];
S = unique(S);
F = setdiff(1:N, S);
nS = numel(S);

Ass = As(S, S); Asf = As(S, F); Afs = As(F, S); Aff = As(F, F);
B_S = Bs(S); B_F = Bs(F);
C_S = Cs(:, S); C_F = Cs(:, F);

% R0: Full 85-state system
sys0 = ss(As, Bs, Cs, D);
ev0 = eig(As);

% R1: Static Schur complement (r = nS = 25)
X_sf = Asf / Aff;
Ar1 = Ass - X_sf * Afs;
Br1 = B_S - X_sf * B_F;
Cr1 = C_S - C_F * (Aff \ Afs);
Dr1 = D   - C_F * (Aff \ B_F);
sys1 = ss(Ar1, Br1, Cr1, Dr1);
ev1 = eig(Ar1);

% Build fast-subsystem realization (F block with inputs [x_S; u] and outputs [y_sf; y_F])
nF = numel(F);
B_inF = [Afs, B_F];
C_outF = [Asf; C_F];
D_outF = zeros(nS + size(Cs, 1), nS + size(Bs, 2));
sysF = ss(Aff, B_inF, C_outF, D_outF);
% Balance / reduce fast block with unweighted truncate (R2: SEMS-like balred)
optTrunc = balredOptions('StateElimMethod', 'Truncate');
optSPA   = balredOptions('StateElimMethod', 'MatchDC', ...
                         'FreqIntervals', [0.2*2*pi, 60*2*pi]);

% Guard in case Aff has any near-zero mode (e.g. disconnected state)
maxRe_F = max(real(eig(Aff)));
if maxRe_F < -1e-6
    sysF2 = balred(sysF, r_F, optTrunc);
    sysF3 = balred(sysF, r_F, optSPA);
    % Close loop for R2 and R3
    [Ar2, Br2, Cr2, Dr2] = close_sf(Ass, B_S, C_S, D, sysF2, nS);
    [Ar3, Br3, Cr3, Dr3] = close_sf(Ass, B_S, C_S, D, sysF3, nS);
    sys2 = ss(Ar2, Br2, Cr2, Dr2); ev2 = eig(Ar2);
    sys3 = ss(Ar3, Br3, Cr3, Dr3); ev3 = eig(Ar3);
else
    sys2 = sys1; ev2 = ev1;
    sys3 = sys1; ev3 = ev1;
end

% Frequency grid (0.1 - 100 Hz) for Hinf-like max relative error
wgrid = 2*pi*logspace(-1, 2, 120);
G0 = freqresp(sys0, wgrid);
G1 = freqresp(sys1, wgrid);
G2 = freqresp(sys2, wgrid);
G3 = freqresp(sys3, wgrid);
norm0 = max(squeeze(vecnorm(G0, 2, 1)));
hinf1 = max(squeeze(vecnorm(G1 - G0, 2, 1))) / max(norm0, 1e-12);
hinf2 = max(squeeze(vecnorm(G2 - G0, 2, 1))) / max(norm0, 1e-12);
hinf3 = max(squeeze(vecnorm(G3 - G0, 2, 1))) / max(norm0, 1e-12);

% DC gain relative error (at w = 1e-3 rad/s to avoid exact 0 from SOC drift)
w_dc = 1e-2;
g0dc = squeeze(freqresp(sys0, w_dc));
dc1 = norm(squeeze(freqresp(sys1, w_dc)) - g0dc) / max(norm(g0dc), 1e-12);
dc2 = norm(squeeze(freqresp(sys2, w_dc)) - g0dc) / max(norm(g0dc), 1e-12);
dc3 = norm(squeeze(freqresp(sys3, w_dc)) - g0dc) / max(norm(g0dc), 1e-12);

% Dominant oscillatory mode matching (0.5 - 20 Hz, zeta < 0.90)
[me1, ze1, nm1, dom_tbl] = match_modes(ev0, ev1, 0.5, 20);
[me2, ze2, nm2, ~]       = match_modes(ev0, ev2, 0.5, 20);
[me3, ze3, nm3, ~]       = match_modes(ev0, ev3, 0.5, 20);

% Step-response time-domain RMSE (0 to 2 s, 201 pts, step on load admittance)
ts = linspace(0, 2.0, 401);
y0 = step(sys0, ts); y1 = step(sys1, ts); y2 = step(sys2, ts); y3 = step(sys3, ts);
rms0 = sqrt(mean(y0.^2, 1));
rmse1 = mean(sqrt(mean((y1 - y0).^2, 1)) ./ max(rms0, 1e-6));
rmse2 = mean(sqrt(mean((y2 - y0).^2, 1)) ./ max(rms0, 1e-6));
rmse3 = mean(sqrt(mean((y3 - y0).^2, 1)) ./ max(rms0, 1e-6));

% Benchmark solve time (100x step response of reduced vs full)
tic; for q = 1:5, step(sys0, ts); end; t0_s = toc/5;
tic; for q = 1:5, step(sys1, ts); end; t1_s = toc/5;
tic; for q = 1:5, step(sys2, ts); end; t2_s = toc/5;
tic; for q = 1:5, step(sys3, ts); end; t3_s = toc/5;

R = struct();
R.N_full = N; R.nS = nS; R.r_F = r_F; R.maxRe_F = maxRe_F;
R.order = [N, size(sys1.A,1), size(sys2.A,1), size(sys3.A,1)];
R.compress_pct = 100 * (1 - R.order / N);
R.hinf_rel = [0, hinf1, hinf2, hinf3];
R.dc_rel   = [0, dc1, dc2, dc3];
R.mode_lam_rel = [0, me1, me2, me3];
R.mode_zeta_abs = [0, ze1, ze2, ze3];
R.n_matched = [nm1, nm1, nm2, nm3];
R.step_nrmse = [0, rmse1, rmse2, rmse3];
R.step_time_ms = 1e3 * [t0_s, t1_s, t2_s, t3_s];
R.speedup = t0_s ./ max([t0_s, t1_s, t2_s, t3_s], 1e-9);
R.ev = {ev0, ev1, ev2, ev3};
R.sys = {sys0, sys1, sys2, sys3};
R.dom_tbl = dom_tbl;
R.ts = ts; R.y = {y0, y1, y2, y3};
R.wgrid = wgrid; R.G = {G0, G1, G2, G3};
end

function [Ac, Bc, Cc, Dc] = close_sf(Ass, B_S, C_S, D, sysFr, nS)
[Af, Bf, Cf, Df] = ssdata(sysFr);
Bfs = Bf(:, 1:nS); Bfu = Bf(:, nS+1:end);
Csf = Cf(1:nS, :); Cfy = Cf(nS+1:end, :);
Dsf = Df(1:nS, 1:nS); Dsu = Df(1:nS, nS+1:end);
Dys = Df(nS+1:end, 1:nS); Dyu = Df(nS+1:end, nS+1:end);
Ac = [Ass + Dsf, Csf; Bfs, Af];
Bc = [B_S + Dsu; Bfu];
Cc = [C_S + Dys, Cfy];
Dc = D + Dyu;
end

function [max_lam_err, max_zeta_err, n_match, tbl] = match_modes(ev_full, ev_red, fmin, fmax)
sel = find(imag(ev_full) > 1e-6);
f_hz = imag(ev_full(sel)) / (2*pi);
z_f  = -real(ev_full(sel)) ./ abs(ev_full(sel));
keep = sel(f_hz >= fmin & f_hz <= fmax & z_f < 0.90);
red_pos = ev_red(imag(ev_red) > 1e-6);
n_match = numel(keep);
if n_match == 0 || isempty(red_pos)
    max_lam_err = NaN; max_zeta_err = NaN; tbl = table(); return;
end
lam_err = zeros(n_match, 1);
zeta_err = zeros(n_match, 1);
full_l = ev_full(keep);
red_l = zeros(n_match, 1);
for k = 1:n_match
    l0 = full_l(k);
    [~, im] = min(abs(red_pos - l0));
    lr = red_pos(im);
    red_l(k) = lr;
    lam_err(k) = abs(lr - l0) / abs(l0);
    zeta_err(k) = abs((-real(lr)/abs(lr)) - (-real(l0)/abs(l0)));
end
max_lam_err = max(lam_err);
max_zeta_err = max(zeta_err);
tbl = table(real(full_l), imag(full_l)/(2*pi), -real(full_l)./abs(full_l), ...
            real(red_l), imag(red_l)/(2*pi), -real(red_l)./abs(red_l), lam_err, zeta_err, ...
            'VariableNames', {'full_sigma','full_f_Hz','full_zeta','red_sigma','red_f_Hz','red_zeta','lam_rel_err','zeta_abs_err'});
end
