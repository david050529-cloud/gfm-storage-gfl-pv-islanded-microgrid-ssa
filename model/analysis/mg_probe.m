function rep = mg_probe(p, verbose, nprint)
%MG_PROBE  求平衡点 + 全阶特征值，并打印/返回最靠近虚轴的若干模态。
if nargin < 2 || isempty(verbose), verbose = true; end
if nargin < 3 || isempty(nprint), nprint = 4; end
rep = struct('ok', false, 'alpha', NaN, 'zeta_min', NaN, 'zeta_min_freq', NaN, 'npos', NaN);
[x0, ws, info] = mg_equilibrium(p, [], false);
rep.ws = ws; rep.info = info; rep.x0 = x0;
if ~isfinite(info.residual_inf) || info.residual_inf > 1e-6 || info.exitflag < 1
    if verbose
        fprintf('  [EQ FAIL] res=%.3e exit=%d cap=%g\n', info.residual_inf, info.exitflag, ws);
    end
    return;
end
p2 = info.p;
R = mg_eigs(p2, x0);
rep.ok = true; rep.R = R; rep.p = p2; rep.y0 = info.y0;
rep.alpha = R.alpha; rep.zeta_min = R.zeta_min;
rep.zeta_min_freq = R.zeta_min_freq; rep.npos = R.npos;
if verbose
    fprintf('  alpha=%9.3f zmin=%7.3f @f=%6.2f Hz npos=%d f0=%.4f Hz res=%.1e\n', ...
        R.alpha, R.zeta_min, R.zeta_min_freq, R.npos, ws/(2*pi), info.residual_inf);
    idx = find(~R.isgauge);
    t = sortrows([idx, real(R.lam(idx)), imag(R.lam(idx)), R.zeta(idx), R.freq(idx)], -2);
    for k = 1:min(nprint, size(t,1))
        i = t(k,1); [~,ii] = max(R.pf(:,i));
        fprintf('     lam=%+9.2f%+9.2fj f=%7.2f z=%7.3f dom=%s\n', ...
            real(R.lam(i)), imag(R.lam(i)), R.freq(i), R.zeta(i), R.labels{ii});
    end
end
end
