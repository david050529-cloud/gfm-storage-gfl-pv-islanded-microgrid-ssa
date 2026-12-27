function chk = mg_jac_check(p, x0)
%MG_JAC_CHECK  Jacobian 独立校核：复步微分 vs 中心差分（缩放范数与逐块误差）。
if nargin < 2 || isempty(x0), x0 = mg_init_guess(p); end
[x0, ~, info] = mg_equilibrium(p, x0, false); p = info.p;
u0 = [1; 1; zeros(p.m+p.n,1)];
L = mg_layout(p);
Acs = mg_jacobian(p, x0, u0, 'cs');
Acd = mg_jacobian(p, x0, u0, 'central');
D = diag(L.scale);
Asc = D\Acs*D; Asd = D\Acd*D;
chk.relF  = norm(Asc - Asd, 'fro')/max(norm(Asc,'fro'), realmin);
chk.maxRel= max(abs(Asc(:)-Asd(:)))/max(max(abs(Asc(:))), realmin);
chk.maxAbsScaled = max(abs(Asc(:)-Asd(:)));
chk.N = L.N;
R = mg_eigs(p, x0, u0, 'cs');
chk.lam = R.lam;
chk.gauge = R.lam(R.ig);
% 与 Simulink linearize（如模型存在）另行比较，见 validate_simulink.m
fprintf('Jacobian check N=%d: relF=%.3e maxRel=%.3e maxAbsScaled=%.3e gaugeZero=%.2e%+.2ej\n', ...
    L.N, chk.relF, chk.maxRel, chk.maxAbsScaled, real(chk.gauge), imag(chk.gauge));
end
