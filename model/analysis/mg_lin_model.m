function sys = mg_lin_model(p, x0, u0)
%MG_LIN_MODEL  由复步 Jacobian 构造 LTI 小信号模型 (A,B,C,D)。
%   y 为 mg_core_impl 的观测量 [Pg;Qg;wg;Ppv;Qpv;wpl;Vbus;fbus;Prl;Qrl]。
if nargin < 3 || isempty(u0), u0 = [1; 1; zeros(p.m+p.n,1)]; end
L = mg_layout(p); par = mg_pack(p);
N = L.N; mu = numel(u0);
[A, B] = mg_jacobian(p, x0, u0, 'cs');
h = 1e-30;
[~, y0] = mg_core_impl(x0, 0, par, u0);
ny = numel(y0);
C = zeros(ny, N);
for j = 1:N
    xp = complex(x0, 0); xp(j) = xp(j) + 1i*h;
    [~, yp] = mg_core_impl(xp, 0, par, u0);
    C(:,j) = imag(yp)/h;
end
D = zeros(ny, mu);
for j = 1:mu
    up = complex(u0, 0); up(j) = up(j) + 1i*h;
    [~, yp] = mg_core_impl(x0, 0, par, up);
    D(:,j) = imag(yp)/h;
end
sys = struct('A', A, 'B', B, 'C', C, 'D', D, 'y0', real(y0), 'ny', ny, 'mu', mu);
end
