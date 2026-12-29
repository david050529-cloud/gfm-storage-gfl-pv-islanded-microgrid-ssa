function [x0, ws, info] = mg_equilibrium(p, xguess, verbose)
%MG_EQUILIBRIUM  求自治系统的定常平衡点（含未知稳态频率 omega_s 与坐标规范）。
%
%   [x0, ws, info] = mg_equilibrium(p)
%   [x0, ws, info] = mg_equilibrium(p, xguess)
%
%   未知量 z = [x; ws]，方程 [F(x,ws); v_b1,q] = 0：
%     * F = f(x; ws) 为全阶非线性 RHS（ws 固定于公共轴系转速）
%     * 添加 v_b1,q = 0 作为坐标规范（消除全局旋转平移 1 维零空间）
%   返回更新后的 p（p.ws = ws）在 info.p 中。

% soc_mode=2 的 E 层 SOC 对非零功率不可能平衡（SOCdot=-Pf/E≠0），
% 因此先按 soc_mode=1（冻结当前 SOC）求解电气平衡点，再在状态末尾附加 SOC 初值。
is_soc2 = isfield(p,'soc_mode') && p.soc_mode > 1.5;
p_solve = p;
if is_soc2
    p_solve.soc_mode = 1;
end
if nargin < 2 || isempty(xguess), xguess = mg_init_guess(p_solve); end
if nargin < 3, verbose = false; end

L  = mg_layout(p_solve);
par = mg_pack(p_solve);
u0 = [1; 1; zeros(p.m + p.n, 1)];
sc = mg_eq_scale(p_solve);
vbq1 = L.b0 + 2;             % Bus1.v_q 状态索引
pv0  = p.Vpk;

    function r = res(z)
        par(2) = z(end);
        [dx, ~] = mg_core_impl(z(1:end-1), 0, par, u0);
        r = [dx ./ sc; z(vbq1)/pv0];
    end

z0 = [xguess; p.ws];
opt = optimoptions('fsolve', 'Algorithm', 'trust-region-dogleg', ...
    'Display', char("off"), 'FunctionTolerance', 1e-13, 'StepTolerance', 1e-14, ...
    'OptimalityTolerance', 1e-13, 'MaxIterations', 800, ...
    'MaxFunctionEvaluations', 4e5);
if verbose
    opt.Display = 'iter';
end
lastwarn('');
[z, fval, exitflag, output] = fsolve(@res, z0, opt);
x0 = z(1:end-1); ws = z(end);

info.exitflag  = exitflag;
info.iterations= output.iterations;
info.funcCount = output.funcCount;
info.fval      = fval;
info.message   = lastwarn;
info.p         = p;
info.p.ws      = ws;
if is_soc2
    % 附加 E 层 SOC 初值；电气部分仍按冻结 SOC 的平衡点启动
    x0 = [x0; p.soc_init(:)];
    info.p.soc_mode = 2;
    par2 = mg_pack(info.p);
    [dx, y] = mg_core_impl(x0, 0, par2, u0);
    info.residual_inf = max(abs(dx(1:end-p.m)));
    info.soc_derivative = dx(end-p.m+1:end);
else
    par2 = mg_pack(info.p);
    [dx, y] = mg_core_impl(x0, 0, par2, u0);
    info.residual_inf = max(abs(dx));
end
info.gauge_vbq1   = x0(vbq1);
info.y0 = y;
info.u0 = u0;
info.N = numel(x0);
info.warn = lastwarn;
end
