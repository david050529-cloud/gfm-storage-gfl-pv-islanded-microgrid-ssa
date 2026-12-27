function [A, B] = mg_jacobian(p, x0, u0, mode)
%MG_JACOBIAN  在平衡点处求全阶状态矩阵 A = df/dx（可选输入矩阵 B = df/du）。
%
%   A = mg_jacobian(p, x0, u0, 'cs')        复步微分（默认，精度接近机器）
%   A = mg_jacobian(p, x0, u0, 'central')   中心差分（独立校核）
%   [A, B] = mg_jacobian(...)
%
%   mg_core_impl 在平衡点邻域内仅含解析运算（sin/cos/多项式/线性），
%   非光滑 max/clamp 均处于未激活侧，因此复步微分 = 解析 Jacobian（至舍入）。

if nargin < 2 || isempty(x0), error('需要平衡点 x0'); end
if nargin < 3 || isempty(u0), u0 = [1; 1; zeros(p.m+p.n,1)]; end
if nargin < 4 || isempty(mode), mode = 'cs'; end
L = mg_layout(p);
par = mg_pack(p);
N = L.N;
mu = numel(u0);

A = zeros(N,N);
B = zeros(N,mu);
if strcmpi(mode,'cs')
    h = 1e-30;
    for j = 1:N
        xp = complex(x0, 0); xp(j) = xp(j) + 1i*h;
        [dx, ~] = mg_core_impl(xp, 0, par, u0);
        A(:,j) = imag(dx)/h;
    end
    if nargout > 1
        for j = 1:mu
            up = complex(u0, 0); up(j) = up(j) + 1i*h;
            [dx, ~] = mg_core_impl(x0, 0, par, up);
            B(:,j) = imag(dx)/h;
        end
    end
elseif strcmpi(mode,'central')
    sc = L.scale;
    for j = 1:N
        hj = 1e-6*max(abs(x0(j)), sc(j));
        xp = x0; xm = x0; xp(j) = xp(j)+hj; xm(j) = xm(j)-hj;
        [dxp, ~] = mg_core_impl(xp, 0, par, u0);
        [dxm, ~] = mg_core_impl(xm, 0, par, u0);
        A(:,j) = (dxp - dxm)/(2*hj);
    end
    if nargout > 1
        for j = 1:mu
            hj = 1e-6*max(abs(u0(j)), 1);
            up = u0; um = u0; up(j) = up(j)+hj; um(j) = um(j)-hj;
            [dxp, ~] = mg_core_impl(x0, 0, par, up);
            [dxm, ~] = mg_core_impl(x0, 0, par, um);
            B(:,j) = (dxp - dxm)/(2*hj);
        end
    end
else
    error('未知微分模式 %s', mode);
end
end
