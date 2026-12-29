function R = mg_eigs(p, x0, u0, mode)
%MG_EIGS  全阶小信号特征值、阻尼、频率、参与因子（状态缩放改善数值条件）。
%
%   R = mg_eigs(p, x0)                 复步 Jacobian
%   R = mg_eigs(p, x0, u0, 'central')  中心差分独立校核
%
%   注意：孤岛公共轴系下含 1 个全局旋转坐标规范零模（R.ig），
%   稳定性谱横坐标 R.alpha 与非零模最小阻尼 R.zeta_min 均剔除该零模。

if nargin < 3 || isempty(u0), u0 = [1; 1; zeros(p.m+p.n,1)]; end
if nargin < 4 || isempty(mode), mode = 'cs'; end
% soc_mode=2 时 SOC 为 E 层慢状态；F 层小信号分析冻结 SOC（只保留电气状态）。
if isfield(p,'soc_mode') && p.soc_mode > 1.5
    if nargin >= 2 && ~isempty(x0) && numel(x0) >= p.m
        p.soc_init = x0(end-p.m+1:end);
    end
    p.soc_mode = 1;
end
L = mg_layout(p);
if nargin < 2 || isempty(x0) || numel(x0) > L.N
    % 平衡点含 SOC 附加状态时截断；全阶 F 层分析不包含 SOC 状态
    if nargin >= 2 && ~isempty(x0) && numel(x0) > L.N
        x0 = x0(1:L.N);
    end
end
if nargin < 2 || isempty(x0), x0 = mg_equilibrium(p); end
A = mg_jacobian(p, x0, u0, mode);
sc = L.scale;
As = diag(1./sc) * A * diag(sc);

[V, D] = eig(As);
lam = diag(D);
[lam, ord] = sort(lam, 'descend');   % 按实部降序（稳定→靠近虚轴靠前）
V = V(:, ord);
W = inv(V);                         % 左特征向量按行存储: W*As = diag(lam)*W
pf = abs(V) .* abs(W.');            % pf(k,i) = |v_ki||w_ik|
pf = pf ./ max(sum(pf,1), realmin);

% 坐标规范零模：模最小且接近 0
[~, ig] = min(abs(lam));
isgauge = false(size(lam));
if abs(lam(ig)) < 1e-6
    isgauge(ig) = true;
end
nz = ~isgauge;
sigma = real(lam);
zeta = nan(size(lam));
ix = abs(imag(lam)) > 1e-9;
zeta(ix) = -sigma(ix)./abs(lam(ix));
freq = abs(imag(lam))/(2*pi);

R.A = A; R.lam = lam; R.zeta = zeta; R.freq = freq;
R.V = V; R.W = W; R.pf = pf; R.labels = L.labels; R.scale = sc;
R.ig = ig; R.isgauge = isgauge;
if any(nz)
    R.alpha = max(sigma(nz));
    zmin = min(zeta(nz & ix));
    R.zeta_min = zmin;
    [~, iz] = min(zeta + (~(nz & ix))*1e9);
    R.zeta_min_idx = iz;
    R.zeta_min_freq = freq(iz);
end
R.N = L.N;
R.npos = sum(sigma(nz & ~ix) > 1e-9) + sum(sigma(ix) > 1e-9);
R.nstab = all(sigma(nz) < 1e-7);
end
