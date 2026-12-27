function [maxfr, maxze, maxrl, info] = mg_decoupling_error(p, fmax, zmax)
%MG_DECOUPLING_ERROR  解耦近似误差：GFM+网络 与 GFL 本地状态块解耦后的特征值 vs 全阶。
%   解耦模型：A_GG = 删去 GFL 状态后的 GFM+网络子矩阵（其物理零模剔除）；
%             A_FF = 各 GFL 本地子块（GFL 端口接理想母线时的模态）。
%   对全阶 f∈[0.5,fmax] Hz、ζ<zmax 的弱/中阻尼振荡模态，最近邻匹配解耦候选谱。
if nargin < 2 || isempty(fmax), fmax = 60; end
if nargin < 3 || isempty(zmax), zmax = 0.9; end
[x0,~,info] = mg_equilibrium(p);
maxfr = NaN; maxze = NaN; maxrl = NaN;
if info.exitflag < 1 || info.residual_inf > 1e-6, return; end
p = info.p; L = mg_layout(p); R = mg_eigs(p,x0);
A = mg_jacobian(p,x0,info.u0,'cs');
nG = p.m*L.Lg; nP = p.n*L.Lp; idxP = nG+(1:nP); idxS = setdiff(1:L.N,idxP);
evS = eig(A(idxS,idxS)); evS = evS(abs(evS) > 1e-6);
evF = eig(A(idxP,idxP)); cand = [evS(:); evF(:)];
lf = R.lam(~R.isgauge);
[fe,ze,rl] = mg_p5_eigerr(lf, cand, 0.5, fmax, zmax);
if ~isempty(fe)
    maxfr = max(fe,[],'omitnan'); maxze = max(ze,[],'omitnan'); maxrl = max(rl,[],'omitnan');
end
info.p = p; info.alpha = R.alpha; info.x0 = x0; info.R = R;
end
