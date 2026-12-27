function [fr_err, z_err, rel_lam] = mg_p5_eigerr(lam_full, lam_approx, fmin, fmax, zmax)
%MG_P5_EIGERR  全阶模态 vs 近似（传统/解耦）模态的逐模态误差。
%   仅取正虚部、振荡且 f∈[fmin,fmax)、ζ<zmax 的全阶模态；最近邻匹配 |λ-λ_approx|。
if nargin < 3 || isempty(fmin), fmin = 0; end
if nargin < 4 || isempty(fmax), fmax = inf; end
if nargin < 5 || isempty(zmax), zmax = 0.95; end
lam_full = lam_full(:); lam_approx = lam_approx(:);
f = abs(imag(lam_full))/(2*pi);
z = -real(lam_full)./max(abs(lam_full),realmin);
sel = find(imag(lam_full) > 1e-9 & f >= fmin & f < fmax & z < zmax);
fr_err = nan(numel(sel),1); z_err = fr_err; rel_lam = fr_err;
for k = 1:numel(sel)
    i = sel(k);
    [~,j] = min(abs(lam_full(i) - lam_approx));
    lt = lam_approx(j);
    ft = abs(imag(lt))/(2*pi);
    fr_err(k) = abs(ft - f(i))/max(f(i),1e-9);
    if abs(imag(lt)) > 1e-9
        zt = -real(lt)/abs(lt);
        z_err(k) = abs(zt - z(i));
    else
        z_err(k) = NaN;      % 近似把振荡模态变成实根：阻尼差无定义
    end
    rel_lam(k) = abs(lt - lam_full(i))/abs(lam_full(i));
end
end
