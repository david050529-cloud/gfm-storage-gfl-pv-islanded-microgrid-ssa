function [J, info] = mg_cosim_objective(z, kind)
%MG_COSIM_OBJECTIVE  P7.5 协同优化目标（最大化 J，patternsearch 中用 -J）。
%   z = ln(theta/theta0)，theta = [M, D, tau_wh, Rv, Lv, Kp_pll, Ki_pll, Kpvg, Kpig]
%   目标 J = zeta_min_low + 0.02*min(alpha_margin,15)，带稳定/频率/电压惩罚。
if nargin < 2 || isempty(kind), kind = 'extension'; end
p0 = mg_default_params(kind);
th0 = [p0.M, p0.D, p0.tau_wh, p0.Rv, p0.Lv, p0.Kp_pll, p0.Ki_pll, p0.Kpvg, p0.Kpig];
th = th0 .* exp(z(:).');
p = p0;
p.M = th(1); p.D = th(2); p.tau_wh = th(3); p.Rv = th(4); p.Lv = th(5);
p.Kp_pll = th(6); p.Ki_pll = th(7); p.Kpvg = th(8); p.Kpig = th(9);
info = struct('z',z(:).','theta',th,'ok',false,'J',-1e3,'zeta_min_low',NaN,'alpha',NaN,'f0',NaN,'Vmin',NaN);
rr = mg_probe(p,false,0);
if ~rr.ok
    J = -1e3; info.J = J; return;
end
R = rr.R; idx = find(~R.isgauge & R.freq>0.2 & R.freq<500);
if isempty(idx), J=-1e3; return; end
zm = min(R.zeta(idx)); am = -rr.alpha;
y = rr.y0; m=p.m; n=p.n; NB=p.NB;
Vbus = y(3*m+3*n + (1:NB));
Vmin = min(Vbus); f0 = rr.ws/(2*pi);
J = zm + 0.02*min(am,15);
if rr.alpha >= 0, J = J - 100; end
if f0 < 49.8 || f0 > 50.2
    J = J - 20*(abs(f0-50) - 0.2);
end
if Vmin < 0.90*p.Vpk
    J = J - 20*(0.90*p.Vpk - Vmin)/p.Vpk;
end
% 防止参数跑到物理无意义区：约束 LCL 谐振频率与电流幅值等可另加；此处仅软惩罚过小/过大虚拟阻抗
if p.Lv > 2.0e-3, J = J - 0.05*(p.Lv-2e-3)/1e-3; end
info.ok = true; info.J = J; info.zeta_min_low = zm; info.alpha = rr.alpha;
info.f0 = f0; info.Vmin = Vmin; info.y0 = y; info.R = R; info.p = rr.p;
info.npos = rr.npos;
end
