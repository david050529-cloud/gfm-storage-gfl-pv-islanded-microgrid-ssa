function [Jrob, info] = mg_cosim_robust_objective(z, conditions)
%MG_COSIM_ROBUST_OBJECTIVE  P7.5 鲁棒协同优化：多工况最差 J 的最小值最大化。
%   conditions 默认：nominal, loweta18, loweta20, pv12, cpl1, f2nominal
%   每个工况的 theta0 为该工况默认参数（Sg 工况已缩放 M/m/n_q）；
%   优化变量 z=ln(theta/theta0)，theta=[M,D,tau_wh,Rv,Lv,Kp_pll,Ki_pll,Kpvg,Kpig]。
if nargin < 2 || isempty(conditions)
    conditions = {'nominal','loweta18','loweta20','pv12','cpl1','f2nominal','pv12cpl1','pll120'};
end
if ~iscell(conditions), conditions = cellstr(conditions); end
Jc = nan(1,numel(conditions)); zc = nan(1,numel(conditions));
ac = nan(1,numel(conditions)); fc = nan(1,numel(conditions)); vc = nan(1,numel(conditions));
thetas = cell(1,numel(conditions));
for c = 1:numel(conditions)
    [p0, tag] = cond_base(conditions{c});
    th0 = [p0.M, p0.D, p0.tau_wh, p0.Rv, p0.Lv, p0.Kp_pll, p0.Ki_pll, p0.Kpvg, p0.Kpig];
    th = th0 .* exp(z(:).');
    p = p0;
    p.M=th(1); p.D=th(2); p.tau_wh=th(3); p.Rv=th(4); p.Lv=th(5);
    p.Kp_pll=th(6); p.Ki_pll=th(7); p.Kpvg=th(8); p.Kpig=th(9);
    thetas{c} = th;
    rr = mg_probe(p,false,0);
    if ~rr.ok, Jc(c) = -1e3; continue; end
    R = rr.R; idx = find(~R.isgauge & R.freq>0.2 & R.freq<500);
    if isempty(idx), Jc(c) = -1e3; continue; end
    zm = min(R.zeta(idx)); am = -rr.alpha;
    y = rr.y0; m=p.m; n=p.n; NB=p.NB; Vbus = y(3*m+3*n + (1:NB));
    Vmin = min(Vbus); f0 = rr.ws/(2*pi);
    J = zm + 0.02*min(am,15);
    if rr.alpha >= 0 || rr.npos > 0, J = J - 100; end
    if isempty(strfind(conditions{c},'loweta'))
        if f0 < 49.4 || f0 > 50.6, J = J - 20*(abs(f0-50) - 0.6); end
        if Vmin < 0.89*p.Vpk, J = J - 20*(0.89*p.Vpk - Vmin)/p.Vpk; end
    end
    if p.Lv > 2.0e-3, J = J - 0.05*(p.Lv-2e-3)/1e-3; end
    Jc(c) = J; zc(c) = zm; ac(c) = rr.alpha; fc(c) = f0; vc(c) = Vmin;
end
Jrob = min(Jc) + 0.02*mean(Jc);
info.Jc = Jc; info.conditions = conditions; info.zeta = zc; info.alpha = ac;
info.f0 = fc; info.Vmin = vc; info.thetas = thetas;
end

function [p0, tag] = cond_base(cond)
switch cond
    case 'nominal'
        p0 = mg_default_params('extension');
    case 'loweta18'
        p0 = mg_default_params('extension'); p0 = set_sg(p0,18e3);
    case 'loweta20'
        p0 = mg_default_params('extension'); p0 = set_sg(p0,20e3);
    case 'loweta25'
        p0 = mg_default_params('extension'); p0 = set_sg(p0,25e3);
    case 'pv12'
        p0 = mg_default_params('extension','Pp',1.2*100e3*ones(3,1));
    case 'cpl1'
        p0 = mg_default_params('extension','lambda',ones(3,1));
    case 'f2nominal'
        p0 = mg_default_params('extension','eps_d',1);
    case 'pv12cpl1'
        p0 = mg_default_params('extension','lambda',ones(3,1),'Pp',1.2*100e3*ones(3,1));
    case 'pll120'
        p0 = mg_default_params('extension'); sc = 120/12;
        p0.Kp_pll = p0.Kp_pll0*sc; p0.Ki_pll = p0.Ki_pll0*sc^2;
    case 'd0'
        p0 = mg_default_params('extension','eps_d',0);
    otherwise
        error('未知工况 %s',cond);
end
tag = cond;
end

function p = set_sg(p, Sg)
p.Sg = Sg; p.M = 2*p.Hg*Sg/p.w0; p.m_droop = 0.01*p.w0/Sg; p.n_q = 0.02*p.Vpk/Sg;
end
