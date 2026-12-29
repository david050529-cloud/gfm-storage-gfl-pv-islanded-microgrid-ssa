function [Jrob, info] = mg_cosim_robust_objective4(z, conditions, vset)
%MG_COSIM_ROBUST_OBJECTIVE4  zrob4 鲁棒协同优化目标（gfm_gfl_soc_zrob4.md §3）。
%   z 为 10 维：前 9 维为 theta=[M,D,tau_wh,Rv,Lv,Kp_pll,Ki_pll,Kpvg,Kpig] 的
%   对数倍率；第 10 维为 log(k_ad/1 Ohm)（k_ad 新纳入优化，[0.5,2.0] Ohm）。
%   vset 固定（文档建议下调；但经 PV0.2 电压可达性预研，下调到 1.04 会把
%   Vmin 从 0.9289 拉到约 0.904，违反其自身 0.925 下限，故最终 zrob4 采用 1.07，
%   保持电压下限可达，过压风险由 Vmax<=1.05 约束封堵；详见审阅报告）。
%   工况集：既有 9 工况 + td300 + 非对称低 SOC + 高 SOC/PV1.2 过频弃光 = 12。
if nargin < 2 || isempty(conditions)
    conditions = {'nominal','pv02','loweta18','loweta20','pv12','cpl1','f2nominal', ...
        'pv12cpl1','pll120','td300','soc_low','soc_high'};
end
if nargin < 3 || isempty(vset), vset = 1.07; end
if ~iscell(conditions), conditions = cellstr(conditions); end
z = z(:).';
if numel(z) < 10
    z(10) = log(2.0);
end
k_ad = exp(z(10));
Jc = nan(1,numel(conditions));
info = struct();
info.conditions = conditions;
info.zlow = Jc; info.zhi = Jc; info.alpha = Jc; info.f0 = Jc;
info.Vmin = Jc; info.Vmax = Jc; info.Vmin_pu = Jc; info.Vmax_pu = Jc;
for c = 1:numel(conditions)
    p0 = cond_base(conditions{c});
    Vrated = p0.Vpk;
    p0.Vpk = vset*Vrated;          % Q-V 空载电压参考提升
    th0 = [p0.M, p0.D, p0.tau_wh, p0.Rv, p0.Lv, p0.Kp_pll, p0.Ki_pll, p0.Kpvg, p0.Kpig];
    th = th0 .* exp(z(1:9));
    p = p0;
    p.M=th(1); p.D=th(2); p.tau_wh=th(3); p.Rv=th(4); p.Lv=th(5);
    p.Kp_pll=th(6); p.Ki_pll=th(7); p.Kpvg=th(8); p.Kpig=th(9);
    p.k_ad = k_ad;
    rr = mg_probe(p,false,0);
    if ~rr.ok
        Jc(c) = -1e3;
        continue;
    end
    R = rr.R;
    zi = ~R.isgauge & R.freq>0.2 & R.freq<500;
    if isempty(zi), Jc(c) = -1e3; continue; end
    zm = min(R.zeta(zi)); am = -rr.alpha;
    zhix = ~R.isgauge & R.freq>500 & R.zeta<0.95;
    if isempty(zhix), zh = 1; else, zh = min(R.zeta(zhix)); end
    y = rr.y0; m=p.m; n=p.n; NB=p.NB;
    Vbus = y(3*m+3*n + (1:NB));
    Vmin = min(Vbus); Vmax = max(Vbus); f0 = rr.ws/(2*pi);
    J = zm + 0.02*min(am,15);
    if rr.alpha >= 0 || rr.npos > 0, J = J - 100; end
    if f0 < 49.4 || f0 > 50.6
        J = J - 50*(abs(f0-50) - 0.6);
    end
    if Vmin < 0.925*Vrated
        J = J - 80*(0.925*Vrated - Vmin)/Vrated;
    end
    if Vmax > 1.05*Vrated
        J = J - 80*(Vmax - 1.05*Vrated)/Vrated;
    end
    % 高频 LCL 软保护阈值 0.02；td300 工况单独要求高频阻尼 >=0.015
    if zh < 0.02
        J = J - 2*(0.02-zh)/0.02;
    end
    if strcmp(conditions{c},'td300') && zh < 0.015
        J = J - 10*(0.015-zh)/0.015;
    end
    % 低 SOC 非物理解支排除：f0/V 已由上面约束；低占比工况同样受 f/V 约束
    Jc(c) = J;
    info.zlow(c)=zm; info.zhi(c)=zh; info.alpha(c)=rr.alpha; info.f0(c)=f0;
    info.Vmin(c)=Vmin; info.Vmax(c)=Vmax;
    info.Vmin_pu(c)=Vmin/Vrated; info.Vmax_pu(c)=Vmax/Vrated;
end
Jrob = min(Jc) + 0.02*mean(Jc);
info.Jc = Jc;
info.k_ad = k_ad;
info.vset = vset;
info.theta = [cond_base('nominal').M, cond_base('nominal').D, ...
    cond_base('nominal').tau_wh, 0.01, 0.2e-3, 0.2177, 11.62, 0.1, 2.0];
end

function p0 = cond_base(cond)
switch cond
    case 'nominal'
        p0 = mg_default_params('extension');
    case 'pv02'
        p0 = mg_default_params('extension','Pp',0.2*100e3*ones(3,1));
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
    case 'td225'
        p0 = mg_default_params('extension','eps_d',1,'Td',225e-6);
    case 'td250'
        p0 = mg_default_params('extension','eps_d',1,'Td',250e-6);
    case 'td300'
        p0 = mg_default_params('extension','eps_d',1,'Td',300e-6);
    case 'pv12cpl1'
        p0 = mg_default_params('extension','lambda',ones(3,1),'Pp',1.2*100e3*ones(3,1));
    case 'pll120'
        p0 = mg_default_params('extension'); sc = 120/12;
        p0.Kp_pll = p0.Kp_pll0*sc; p0.Ki_pll = p0.Ki_pll0*sc^2;
    case 'soc_low'
        p0 = mg_default_params('extension','soc_mode',1,'soc_init',[0.15;0.75]);
    case 'soc_high'
        p0 = mg_default_params('extension','soc_mode',1,'soc_init',[0.88;0.88], ...
            'Pp',1.2*100e3*ones(3,1));
    otherwise
        error('未知工况 %s',cond);
end
end

function p = set_sg(p, Sg)
p.Sg = Sg; p.M = 2*p.Hg*Sg/p.w0; p.m_droop = 0.01*p.w0/Sg; p.n_q = 0.02*p.Vpk/Sg;
p.K_soc_hi = 0.02*Sg; p.K_soc_lo = 0.1*Sg;
end
