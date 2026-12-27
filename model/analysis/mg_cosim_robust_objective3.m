function [Jrob, info] = mg_cosim_robust_objective3(z, conditions, k_ad, vset)
%MG_COSIM_ROBUST_OBJECTIVE3  改进版 P7.5 鲁棒协同优化目标（问题报告 1/4/12）。
%   相对原 mg_cosim_robust_objective 的三点变化：
%     1) 默认工况集合纳入 PV0.2（低光伏、低母线电压工况）；
%     2) 非低占比工况的母线电压下限由 0.89 Vpk 收紧到 0.92 Vpk，并加大惩罚；
%     3) 固定电容电流有源阻尼 k_ad（默认 2 Ohm），同时增加 f>500 Hz 模态阻尼软保护；
%     4) vset>1 时把全部 GFM 的 Q-V 空载电压参考 V0=Vpk 提高 vset 倍
%        （二次调压/电压支撑偏置），用于检验低光伏下的电压质量约束是否可达。
%        电压约束以原始额定 Vpk 为基准：Vmin >= 0.93*Vrated。
%   优化变量仍为 z=ln(theta/theta0)，theta=[M,D,tau_wh,Rv,Lv,Kp_pll,Ki_pll,Kpvg,Kpig]。
%   Jrob = min(Jc) + 0.02*mean(Jc)，越大越好。
if nargin < 2 || isempty(conditions)
    conditions = {'nominal','pv02','loweta18','loweta20','pv12','cpl1','f2nominal','pv12cpl1','pll120'};
end
if nargin < 3 || isempty(k_ad), k_ad = 2.0; end
if nargin < 4 || isempty(vset), vset = 1.07; end
if ~iscell(conditions), conditions = cellstr(conditions); end
Jc = nan(1,numel(conditions)); zc = nan(1,numel(conditions));
ac = nan(1,numel(conditions)); fc = nan(1,numel(conditions)); vc = nan(1,numel(conditions));
zhc = nan(1,numel(conditions)); thetas = cell(1,numel(conditions));
for c = 1:numel(conditions)
    p0 = cond_base(conditions{c});
    Vrated = p0.Vpk;
    p0.Vpk = vset*Vrated;          % Q-V 空载电压参考/额定电压基准提升
    th0 = [p0.M, p0.D, p0.tau_wh, p0.Rv, p0.Lv, p0.Kp_pll, p0.Ki_pll, p0.Kpvg, p0.Kpig];
    th = th0 .* exp(z(:).');
    p = p0;
    p.M=th(1); p.D=th(2); p.tau_wh=th(3); p.Rv=th(4); p.Lv=th(5);
    p.Kp_pll=th(6); p.Ki_pll=th(7); p.Kpvg=th(8); p.Kpig=th(9);
    p.k_ad = k_ad;
    thetas{c} = th;
    rr = mg_probe(p,false,0);
    if ~rr.ok, Jc(c) = -1e3; continue; end
    R = rr.R; idx = find(~R.isgauge & R.freq>0.2 & R.freq<500);
    if isempty(idx), Jc(c) = -1e3; continue; end
    zm = min(R.zeta(idx)); am = -rr.alpha;
    idxh = find(~R.isgauge & R.freq>500 & R.zeta<0.95);
    if isempty(idxh), zh = 1; else, zh = min(R.zeta(idxh)); end
    y = rr.y0; m=p.m; n=p.n; NB=p.NB; Vbus = y(3*m+3*n + (1:NB));
    Vmin = min(Vbus); f0 = rr.ws/(2*pi);
    J = zm + 0.02*min(am,15);
    if rr.alpha >= 0 || rr.npos > 0, J = J - 100; end
    if isempty(strfind(conditions{c},'loweta'))
        if f0 < 49.4 || f0 > 50.6, J = J - 20*(abs(f0-50) - 0.6); end
        if Vmin < 0.93*Vrated, J = J - 60*(0.93*Vrated - Vmin)/Vrated; end
    end
    % 高频 LCL/延时模态只设低保护阈值（0.01）；F2 的 150us Padé 会降低
    % 最高频段阻尼，逐型号的精确裕度在 run_p9_highfreq 中单独审计。
    if zh < 0.01, J = J - 2*(0.01-zh)/0.01; end
    if p.Lv > 2.0e-3, J = J - 0.05*(p.Lv-2e-3)/1e-3; end
    Jc(c) = J; zc(c) = zm; ac(c) = rr.alpha; fc(c) = f0; vc(c) = Vmin; zhc(c) = zh;
end
Jrob = min(Jc) + 0.02*mean(Jc);
info.Jc = Jc; info.conditions = conditions; info.zeta = zc; info.alpha = ac;
info.f0 = fc; info.Vmin = vc; info.Vmin_rated_pu = vc/Vrated; info.zhi = zhc;
info.thetas = thetas; info.k_ad = k_ad; info.vset = vset; info.Vrated = Vrated;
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
    otherwise
        error('未知工况 %s',cond);
end
end

function p = set_sg(p, Sg)
p.Sg = Sg; p.M = 2*p.Hg*Sg/p.w0; p.m_droop = 0.01*p.w0/Sg; p.n_q = 0.02*p.Vpk/Sg;
end
