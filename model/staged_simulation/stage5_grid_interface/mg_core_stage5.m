function [dx, y] = mg_core_stage5(x, t, par, u)
%MG_CORE_STAGE5  Extension model with grid interface, STS and pre-sync.
%
%   [dx, y] = mg_core_impl(x, t, par, u)
%
%   状态向量 x 的排列顺序（每台设备内部顺序固定，开关只改变长度）：
%     GFM g (Lg = 14 + eps_wh + 2*eps_d):
%       [delta_g, omega_g, P_f, Q_f, (x_wh), xi_vd, xi_vq, xi_id, xi_iq,
%        i_Ld, i_Lq, v_cd, v_cq, i_od, i_oq, (x_td, x_tq)]
%     GFL p (Lp = 10 + 2*eps_d + 2*eps_dc):
%       [delta_p, xi_pll, xi_id, xi_iq,
%        i_Ld, i_Lq, v_cd, v_cq, i_od, i_oq, (x_td,x_tq), (v_dc, xi_dc)]
%     母线 k: [v_bd, v_bq]         (公共轴系)
%     线路 l: [i_ld, i_lq]         (公共轴系，首端 a -> 末端 b)
%     负荷 z: [i_RLd, i_RLq]       (RL 负荷，每母线一条)
%     若 cplflag(z)>0: [i_CPLd, i_CPLq]  (一阶 CPL 电流响应)
%
%   输入扰动 u (长度 2+m+n)：
%     u(1) 负荷导纳缩放系数（1=额定）；u(2) 光伏出力缩放；
%     u(3..2+m)  各 GFM 的 P0 增扰 [W]；
%     u(3+m..2+m+n) 各 GFL 的 PV 功率增扰 [W]。
%
%   t 不参与自治动力学，仅为 Simulink MATLAB Function 端口兼容保留。
%   参数顺序必须与 mg_pack.m 一致。

%#codegen

% ---------------- 标量参数解包 ----------------
w0       = par(1);
ws       = par(2);
V0       = par(3);
M        = par(4);
D        = par(5);
m_droop  = par(6);
tau_wh   = par(7);
tau_P    = par(8);
tau_Q    = par(9);
n_q      = par(10);
Rv       = par(11);
Lv       = par(12);
Kpvg     = par(13);
Kivg     = par(14);
Kpig     = par(15);
Kiig     = par(16);
g_iff    = par(17);
g_cdec   = par(18);
g_ff     = par(19);
g_dec    = par(20);
L1       = par(21);
R1       = par(22);
Cf       = par(23);
L2       = par(24);
R2       = par(25);
Kppll    = par(26);
Kipll    = par(27);
Kpip     = par(28);
Kiip     = par(29);
g_ffp    = par(30);
g_decp   = par(31);
Td       = par(32);
eps_wh   = par(33);
eps_d    = par(34);
eps_dc   = par(35);
Cdc      = par(36);
Vdc_ref  = par(37);
Kp_dc    = par(38);
Ki_dc    = par(39);
Ploss_dc = par(40);
pv_mode  = par(41);
iref_d   = par(42);
iref_q   = par(43);
% ==== CODEGEN_CONSTANTS_BEGIN ====
m  = par(44);
n  = par(45);
NB = par(46);
NL = par(47);
% ==== CODEGEN_CONSTANTS_END ====

k = 48;
bus_gfm = par(k:k+m-1);          k = k + m;
bus_gfl = par(k:k+n-1);          k = k + n;
P0      = par(k:k+m-1);          k = k + m;
Q0      = par(k:k+m-1);          k = k + m;
Pp      = par(k:k+n-1);          k = k + n;
Qp      = par(k:k+n-1);          k = k + n;
Cb      = par(k:k+NB-1);         k = k + NB;
Rline   = par(k:k+NL-1);         k = k + NL;
Lline   = par(k:k+NL-1);         k = k + NL;
lf      = par(k:k+NL-1);         k = k + NL;
lt      = par(k:k+NL-1);         k = k + NL;
RL      = par(k:k+NB-1);         k = k + NB;
LL      = par(k:k+NB-1);         k = k + NB;
Pcpl    = par(k:k+NB-1);         k = k + NB;
Qcpl    = par(k:k+NB-1);         k = k + NB;
tauL    = par(k:k+NB-1);         k = k + NB;
cplflag = par(k:k+NB-1);
% E2 开关级附加开关（旧版 par 无此三项时默认关闭，兼容已生成模型）
e2_mode = 0; Vdc_e2 = 800; fc_e2 = 1e4;
if numel(par) >= k + NB + 2
    e2_mode = par(k+NB);
    Vdc_e2  = par(k+NB+1);
    fc_e2   = par(k+NB+2);
end
% 电容电流比例有源阻尼（旧版 par 无此参数时默认关闭）
k_ad = 0;
if numel(par) >= k + NB + 3
    k_ad = par(k+NB+3);
end

% ---- SOC 分层控制与过频弃光附加参数（旧版 par 无此段时默认关闭） ----
Sp = 60e3;
soc_mode = 0; k_soc = 1; K_soc_hi = 0; K_soc_lo = 0;
soc_ref = 0.5; soc_hi_mid = 0.85; soc_lo_mid = 0.15; delta_soc = 0.025;
P_trans = 5e3; E_eq = 1.5e6; k_curt = 1.25; f_th = 50.20; eps_f = 2*pi*0.02;
soc_init = 0.5*ones(m,1);
Rg = 0.02; Lg_grid = 0.25e-3; tau_sw = 0.01; tau_off = 0.02;
Kp_th = 4.0; Ki_th = 3.0; Kp_v = 0.5; Ki_v = 2.0;
tau_sync = 0.05; tau_rel = 0.5; tau_reset = 0.2;
dw_lim = 2*pi*0.5; dv_lim = 0.1*V0;
Vg = V0; wg_grid = w0; theta_g0 = 0;
if numel(par) >= k + NB + 4 + 13 + m
    q = k + NB + 4;
    Sp       = par(q);
    soc_mode = par(q+1);
    k_soc    = par(q+2);
    K_soc_hi = par(q+3);
    K_soc_lo = par(q+4);
    soc_ref  = par(q+5);
    soc_hi_mid = par(q+6);
    soc_lo_mid = par(q+7);
    delta_soc  = par(q+8);
    P_trans    = par(q+9);
    E_eq       = par(q+10);
    k_curt     = par(q+11);
    f_th       = par(q+12);
    eps_f      = par(q+13);
    soc_init   = par(q+14:q+13+m);
    grid0      = q + 14 + m;
    if numel(par) >= grid0 + 15
        Rg       = par(grid0);
        Lg_grid  = par(grid0+1);
        tau_sw   = par(grid0+2);
        tau_off  = par(grid0+3);
        Kp_th    = par(grid0+4);
        Ki_th    = par(grid0+5);
        Kp_v     = par(grid0+6);
        Ki_v     = par(grid0+7);
        tau_sync = par(grid0+8);
        tau_rel  = par(grid0+9);
        tau_reset= par(grid0+10);
        dw_lim   = par(grid0+11);
        dv_lim   = par(grid0+12);
        Vg       = par(grid0+13);
        wg_grid  = par(grid0+14);
        theta_g0 = par(grid0+15);
    end
end

% ---------------- 布局 ----------------
Lg  = 14 + eps_wh + 2*eps_d;
Lp  = 10 + 2*eps_d + 2*eps_dc;
b0  = m*Lg + n*Lp;                % 母线状态的 0 基偏移
l0  = b0 + 2*NB;
r0  = l0 + 2*NL;
c0  = r0 + 2*NB;
ncpl = sum(cplflag);
nsoc = m * double(soc_mode > 1.5);
s0  = c0 + 2*ncpl;                % 首个 SOC 状态的 1 基索引 = s0+1
Nbase = s0 + nsoc;
i_igd = Nbase + 1;
i_igq = Nbase + 2;
i_ksw = Nbase + 3;
i_xth = Nbase + 4;
i_dw  = Nbase + 5;
i_xv  = Nbase + 6;
i_dv  = Nbase + 7;
N   = Nbase + 7;

dx   = zeros(N,1);
injd = zeros(NB,1);
injq = zeros(NB,1);

Pg  = zeros(m,1); Qg = zeros(m,1); wg = zeros(m,1);
Ppv = zeros(n,1); Qpv = zeros(n,1); wpl_arr = zeros(n,1);
Prl_out = zeros(NB,1); Qrl_out = zeros(NB,1);

% ---- Grid interface and pre-synchronization supervisor ----
vb1d = x(b0+1); vb1q = x(b0+2);
theta_g = (wg_grid - ws)*t + theta_g0;
vgd = Vg*cos(theta_g); vgq = Vg*sin(theta_g);
theta_b = atan2(vb1q, vb1d);
e_th = atan2(sin(theta_g - theta_b), cos(theta_g - theta_b));
Vb1 = sqrt(vb1d*vb1d + vb1q*vb1q);
e_v = Vg - Vb1;
ksw = max(min(x(i_ksw), 1), 0);
sync_en = (u(9) > 0.5) && (ksw < 0.5);
igd = x(i_igd); igq = x(i_igq);
xth = x(i_xth); xv = x(i_xv);
domega_sync = max(-dw_lim, min(dw_lim, x(i_dw)));
dV_sync = max(-dv_lim, min(dv_lim, x(i_dv)));
sync_ok = (abs(e_th) < 0.034906585) && (abs(e_v) < 0.02*Vg);
for g_chk = 1:m
    sync_ok = sync_ok && (abs(x((g_chk-1)*Lg + 2) - wg_grid) < 2*pi*0.05);
end
if (u(8) > 0.5) && (ksw > 0.5 || sync_ok)
    sw_cmd = 1;
else
    sw_cmd = 0;
end

% =====================================================================
%  GFM-ESS：VSG(洗出) + Q-V 下垂 + 虚拟阻抗 + 电压/电流 PI + LCL
% =====================================================================
for g = 1:m
    off = (g-1)*Lg;
    ib  = bus_gfm(g);
    vb  = b0 + 2*(ib-1);
    vgB = off + 4 + eps_wh;      % 最后一个偏移对应 x_wh；其后为 xi_v

    delta = x(off+1);
    om    = x(off+2);
    Pf    = x(off+3);
    Qf    = x(off+4);
    if eps_wh > 0.5
        xwh = x(off+5);
    else
        xwh = 0;
    end
    xvd = x(vgB+1); xvq = x(vgB+2);
    xid = x(vgB+3); xiq = x(vgB+4);
    iLd = x(vgB+5); iLq = x(vgB+6);
    vcd = x(vgB+7); vcq = x(vgB+8);
    iod = x(vgB+9); ioq = x(vgB+10);

    vbd = x(vb+1); vbq = x(vb+2);
    c = cos(delta); s = sin(delta);
    % 公共轴系母线电压旋到 GFM 本地轴系: v_b^g = e^{-j delta} v_b^c
    vbgd =  c*vbd + s*vbq;
    vbgq = -s*vbd + c*vbq;

    % ---- 功率测量（变流器输出端口 v_c 与 i_o）----
    pg = 1.5*(vcd*iod + vcq*ioq);
    qg = 1.5*(vcq*iod - vcd*ioq);
    dx(off+3) = (pg - Pf)/tau_P;
    dx(off+4) = (qg - Qf)/tau_Q;

    % ---- 角度/频率、VSG 摇摆 + 洗出瞬态阻尼 ----
    dx(off+1) = om - ws;
    dw = om - w0;
    if eps_wh > 0.5
        dx(off+5) = (dw - xwh)/tau_wh;
        dtran = dw - xwh;
    else
        dtran = dw;
    end
    % ---- SOC 自适应有功下垂 + 上下限缓冲区光滑功率偏置 ----
    m_eff = m_droop;
    dP0_soc = 0;
    if soc_mode > 0.5
        if soc_mode > 1.5
            socg = max(min(x(s0+g), 1.0), 0.0);
        else
            socg = max(min(soc_init(g), 1.0), 0.0);
        end
        soc_safe = max(socg, 0.02);
        % 符号感知 SOC 自适应下垂：在任意频差符号下均满足
        %   低 SOC -> 少放电；高 SOC -> 少充电。
        % 放宽过渡宽度至 2*pi*0.05 rad/s (0.05 Hz) 并对 m_eff 上下限钳位 [0.5, 1.5]*m_droop，
        % 消除零频差附近陡峭斜率引起的负阻尼与极端 SOC 下的过度调频偏差。
        w_soc = 2*pi*0.05;
        w_sign = tanh(dw/w_soc);
        m_eff = m_droop*(soc_safe/soc_ref)^(k_soc*w_sign);
        m_eff = max(0.5*m_droop, min(1.5*m_droop, m_eff));
        s_hi = 0.5*(1 + tanh((soc_safe - soc_hi_mid)/delta_soc));
        s_lo = 0.5*(1 + tanh((soc_lo_mid - soc_safe)/delta_soc));
        dP0_soc = K_soc_hi*s_hi - K_soc_lo*s_lo;
    end
    Peff = P0(g) + u(2+g) + dP0_soc;
    % 预同步频率前馈采用固定 m_droop，与非线性 SOC 自适应下垂解耦，
    % 消除 d(domega_sync/m_eff)/d(dw) 在 SOC<0.5 且 domega_sync>0 时引入的负阻尼。
    Peff = Peff + domega_sync/m_droop;
    dx(off+2) = (Peff - Pf - dw/m_eff - D*dtran)/M;

    % ---- Q-V 下垂与静态虚拟阻抗（保留 omega_g L_v 乘积项）----
    Vstar = V0 + n_q*(Q0(g) - Qf);
    Vstar = Vstar + dV_sync;
    vcdv  = Vstar - Rv*iod + om*Lv*ioq;
    vcqv  = -Rv*ioq - om*Lv*iod;
    evd   = vcdv - vcd;
    evq   = vcqv - vcq;
    dx(vgB+1) = evd;
    dx(vgB+2) = evq;

    % ---- 电压外环 PI + 电流前馈 + 电容交叉解耦 ----
    iLdref = Kpvg*evd + Kivg*xvd + g_iff*iod - g_cdec*om*Cf*vcq;
    iLqref = Kpvg*evq + Kivg*xvq + g_iff*ioq + g_cdec*om*Cf*vcd;
    eid = iLdref - iLd;
    eiq = iLqref - iLq;
    dx(vgB+3) = eid;
    dx(vgB+4) = eiq;

    % ---- 电流内环 PI + 电压前馈 + 电感交叉解耦 ----
    vid_cmd = Kpig*eid + Kiig*xid + g_ff*vcd - g_dec*om*L1*iLq;
    viq_cmd = Kpig*eiq + Kiig*xiq + g_ff*vcq + g_dec*om*L1*iLd;
    % ---- 可选：电容电流比例反馈有源阻尼（虚拟电阻与 Cf 串联）----
    % i_C = i_L - i_o（本地 dq），对调制电压施加 -k_ad*i_C。
    if k_ad ~= 0
        vid_cmd = vid_cmd - k_ad*(iLd - iod);
        viq_cmd = viq_cmd - k_ad*(iLq - ioq);
    end
    if eps_d > 0.5
        xtd = x(vgB+11); xtq = x(vgB+12);
        dx(vgB+11) = (-xtd + vid_cmd)/(Td/2);
        dx(vgB+12) = (-xtq + viq_cmd)/(Td/2);
        vid = 2*xtd - vid_cmd;
        viq = 2*xtq - viq_cmd;
    else
        vid = vid_cmd;
        viq = viq_cmd;
    end
    % E2：理想三相两电平桥 PWM 开关函数（把平均桥臂电压换成实际开关线电压的 dq 分量）
    if e2_mode > 0.5
        [vid, viq] = pwm_sw(vid, viq, ws*t + delta, t, Vdc_e2, fc_e2);
    end

    % ---- LCL 滤波器（本地轴系，角速度 omega_g）----
    dx(vgB+5) = (vid - vcd - R1*iLd + om*L1*iLq)/L1;
    dx(vgB+6) = (viq - vcq - R1*iLq - om*L1*iLd)/L1;
    dx(vgB+7) = (iLd - iod + om*Cf*vcq)/Cf;
    dx(vgB+8) = (iLq - ioq - om*Cf*vcd)/Cf;
    dx(vgB+9)  = (vcd - vbgd - R2*iod + om*L2*ioq)/L2;
    dx(vgB+10) = (vcq - vbgq - R2*ioq - om*L2*iod)/L2;

    % ---- 注入公共轴系 KCL 的电流: i_o^c = e^{j delta} i_o ----
    iocd = c*iod - s*ioq;
    iocq = s*iod + c*ioq;
    injd(ib) = injd(ib) + iocd;
    injq(ib) = injq(ib) + iocq;

    Pg(g) = pg; Qg(g) = qg; wg(g) = om;
end

% ---- E 层加速 SOC 积分状态（soc_mode=2）：SOCdot = -P_f / E_eq ----
if soc_mode > 1.5
    for g = 1:m
        dx(s0+g) = -x((g-1)*Lg + 3)/E_eq;
    end
end

% =====================================================================
%  GFL-PV：SRF-PLL + 电流 PI + LCL（+ 可选直流电压环）
% =====================================================================
for j = 1:n
    off = m*Lg + (j-1)*Lp;
    ib  = bus_gfl(j);
    vb  = b0 + 2*(ib-1);

    delta = x(off+1);
    xipll = x(off+2);
    xid   = x(off+3);
    xiq   = x(off+4);
    iLd   = x(off+5); iLq = x(off+6);
    vcd   = x(off+7); vcq = x(off+8);
    iod   = x(off+9); ioq = x(off+10);

    vbd = x(vb+1); vbq = x(vb+2);
    c = cos(delta); s = sin(delta);
    % v_b^pll = e^{-j delta_p} v_b^c
    vpd =  c*vbd + s*vbq;
    vpq = -s*vbd + c*vbq;

    % ---- SRF-PLL（使 q 轴电压趋于零）----
    dx(off+2) = vpq;
    wpl = w0 + Kppll*vpq + Kipll*xipll;
    dx(off+1) = wpl - ws;

    % ---- 输出功率（用于观测）----
    pp = 1.5*(vcd*iod + vcq*ioq);
    qq = 1.5*(vcq*iod - vcd*ioq);
    Ppv(j) = pp; Qpv(j) = qq; wpl_arr(j) = wpl;

    % ---- 电流指令：恒功率(PV MPPT 恒功率) / 恒流 / 直流电压环 ----
    vpd_safe = max(vpd, 0.25*V0);
    Ppv_eff  = Pp(j)*u(2) + u(2+m+j);
    if soc_mode > 0.5
        % FBS 过频弃光：softplus 平滑启动 + 光滑下界（避免 max 破坏复步微分）
        % FBS 公共频率：取参考 GFM 的惯性频率状态（低频总线信号），
        % 避免 GFL-PLL 瞬时频率直接反馈激发 LCL 高频模态。
        if m >= 1
            w_fbs = wg(1);
        else
            w_fbs = wpl;
        end
        uf = w_fbs - 2*pi*f_th;
        sp = eps_f*log(1 + exp(uf/eps_f));
        Praw = Ppv_eff - k_curt*Sp*sp/(2*pi);
        dlt = 1e-3*Sp;
        Ppv_eff = 0.5*(Praw + sqrt(Praw*Praw + dlt*dlt));
    end
    if eps_dc > 0.5
        idc_off = off + 10 + 2*eps_d;
        vdc  = x(idc_off+1);
        xidc = x(idc_off+2);
        edc  = vdc - Vdc_ref;
        dx(idc_off+2) = edc;
        dx(idc_off+1) = (Ppv_eff - pp - Ploss_dc)/(Cdc*vdc);
        iLdref = Kp_dc*edc + Ki_dc*xidc;
        iLqref = -(2/3)*Qp(j)/vpd_safe;
    else
        if pv_mode > 0.5
            iLdref = (2/3)*Ppv_eff/vpd_safe;
            iLqref = -(2/3)*Qp(j)/vpd_safe;
        else
            iLdref = iref_d;
            iLqref = iref_q;
        end
    end

    eid = iLdref - iLd;
    eiq = iLqref - iLq;
    dx(off+3) = eid;
    dx(off+4) = eiq;

    % ---- 电流内环 PI + 电容电压前馈 + 电感交叉解耦 ----
    vid_cmd = Kpip*eid + Kiip*xid + g_ffp*vcd - g_decp*wpl*L1*iLq;
    viq_cmd = Kpip*eiq + Kiip*xiq + g_ffp*vcq + g_decp*wpl*L1*iLd;
    % ---- 可选：电容电流比例反馈有源阻尼 ----
    if k_ad ~= 0
        vid_cmd = vid_cmd - k_ad*(iLd - iod);
        viq_cmd = viq_cmd - k_ad*(iLq - ioq);
    end
    if eps_d > 0.5
        xtd = x(off+11); xtq = x(off+12);
        dx(off+11) = (-xtd + vid_cmd)/(Td/2);
        dx(off+12) = (-xtq + viq_cmd)/(Td/2);
        vid = 2*xtd - vid_cmd;
        viq = 2*xtq - viq_cmd;
    else
        vid = vid_cmd;
        viq = viq_cmd;
    end
    if e2_mode > 0.5
        [vid, viq] = pwm_sw(vid, viq, ws*t + delta, t, Vdc_e2, fc_e2);
    end

    % ---- LCL（PLL 轴系，角速度 omega_pll）----
    dx(off+5)  = (vid - vcd - R1*iLd + wpl*L1*iLq)/L1;
    dx(off+6)  = (viq - vcq - R1*iLq - wpl*L1*iLd)/L1;
    dx(off+7)  = (iLd - iod + wpl*Cf*vcq)/Cf;
    dx(off+8)  = (iLq - ioq - wpl*Cf*vcd)/Cf;
    dx(off+9)  = (vcd - vpd - R2*iod + wpl*L2*ioq)/L2;
    dx(off+10) = (vcq - vpq - R2*ioq - wpl*L2*iod)/L2;

    % ---- 注入公共轴系电流: i_o^c = e^{j delta_p} i_o ----
    iocd = c*iod - s*ioq;
    iocq = s*iod + c*ioq;
    injd(ib) = injd(ib) + iocd;
    injq(ib) = injq(ib) + iocq;
end

% =====================================================================
%  网络：联络线 (NET-L，公共轴系 omega_s)
% =====================================================================
for l = 1:NL
    off = l0 + 2*(l-1);
    a = lf(l); b = lt(l);
    va = b0 + 2*(a-1);
    vb = b0 + 2*(b-1);
    ild = x(off+1); ilq = x(off+2);
    dx(off+1) = (x(va+1) - x(vb+1) - Rline(l)*ild + ws*Lline(l)*ilq)/Lline(l);
    dx(off+2) = (x(va+2) - x(vb+2) - Rline(l)*ilq - ws*Lline(l)*ild)/Lline(l);
    % 支路电流从 a 流向 b: 对 a 母线是流出, 对 b 母线是流入
    injd(a) = injd(a) - ild;  injq(a) = injq(a) - ilq;
    injd(b) = injd(b) + ild;  injq(b) = injq(b) + ilq;
end

% =====================================================================
%  负荷：RL 支路（导纳缩放 u(1)） + 可选一阶 CPL
% =====================================================================
lscale = max(u(1), 1e-3);
for z = 1:NB
    off = r0 + 2*(z-1);
    vz  = b0 + 2*(z-1);
    vbd = x(vz+1); vbq = x(vz+2);
    ild = x(off+1); ilq = x(off+2);
    Rz  = RL(z)/lscale;
    Lz  = LL(z)/lscale;
    dx(off+1) = (vbd - Rz*ild + ws*Lz*ilq)/Lz;
    dx(off+2) = (vbq - Rz*ilq - ws*Lz*ild)/Lz;
    injd(z) = injd(z) - ild;
    injq(z) = injq(z) - ilq;
    Prl_out(z) = 1.5*(vbd*ild + vbq*ilq);
    Qrl_out(z) = 1.5*(vbq*ild - vbd*ilq);
end

cplcount = 0;
for z = 1:NB
    if cplflag(z) > 0.5
        off = c0 + 2*cplcount;
        vz  = b0 + 2*(z-1);
        vbd = x(vz+1); vbq = x(vz+2);
        ild = x(off+1); ilq = x(off+2);
        vmag2 = max(vbd*vbd + vbq*vbq, (0.05*V0)^2);
        Pd = Pcpl(z)*u(1);
        Qd = Qcpl(z)*u(1);
        icd = (Pd*vbd + Qd*vbq)/(1.5*vmag2);
        icq = (Pd*vbq - Qd*vbd)/(1.5*vmag2);
        dx(off+1) = (icd - ild)/tauL(z);
        dx(off+2) = (icq - ilq)/tauL(z);
        injd(z) = injd(z) - ild;
        injq(z) = injq(z) - ilq;
        cplcount = cplcount + 1;
    end
end

% ---- Grid tie branch and STS: current positive from microgrid to grid ----
i_grid_d = ksw*igd;
i_grid_q = ksw*igq;
injd(1) = injd(1) - i_grid_d;
injq(1) = injq(1) - i_grid_q;

% =====================================================================
%  母线并联电容 KCL (NET-KCL)
% =====================================================================
for z = 1:NB
    vz  = b0 + 2*(z-1);
    vbd = x(vz+1); vbq = x(vz+2);
    dx(vz+1) = (injd(z) + ws*Cb(z)*vbq)/Cb(z);
    dx(vz+2) = (injq(z) - ws*Cb(z)*vbd)/Cb(z);
end

% ---- Grid interface states, STS and pre-sync PI ----
dx(i_ksw) = (sw_cmd - ksw)/tau_sw;
dx(i_igd) = ksw*(vb1d - vgd - Rg*igd + ws*Lg_grid*igq)/Lg_grid - (1-ksw)*igd/tau_off;
dx(i_igq) = ksw*(vb1q - vgq - Rg*igq - ws*Lg_grid*igd)/Lg_grid - (1-ksw)*igq/tau_off;
if sync_en
    raw_dw_unsat = Kp_th*e_th + Ki_th*xth;
    raw_dv_unsat = Kp_v*e_v + Ki_v*xv;
    % 条件积分抗饱和：输出饱和且误差继续推动饱和时冻结积分
    if (raw_dw_unsat >= dw_lim && e_th > 0) || (raw_dw_unsat <= -dw_lim && e_th < 0)
        dx(i_xth) = 0;
    else
        dx(i_xth) = e_th;
    end
    if (raw_dv_unsat >= dv_lim && e_v > 0) || (raw_dv_unsat <= -dv_lim && e_v < 0)
        dx(i_xv) = 0;
    else
        dx(i_xv) = e_v;
    end
    raw_dw = raw_dw_unsat;
    raw_dv = raw_dv_unsat;
else
    dx(i_xth) = -xth/tau_reset;
    dx(i_xv)  = -xv/tau_reset;
    raw_dw = 0;
    raw_dv = 0;
end
raw_dw = max(-dw_lim, min(dw_lim, raw_dw));
raw_dv = max(-dv_lim, min(dv_lim, raw_dv));
if sync_en
    dx(i_dw) = (raw_dw - domega_sync)/tau_sync;
    dx(i_dv) = (raw_dv - dV_sync)/tau_sync;
else
    dx(i_dw) = (0 - domega_sync)/tau_rel;
    dx(i_dv) = (0 - dV_sync)/tau_rel;
end

% =====================================================================
%  观测量 y = [Pg; Qg; wg; Ppv; Qpv; wpl; Vbus; fbus; Prl; Qrl]
% =====================================================================
Vbus = zeros(NB,1);
fbus = zeros(NB,1);
for z = 1:NB
    vz  = b0 + 2*(z-1);
    vbd = x(vz+1); vbq = x(vz+2);
    vmag2 = max(vbd*vbd + vbq*vbq, 1e-9);
    Vbus(z) = sqrt(vmag2);
    wb = ws + (vbd*dx(vz+2) - vbq*dx(vz+1))/vmag2;
    fbus(z) = wb/(2*pi);
end

Pcc = 1.5*(vb1d*i_grid_d + vb1q*i_grid_q);
Qcc = 1.5*(vb1q*i_grid_d - vb1d*i_grid_q);
y = [Pg; Qg; wg; Ppv; Qpv; wpl_arr; Vbus; fbus; Prl_out; Qrl_out; ...
     Pcc; Qcc; i_grid_d; i_grid_q; Vb1; Vg; e_th; e_v; ksw; domega_sync; dV_sync; ...
     double(sync_ok); sw_cmd];

end

function [vd, vq] = pwm_sw(vdref, vqref, theta, t, Vdc, fc)
%PWM_SW  三相两电平桥（SPWM，三角载波）理想开关函数的 dq 平均提取。
%   输入为本地 dq 电压参考（相电压峰值）；输出为开关线电压经同一 Park 变换后的 dq 电压。
%   不含死区、器件压降、直流纹波；用于 E2-lite 开关纹波/离散效应研究。
c = cos(theta); s = sin(theta);
va_ref = vdref*c - vqref*s;
vb_ref = vdref*cos(theta-2*pi/3) - vqref*sin(theta-2*pi/3);
vc_ref = vdref*cos(theta+2*pi/3) - vqref*sin(theta+2*pi/3);
ph = fc*t - floor(fc*t);
tri = 4*abs(ph-0.5) - 1;             % [-1,1] 三角载波
h = Vdc/2;
sa = 2*(va_ref > h*tri) - 1;
sb = 2*(vb_ref > h*tri) - 1;
sc = 2*(vc_ref > h*tri) - 1;
v0 = (sa + sb + sc)/3;
van = h*(sa - v0); vbn = h*(sb - v0); vcn = h*(sc - v0);
vd = (2/3)*(van*cos(theta) + vbn*cos(theta-2*pi/3) + vcn*cos(theta+2*pi/3));
vq = (2/3)*(-van*sin(theta) - vbn*sin(theta-2*pi/3) - vcn*sin(theta+2*pi/3));
end
