function p = mg_default_params(kind, varargin)
%MG_DEFAULT_PARAMS  孤岛 GFM-ESS + GFL-PV 微电网 P0 参数台账。
%   p = mg_default_params('base')       1 GFM-ESS + 1 GFL-PV，单母线 (T1)
%   p = mg_default_params('extension')  2 GFM-ESS + 3 GFL-PV，三母线辐射网络 (T4)
%
%   物理口径（与 gfm_gfl_v2_2.md 一致）：
%     * 空间矢量峰值不变，p = 3/2 (vd id + vq iq)，q = 3/2 (vq id - vd iq)
%     * 所有量用 SI 单位（V 相电压峰值、A、W、var、rad/s、s、H、F、Ohm）
%     * 公共轴系以稳态频率 omega_s 恒速旋转；ws 存在 p.ws 中，平衡点求解时更新
%     * GFM：含洗出阻尼（eps_wh）、静态虚拟阻抗、电压/电流双 PI、LCL
%     * GFL：SRF-PLL + 电流 PI + LCL，默认恒功率（MPPT 恒功率电流指令）模式
%     * 可选一阶 Pade 数字延时（eps_d，Td=1.5Ts）与 GFL 直流电压环（eps_dc）
%
%   可选覆盖：p = mg_default_params(kind, 'field', value, ...)

if nargin < 1 || isempty(kind), kind = 'base'; end

% ---------- 额定值与公共量 ----------
p.kind      = kind;
p.f0        = 50;
p.w0        = 2*pi*p.f0;
p.ws        = p.w0;              % 稳态公共轴系频率（平衡点求解后更新）
p.Vll       = 400;               % 线电压 rms
p.Vpk       = p.Vll*sqrt(2/3);   % 相电压峰值 326.6 V
p.Sbase     = 100e3;

% ---------- GFM（构网型储能）----------
p.Sg        = 100e3;             % 单台额定容量 VA
p.Hg        = 2.0;               % 虚拟惯量时间常数 s
p.M         = 2*p.Hg*p.Sg/p.w0;  % 虚惯量 M = 2 H S / w0 [W s^2/rad]
p.D         = 3000;              % 洗出瞬态阻尼系数 [W/(rad/s)]
p.m_droop   = 0.01*p.w0/p.Sg;    % 有功下垂 1% 频差 / 100% 功率 [rad/(s W)]
p.tau_wh    = 0.08;              % 洗出时间常数 s（omega_hp = 1/tau_wh）
p.tau_P     = 0.01;              % P 测量 LPF s
p.tau_Q     = 0.01;              % Q 测量 LPF s
p.n_q       = 0.02*p.Vpk/p.Sg;   % 无功-电压下垂 2% / 100% 无功 [V/var]
p.Rv        = 0.01;              % 静态虚拟阻抗电阻 Ohm
p.Lv        = 0.20e-3;           % 静态虚拟阻抗电感 H (Xv = wg Lv)
p.Kpvg      = 0.10;              % 电压外环比例（为电流内环引入相位超前，抑制 55Hz 交互失稳）
p.Kivg      = 20;                % 电压外环积分
p.Kpig      = 2.0;               % 电流内环比例
p.Kiig      = 600;               % 电流内环积分
p.gamma_iff = 1;                 % 电压外环输出电流前馈
p.gamma_cdec= 1;                 % 滤波电容交叉解耦
p.gamma_ff  = 1;                 % 电流内环电压前馈
p.gamma_dec = 0;                 % 电感交叉解耦（多 GFM 网络下置 1 会激发 ~22Hz 交互失稳，见报告 C4）

% ---------- GFL（跟网型光伏）----------
p.Sp        = 60e3;              % 单台额定容量 VA
p.Kp_pll0   = 0.2177;            % 基准 PLL 比例 [rad/(s V)]
p.Ki_pll0   = 11.62;             % 基准 PLL 积分 [rad/(s^2 V)]  f_n=12Hz zeta=0.707
p.Kp_pll    = p.Kp_pll0;
p.Ki_pll    = p.Ki_pll0;
p.Kpip      = 2.0;               % 电流环比例
p.Kiip      = 1500;              % 电流环积分
p.gamma_ffp = 1;                 % 电压前馈
p.gamma_decp= 1;                 % 电感解耦
p.pv_mode   = 1;                 % 1=恒功率电流指令(MPPT 恒功率，F1/F2 推荐) 0=恒流指令
p.i_ref_d   = 80;                % pv_mode=0 时的 d 轴电流调度
p.i_ref_q   = 0;

% ---------- 公共 LCL 参数（GFM/GFL 同型，便于对照）----------
p.L1        = 1.0e-3;            % 逆变器侧电感 H
p.R1        = 0.10;              % 逆变器侧寄生电阻 Ohm（含无源阻尼，抑制 LCL 谐振）
p.Cf        = 50e-6;             % 滤波电容 F
p.L2        = 0.35e-3;           % 网侧电感 H（可与馈线合并）
p.R2        = 0.05;              % 网侧寄生电阻 Ohm

% ---------- 数字延时 / 直流环（F2 / F3）----------
p.fs_ctrl   = 10e3;              % 控制采样频率 Hz
p.Td        = 1.5/p.fs_ctrl;     % 一阶 Pade 总延时 s (=150 us)
p.eps_wh    = 1;                 % F1/F2 洗出开关
p.eps_d     = 0;                 % F2 一阶 Pade 开关
p.eps_dc    = 0;                 % F3 GFL 直流电压环开关
p.Cdc       = 2e-3;              % 直流母线电容 F
p.Vdc_ref   = 700;               % 直流电压参考 V
p.Kp_dc     = 0.6;               % 直流电压环比例 A/V
p.Ki_dc     = 60;                % 直流电压环积分 A/(V s)
p.Ploss_dc  = 0;

% ---------- E2 开关级（理想开关函数）附加开关 ----------
p.e2_mode   = 0;                 % 1 = 三相两电平 PWM 理想开关函数（固定直流母线）
p.Vdc_e2    = 800;               % E2 直流母线电压 V（Vdc/2=400V > 相电压峰值 326.6V）
p.fc_e2     = p.fs_ctrl;         % PWM 载波频率 Hz

% ---------- 高频 LCL 有源阻尼：电容电流比例反馈 ----------
% 在电流内环电压指令上叠加 -k_ad*(i_L - i_o) = -k_ad*i_C,dq；
% k_ad=0 时完全退化为原模型。单位 V/A（等效为与滤波电容串联的虚拟电阻）。
p.k_ad      = 0;                 % 有源阻尼系数 Ohm（GFM/GFL 统一）

% ---------- SOC 分层控制（soc_mode: 0=关闭, 1=F 层冻结 SOC, 2=E 层加速 SOC 状态） ----------
% 方案见 ../创新点与改进建议/gfm_gfl_soc_zrob4.md §2.2-2.3。
p.soc_mode = 0;
p.soc_init = [];                 % 各 GFM 初始/冻结 SOC；长度 m，默认 0.5
p.soc_ref  = 0.5;                % SOC 参考值
p.k_soc    = 1.0;                % 自适应下垂指数
p.K_soc_hi = 0.02*p.Sg;          % 高 SOC 功率偏置增益 W（0.02 p.u. × Sg，使 S2 渐近逼近 0.90）
p.K_soc_lo = 0.1*p.Sg;           % 低 SOC 功率偏置增益 W
p.soc_hi_mid = 0.85;             % 高 SOC 缓冲区中点
p.soc_lo_mid = 0.15;             % 低 SOC 缓冲区中点
p.delta_soc  = 0.025;            % 缓冲区过渡宽度
p.P_trans    = 5e3;              % 充放电权重过渡功率 W
p.E_eq       = 1.5e6;            % E 层加速等效容量 J（0.417 kWh）
p.k_curt     = 1.25;             % 过频弃光斜率 p.u./Hz
p.f_th       = 50.20;            % 过频弃光启动频率 Hz
p.eps_f      = 2*pi*0.02;        % softplus 平滑宽度 rad/s

% ---------- 工况（可按需覆盖）----------
p.load_on   = 1;                 % 负荷投入系数（1=运行）
switch lower(kind)
    case 'base'
        p.m = 1; p.n = 1; p.NB = 1; p.NL = 0;
        p.bus_gfm = [1];
        p.bus_gfl = [1];
        p.P0      = [40e3];       % GFM 有功基准 W（>0 放电，<0 充电）
        p.Q0      = [0];
        p.Pp      = [40e3];       % GFL 光伏有功 W
        p.Qp      = [0];
        p.Cb      = [100e-6];     % 母线并联电容 F
        p.Rline   = zeros(1,0);
        p.Lline   = zeros(1,0);
        p.lf      = zeros(1,0);
        p.lt      = zeros(1,0);
        p.Pload   = [80e3];       % 总有功负荷 W
        p.Qload   = [20e3];       % 总无功负荷 var
        p.lambda  = [0];          % CPL 占比 0=纯 RL
    case 'extension'
        p.m = 2; p.n = 3; p.NB = 3; p.NL = 2;
        p.bus_gfm = [1; 2];       % GFM1@Bus1, GFM2@Bus2
        p.bus_gfl = [1; 2; 3];    % GFL1@Bus1, GFL2@Bus2, GFL3@Bus3
        p.P0      = [60e3; 60e3];
        p.Q0      = [0; 0];
        p.Pp      = [60e3; 60e3; 60e3];
        p.Qp      = [0; 0; 0];
        p.Cb      = [100e-6; 100e-6; 100e-6];
        p.Rline   = [0.05; 0.08];         % 线路 1-2, 2-3 电阻 Ohm
        p.Lline   = [0.40e-3; 0.60e-3];   % 线路 1-2, 2-3 电感 H
        p.lf      = [1; 2];
        p.lt      = [2; 3];
        p.Pload   = [120e3; 100e3; 80e3]; % 总负荷 300 kW
        p.Qload   = [30e3; 30e3; 20e3];   % 总无功 80 kvar
        p.lambda  = [0; 0; 0];
    otherwise
        error('mg_default_params:kind','未知模型类型 %s',kind);
end

% ---------- 可选字段覆盖 ----------
for k = 1:2:numel(varargin)
    p.(varargin{k}) = varargin{k+1};
end

% SOC 初值长度必须与 GFM 台数一致；未给出时默认全 0.5
if isempty(p.soc_init) || numel(p.soc_init) ~= p.m
    p.soc_init = 0.5*ones(p.m,1);
else
    p.soc_init = p.soc_init(:);
end

% ---------- 由负荷 S 反算 RL 支路参数（每相星形等值，额定电压下消耗给定 P/Q）----------
p.tau_L   = 0.005*ones(p.NB,1);
lam       = p.lambda(:);
p.Prl     = (1-lam).*p.Pload(:);
p.Qrl     = (1-lam).*p.Qload(:);
p.Pcpl    = lam.*p.Pload(:);
p.Qcpl    = lam.*p.Qload(:);
S2        = p.Prl.^2 + p.Qrl.^2;
p.RL      = p.Vll^2 * p.Prl ./ max(S2, 100);
p.LL      = p.Vll^2 * p.Qrl ./ max(S2, 100) / p.w0;
p.cpl_flag= double(lam > 0);
% RL 支路始终存在；若剩余 RL 功率可忽略（S2<1 VA^2，例如 lambda=1 纯 CPL），
% 用大电阻+合理电感表示开路（避免 R/L 过大造成数值病态）
p.RL(~isfinite(p.RL) | p.RL<=0 | S2<1) = 1e6;
p.LL(~isfinite(p.LL) | p.LL<=0 | S2<1) = 1.0;

% 记录默认文件路径
p.root = fileparts(mfilename('fullpath'));
end
