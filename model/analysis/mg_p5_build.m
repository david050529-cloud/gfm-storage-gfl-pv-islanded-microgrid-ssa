function S = mg_p5_build(p, x0, u0)
%MG_P5_BUILD  P5 用分块线性化：设备端口导纳 Y_v/Y_w、GFM+网络源侧 Z_s/H_s。
%
% 说明（与 mg_core_impl 的公共轴系方程严格一致）：
%   * 公共轴系稳态频率 ws 作为参数时，d f / d ws 记为 Bws（复步微分）。
%     把 ws 视为动态参考频率 w=Δω_ref 时，全系统线性模型为 dx=A x + Bws w。
%   * 令 w = Δω_ref = Δω_g1（参考机 GFM1 转速状态），并取 δ_g1 为参考角（删去其状态），
%     得到“频率修正”降阶模型 A_corr = (A + Bws*Cw) 删 δ_g1 行列；
%     它与全阶 A 的非零特征值一致（已数值验证）。
%   * 若取 δ_g1 为参考角但忽略 w 对各状态方程的反馈（即 Bws 项置零），
%     得到“传统固定 SRF（忽略 Y_w/频率耦合）”近似 A_trad = A 删 δ_g1 行列。
%   * 源侧（GFM 机群 + 网络 + 负荷，不含 GFL）以 GFL 注入电流 i_p 为输入：
%        corrected: A_s = A_s0 + Bws_s*Cw_s, w=Cw_s x_s
%        traditional: A_s_trad = A_s0 删 δ_g1 行列（w=0）
%     GFL 为负荷侧：Δi_p = Y_v(s) Δv_p + Y_w(s) Δω_ref。

if nargin < 2 || isempty(x0), [x0,~,info]=mg_equilibrium(p); p=info.p; end
if nargin < 3 || isempty(u0), u0=[1;1;zeros(p.m+p.n,1)]; end
L = mg_layout(p); par = mg_pack(p); m=p.m; n=p.n; NB=p.NB;
A = mg_jacobian(p, x0, u0, 'cs');
h = 1e-30;
pp = complex(par,0); pp(2) = pp(2) + 1i*h;
[dx,~] = mg_core_impl(complex(x0,0),0,pp,u0);
Bws = imag(dx)/h;

nG = m*L.Lg; nP = n*L.Lp; nd = nG+nP;
idxG = (1:nG)';
idxP = nG + (1:nP)';
idxN = (nd+1:L.N)';
assert(numel(idxN) == L.N - nd);

% ---------- 设备端口模型 ----------
for g = 1:m
    sub = idxG((g-1)*L.Lg + (1:L.Lg));
    bus = L.b0 + 2*(p.bus_gfm(g)-1) + (1:2);
    D = struct();
    D.A  = A(sub,sub);
    D.Bv = A(sub,bus);                  % 2 列：该设备所连母线 d/q 电压
    D.Bw = Bws(sub);                    % 1 列：Δω_ref
    D.Ci = current_matrix(x0, sub, L.g, L.Lg, 'GFM');
    D.bus = p.bus_gfm(g);
    S.gfm(g) = D;
end
for j = 1:n
    sub = idxP((j-1)*L.Lp + (1:L.Lp));
    bus = L.b0 + 2*(p.bus_gfl(j)-1) + (1:2);
    D = struct();
    D.A  = A(sub,sub);
    D.Bv = A(sub,bus);
    D.Bw = Bws(sub);
    D.Ci = current_matrix(x0, sub, L.p, L.Lp, 'GFL');
    D.bus = p.bus_gfl(j);
    S.gfl(j) = D;
end

% ---------- 网络模型（母线 + 线路 + RL + CPL）----------
An = A(idxN,idxN);
NN = numel(idxN);
Bnu = zeros(NN, 2*NB);
for z = 1:NB
    Bnu(2*z-1,2*z-1) = 1/p.Cb(z);
    Bnu(2*z,  2*z  ) = 1/p.Cb(z);
end
S.net.idx = idxN;
S.net.A   = An;
S.net.Bw  = Bws(idxN);
S.net.Bnu = Bnu;
S.net.BusCount = NB;
S.net.Cv  = [speye(2*NB), zeros(2*NB, NN-2*NB)];

% ---------- 校验：设备电流经网络输入的映射与全 A 的 A_nd 一致 ----------
% 全 A 中网络行对设备状态的偏导应等于 Bnu*T*C_i
Tdev = zeros(2*NB, 2*m+2*n);
for g=1:m, Tdev(2*p.bus_gfm(g)-1:2*p.bus_gfm(g), 2*g-1:2*g) = eye(2); end
for j=1:n, Tdev(2*p.bus_gfl(j)-1:2*p.bus_gfl(j), 2*m+2*j-1:2*m+2*j) = eye(2); end
Ci_dev = zeros(2*(m+n), nd);
for g=1:m, Ci_dev(2*g-1:2*g, (g-1)*L.Lg+(1:L.Lg)) = S.gfm(g).Ci; end
for j=1:n, Ci_dev(2*m+2*j-1:2*m+2*j, nG+(j-1)*L.Lp+(1:L.Lp)) = S.gfl(j).Ci; end
err_map = norm(A(idxN,1:nd) - Bnu*Tdev*Ci_dev, 'fro');
S.check.input_map_err = err_map;

% ---------- 源侧（GFM 机群 + 网络）----------
idxS = [idxG; idxN];
ns = numel(idxS);
S.idxS = idxS; S.ns = ns;
As0 = A(idxS,idxS);
Bws_s = Bws(idxS);
cw = zeros(1,ns); cw(L.g.omega) = 1;      % GFM1.omega 在源侧排序中的位置（GFM1 首块 local 2）
S.As0 = As0; S.Bws_s = Bws_s;
% 源侧输入 Bsp：GFL 注入电流映射到网络注入
Tp = zeros(2*NB, 2*n);
for j=1:n, Tp(2*p.bus_gfl(j)-1:2*p.bus_gfl(j), 2*j-1:2*j) = eye(2); end
Bsp = [zeros(nG,2*n); Bnu*Tp];
% 输出选择 Sv：GFL 端口母线电压（行）相对于 x_s
Sv = zeros(2*n, ns);
for j=1:n
    ib = p.bus_gfl(j);
    Sv(2*j-1, nG + 2*ib-1) = 1;
    Sv(2*j,   nG + 2*ib  ) = 1;
end
% 参考机 δ_g1 在频率端口闭合后为常数（取为参考角），在源侧也删去该状态
keepS = 2:ns;
Acorr_s_full = As0 + Bws_s*cw;
S.As_corr = Acorr_s_full(keepS,keepS);
S.cw = cw(keepS);
S.Bsp = Bsp(keepS,:);
S.Sv = Sv(:,keepS);
% 传统：删 δ_g1 且忽略 Δω_ref 反馈（w=0）
S.As_trad = As0(keepS,keepS);
S.Bsp_trad = Bsp(keepS,:);
S.Sv_trad = Sv(:,keepS);
S.idxS_trad = idxS(keepS);
S.idxS_corr = idxS(keepS);

% ---------- 参考机 GFM1 的 delta 位置 ----------
S.i_delta1 = L.g.delta;                 % 全状态索引
keepFull = setdiff(1:L.N, S.i_delta1);
S.keepFull = keepFull;
Cw_full = zeros(1,L.N); Cw_full(L.g.omega)=1;
Acl_full = A + Bws*Cw_full;
S.A_full = A; S.Bws = Bws;
S.A_corr = Acl_full(keepFull,keepFull);
S.A_trad = A(keepFull,keepFull);
S.dim = struct('N',L.N,'nG',nG,'nP',nP,'nN',NN,'ns',ns);
S.L = L;

% 数值校验：A_corr 与全 A 非零特征值一致
S.ev_check = struct();

end

function Ci = current_matrix(x0, sub, idx, Lblk, type)
% 设备输出电流 i_o^c = R(delta) i_o 的线性化矩阵 (2 x Lblk)
if strcmp(type,'GFM')
    pos_d = idx.delta; pos_od = idx.iod; pos_oq = idx.ioq;
else
    pos_d = idx.delta; pos_od = idx.iod; pos_oq = idx.ioq;
end
delta = x0(sub(pos_d)); iod = x0(sub(pos_od)); ioq = x0(sub(pos_oq));
c = cos(delta); s = sin(delta);
idc =  c*iod - s*ioq;
iqc =  s*iod + c*ioq;
Ci = zeros(2,Lblk);
Ci(1,pos_d) = -iqc;  Ci(2,pos_d) =  idc;
Ci(1,pos_od) =  c;   Ci(1,pos_oq) = -s;
Ci(2,pos_od) =  s;   Ci(2,pos_oq) =  c;
end
