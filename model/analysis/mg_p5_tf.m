function T = mg_p5_tf(S, s)
%MG_P5_TF  P5 传递矩阵在复频率 s 处的取值。
%   [Z_s, H_s, Y_v, Y_w] 与修正返回比 L_corr = Y_v Z_s + Y_w H_s + Y_w?
%   说明：Y_v 为 2n×2n 分块对角；Y_w 为 2n×1；Z_s 为 2n×2n；H_s 为 1×2n。
%   传统固定 SRF 近似：Z_trad 基于 A_s_trad（忽略 Δω_ref），且不含 Y_w 项。
L = S.L; p_m = numel(S.gfm); p_n = numel(S.gfl);
s = s(:).';

% 源侧 corrected
ns = size(S.As_corr,1);
Xs = (s(1)*eye(ns) - S.As_corr) \ S.Bsp;
Z  = S.Sv * Xs;
H  = S.cw * Xs;

% 源侧 traditional
ns2 = size(S.As_trad,1);
Xt = (s(1)*eye(ns2) - S.As_trad) \ S.Bsp_trad;
Zt = S.Sv_trad * Xt;

% GFL admittances
Yv = zeros(2*p_n, 2*p_n);
Yw = zeros(2*p_n, 1);
for j = 1:p_n
    D = S.gfl(j);
    lp = size(D.A,1);
    Xj = (s(1)*eye(lp) - D.A) \ [D.Bv, D.Bw];
    Yvj = D.Ci * Xj(:,1:2);
    Ywj = D.Ci * Xj(:,3);
    Yv(2*j-1:2*j, 2*j-1:2*j) = Yvj;
    Yw(2*j-1:2*j) = Ywj;
end
T.Z = Z; T.H = H; T.Zt = Zt; T.Yv = Yv; T.Yw = Yw;
T.Lcorr = Yv*Z + Yw*H;
T.Ltrad = Yv*Zt;
end
