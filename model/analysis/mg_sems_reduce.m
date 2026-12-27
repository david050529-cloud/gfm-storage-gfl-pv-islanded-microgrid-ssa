function out = mg_sems_reduce(S, rs, rg)
%MG_SEMS_REDUCE  两子系统等效降阶（SEMS-like）：GFM+网络源侧与 GFL 负荷侧分别平衡截断后闭环。
%   输入 S = mg_p5_build 结果；rs = 源侧等效阶数；rg = 每台 GFL 等效阶数。
%   源侧输入为 3 台 GFL 注入电流 (6)，输出 [v_p(6); w_ref(1)]。
%   GFL 本地：输入 [v_bd,v_bq,w_ref]，输出注入电流 [id,iq]。
n = numel(S.gfl); m = numel(S.gfm);
sysS = ss(S.As_corr, S.Bsp, [S.Sv; S.cw], zeros(2*n+1, 2*n));
sysSr = balred(sysS, rs);
[Asr, Bsr, Csr] = ssdata(sysSr);
Cvr = Csr(1:2*n, :); Chr = Csr(end, :);
A_L = []; Bv_L = zeros(n*rg, 2*n); Bw_L = zeros(n*rg,1); C_L = zeros(2*n, n*rg);
for j = 1:n
    D = S.gfl(j);
    sysG = ss(D.A, [D.Bv, D.Bw], D.Ci, zeros(2,3));
    sysGr = balred(sysG, rg);
    [Ag, Bg, Cg] = ssdata(sysGr);
    ri = (j-1)*rg + (1:rg);
    A_L(ri,ri) = Ag;
    Bv_L(ri, 2*j-1:2*j) = Bg(:,1:2);
    Bw_L(ri) = Bg(:,3);
    C_L(2*j-1:2*j, ri) = Cg;
end
Acl = [Asr, Bsr*C_L; Bv_L*Cvr + Bw_L*Chr, A_L];
out.Acl = Acl; out.ev = eig(Acl); out.Asr = Asr; out.A_L = A_L;
out.rs = rs; out.rg = rg; out.order = size(Acl,1);
out.Asr_poles = eig(Asr);
end
