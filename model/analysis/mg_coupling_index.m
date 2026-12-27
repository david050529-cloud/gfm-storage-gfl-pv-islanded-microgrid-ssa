function rho = mg_coupling_index(R, p)
%MG_COUPLING_INDEX  md §7.3.2 的模态耦合指标（状态缩放坐标，与参与因子同基）。
%   rho_i = (|w_G^T A_GP v_P| + |w_P^T A_PG v_G|) / |lambda_i|
%   G = GFM 状态（含网络作为其环境时可选扩展，这里 G=GFM, P=GFL）。
L = mg_layout(p); A = R.A; D = diag(R.scale); As = D\A*D;
V = R.V; W = R.W;                    % W = inv(V)
nG = p.m*L.Lg; nP = p.n*L.Lp;
P = nG+(1:nP);                       % GFL 本地状态块
G = setdiff(1:L.N, P);               % 其余 = GFM 机群 + 网络（含母线/线路/负荷）状态
AGP = As(G,P); APG = As(P,G);
rho = zeros(R.N,1);
for i = 1:R.N
    v = V(:,i); w = W(i,:).';
    rho(i) = (abs(w(G).' * AGP * v(P)) + abs(w(P).' * APG * v(G))) / max(abs(R.lam(i)),realmin);
end
end
