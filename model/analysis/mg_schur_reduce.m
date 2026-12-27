function out = mg_schur_reduce(R, S5, retain_labels)
%MG_SCHUR_REDUCE  奇异摄动/Schur 补降阶（在已去坐标规范零模的频率修正模型上）。
%   A_red = A_ss - A_sf * A_ff^{-1} * A_fs（状态缩放坐标，特征值相似不变）
%   输入 R = mg_eigs 结果，S5 = mg_p5_build 结果（使用 S5.A_corr 与删 δ_g1）。
%   返回 Ar（缩放坐标）、ev、Aff 稳定性、标签等。
iD = find(strcmp(R.labels,'GFM1.delta'));
keep = setdiff((1:R.N)', iD);
labels = R.labels(keep); sc = R.scale(keep);
As = diag(1./sc) * S5.A_corr * diag(sc);
S = zeros(0,1);
for k = 1:numel(retain_labels)
    ix = find(strcmp(labels, retain_labels{k}));
    if isempty(ix), error('mg_schur_reduce: 标签不存在: %s', retain_labels{k}); end
    S(end+1,1) = ix(1); %#ok<AGROW>
end
S = unique(S); F = setdiff((1:numel(labels))', S);
Ass = As(S,S); Asf = As(S,F); Afs = As(F,S); Aff = As(F,F);
Ar = Ass - Asf * (Aff \ Afs);
out.Ar = Ar; out.ev = eig(Ar); out.S = S; out.F = F; out.labels = labels(S);
out.ev_ff = eig(Aff); out.maxRe_ff = max(real(out.ev_ff));
out.full_low = R.lam(~R.isgauge);
end
