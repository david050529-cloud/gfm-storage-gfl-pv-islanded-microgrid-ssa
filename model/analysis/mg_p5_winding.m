function [W, detv, w] = mg_p5_winding(S, mode, wgrid)
%MG_P5_WINDING  广义 Nyquist：det(I-L(jw)) 沿正虚轴的辐角变化。
%   对实系数系统、沿 ω:0→+∞ 的路径，W = Δarg / π = P - Z，
%   其中 P 为开环子系统（源侧 A_s 与各 GFL 块 A_pj）的 RHP 极点总数，
%   Z 为闭环（修正/传统返回比对应的特征方程）RHP 零点总数。
%   因此必须另行校验 P：仅当 P=0 时才有 Z=-W。本函数只返回 W。
%   mode = 'corr'（修正返回比，含 Y_w/H_s）或 'trad'（传统固定 SRF，仅 Y_v）。
%   要求开环 L 无 RHP 极点（已由 source/GFL 子模型稳定性保证）。
if nargin < 2 || isempty(mode), mode = 'corr'; end
if nargin < 3 || isempty(wgrid), wgrid = logspace(-2, 6, 2400); end
w = wgrid(:)';
nv = size(S.gfl(1).A,1); n = numel(S.gfl);
detv = zeros(size(w));
for k = 1:numel(w)
    T = mg_p5_tf(S, 1i*w(k));
    if strcmpi(mode,'corr')
        M = eye(2*n) - T.Lcorr;
    else
        M = eye(2*n) - T.Ltrad;
    end
    detv(k) = det(M);
end
% 处理可能的符号跳变：unwrap(angle)
ang = unwrap(angle(detv));
W = (ang(end) - ang(1))/pi;
end
