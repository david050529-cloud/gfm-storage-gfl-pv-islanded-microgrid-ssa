function run_p14_physical_mask()
%RUN_P14_PHYSICAL_MASK  重算 GFM 占比下界（gfm_gfl_soc_zrob4.md §4.1）。
%   从高 Sg=100 kVA 沿连续分支向下扫描；同时给出
%     (1) 纯数学小信号稳定边界（alpha<0,npos=0）
%     (2) 物理可行域遮罩边界（另加 f0∈[49,51] Hz、Vbus∈[0.90,1.07]Vpk）
%   输出 results/p14_physical_mask.csv。
here = fileparts(mfilename('fullpath')); resdir = fullfile(here,'results');
if ~isfolder(resdir), mkdir(resdir); end
R4 = load(fullfile(resdir,'p7_opt_ext_robust4.mat'),'zrob9','k_ad','vset');
cases = {'baseline','zrob4'};
rows = {};
for c = 1:numel(cases)
    p0 = mg_default_params('extension');
    p0.Vrated = p0.Vpk;           % 原始额定峰值 326.6 V（遮罩以额定为基准）
    if strcmp(cases{c},'zrob4')
        p0.Vpk = R4.vset*p0.Vpk; p0.k_ad = R4.k_ad; p0 = mg_apply_z(p0,R4.zrob9);
    end
    [Sg_stat,rec_stat] = scan_boundary(p0,false);
    [Sg_mask,rec_mask] = scan_boundary(p0,true);
    eta = @(S) 2*S/(2*S+3*60e3);
    rows(end+1,:) = {string(cases{c}),'math_stable',Sg_stat/1e3,eta(Sg_stat),rec_stat.f0,rec_stat.Vpu,rec_stat.alpha,rec_stat.V_V}; %#ok<AGROW>
    rows(end+1,:) = {string(cases{c}),'physical_mask',Sg_mask/1e3,eta(Sg_mask),rec_mask.f0,rec_mask.Vpu,rec_mask.alpha,rec_mask.V_V}; %#ok<AGROW>
    fprintf('[mask] %-8s math=%.3f kVA (eta=%.4f) physical=%.3f kVA (eta=%.4f) f=%.3f Vpu=%.3f\n', ...
        cases{c},Sg_stat/1e3,eta(Sg_stat),Sg_mask/1e3,eta(Sg_mask),rec_mask.f0,rec_mask.Vpu);
end
T = cell2table(rows,'VariableNames',{'case','boundary_type','Sg_kVA','eta_low','f0_Hz','Vmin_over_Vpk','alpha','Vbus_min_V'});
writetable(T,fullfile(resdir,'p14_physical_mask.csv')); disp(T);
end

function [Sg,rec] = scan_boundary(p0,useMask)
S = 100e3;
rec = evalS(p0,S,useMask);
if ~rec.ok_mask
    Sg = NaN; return;
end
% 从高 Sg 连续向下（几何步长 1.5%）
Sbad = NaN;
for q = 1:400
    Sn = S/1.015;
    if Sn < 0.05e3, break; end
    rn = evalS(p0,Sn,useMask);
    if ~rn.ok_mask
        Sbad = Sn; break;
    end
    S = Sn; rec = rn;
end
if isnan(Sbad), Sg = S; return; end
% 二分 [Sbad, Sgood]
lo = Sbad; hi = S;
for it = 1:22
    mid = sqrt(lo*hi);
    rm = evalS(p0,mid,useMask);
    if rm.ok_mask, hi = mid; rec = rm; else lo = mid; end
end
Sg = hi;
end

function rec = evalS(p0,Sg,useMask)
p = mg_set_sg(p0,Sg);
rr = mg_probe(p,false,0);
rec = struct('ok_mask',false,'f0',NaN,'Vpu',NaN,'alpha',NaN,'V_V',NaN);
if ~rr.ok, return; end
y = rr.y0; m=rr.p.m; n=rr.p.n; NB=rr.p.NB;
V = y(3*m+3*n+(1:NB)); Vmin=min(V);
rec.f0 = rr.ws/(2*pi); rec.Vpu = Vmin/p0.Vrated; rec.alpha = rr.alpha; rec.V_V = Vmin;
ok = rr.alpha < 0 && rr.npos == 0;
if useMask
    ok = ok && rec.f0 >= 49 && rec.f0 <= 51 && rec.Vpu >= 0.90 && rec.Vpu <= 1.07;
end
rec.ok_mask = ok;
end
