function run_p14_exact_delay()
%RUN_P14_EXACT_DELAY  精确纯延时 e^{-sTd} 边界复核（gfm_gfl_soc_zrob4.md §5）。
%   方法：从无延时状态空间 A0 与调制通道 B_D,C_cmd 构造
%     A_delay(s)=A0+B_D*(e^{-sTd}-1)*C_cmd，
%   闭环特征方程 det(I-Ld(s))=0, Ld=(e^{-sTd}-1)*C_cmd*(sI-A0)^{-1}*B_D。
%   对 Td 由小到大扫描 min_w svd(I-Ld(jw))，对首个局部极小做 fminsearch 精化。
%   输出 results/p14_exact_delay_check.csv 与 p14_exact_delay_scan.csv。
here=fileparts(mfilename('fullpath')); resdir=fullfile(here,'results');
R3=load(fullfile(resdir,'p7_opt_ext_robust3.mat'));
R4=load(fullfile(resdir,'p7_opt_ext_robust4.mat'));
cases={'baseline','zrob3','zrob4'};
Tdgrid=50:10:420; wgrid=2*pi*(200:20:3000);
scanRows={}; outRows={};
for c=1:numel(cases)
    p=mg_default_params('extension','eps_d',1);
    if strcmp(cases{c},'zrob3')
        p.Vpk=R3.vset*p.Vpk; p.k_ad=R3.k_ad; p=mg_apply_z(p,R3.zrob3);
    elseif strcmp(cases{c},'zrob4')
        p.Vpk=R4.vset*p.Vpk; p.k_ad=R4.k_ad; p=mg_apply_z(p,R4.zrob9);
    end
    tdc_pade=td_critical(p);
    pnd=p; pnd.eps_d=0; S=mg_exact_delay_setup(pnd);
    A0=S.A0; B=S.B; C=S.C; D=S.D; I=eye(size(A0,1));
    svfun=@(w,Td) min(svd(eye(2*D)-(exp(-1i*w*Td)-1)*(C*((1i*w*I-A0)\B))));
    svmin=nan(size(Tdgrid));
    for ii=1:numel(Tdgrid)
        Td=Tdgrid(ii)*1e-6; mn=inf;
        for w=wgrid
            v=svfun(w,Td); if v<mn, mn=v; end
        end
        svmin(ii)=mn;
        scanRows{end+1}=[c Tdgrid(ii) mn]; %#ok<AGROW>
    end
    % 找局部极小（sv<0.05），按 Td 从小到大逐个精化，首个收敛根即边界
    cand=[];
    for ii=2:numel(Tdgrid)-1
        if svmin(ii)<0.05 && svmin(ii)<=svmin(ii-1) && svmin(ii)<=svmin(ii+1)
            cand(end+1)=ii; %#ok<AGROW>
        end
    end
    % 若没有局部极小，取最小点
    if isempty(cand), [~,j]=min(svmin); cand=j; end
    Td_exact=NaN; f_exact=NaN; sv_exact=NaN;
    for ii=cand
        z0=[wgrid(find(svmin(ii)==svmin(ii),1)); Tdgrid(ii)];
        % 用该 Td 下最优 w 作初值
        w0=NaN; mn=inf;
        for w=wgrid, v=svfun(w,Tdgrid(ii)*1e-6); if v<mn, mn=v; w0=w; end; end
        z0=[w0; Tdgrid(ii)];
        z=fminsearch(@(z) svfun(z(1),z(2)*1e-6), z0, ...
            optimset('Display','off','TolX',1e-10,'TolFun',1e-10,'MaxIter',500,'MaxFunEvals',800));
        vv=svfun(z(1),z(2)*1e-6);
        if vv<1e-8
            Td_exact=z(2); f_exact=z(1)/(2*pi); sv_exact=vv; break;
        end
    end
    err=NaN;
    if isfinite(f_exact)
        err=abs(-2*atand(pi*f_exact*Td_exact*1e-6) - (-360*f_exact*Td_exact*1e-6));
    end
    fprintf('[exact] %-8s Pade=%.2f us | exact=%.2f us @%.1f Hz sv=%.1e | Padé相位误差@f=%.1f deg\n', ...
        cases{c},tdc_pade*1e6,Td_exact,f_exact,sv_exact,err);
    outRows(end+1,:)={string(cases{c}),tdc_pade*1e6,Td_exact,f_exact, ...
        Td_exact/150,err,sv_exact}; %#ok<AGROW>
end
T=cell2table(outRows,'VariableNames',{'case','Td_critical_pade_us','Td_critical_exact_us', ...
    'freq_exact_Hz','ratio_exact_to_150us','pade_phase_err_deg','min_sv'});
writetable(T,fullfile(resdir,'p14_exact_delay_check.csv')); disp(T);
writematrix(cell2mat(scanRows),fullfile(resdir,'p14_exact_delay_scan.csv'));
end

function tdc=td_critical(p)
lo=5e-6; hi=2e-3;
rlo=mg_probe(setfield(p,'Td',lo),false,0); rhi=mg_probe(setfield(p,'Td',hi),false,0);
if ~(rlo.ok && rhi.ok && rlo.alpha<0 && rhi.alpha>0), tdc=NaN; return; end
for it=1:22
    mid=sqrt(lo*hi); rm=mg_probe(setfield(p,'Td',mid),false,0);
    if rm.ok && rm.alpha<0, lo=mid; else hi=mid; end
end
tdc=sqrt(lo*hi);
end
