function run_p14_acceptance()
%RUN_P14_ACCEPTANCE  zrob4 验收指标汇总：12 工况、Td_cr、MC、物理遮罩。
here=fileparts(mfilename('fullpath')); resdir=fullfile(here,'results');
R4=load(fullfile(resdir,'p7_opt_ext_robust4.mat'));
R3=load(fullfile(resdir,'p7_opt_ext_robust3.mat'));
rows={};
% 12 工况
for c=1:numel(R4.ir4.conditions)
    rows(end+1,:)={'condition',R4.ir4.conditions{c},R4.ir4.Jc(c),R4.ir4.alpha(c), ...
        R4.ir4.zlow(c),R4.ir4.zhi(c),R4.ir4.f0(c),R4.ir4.Vmin_pu(c),R4.ir4.Vmax_pu(c)}; %#ok<AGROW>
end
% Td_cr（一阶 Padé）
for nm={'baseline','zrob3','zrob4'}
    switch nm{1}
        case 'baseline'
            p=mg_default_params('extension','eps_d',1);
        case 'zrob3'
            p=mg_default_params('extension','eps_d',1); p.Vpk=R3.vset*p.Vpk; p.k_ad=R3.k_ad; p=mg_apply_z(p,R3.zrob3);
        case 'zrob4'
            p=mg_default_params('extension','eps_d',1); p.Vpk=R4.vset*p.Vpk; p.k_ad=R4.k_ad; p=mg_apply_z(p,R4.zrob9);
    end
    tdc=td_critical(p);
    rows(end+1,:)={'Td_critical_us',nm{1},NaN,NaN,NaN,NaN,NaN,tdc*1e6,tdc/150e-6}; %#ok<AGROW>
end
T=cell2table(rows,'VariableNames',{'type','name','J','alpha','zeta_low','zeta_high','f0_Hz','value1','value2'});
writetable(T,fullfile(resdir,'p14_acceptance.csv')); disp(T);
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
