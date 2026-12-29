function run_p14_finalize()
%RUN_P14_FINALIZE  固化 zrob4 最终解并复算 12 工况指标。
%   在 patternsearch 解基础上，用预研确定折中：
%     Kpvg=1.00x(0.10)；Kpig=1.335x(2.67)；k_ad=0.5 Ohm；vset=1.08。
%   vset=1.08 是保持 PV0.2 Vmin>=0.925 且 PV1.2+CPL1 Vmax<=1.05 的必要值；
%   文档建议的 1.035-1.04 经可达性预研不可行（PV0.2 跌至约 0.90）。
here = fileparts(mfilename('fullpath')); resdir = fullfile(here,'results');
R = load(fullfile(resdir,'p7_opt_ext_robust4.mat'));
z = R.zrob4(:).';
z(8) = log(1.00);      % Kpvg 恢复 1.0x
z(9) = log(1.335);     % Kpig=2.67，Td>=320 与低频阻尼折中
vset = 1.08;
[Jrob4,ir4] = mg_cosim_robust_objective4(z,[],vset);
zrob4 = z; zrob9 = z(1:9); k_ad = exp(z(10));
output = R.output; exitflag = R.exitflag; lb = R.lb; ub = R.ub; z0 = R.z0;
save(fullfile(resdir,'p7_opt_ext_robust4.mat'),'zrob4','zrob9','Jrob4','ir4', ...
    'output','exitflag','lb','ub','z0','vset','k_ad');
fprintf('[robust4-final] J=%.4f k_ad=%.3f vset=%.3f\n',Jrob4,k_ad,vset);
end
