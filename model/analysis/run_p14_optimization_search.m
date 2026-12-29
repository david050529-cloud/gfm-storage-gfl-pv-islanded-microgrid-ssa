function run_p14_optimization_search(mode)
%RUN_P14_OPTIMIZATION_SEARCH  zrob4 鲁棒协同优化（gfm_gfl_soc_zrob4.md §3）。
%   10 维变量：9 个既有参数对数倍率 + log(k_ad/1 Ohm)。
%   k_ad∈[0.5,2.0] Ω；Kpig 上界 1.4x（2.8）；M 下界 0.95x（H>=1.9 s）。
%   vset 采用 1.07（下降至 1.035-1.04 会破坏 PV0.2 的 0.925 电压下限，见审阅报告）。
%   输出 results/p7_opt_ext_robust4.mat：zrob4(10维), zrob9, Jrob4, ir4, ...
if nargin < 1, mode = 'short'; end
here = fileparts(mfilename('fullpath')); resdir = fullfile(here,'results');
if ~isfolder(resdir), mkdir(resdir); end
vset = 1.07;
lb = log([0.95 0.25 0.5 0.2 0.5 0.5 0.25 0.7 0.7]);
ub = log([1.40 3.00 3.0 1.3 4.0 1.2 1.50 2.3 1.4]);
lb(10) = log(0.5); ub(10) = log(2.0);
if isfile(fullfile(resdir,'p7_opt_ext_robust3.mat'))
    R3 = load(fullfile(resdir,'p7_opt_ext_robust3.mat'),'zrob3');
    z0 = [R3.zrob3(:).', log(2.0)];
    z0(1) = log(0.95);              % 收紧 M 下界：H>=1.9 s
    z0(9) = log(1.40);              % 收紧 Kpig 上界：<=2.8
    z0(10) = log(0.45);             % 预研：k_ad 取低值以保 Td/td300
else
    z0 = [zeros(1,9), log(0.45)];
    z0(1) = log(0.95); z0(9) = log(1.40);
end
z0 = min(max(z0,lb),ub);
if strcmpi(mode,'short')
    MaxIter = 1; MaxFun = 30;
elseif strcmpi(mode,'medium')
    MaxIter = 3; MaxFun = 90;
else
    MaxIter = 8; MaxFun = 360;
end
opts = optimoptions('patternsearch','Display','off','MaxIterations',MaxIter, ...
    'MaxFunctionEvaluations',MaxFun,'FunctionTolerance',1e-3,'StepTolerance',5e-3, ...
    'InitialMeshSize',0.2,'UseCompletePoll',false,'PollMethod','GPSPositiveBasis2N');
fprintf('[robust4] initial J=%.4f (k_ad=%.3f)\n', mg_cosim_robust_objective4(z0,[],vset), exp(z0(10)));
[zrob4,fval,exitflag,output] = patternsearch(@(z) -mg_cosim_robust_objective4(z,[],vset), z0, ...
    [],[],[],[],lb,ub,[],opts);
[Jrob4,ir4] = mg_cosim_robust_objective4(zrob4,[],vset);
zrob9 = zrob4(1:9); k_ad = exp(zrob4(10));
fprintf('[robust4] done: J=%.4f exit=%d iters=%d fevals=%d k_ad=%.3f\n', ...
    Jrob4, exitflag, output.iterations, output.funccount, k_ad);
save(fullfile(resdir,'p7_opt_ext_robust4.mat'),'zrob4','zrob9','Jrob4','ir4', ...
    'output','exitflag','lb','ub','z0','vset','k_ad');
end
