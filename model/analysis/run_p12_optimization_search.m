function run_p12_optimization_search(mode)
%RUN_P12_OPTIMIZATION_SEARCH  改进版鲁棒优化搜索（问题报告 1/4/12）。
%   以旧 robust2 解在收紧后的盒约束内投影为初值，执行 patternsearch。
%   输出 results/p7_opt_ext_robust3.mat：zrob3, Jrob3, ir3, bounds。
%   mode='short' 时最多 8 次迭代（用于快速检查），默认 'full' 最多 30 次迭代。
if nargin < 1, mode = 'full'; end
here = fileparts(mfilename('fullpath')); resdir = fullfile(here,'results');
if ~isfolder(resdir), mkdir(resdir); end
k_ad = 2.0;
vset = 1.07;
% 收紧盒约束：M>=0.8x、Rv<=1.3x、tau_wh>=0.5x、Kpig<=1.8x、Kpvg<=2.3x
lb = log([0.8 0.25 0.5 0.2 0.5 0.5 0.25 0.7 0.7]);
ub = log([1.4 3.0 3.0 1.3 4.0 1.2 1.5 2.3 1.8]);
if isfile(fullfile(resdir,'p7_opt_ext_robust2.mat'))
    R0 = load(fullfile(resdir,'p7_opt_ext_robust2.mat'),'zrob2');
    z0 = min(max(R0.zrob2(:).', lb), ub);
else
    z0 = zeros(1,9);
end
if strcmpi(mode,'short')
    MaxIter = 6; MaxFun = 160;
else
    MaxIter = 30; MaxFun = 900;
end
opts = optimoptions('patternsearch','Display','iter','MaxIterations',MaxIter, ...
    'MaxFunctionEvaluations',MaxFun,'FunctionTolerance',1e-4,'StepTolerance',1e-4, ...
    'UseCompletePoll',true,'PollMethod','GPSPositiveBasis2N');
fprintf('[robust3] initial J=%.4f\n', mg_cosim_robust_objective3(z0,[],k_ad,vset));
[zrob3,fval,exitflag,output] = patternsearch(@(z) -mg_cosim_robust_objective3(z,[],k_ad,vset), z0, ...
    [],[],[],[],lb,ub,[],opts);
[Jrob3,ir3] = mg_cosim_robust_objective3(zrob3,[],k_ad,vset);
fprintf('[robust3] done: J=%.4f exit=%d iters=%d fevals=%d\n', Jrob3, exitflag, output.iterations, output.funccount);
save(fullfile(resdir,'p7_opt_ext_robust3.mat'),'zrob3','Jrob3','ir3','output','exitflag','lb','ub','k_ad','vset','z0');
end
