function run_p7_optimization_search()
%RUN_P7_OPTIMIZATION_SEARCH  P7.5 协同优化的 patternsearch 搜索过程（约 4–6 分钟）。
%   输出 results/p7_opt_ext.mat（局部名义优化）与 results/p7_opt_ext_robust2.mat（8 工况鲁棒优化）。
%   run_p7_optimization.m 读取 robust2 结果并生成对比表/图；若结果文件已存在，run_all 不会重复调用本函数。
here = fileparts(mfilename('fullpath')); resdir = fullfile(here,'results');
if ~isfolder(resdir), mkdir(resdir); end
lb = log([0.6 0.25 0.4 0.2 0.5 0.5 0.25 0.7 0.7]);
ub = log([1.4 3 3 5 4 1.2 1.5 2.5 2.0]);

fprintf('Stage 1: local nominal optimization...\n');
opts = optimoptions('patternsearch','Display','off','MaxIterations',60,'MaxFunctionEvaluations',1200, ...
    'FunctionTolerance',1e-4,'StepTolerance',1e-4,'UseCompletePoll',true,'PollMethod','GPSPositiveBasis2N');
[zloc,fvall,exitl,outputl] = patternsearch(@(z) -mg_cosim_objective(z,'extension'), zeros(1,9), ...
    [],[],[],[],lb,ub,[],opts);
[Jloc,il] = mg_cosim_objective(zloc,'extension');
save(fullfile(resdir,'p7_opt_ext.mat'),'zloc','Jloc','il','outputl','exitl');

fprintf('Stage 2: robust multi-condition optimization...\n');
opts2 = optimoptions('patternsearch','Display','off','MaxIterations',35,'MaxFunctionEvaluations',500, ...
    'FunctionTolerance',1e-4,'StepTolerance',1e-4,'UseCompletePoll',true,'PollMethod','GPSPositiveBasis2N');
% 第 1 步从零开始得到鲁棒一版，再以鲁棒一版为初值加入 PV1.2+CPL1 与 PLL120 两个工况
[z1,~,~,o1] = patternsearch(@(z) -mg_cosim_robust_objective(z, ...
    {'nominal','loweta18','loweta20','pv12','cpl1','f2nominal'}), zeros(1,9), [],[],[],[],lb,ub,[],opts2);
[zrob2,fval2,exit2,output2] = patternsearch(@(z) -mg_cosim_robust_objective(z), z1, ...
    [],[],[],[],lb,ub,[],opts2);
[Jrob2,ir2] = mg_cosim_robust_objective(zrob2);
save(fullfile(resdir,'p7_opt_ext_robust2.mat'),'zrob2','Jrob2','ir2','output2','exit2','z1','o1');
fprintf('done: Jloc=%.4f Jrob2=%.4f\n',Jloc,Jrob2);
end
