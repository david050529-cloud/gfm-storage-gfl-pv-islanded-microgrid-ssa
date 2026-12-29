function run_all_p14p15()
%RUN_ALL_P14P15  在既有 16 步 run_all 之后追加 zrob4/SOC 复现（不改变原基线步数）。
here=fileparts(mfilename('fullpath')); addpath(here);
run_all();
if exist(fullfile(here,'results','p7_opt_ext_robust4.mat'),'file')
    run_p14_acceptance();
    run_p14_monte_carlo(200);
    run_p14_physical_mask();
    run_p14_exact_delay();
end
run_p15_soc_analysis();
fprintf('[run_all_p14p15] done\n');
end
