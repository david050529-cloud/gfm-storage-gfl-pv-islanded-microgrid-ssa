function run_all()
%RUN_ALL  复现本交付全部数值结果（约 5–8 分钟，不含 P7.5 patternsearch 搜索）。
%   顺序：基线 → 重建Simulink模型 → E1a/E1b近似/E2-lite → P5 → P6 → P7 → P7.5汇总 → P8。
%   P7.5 搜索过程耗时较长，若 results/p7_opt_ext_robust2.mat 不存在，
%   请先单独运行 run_p7_optimization_search（约 5 分钟），本脚本会跳过 P7.5 汇总。
here = fileparts(mfilename('fullpath'));
addpath(here);
fprintf('===== [1/9] baseline analysis =====\n'); run_baseline_analysis();
fprintf('===== [2/9] build Simulink models =====\n'); build_all_models();
fprintf('===== [3/9] Simulink validation =====\n'); run_simulink_validation();
fprintf('===== [4/9] P5 impedance / GNC =====\n'); run_p5_impedance();
fprintf('===== [5/9] P6 core sweeps =====\n'); run_sensitivity_core();
fprintf('===== [6/9] P6 extra sweeps =====\n'); run_sensitivity_extra();
fprintf('===== [7/9] P6 enhancements =====\n'); run_p6_enhancements();
fprintf('===== [8/9] P7 reduction / Routh / SEMS =====\n'); run_p7_reduction();
if isfile(fullfile(here,'results','p7_opt_ext_robust2.mat'))
    fprintf('===== [8b] P7.5 optimization summary =====\n'); run_p7_optimization();
else
    fprintf('[skip] P7.5 robust result not found; run run_p7_optimization_search first.\n');
end
fprintf('===== [9/9] P8 layered EMT matrix =====\n'); run_p8_layers();
fprintf('===== all done =====\n');
end

function build_all_models()
base = fileparts(mfilename('fullpath'));
outbase = fullfile(base,'..','base-model');
outext  = fullfile(base,'..','extension-model');
build_simulink_model('base', struct('name','base_version2_F0','folder',outbase,'eps_wh',0,'eps_d',0,'eps_dc',0,'stop_time','2'));
build_simulink_model('base', struct('name','base_version2_F1','folder',outbase,'eps_wh',1,'eps_d',0,'eps_dc',0,'stop_time','2'));
build_simulink_model('base', struct('name','base_version2_F2','folder',outbase,'eps_wh',1,'eps_d',1,'eps_dc',0,'stop_time','2'));
build_simulink_model('base', struct('name','base_version2_F3','folder',outbase,'eps_wh',1,'eps_d',1,'eps_dc',1,'stop_time','2'));
build_simulink_model('extension', struct('name','extension_2gfm_3gfl_F0','folder',outext,'eps_wh',0,'eps_d',0,'eps_dc',0,'stop_time','2'));
build_simulink_model('extension', struct('name','extension_2gfm_3gfl_F1','folder',outext,'eps_wh',1,'eps_d',0,'eps_dc',0,'stop_time','2'));
build_simulink_model('extension', struct('name','extension_2gfm_3gfl_F2','folder',outext,'eps_wh',1,'eps_d',1,'eps_dc',0,'stop_time','2'));
build_simulink_model('extension', struct('name','extension_2gfm_3gfl_F3','folder',outext,'eps_wh',1,'eps_d',1,'eps_dc',1,'stop_time','2'));
if isfile(fullfile(base,'results','p7_opt_ext_robust2.mat'))
    r = load(fullfile(base,'results','p7_opt_ext_robust2.mat'),'zrob2');
    build_simulink_model('extension', struct('name','extension_2gfm_3gfl_F1_opt','folder',outext,'eps_wh',1,'eps_d',0,'eps_dc',0,'stop_time','2','opt_z',r.zrob2));
    build_simulink_model('extension', struct('name','extension_2gfm_3gfl_F2_opt','folder',outext,'eps_wh',1,'eps_d',1,'eps_dc',0,'stop_time','2','opt_z',r.zrob2));
end
% E2-lite：理想三相两电平 SPWM 开关函数，固定直流母线 800V；平衡点用平均模型求解
build_simulink_model('base', struct('name','base_version2_E2_lite','folder',outbase,'eps_d',0,'e2_mode',1,'stop_time','0.05','fixed_step',2e-6,'log_ts',1e-5,'quiet',true));
end
