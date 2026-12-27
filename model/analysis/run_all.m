function run_all()
%RUN_ALL  复现本交付全部数值结果（约数分钟）。
%   依次：基线模态分析 → 重建7个Simulink模型 → Simulink/线性化验证 → 核心扫描 → 扩展扫描。
here = fileparts(mfilename('fullpath'));
addpath(here);
fprintf('===== [1/5] baseline analysis =====\n'); run_baseline_analysis();
fprintf('===== [2/5] build Simulink models =====\n'); build_all_models();
fprintf('===== [3/5] Simulink validation =====\n'); run_simulink_validation();
fprintf('===== [4/5] core sensitivity sweeps =====\n'); run_sensitivity_core();
fprintf('===== [5/5] extra sensitivity sweeps =====\n'); run_sensitivity_extra();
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
end
