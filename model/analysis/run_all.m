function run_all()
%RUN_ALL  复现交付结果（不含优化搜索；改进版结果由 run_p9~p12 脚本生成）。
%   顺序：基线 → 重建全部模型 → E1a 验证 → P5 → P6 → P7 → 改进版 zrob3 汇总
%         → P8 → 高频/有源阻尼/Td 审计 → E2 改进辨识 → 独立 Simscape 对照
%         → P1 修正/ MAC 配对 → 蒙特卡洛与 10% 负荷阶跃。
%   P7.5 新优化搜索见 run_p12_optimization_search.m（约 3 分钟，结果已保存
%   results/p7_opt_ext_robust3.mat）；若结果不存在，第 [9] 步会跳过。
here = fileparts(mfilename('fullpath'));
addpath(here);
fprintf('===== [1/16] baseline analysis =====\n'); run_baseline_analysis();
fprintf('===== [2/16] build all models =====\n'); build_all_models();
fprintf('===== [3/16] Simulink validation =====\n'); run_simulink_validation();
fprintf('===== [4/16] P5 impedance / GNC =====\n'); run_p5_impedance();
fprintf('===== [5/16] P6 core sweeps =====\n'); run_sensitivity_core();
fprintf('===== [6/16] P6 extra sweeps =====\n'); run_sensitivity_extra();
fprintf('===== [7/16] P6 enhancements =====\n'); run_p6_enhancements();
fprintf('===== [8/16] P7 reduction / Routh / SEMS =====\n'); run_p7_reduction();
if isfile(fullfile(here,'results','p7_opt_ext_robust3.mat'))
    fprintf('===== [9/16] improved robust zrob3 summary =====\n'); run_p9_opt_summary();
else
    fprintf('[skip] improved robust3 result not found; run run_p12_optimization_search first.\n');
end
fprintf('===== [10/16] P8 layered EMT matrix (historical) =====\n'); run_p8_layers();
fprintf('===== [11/16] high-frequency / active damping / Td audit =====\n'); run_p9_highfreq();
fprintf('===== [12/16] improved E2-lite identification =====\n'); run_p10_E2_improved();
fprintf('===== [13/16] independent Simscape physical validation =====\n'); run_independent_validation();
fprintf('===== [14/16] P1 checks + MAC pairing =====\n'); run_p11_p1_checks(); run_p11_mac_layers(); run_p11_kjump();
fprintf('===== [15/16] Monte Carlo 200 =====\n'); run_p12_monte_carlo(200);
fprintf('===== [16/16] 10%% load-step baseline vs robust3 =====\n'); run_p12_loadstep();
fprintf('===== [extra] Padé phase-error table =====\n'); run_p13_pade_phase();
fprintf('===== all done =====\n');
end
