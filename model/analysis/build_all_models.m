function build_all_models()
%BUILD_ALL_MODELS  重建全部 V2 模型（含 k_ad 参数、改进鲁棒优化、改进 E2-lite 与独立 Simscape 对照）。
here=fileparts(mfilename('fullpath')); outbase=fullfile(here,'..','base-model'); outext=fullfile(here,'..','extension-model');
R3=load(fullfile(here,'results','p7_opt_ext_robust3.mat'),'zrob3','k_ad','vset');
Rbuild = R3; Rbuild.tag = 'zrob3';
Rbuild.zrob9 = Rbuild.zrob3;
if isfile(fullfile(here,'results','p7_opt_ext_robust4.mat'))
    R4=load(fullfile(here,'results','p7_opt_ext_robust4.mat'),'zrob4','zrob9','k_ad','vset');
    Rbuild = R4; Rbuild.tag = 'zrob4';
end
for F=0:3
    ew=F>=1; ed=F>=2; dc=F>=3;
    build_simulink_model('base',struct('name',sprintf('base_version2_F%d',F),'folder',outbase, ...
        'eps_wh',ew,'eps_d',ed,'eps_dc',dc,'stop_time','2'));
    build_simulink_model('extension',struct('name',sprintf('extension_2gfm_3gfl_F%d',F),'folder',outext, ...
        'eps_wh',ew,'eps_d',ed,'eps_dc',dc,'stop_time','2'));
end
build_simulink_model('extension',struct('name','extension_2gfm_3gfl_F1_opt','folder',outext,'eps_wh',1,'eps_d',0,'eps_dc',0, ...
    'stop_time','2','opt_z',Rbuild.zrob9,'k_ad',Rbuild.k_ad,'vset',Rbuild.vset));
build_simulink_model('extension',struct('name','extension_2gfm_3gfl_F2_opt','folder',outext,'eps_wh',1,'eps_d',1,'eps_dc',0, ...
    'stop_time','2','opt_z',Rbuild.zrob9,'k_ad',Rbuild.k_ad,'vset',Rbuild.vset));
% SOC 分层控制 E 层模型：扩展 F1 + 2 个加速 SOC 积分状态（76→78 阶）
build_simulink_model('extension',struct('name','extension_2gfm_3gfl_F1_soc','folder',outext, ...
    'eps_wh',1,'eps_d',0,'eps_dc',0,'soc_mode',2,'soc_init',[0.5;0.5], ...
    'stop_time','10','fixed_step',2e-5,'log_ts',0.01,'quiet',true));
build_simulink_model('base',struct('name','base_version2_E2_lite','folder',outbase,'eps_wh',1,'eps_d',0,'eps_dc',0, ...
    'e2_mode',1,'stop_time','1.35','fixed_step',2e-6,'log_ts',1e-5,'k_ad',0,'quiet',true));
if isfile(fullfile(here,'build_independent_simscape.m'))
    build_independent_simscape();
end
end
