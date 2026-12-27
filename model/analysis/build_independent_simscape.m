function out = build_independent_simscape()
%BUILD_INDEPENDENT_SIMSCAPE  搭建独立于 mg_core_impl 的三相物理电路对照模型（1 GFM + 1 GFL）。
%   电路：Simscape Electrical 受控电压源(三相桥平均调制) + 物理 R1/L1/Cf/R2/L2
%         + 母线电容 Cb + 三相物理 RL 负荷；控制器为独立 Simulink/MATLAB Function，
%         测量 abc 物理电压电流并做 Park / 逆 Park。
%   该模型不调用 mg_core_impl 做动力学积分，仅用 mg_equilibrium 的结果初始化
%   电感初始电流与电容初始电压（控制器外部给定初始状态 xc0_g/xc0_f）。
%   输出：base-model/independent_1gfm_1gfl_simscape.slx
here = fileparts(mfilename('fullpath'));
mdl = 'independent_1gfm_1gfl_simscape';
folder = fullfile(here,'..','base-model');
mdlfull = fullfile(folder,[mdl '.slx']);
I = ind_prepare();
p = I.p;
if bdIsLoaded(mdl), close_system(mdl,0); end
if isfile(mdlfull), delete(mdlfull); end
new_system(mdl);
% ---------- 配置 ----------
set_param(mdl,'SolverType','Variable-step','Solver','daessc','RelTol','1e-5','AbsTol','1e-6', ...
    'MaxStep','2e-5','StopTime','0.45','SaveTime','on','ReturnWorkspaceOutputs','on', ...
    'SaveOutput','on','SaveFormat','Dataset');
% ---------- 控制器与参数 ----------
addb(mdl,'simulink/Sources/Clock','clk',[40 40 70 70]);
addb(mdl,'simulink/Sources/Constant','parg',[40 110 140 140],'Value','par_g');
addb(mdl,'simulink/Sources/Constant','parf',[40 180 140 210],'Value','par_f');
addb(mdl,'simulink/Continuous/Integrator','xg_int',[520 120 570 170],'InitialCondition','xc0_g');
addb(mdl,'simulink/Continuous/Integrator','xf_int',[520 270 570 320],'InitialCondition','xc0_f');
addb(mdl,'simulink/User-Defined Functions/MATLAB Function','GFM_ctrl',[240 80 400 220]);
addb(mdl,'simulink/User-Defined Functions/MATLAB Function','GFL_ctrl',[240 250 400 390]);
set_emchart(mdl,fullfile(here,'ind_gfm_ctrl.m'),'ind_gfm_ctrl','GFM_ctrl');
set_emchart(mdl,fullfile(here,'ind_gfl_ctrl.m'),'ind_gfl_ctrl','GFL_ctrl');
% GFM: inputs xg(1), t(2), meas_g(3), par_g(4); outputs dxg(1), vg(2)
add_line(mdl,ph(mdl,'GFM_ctrl').Outport(1),ph(mdl,'xg_int').Inport(1));
add_line(mdl,ph(mdl,'xg_int').Outport(1),ph(mdl,'GFM_ctrl').Inport(1));
add_line(mdl,ph(mdl,'clk').Outport(1),ph(mdl,'GFM_ctrl').Inport(2));
add_line(mdl,ph(mdl,'parg').Outport(1),ph(mdl,'GFM_ctrl').Inport(4));
% GFL
add_line(mdl,ph(mdl,'GFL_ctrl').Outport(1),ph(mdl,'xf_int').Inport(1));
add_line(mdl,ph(mdl,'xf_int').Outport(1),ph(mdl,'GFL_ctrl').Inport(1));
add_line(mdl,ph(mdl,'clk').Outport(1),ph(mdl,'GFL_ctrl').Inport(2));
add_line(mdl,ph(mdl,'parf').Outport(1),ph(mdl,'GFL_ctrl').Inport(4));
% 调制指令分解到三相
addb(mdl,'simulink/Signal Routing/Demux','vg_demux',[460 110 480 160],'Outputs','3');
addb(mdl,'simulink/Signal Routing/Demux','vf_demux',[460 260 480 310],'Outputs','3');
add_line(mdl,ph(mdl,'GFM_ctrl').Outport(2),ph(mdl,'vg_demux').Inport(1));
add_line(mdl,ph(mdl,'GFL_ctrl').Outport(2),ph(mdl,'vf_demux').Inport(1));
% ---------- 物理电路：三个单相，每相 GFM 与 GFL LCL 并接单母线 ----------
addb(mdl,'fl_lib/Electrical/Electrical Elements/Electrical Reference','Ref',[100 1000 140 1040]);
addb(mdl,'nesl_utility/Solver Configuration','Solver',[40 1000 80 1040]);
add_line(mdl,ph(mdl,'Solver').RConn(1),ph(mdl,'Ref').LConn(1));
pn = {'a','b','c'};
for k = 1:3
    yG = 80 + 170*(k-1); yF = 620 + 170*(k-1);
    % ===== GFM 分支 =====
    addb(mdl,'fl_lib/Electrical/Electrical Sources/Controlled Voltage Source',['G_cvs_' pn{k}],[40 yG 80 yG+40]);
    addb(mdl,'nesl_utility/Simulink-PS Converter',['G_cmdps_' pn{k}],[0 yG 35 yG+40],'InputFilterTimeConstant','1e-9');
    addb(mdl,'simulink/Continuous/Transport Delay',['G_dly_' pn{k}],[0 yG+50 35 yG+80],'DelayTime','1e-6');
    addb(mdl,'fl_lib/Electrical/Electrical Elements/Resistor',['G_R1_' pn{k}],[120 yG 160 yG+40],'R',num2str(p.R1));
    addb(mdl,'fl_lib/Electrical/Electrical Elements/Inductor',['G_L1_' pn{k}],[200 yG 240 yG+40],'l',num2str(p.L1),'i_L_specify','on','i_L_priority','High','i_L',num2str(I.iLg(k)));
    addb(mdl,'fl_lib/Electrical/Electrical Sensors/Current Sensor',['G_isL_' pn{k}],[280 yG 320 yG+40]);
    addb(mdl,'fl_lib/Electrical/Electrical Elements/Capacitor',['G_Cf_' pn{k}],[360 yG+40 400 yG+80],'c',num2str(p.Cf),'vc_specify','on','vc_priority','High','vc',num2str(I.vcg(k)));
    addb(mdl,'fl_lib/Electrical/Electrical Elements/Resistor',['G_R2_' pn{k}],[360 yG 400 yG+40],'R',num2str(p.R2));
    addb(mdl,'fl_lib/Electrical/Electrical Elements/Inductor',['G_L2_' pn{k}],[440 yG 480 yG+40],'l',num2str(p.L2),'i_L_specify','on','i_L_priority','High','i_L',num2str(I.iog(k)));
    addb(mdl,'fl_lib/Electrical/Electrical Sensors/Current Sensor',['G_iso_' pn{k}],[520 yG 560 yG+40]);
    addb(mdl,'fl_lib/Electrical/Electrical Sensors/Voltage Sensor',['G_vc_' pn{k}],[620 yG+80 660 yG+120]);
    addb(mdl,'nesl_utility/PS-Simulink Converter',['G_vcps_' pn{k}],[700 yG+80 730 yG+120]);
    addb(mdl,'nesl_utility/PS-Simulink Converter',['G_iLps_' pn{k}],[700 yG+20 730 yG+50]);
    addb(mdl,'nesl_utility/PS-Simulink Converter',['G_iops_' pn{k}],[700 yG-40 730 yG-10]);
    % CVS
    add_line(mdl,ph(mdl,['vg_demux']).Outport(k),ph(mdl,['G_dly_' pn{k}]).Inport(1));
    add_line(mdl,ph(mdl,['G_dly_' pn{k}]).Outport(1),ph(mdl,['G_cmdps_' pn{k}]).Inport(1));
    add_line(mdl,ph(mdl,['G_cmdps_' pn{k}]).RConn(1),ph(mdl,['G_cvs_' pn{k}]).RConn(1));
    add_line(mdl,ph(mdl,['G_cvs_' pn{k}]).LConn(1),ph(mdl,['G_R1_' pn{k}]).LConn(1));
    add_line(mdl,ph(mdl,['G_cvs_' pn{k}]).RConn(2),ph(mdl,'Ref').LConn(1));
    add_line(mdl,ph(mdl,['G_R1_' pn{k}]).RConn(1),ph(mdl,['G_L1_' pn{k}]).LConn(1));
    add_line(mdl,ph(mdl,['G_L1_' pn{k}]).RConn(1),ph(mdl,['G_isL_' pn{k}]).LConn(1));
    add_line(mdl,ph(mdl,['G_isL_' pn{k}]).RConn(2),ph(mdl,['G_Cf_' pn{k}]).LConn(1));
    add_line(mdl,ph(mdl,['G_Cf_' pn{k}]).LConn(1),ph(mdl,['G_R2_' pn{k}]).LConn(1));
    add_line(mdl,ph(mdl,['G_Cf_' pn{k}]).RConn(1),ph(mdl,'Ref').LConn(1));
    add_line(mdl,ph(mdl,['G_R2_' pn{k}]).RConn(1),ph(mdl,['G_L2_' pn{k}]).LConn(1));
    add_line(mdl,ph(mdl,['G_L2_' pn{k}]).RConn(1),ph(mdl,['G_iso_' pn{k}]).LConn(1));
    % 电压/电流传感器信号
    add_line(mdl,ph(mdl,['G_vc_' pn{k}]).LConn(1),ph(mdl,['G_Cf_' pn{k}]).LConn(1));
    add_line(mdl,ph(mdl,['G_vc_' pn{k}]).RConn(2),ph(mdl,'Ref').LConn(1));
    add_line(mdl,ph(mdl,['G_vc_' pn{k}]).RConn(1),ph(mdl,['G_vcps_' pn{k}]).LConn(1));
    add_line(mdl,ph(mdl,['G_isL_' pn{k}]).RConn(1),ph(mdl,['G_iLps_' pn{k}]).LConn(1));
    add_line(mdl,ph(mdl,['G_iso_' pn{k}]).RConn(1),ph(mdl,['G_iops_' pn{k}]).LConn(1));

    % ===== GFL 分支 =====
    addb(mdl,'fl_lib/Electrical/Electrical Sources/Controlled Voltage Source',['F_cvs_' pn{k}],[40 yF 80 yF+40]);
    addb(mdl,'nesl_utility/Simulink-PS Converter',['F_cmdps_' pn{k}],[0 yF 35 yF+40],'InputFilterTimeConstant','1e-9');
    addb(mdl,'simulink/Continuous/Transport Delay',['F_dly_' pn{k}],[0 yF+50 35 yF+80],'DelayTime','1e-6');
    addb(mdl,'fl_lib/Electrical/Electrical Elements/Resistor',['F_R1_' pn{k}],[120 yF 160 yF+40],'R',num2str(p.R1));
    addb(mdl,'fl_lib/Electrical/Electrical Elements/Inductor',['F_L1_' pn{k}],[200 yF 240 yF+40],'l',num2str(p.L1),'i_L_specify','on','i_L_priority','High','i_L',num2str(I.iLf(k)));
    addb(mdl,'fl_lib/Electrical/Electrical Sensors/Current Sensor',['F_isL_' pn{k}],[280 yF 320 yF+40]);
    addb(mdl,'fl_lib/Electrical/Electrical Elements/Capacitor',['F_Cf_' pn{k}],[360 yF+40 400 yF+80],'c',num2str(p.Cf),'vc_specify','on','vc_priority','High','vc',num2str(I.vcf(k)));
    addb(mdl,'fl_lib/Electrical/Electrical Elements/Resistor',['F_R2_' pn{k}],[360 yF 400 yF+40],'R',num2str(p.R2));
    addb(mdl,'fl_lib/Electrical/Electrical Elements/Inductor',['F_L2_' pn{k}],[440 yF 480 yF+40],'l',num2str(p.L2),'i_L_specify','on','i_L_priority','High','i_L',num2str(I.iof(k)));
    addb(mdl,'fl_lib/Electrical/Electrical Sensors/Current Sensor',['F_iso_' pn{k}],[520 yF 560 yF+40]);
    addb(mdl,'fl_lib/Electrical/Electrical Sensors/Voltage Sensor',['F_vc_' pn{k}],[620 yF+80 660 yF+120]);
    addb(mdl,'nesl_utility/PS-Simulink Converter',['F_vcps_' pn{k}],[700 yF+80 730 yF+120]);
    addb(mdl,'nesl_utility/PS-Simulink Converter',['F_iLps_' pn{k}],[700 yF+20 730 yF+50]);
    addb(mdl,'nesl_utility/PS-Simulink Converter',['F_iops_' pn{k}],[700 yF-40 730 yF-10]);
    addb(mdl,'fl_lib/Electrical/Electrical Sensors/Voltage Sensor',['Bus_v_' pn{k}],[820 yF+80 860 yF+120]);
    addb(mdl,'nesl_utility/PS-Simulink Converter',['Bus_vps_' pn{k}],[900 yF+80 930 yF+120]);
    add_line(mdl,ph(mdl,['vf_demux']).Outport(k),ph(mdl,['F_dly_' pn{k}]).Inport(1));
    add_line(mdl,ph(mdl,['F_dly_' pn{k}]).Outport(1),ph(mdl,['F_cmdps_' pn{k}]).Inport(1));
    add_line(mdl,ph(mdl,['F_cmdps_' pn{k}]).RConn(1),ph(mdl,['F_cvs_' pn{k}]).RConn(1));
    add_line(mdl,ph(mdl,['F_cvs_' pn{k}]).LConn(1),ph(mdl,['F_R1_' pn{k}]).LConn(1));
    add_line(mdl,ph(mdl,['F_cvs_' pn{k}]).RConn(2),ph(mdl,'Ref').LConn(1));
    add_line(mdl,ph(mdl,['F_R1_' pn{k}]).RConn(1),ph(mdl,['F_L1_' pn{k}]).LConn(1));
    add_line(mdl,ph(mdl,['F_L1_' pn{k}]).RConn(1),ph(mdl,['F_isL_' pn{k}]).LConn(1));
    add_line(mdl,ph(mdl,['F_isL_' pn{k}]).RConn(2),ph(mdl,['F_Cf_' pn{k}]).LConn(1));
    add_line(mdl,ph(mdl,['F_Cf_' pn{k}]).LConn(1),ph(mdl,['F_R2_' pn{k}]).LConn(1));
    add_line(mdl,ph(mdl,['F_Cf_' pn{k}]).RConn(1),ph(mdl,'Ref').LConn(1));
    add_line(mdl,ph(mdl,['F_R2_' pn{k}]).RConn(1),ph(mdl,['F_L2_' pn{k}]).LConn(1));
    add_line(mdl,ph(mdl,['F_L2_' pn{k}]).RConn(1),ph(mdl,['F_iso_' pn{k}]).LConn(1));
    add_line(mdl,ph(mdl,['F_vc_' pn{k}]).LConn(1),ph(mdl,['F_Cf_' pn{k}]).LConn(1));
    add_line(mdl,ph(mdl,['F_vc_' pn{k}]).RConn(2),ph(mdl,'Ref').LConn(1));
    add_line(mdl,ph(mdl,['F_vc_' pn{k}]).RConn(1),ph(mdl,['F_vcps_' pn{k}]).LConn(1));
    add_line(mdl,ph(mdl,['F_isL_' pn{k}]).RConn(1),ph(mdl,['F_iLps_' pn{k}]).LConn(1));
    add_line(mdl,ph(mdl,['F_iso_' pn{k}]).RConn(1),ph(mdl,['F_iops_' pn{k}]).LConn(1));

    % ===== 公共母线节点：把 GFM/GFL 输出、Cb、RL 负荷、vbus 传感器接在一起 =====
    % 用电气节点汇总：Cb、负荷电阻、bus 电压传感器、两个电流传感器输出端、Solver 都接同一节点
    addb(mdl,'fl_lib/Electrical/Electrical Elements/Capacitor',['Cb_' pn{k}],[980 yF+120 1020 yF+160],'c',num2str(p.Cb),'vc_specify','on','vc_priority','High','vc',num2str(I.vbus(k)));
    addb(mdl,'fl_lib/Electrical/Electrical Elements/Resistor',['Load_R_' pn{k}],[1040 yF 1080 yF+40],'R',num2str(p.RL(1)));
    addb(mdl,'fl_lib/Electrical/Electrical Elements/Inductor',['Load_L_' pn{k}],[1120 yF 1160 yF+40],'l',num2str(p.LL(1)),'i_L_specify','on','i_L_priority','High','i_L',num2str(I.iLoad(k)));
    addb(mdl,'fl_lib/Electrical/Electrical Sources/Controlled Current Source',['Extra_I_' pn{k}],[1200 yF 1240 yF+40]);
    addb(mdl,'nesl_utility/Simulink-PS Converter',['Extra_ps_' pn{k}],[1120 yF+120 1160 yF+160],'InputFilterTimeConstant','1e-9');
    add_line(mdl,ph(mdl,['G_iso_' pn{k}]).RConn(2),ph(mdl,['Cb_' pn{k}]).LConn(1));
    add_line(mdl,ph(mdl,['F_iso_' pn{k}]).RConn(2),ph(mdl,['Cb_' pn{k}]).LConn(1));
    add_line(mdl,ph(mdl,['Cb_' pn{k}]).RConn(1),ph(mdl,'Ref').LConn(1));
    add_line(mdl,ph(mdl,['Cb_' pn{k}]).LConn(1),ph(mdl,['Load_R_' pn{k}]).LConn(1));
    add_line(mdl,ph(mdl,['Load_R_' pn{k}]).RConn(1),ph(mdl,['Load_L_' pn{k}]).LConn(1));
    add_line(mdl,ph(mdl,['Load_L_' pn{k}]).RConn(1),ph(mdl,'Ref').LConn(1));
    add_line(mdl,ph(mdl,['Bus_v_' pn{k}]).LConn(1),ph(mdl,['Cb_' pn{k}]).LConn(1));
    add_line(mdl,ph(mdl,['Bus_v_' pn{k}]).RConn(2),ph(mdl,'Ref').LConn(1));
    add_line(mdl,ph(mdl,['Bus_v_' pn{k}]).RConn(1),ph(mdl,['Bus_vps_' pn{k}]).LConn(1));
    add_line(mdl,ph(mdl,['Extra_I_' pn{k}]).LConn(1),ph(mdl,['Cb_' pn{k}]).LConn(1));
    add_line(mdl,ph(mdl,['Extra_I_' pn{k}]).RConn(2),ph(mdl,'Ref').LConn(1));
end
% ---------- 额外 +1% 负荷阶跃：受控电流源 i_extra = step*g_extra*v_bus ----------
addb(mdl,'simulink/Sources/Step','step_load',[860 400 900 440],'Time','t_step','Before','0','After','1');
addb(mdl,'simulink/Signal Routing/Mux','mux_g',[720 80 725 140],'Inputs','9');
addb(mdl,'simulink/Signal Routing/Mux','mux_f',[960 560 965 640],'Inputs','12');
% GFM 测量 [vc a/b/c, iL a/b/c, io a/b/c]
for k=1:3, add_line(mdl,ph(mdl,['G_vcps_' pn{k}]).Outport(1),ph(mdl,'mux_g').Inport(k)); end
for k=1:3, add_line(mdl,ph(mdl,['G_iLps_' pn{k}]).Outport(1),ph(mdl,'mux_g').Inport(3+k)); end
for k=1:3, add_line(mdl,ph(mdl,['G_iops_' pn{k}]).Outport(1),ph(mdl,'mux_g').Inport(6+k)); end
% GFL 测量 [vb a/b/c, vcf a/b/c, iLf a/b/c, iof a/b/c]
for k=1:3, add_line(mdl,ph(mdl,['Bus_vps_' pn{k}]).Outport(1),ph(mdl,'mux_f').Inport(k)); end
for k=1:3, add_line(mdl,ph(mdl,['F_vcps_' pn{k}]).Outport(1),ph(mdl,'mux_f').Inport(3+k)); end
for k=1:3, add_line(mdl,ph(mdl,['F_iLps_' pn{k}]).Outport(1),ph(mdl,'mux_f').Inport(6+k)); end
for k=1:3, add_line(mdl,ph(mdl,['F_iops_' pn{k}]).Outport(1),ph(mdl,'mux_f').Inport(9+k)); end
add_line(mdl,ph(mdl,'mux_g').Outport(1),ph(mdl,'GFM_ctrl').Inport(3));
add_line(mdl,ph(mdl,'mux_f').Outport(1),ph(mdl,'GFL_ctrl').Inport(3));
% Extra load current sources
for k=1:3
    addb(mdl,'simulink/Math Operations/Product',['prod_' pn{k}],[980 300+80*k 1010 330+80*k],'Inputs','2');
    % 负号：受控电流源按 LConn→RConn 为吸收功率方向时，取其电流为负以形成负荷
    addb(mdl,'simulink/Math Operations/Gain',['gain_' pn{k}],[1040 300+80*k 1070 330+80*k],'Gain','-g_extra');
    addb(mdl,'simulink/Continuous/Transport Delay',['Extra_dly_' pn{k}],[930 300+80*k 970 330+80*k],'DelayTime','1e-5');
    add_line(mdl,ph(mdl,['Bus_vps_' pn{k}]).Outport(1),ph(mdl,['Extra_dly_' pn{k}]).Inport(1));
    add_line(mdl,ph(mdl,['Extra_dly_' pn{k}]).Outport(1),ph(mdl,['prod_' pn{k}]).Inport(1));
    add_line(mdl,ph(mdl,'step_load').Outport(1),ph(mdl,['prod_' pn{k}]).Inport(2));
    add_line(mdl,ph(mdl,['prod_' pn{k}]).Outport(1),ph(mdl,['gain_' pn{k}]).Inport(1));
    add_line(mdl,ph(mdl,['gain_' pn{k}]).Outport(1),ph(mdl,['Extra_ps_' pn{k}]).Inport(1));
    add_line(mdl,ph(mdl,['Extra_ps_' pn{k}]).RConn(1),ph(mdl,['Extra_I_' pn{k}]).RConn(1));
end
% ---------- 日志 ----------
addb(mdl,'simulink/Sinks/To Workspace','log_meas_g',[820 80 900 120],'VariableName','log_meas_g','SaveFormat','Array','SampleTime','log_ts');
addb(mdl,'simulink/Sinks/To Workspace','log_meas_f',[1040 560 1140 600],'VariableName','log_meas_f','SaveFormat','Array','SampleTime','log_ts');
addb(mdl,'simulink/Sinks/To Workspace','log_xg',[820 160 900 200],'VariableName','log_xg','SaveFormat','Array','SampleTime','log_ts');
addb(mdl,'simulink/Sinks/To Workspace','log_xf',[820 300 900 340],'VariableName','log_xf','SaveFormat','Array','SampleTime','log_ts');
add_line(mdl,ph(mdl,'mux_g').Outport(1),ph(mdl,'log_meas_g').Inport(1));
add_line(mdl,ph(mdl,'mux_f').Outport(1),ph(mdl,'log_meas_f').Inport(1));
add_line(mdl,ph(mdl,'xg_int').Outport(1),ph(mdl,'log_xg').Inport(1));
add_line(mdl,ph(mdl,'xf_int').Outport(1),ph(mdl,'log_xf').Inport(1));
% ---------- 模型工作区 ----------
hws = get_param(mdl,'ModelWorkspace'); hws.DataSource = 'Model File';
assignin(hws,'par_g',I.par_g); assignin(hws,'par_f',I.par_f);
assignin(hws,'xc0_g',I.xg0); assignin(hws,'xc0_f',I.xf0);
assignin(hws,'log_ts',1e-4); assignin(hws,'t_step',0.25); assignin(hws,'g_extra',I.g_extra);
set_param(mdl,'Description',sprintf(['独立 Simscape 三相物理电路对照模型（1 GFM + 1 GFL，单母线）。\n' ...
    '物理电路：受控电压源→R1/L1→Cf→R2/L2→公共母线（Cb、三相 RL 负荷）；\n' ...
    '控制器为独立 GFM_ctrl/GFL_ctrl（Park/逆 Park、VSG、Q-V、双 PI），不调用 mg_core_impl。\n' ...
    '初值由 mg_equilibrium 提供，仅用于初始化；t_step 时通过受控电流源增加 1%% 恒导纳负荷。']));
save_system(mdl,mdlfull);
out = struct('name',mdl,'file',mdlfull,'I',I);
fprintf('[independent] saved %s (%d blocks)\n',mdlfull,numel(find_system(mdl,'Type','Block')));
end

function addb(mdl,lib,name,pos,varargin)
blk=[mdl '/' name];
add_block(lib,blk,'Position',pos);
for i=1:2:numel(varargin)
    set_param(blk,varargin{i},varargin{i+1});
end
end

function h=ph(mdl,name)
h=get_param([mdl '/' name],'PortHandles');
end

function set_emchart(mdl,srcfile,oldname,newname)
src=fileread(srcfile);
code=strrep(src,['= ' oldname '('],['= ' newname '(']);
assert(~strcmp(code,src),'未能定位函数头');
rt=sfroot; ch=rt.find('-isa','Stateflow.EMChart','Path',[mdl '/' newname]);
assert(~isempty(ch),'未找到 MATLAB Function chart');
ch.Script=code;
end
