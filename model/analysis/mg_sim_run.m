function S = mg_sim_run(mdl, p, x0, u_ts, stop_time, log_ts)
%MG_SIM_RUN  运行生成的 Simulink 平均值模型并整理日志。
%   S = mg_sim_run(mdl, p, x0, u_ts, stop_time, log_ts)
%   mdl 为模型名（已加载或可被加载），p/x0 为工况参数与平衡点，
%   u_ts 为 From Workspace 输入 (timeseries 或 struct)，stop_time 秒，
%   log_ts 采样周期（需与模型 To Workspace SampleTime=model workspace log_ts 一致）。
if nargin < 6 || isempty(log_ts), log_ts = 2e-4; end
if nargin < 5 || isempty(stop_time), stop_time = 1.2; end
if ~bdIsLoaded(mdl)
    here = fileparts(mfilename('fullpath'));
    addpath(fullfile(here,'..','base-model'), fullfile(here,'..','extension-model'));
    load_system(mdl);
end
par = mg_pack(p);
in = Simulink.SimulationInput(mdl);
in = in.setModelParameter('StopTime', num2str(stop_time), 'SaveTime','on');
in = in.setVariable('parvec', par, 'Workspace', mdl);
in = in.setVariable('x0', x0, 'Workspace', mdl);
in = in.setVariable('u_ts', u_ts, 'Workspace', mdl);
in = in.setVariable('log_ts', log_ts, 'Workspace', mdl);
out = sim(in);
X = squeeze(out.log_x);
Y = squeeze(out.log_y);
if size(X,1) ~= numel(x0), X = X.'; end
if size(X,1) ~= numel(x0), X = reshape(out.log_x, numel(x0), []); end
if size(Y,1) ~= numel(out.log_y)/size(Y,2) && size(Y,1) > size(Y,2)
    % 一般为 [ny,1,Nt] -> squeeze 后 [ny,Nt]；若被压成 [Nt,ny] 则转置
end
% 判断 ny 用模型默认输出维数：优先按第一维较小者作为通道维
ny = size(Y,1);
S = struct('X',X,'Y',Y,'t',(0:size(Y,2)-1)*log_ts, 'out', out);
end
