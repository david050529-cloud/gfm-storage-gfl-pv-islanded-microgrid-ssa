function out = build_simulink_model(kind, opts)
%BUILD_SIMULINK_MODEL  由 mg_core_impl.m 自动生成 Simulink 平均值模型 (.slx)。
%
%   out = build_simulink_model('base', struct('name','base_version2_F1','folder',...))
%
%   生成的模型结构（全部为原生 Simulink 块 + 1 个 MATLAB Function）：
%     Parameters(Constant: parvec) ─┐
%     Disturbance(From Workspace: u_ts) ─┤
%     Clock(t) ────────────────────────┼─> MicrogridRHS(x,t,par,u) ─ dx ─> Integrator ─ x
%                                        │                         └ y ─> To Workspace / Scope
%     Integrator 输出 x 回送 RHS，并记入 log_x；y 记入 log_y (Array, SampleTime=log_ts)
%
%   模型工作区保存 parvec, x0, u_ts(默认), log_ts；可用 Simulink.SimulationInput
%   setVariable(...,'Workspace',mdl) 覆盖，实现多工况/小扰动实验。
%
%   注意：RHS 代码是 mg_core_impl.m 的自动内嵌副本（常量开关固化），
%   与 F 层分析使用完全相同的方程，保证 F/E 一致。

if nargin < 1, kind = 'base'; end
if nargin < 2, opts = struct(); end

def = struct('name','', 'folder','', 'eps_wh',1, 'eps_d',0, 'eps_dc',0, ...
    'e2_mode',0, 'Vdc_e2',800, 'fc_e2',[], 'opt_z',[], 'k_ad',0, 'vset',1, ...
    'soc_mode',0, 'soc_init',[], 'k_soc',[], 'K_soc_hi',[], 'K_soc_lo',[], ...
    'soc_ref',[], 'soc_hi_mid',[], 'soc_lo_mid',[], 'delta_soc',[], ...
    'P_trans',[], 'E_eq',[], 'k_curt',[], 'f_th',[], 'eps_f',[], ...
    'log_ts',2e-4, 'fixed_step',1e-5, 'stop_time','2', 'save',true, 'quiet',false);
fn = fieldnames(def);
for i = 1:numel(fn)
    if ~isfield(opts, fn{i}), opts.(fn{i}) = def.(fn{i}); end
end
here = fileparts(mfilename('fullpath'));
if isempty(opts.folder)
    if strcmpi(kind,'base')
        opts.folder = fullfile(here,'..','base-model');
    else
        opts.folder = fullfile(here,'..','extension-model');
    end
end
if isempty(opts.name)
    if strcmpi(kind,'base')
        opts.name = sprintf('base_version2_F%d', 1 + (opts.eps_d>0));
    else
        opts.name = sprintf('extension_2gfm_3gfl_F%d', 1 + (opts.eps_d>0));
    end
end
opts.folder = char(opts.folder);
mdl = char(opts.name);
mdlfull = fullfile(opts.folder, [mdl '.slx']);
if ~isfolder(opts.folder), mkdir(opts.folder); end

% ---------- 参数、平衡点 ----------
% E2 开关模型的平衡点用平均模型（e2_mode=0）求，再在切换 RHS 中从该平均平衡点启动
p = mg_default_params(kind, 'eps_wh', opts.eps_wh, 'eps_d', opts.eps_d, 'eps_dc', opts.eps_dc, ...
    'Vdc_e2', opts.Vdc_e2, 'k_ad', opts.k_ad);
if ~isempty(opts.fc_e2), p.fc_e2 = opts.fc_e2; end
if opts.vset ~= 1, p.Vpk = opts.vset*p.Vpk; end
if ~isempty(opts.opt_z), p = mg_apply_z(p, opts.opt_z); end
% 可选 SOC 控制参数覆盖
soc_fields = {'k_soc','K_soc_hi','K_soc_lo','soc_ref','soc_hi_mid','soc_lo_mid', ...
    'delta_soc','P_trans','E_eq','k_curt','f_th','eps_f'};
for i = 1:numel(soc_fields)
    f = soc_fields{i};
    if ~isempty(opts.(f)), p.(f) = opts.(f); end
end
p.soc_mode = opts.soc_mode;
if ~isempty(opts.soc_init)
    p.soc_init = opts.soc_init(:);
    if numel(p.soc_init) ~= p.m
        error('build_simulink_model:soc_init','soc_init 长度必须等于 GFM 台数 %d', p.m);
    end
end
p.e2_mode = 0;
[x0, ws, info] = mg_equilibrium(p);
if info.exitflag < 1 || info.residual_inf > 1e-6
    error('build_simulink_model:eq','平衡点不收敛: res=%g exit=%d', info.residual_inf, info.exitflag);
end
p = info.p; p.e2_mode = opts.e2_mode;
par = mg_pack(p);
u0 = [1; 1; zeros(p.m+p.n,1)];
N = numel(x0);
if ~opts.quiet
    fprintf('[build] %s: N=%d, ws=%.6f rad/s (f=%.5f Hz), res=%.2e\n', ...
        mdl, N, ws, ws/(2*pi), info.residual_inf);
end

% ---------- 生成内嵌 RHS 代码（固化开关与维数） ----------
src = fileread(fullfile(here,'mg_core_impl.m'));
code = strrep(src, 'function [dx, y] = mg_core_impl(x, t, par, u)', ...
                   'function [dx, y] = MicrogridRHS(x, t, par, u)');
code = regexprep(code, 'eps_wh\s*=\s*par\(33\);', sprintf('eps_wh = %g;', p.eps_wh));
code = regexprep(code, 'eps_d\s*=\s*par\(34\);',  sprintf('eps_d = %g;', p.eps_d));
code = regexprep(code, 'eps_dc\s*=\s*par\(35\);', sprintf('eps_dc = %g;', p.eps_dc));
code = regexprep(code, 'soc_mode\s*=\s*par\(q\+1\);', sprintf('soc_mode = %g;', p.soc_mode));
code = strrep(code, 'm  = par(44);', sprintf('m  = %d;', p.m));
code = strrep(code, 'n  = par(45);', sprintf('n  = %d;', p.n));
code = strrep(code, 'NB = par(46);', sprintf('NB = %d;', p.NB));
code = strrep(code, 'NL = par(47);', sprintf('NL = %d;', p.NL));
assert(isempty(strfind(code,'par(44)')) && isempty(strfind(code,'par(45)')), '常量维数替换失败');
code = regexprep(code, 'cplflag\s*=\s*par\(k:k\+NB-1\);', ...
    ['cplflag = [' sprintf('%g;', p.cpl_flag(:)) ' ];']);

% ---------- 新建模型 ----------
if bdIsLoaded(mdl), close_system(mdl, 0); end
if exist(mdlfull,'file'), delete(mdlfull); end
new_system(mdl);
set_param(mdl, 'SolverType','Fixed-step', 'Solver','ode4', ...
    'FixedStep', num2str(opts.fixed_step), 'StartTime','0', 'StopTime', char(opts.stop_time), ...
    'SaveTime','on', 'ReturnWorkspaceOutputs','on', 'SaveOutput','on', 'SaveFormat','Dataset', ...
    'AlgebraicLoopSolver','TrustRegion', 'SignalLogging','off');

add_block('simulink/Sources/Constant', [mdl '/Parameters'], ...
    'Position',[40 40 170 80], 'Value','parvec', 'VectorParams1D','on', 'SampleTime','inf');
add_block('simulink/Sources/From Workspace', [mdl '/Disturbance'], ...
    'Position',[40 120 170 170], 'VariableName','u_ts', 'SampleTime','0', ...
    'Interpolate','on', 'OutputAfterFinalValue','Holding final value');
add_block('simulink/Sources/Clock', [mdl '/Clock'], ...
    'Position',[60 215 95 245]);
add_block('simulink/User-Defined Functions/MATLAB Function', [mdl '/MicrogridRHS'], ...
    'Position',[260 60 430 290]);
add_block('simulink/Continuous/Integrator', [mdl '/Integrator'], ...
    'Position',[520 70 575 120], 'InitialCondition','x0');
add_block('simulink/Sinks/To Workspace', [mdl '/log_x'], ...
    'Position',[680 65 800 115], 'VariableName','log_x', 'SaveFormat','Array', ...
    'SampleTime','log_ts', 'MaxDataPoints','inf');
add_block('simulink/Sinks/To Workspace', [mdl '/log_y'], ...
    'Position',[680 165 800 215], 'VariableName','log_y', 'SaveFormat','Array', ...
    'SampleTime','log_ts', 'MaxDataPoints','inf');
add_block('simulink/Sinks/Scope', [mdl '/Scope_y'], ...
    'Position',[680 260 740 320]);

% 写入 RHS 脚本
rt = sfroot;
ch = rt.find('-isa','Stateflow.EMChart','Path',[mdl '/MicrogridRHS']);
if isempty(ch), error('未找到 MATLAB Function chart'); end
ch.Script = code;

% 端口连线：输入 x(1), t(2), par(3), u(4)；输出 dx(1), y(2)
add_line(mdl, 'Clock/1',        'MicrogridRHS/2', 'autorouting','on');
add_line(mdl, 'Parameters/1',   'MicrogridRHS/3', 'autorouting','on');
add_line(mdl, 'Disturbance/1',  'MicrogridRHS/4', 'autorouting','on');
add_line(mdl, 'MicrogridRHS/1', 'Integrator/1',   'autorouting','on');
add_line(mdl, 'Integrator/1',   'MicrogridRHS/1', 'autorouting','on');
add_line(mdl, 'Integrator/1',   'log_x/1',        'autorouting','on');
add_line(mdl, 'MicrogridRHS/2', 'log_y/1',        'autorouting','on');
add_line(mdl, 'MicrogridRHS/2', 'Scope_y/1',      'autorouting','on');

% ---------- 模型工作区 ----------
log_ts = opts.log_ts;
u_ts = struct('time', [0; 1e6], 'signals', struct('values', [u0'; u0']));
hws = get_param(mdl, 'ModelWorkspace');
hws.DataSource = 'Model File';
assignin(hws, 'parvec', par);
assignin(hws, 'x0', x0);
assignin(hws, 'u_ts', u_ts);
assignin(hws, 'log_ts', log_ts);
assignin(hws, 'u0', u0);

% 模型说明注释
set_param(mdl, 'Description', sprintf([ ...
    '孤岛光储微电网平均值模型 v2（%s, F%s）。由 build_simulink_model.m 生成。\n' ...
    '状态维数 N=%d；GFM=%d 台，GFL=%d 台，母线=%d，线路=%d。\n' ...
    'eps_wh=%g, eps_d=%g, eps_dc=%g；ws=%.6f rad/s。\n' ...
    '模型工作区变量：parvec, x0, u_ts, log_ts, u0。\n' ...
    'soc_mode=%d；RHS 与 mg_core_impl.m 完全一致（方程见块内代码）。'], ...
    kind, char(string(1+(opts.eps_d>0)+(opts.eps_dc>0)+0)), N, p.m, p.n, p.NB, p.NL, ...
    p.eps_wh, p.eps_d, p.eps_dc, ws, p.soc_mode));

if opts.save
    save_system(mdl, mdlfull);
    if ~opts.quiet, fprintf('[build] saved %s\n', mdlfull); end
end

out = struct('name', mdl, 'file', mdlfull, 'p', p, 'par', par, 'x0', x0, ...
    'ws', ws, 'info', info, 'u0', u0, 'N', N, 'log_ts', log_ts);
end
