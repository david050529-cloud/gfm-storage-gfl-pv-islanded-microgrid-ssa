function out = build_stage5_model(p, x0, u_ts, log_ts, stop_time, u0)
%BUILD_STAGE5_MODEL  Copy stage-4 SLX and embed the stage-5 RHS.
here = fileparts(mfilename('fullpath'));
parent = fileparts(fileparts(here));
src = fullfile(parent, 'staged_simulation', 'stage4_extension_soc', 'models', 's4_extension_soc.slx');
dst = fullfile(here, 'models', 's5_grid_interface_soc.slx');
mdl = 's5_grid_interface_soc';
if bdIsLoaded(mdl), close_system(mdl, 0); end
copyfile(src, dst);
load_system(dst);
rt = sfroot;
ch = rt.find('-isa', 'Stateflow.EMChart', 'Path', [mdl '/MicrogridRHS']);
if isempty(ch), error('build_stage5_model:chart', 'MicrogridRHS chart not found.'); end
srcCode = fileread(fullfile(here, 'mg_core_stage5.m'));
code = strrep(srcCode, 'function [dx, y] = mg_core_stage5(x, t, par, u)', ...
    'function [dx, y] = MicrogridRHS(x, t, par, u)');
code = regexprep(code, 'eps_wh\s*=\s*par\(33\);', 'eps_wh = 1;');
code = regexprep(code, 'eps_d\s*=\s*par\(34\);',  'eps_d = 0;');
code = regexprep(code, 'eps_dc\s*=\s*par\(35\);', 'eps_dc = 0;');
code = regexprep(code, 'soc_mode\s*=\s*par\(q\+1\);', 'soc_mode = 2;');
code = strrep(code, 'm  = par(44);', 'm  = 2;');
code = strrep(code, 'n  = par(45);', 'n  = 3;');
code = strrep(code, 'NB = par(46);', 'NB = 3;');
code = strrep(code, 'NL = par(47);', 'NL = 2;');
code = regexprep(code, 'cplflag\s*=\s*par\(k:k\+NB-1\);', 'cplflag = [0; 0; 0];');
ch.Script = code;
hws = get_param(mdl, 'ModelWorkspace');
hws.DataSource = 'Model File';
assignin(hws, 'parvec', stage5_pack(p));
assignin(hws, 'x0', x0);
assignin(hws, 'u_ts', u_ts);
assignin(hws, 'log_ts', log_ts);
assignin(hws, 'u0', u0);
set_param(mdl, 'StopTime', num2str(stop_time));
set_param(mdl, 'Description', ...
    'Stage 5: extension model with SOC control, public-grid Thevenin branch, STS and pre-synchronization.');
save_system(mdl);
out = struct('model', mdl, 'file', dst, 'p', p, 'x0', x0, 'parvec', stage5_pack(p));
fprintf('[stage5] model saved: %s\n', dst);
end
