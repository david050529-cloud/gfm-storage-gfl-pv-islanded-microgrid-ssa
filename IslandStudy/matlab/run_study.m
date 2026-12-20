function run_study
% Run from the directory containing this function.
mdl='IslandPV12';
if ~isfile([mdl '.slx'])
    mg_build();
end
load_system(mdl);
set_param(mdl,'SimulationCommand','update');
fprintf('MODEL OK\n');
mg_study("steady");
fprintf('STEADY OK\n');
mg_study("step");
fprintf('STANDARD OK\n');
mg_study("step",0.004,50e-6);
fprintf('HALF OK\n');
mg_study("step",0.008,25e-6);
fprintf('ALL OK\n');
end
