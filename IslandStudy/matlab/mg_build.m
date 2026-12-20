function mdl=mg_build()
% Create only. Does not run sim or overwrite an existing model.
mdl='IslandPV12';
root=fileparts(mfilename('fullpath'));
target=fullfile(root,[mdl '.slx']);
assert(~bdIsLoaded(mdl) && ~isfile(target) && isempty(which([mdl '.slx'])), ...
    'Model already exists or is loaded. Use the existing file or close and rename it first.');
load_system('simulink');
new_system(mdl);
ws=get_param(mdl,'ModelWorkspace');
assignin(ws,'Ppv',.40); assignin(ws,'D',12);
assignin(ws,'dP',0); assignin(ws,'Ts',50e-6);
assignin(ws,'x0',mg_init(.4));
set_param(mdl,'SolverType','Variable-step','Solver','ode15s', ...
    'StartTime','0','StopTime','9','MaxStep','50e-6', ...
    'RelTol','1e-9','AbsTol','1e-11','ReturnWorkspaceOutputs','on', ...
    'SaveOutput','off','SaveTime','off','AlgebraicLoopMsg','error');
blk(mdl,'Signal Routing/Mux','Pack',[510 40 518 680],'Inputs','[2 2 2 2 2 2 1 1 1]');
blk(mdl,'Signal Routing/Goto','Feedback',[600 345 705 375], ...
    'GotoTag','MG_U','TagVisibility','local');
wire(mdl,'Pack/1','Feedback/1');
names={'GFM','RL_branch','PCC','PQ_load','PLL','PV_current'};
for k=1:6
    y=75+71*(k-1); name=names{k}; tag=['Read' num2str(k)];
    blk(mdl,'Signal Routing/From',tag,[38 y-13 138 y+13],'GotoTag','MG_U');
    sub=[mdl '/' name];
    add_block('built-in/Subsystem',sub,'Position',[205 y-24 415 y+24]);
    add_block('built-in/Inport',[sub '/u'],'Position',[25 78 55 92], ...
        'PortDimensions','15');
    fun(sub,'Rate',[100 53 225 117],sprintf('mg_pair(%d,u)',k));
    blk(sub,'Math Operations/Reshape','Vector',[260 65 324 105], ...
        'OutputDimensionality','1-D array');
    blk(sub,'Continuous/Integrator','State',[380 63 428 107], ...
        'InitialCondition',sprintf('x0(%d:%d)',2*k-1,2*k));
    add_block('built-in/Outport',[sub '/pair'],'Position',[495 78 525 92]);
    wire(sub,'u/1','Rate/1'); wire(sub,'Rate/1','Vector/1');
    wire(sub,'Vector/1','State/1'); wire(sub,'State/1','pair/1');
    wire(mdl,[tag '/1'],[name '/1']);
    wire(mdl,[name '/1'],sprintf('Pack/%d',k));
end
blk(mdl,'Sources/Constant','PV_ref',[290 480 407 520],'Value','Ppv');
blk(mdl,'Sources/Constant','Damping',[290 550 407 590],'Value','D');
blk(mdl,'Sources/Step','Load_ref',[290 620 407 660], ...
    'Time','1','Before','0.8','After','0.8+dP','SampleTime','0');
wire(mdl,'PV_ref/1','Pack/7'); wire(mdl,'Damping/1','Pack/8');
wire(mdl,'Load_ref/1','Pack/9');
blk(mdl,'Signal Routing/From','MonitorInput',[35 752 130 778],'GotoTag','MG_U');
blk(mdl,'Discrete/Zero-Order Hold','Sample',[170 745 245 785],'SampleTime','Ts');
fun(mdl,'Observe',[285 733 400 797],'mg_observe(u)');
blk(mdl,'Math Operations/Reshape','Channels',[445 745 510 785], ...
    'OutputDimensionality','1-D array');
blk(mdl,'Sinks/To Workspace','Log',[585 745 710 785], ...
    'VariableName','mgLog','SaveFormat','Timeseries','MaxDataPoints','inf','Decimation','1');
blk(mdl,'Signal Routing/Demux','Split',[595 825 600 895],'Outputs','[3 8]');
blk(mdl,'Sinks/Scope','Frequency_Hz',[675 816 740 864]);
blk(mdl,'Sinks/Terminator','OtherChannels',[692 870 712 890]);
wire(mdl,'MonitorInput/1','Sample/1'); wire(mdl,'Sample/1','Observe/1');
blk(mdl,'Sinks/To Workspace','States',[158 848 258 884], ...
    'VariableName','stateLog','SaveFormat','Timeseries','MaxDataPoints','inf','Decimation','1');
wire(mdl,'Sample/1','States/1');
wire(mdl,'Observe/1','Channels/1'); wire(mdl,'Channels/1','Log/1');
wire(mdl,'Channels/1','Split/1'); wire(mdl,'Split/1','Frequency_Hz/1');
wire(mdl,'Split/2','OtherChannels/1');
save_system(mdl,target);
fprintf('Created %s. Update diagram before running.\n',target);
end

function blk(sys,src,name,pos,varargin)
add_block(['simulink/' src],[sys '/' name],'Position',pos,varargin{:});
end

function fun(sys,name,pos,expr)
blk(sys,'User-Defined Functions/MATLAB Function',name,pos);
cfg=get_param([sys '/' name],'MATLABFunctionConfiguration');
cfg.FunctionScript=sprintf('function y=fcn(u)\n%%#codegen\ny=%s;\nend\n',expr);
end

function wire(sys,a,b)
add_line(sys,a,b,'autorouting','on');
end
