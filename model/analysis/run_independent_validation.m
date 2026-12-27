function T = run_independent_validation()
%RUN_INDEPENDENT_VALIDATION  独立 Simscape 物理电路对照模型（问题报告 2）。
%   1 GFM + 1 GFL，单母线；物理 R/L/C 电路 + 独立 abc/dq 控制器，不调用 mg_core_impl 积分。
%   t_step=0.25 s 时通过受控电流源增加 1% 恒导纳负荷，Prony 辨识 34.87 Hz GFM 内环模。
here = fileparts(mfilename('fullpath')); resdir = fullfile(here,'results'); figdir = fullfile(here,'figures');
mdl = 'independent_1gfm_1gfl_simscape';
if ~isfile(fullfile(here,'..','base-model',[mdl '.slx']))
    outb = build_independent_simscape(); %#ok<NASGU>
end
if ~bdIsLoaded(mdl), load_system(fullfile(here,'..','base-model',[mdl '.slx'])); end
in = Simulink.SimulationInput(mdl);
in = in.setModelParameter('StopTime','0.45');
fprintf('[independent] running Simscape model...\n');
tic; out = sim(in); ts = toc;
xg = squeeze(out.log_xg); xf = squeeze(out.log_xf); mg = out.log_meas_g; mf = out.log_meas_f;
log_ts = 1e-4; t = (0:size(xg,2)-1)*log_ts;
f = xg(2,:)'/(2*pi);
f0 = mean(f(t<0.24)); y = f - f0; Fs = 1/log_ts;
[b,a] = butter(4,[12 100]/(Fs/2)); yf = filtfilt(b,a,y);
% Prony 辨识（与 E1a 相同的频带限制 + 16 阶线性预测）
i0 = find(t>=0.27,1); i1 = find(t<=0.44,1,'last');
xx = yf(i0:10:i1); Ts = 1e-3; xx = detrend(xx(:)).'; xx = xx/max(abs(xx));
[nb,den] = prony_any(xx,16,16); pc = log(roots(den))/Ts;
cand = pc(imag(pc)>0 & abs(imag(pc))/(2*pi)>20 & abs(imag(pc))/(2*pi)<55);
[~,q] = min(abs(abs(imag(cand))/(2*pi)-34.87)); ph = cand(q);
fi = abs(imag(ph))/(2*pi); zi = -real(ph)/abs(ph); si = real(ph);
% 与全阶解析特征值比较
p = mg_default_params('base'); rr = mg_probe(p,false,0); R = rr.R; y0 = rr.y0;
ix = find(~R.isgauge & R.freq>30 & R.freq<45); [~,jj] = min(abs(R.freq(ix)-34.871)); ii = ix(jj);
fe = R.freq(ii); ze = R.zeta(ii); se = real(R.lam(ii));
% 稳态物理量比较
Vpeak_phys = sqrt(2)*sqrt(mean(mf(t<0.24,1:3).^2,'all')); Pg_phys = mean(xg(3,t<0.24)); Qg_phys = mean(xg(4,t<0.24));
Pg_core = y0(1); Qg_core = y0(2); Vpeak_core = y0(7);
T = table(fi,zi,si,fe,ze,se,abs(fi-fe)/fe,abs(zi-ze), ...
    f0, Vpeak_phys, Vpeak_core, Pg_phys, Pg_core, Qg_phys, Qg_core, ...
    min(f(t>0.25))-f0, ts, ...
    'VariableNames',{'f_ident_Hz','zeta_ident','sigma_ident','f_eig_Hz','zeta_eig','sigma_eig', ...
    'freq_rel_err','zeta_abs_err','f_stationary_Hz','Vbus_peak_phys','Vbus_peak_core', ...
    'Pg_phys','Pg_core','Qg_phys','Qg_core','freq_drop_step_Hz','sim_wall_s'});
writetable(T, fullfile(resdir,'p9_independent_validation.csv'));
disp(T);
fprintf('[independent] f=%.3f/%.3f Hz, z=%.4f/%.4f, sigma=%.2f/%.2f; f0=%.6f/%.6f Hz, Vbus=%.2f/%.2f V, Pg=%.0f/%.0f W\n', ...
    fi,fe,zi,ze,si,se,f0,y0(3)/(2*pi),Vpeak_phys,Vpeak_core,Pg_phys,Pg_core);
save(fullfile(resdir,'p9_independent_validation_data.mat'),'t','f','f0','out','fi','zi','si','fe','ze','se','-v7.3');
fig = figure('Visible','off','Color','w','Position',[80 60 1000 560]);
ax = axes; plot(ax,t,(f-f0)*1e3,'-','LineWidth',1.2); hold(ax,'on');
xline(ax,0.25,'--k'); grid(ax,'on'); xlim(ax,[0 0.45]);
xlabel(ax,'t / s'); ylabel(ax,'f_{GFM}-f_0 / mHz');
title(ax,sprintf('独立 Simscape 物理电路：1%% 负荷阶跃  辨识 f=%.2f Hz, \\zeta=%.3f | 解析 f=%.2f Hz, \\zeta=%.3f',fi,zi,fe,ze));
set(ax,'FontName','Microsoft YaHei','FontSize',9); exportgraphics(fig,fullfile(figdir,'fig_p9_independent_freq.png'),'Resolution',180); close(fig);
end

function [b,a] = prony_any(x,p,q)
% 优先调用 Signal Processing Toolbox 的 prony；若不可用则调用本地实现（与旧脚本一致）
try
    [b,a] = prony(x,p,q);
catch
    [b,a] = prony_local(x,p,q);
end
end

function [b,a] = prony_local(x,p,q)
x=x(:); N=numel(x); L=N-1;
H=zeros(N-p,p+1);
for i=1:N-p
    H(i,:)=x(p+i:-1:i).';
end
[~,~,V]=svd(H,0); h=H*V(:,end);
a=zeros(p+1,1); a(1)=1; a(2:end)=-h;
b=zeros(q+1,1); b(1)=x(1);
end
