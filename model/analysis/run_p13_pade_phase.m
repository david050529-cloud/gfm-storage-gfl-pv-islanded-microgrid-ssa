function run_p13_pade_phase()
%RUN_P13_PADE_PHASE  一阶 Padé 延时相位误差表（问题报告 10 的轻量校核）。
here=fileparts(mfilename('fullpath')); resdir=fullfile(here,'results');
Td=150e-6; fs=[10 34.87 100 500 1000 1455.6 2000 3000 5000];
ph_exact=-2*pi*fs*Td; ph_pade=-2*atan(2*pi*fs*Td/2); err=ph_pade-ph_exact;
T=table(fs(:),ph_exact(:)*180/pi,ph_pade(:)*180/pi,err(:)*180/pi,abs(err(:)), ...
    'VariableNames',{'freq_Hz','phase_exact_deg','phase_pade1_deg','phase_err_deg','phase_err_rad'});
writetable(T,fullfile(resdir,'p13_pade_phase_error.csv')); disp(T);
end
