function p = mg_apply_z(p, z)
%MG_APPLY_Z  将优化对数倍率 z 作用到参数 p（以其当前 M,D,tau,Rv,Lv,Kp,Ki,Kpvg,Kpig 为基准）。
th0 = [p.M, p.D, p.tau_wh, p.Rv, p.Lv, p.Kp_pll, p.Ki_pll, p.Kpvg, p.Kpig];
th = th0 .* exp(z(:).');
p.M=th(1); p.D=th(2); p.tau_wh=th(3); p.Rv=th(4); p.Lv=th(5);
p.Kp_pll=th(6); p.Ki_pll=th(7); p.Kpvg=th(8); p.Kpig=th(9);
end
