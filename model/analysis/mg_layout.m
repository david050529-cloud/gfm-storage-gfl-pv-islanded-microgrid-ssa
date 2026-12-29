function L = mg_layout(p)
%MG_LAYOUT  状态索引、标签与数值缩放（与 mg_core_impl.m 中的排列严格一致）。
L.eps_wh = p.eps_wh; L.eps_d = p.eps_d; L.eps_dc = p.eps_dc;
L.m = p.m; L.n = p.n; L.NB = p.NB; L.NL = p.NL;
L.Lg = 14 + p.eps_wh + 2*p.eps_d;
L.Lp = 10 + 2*p.eps_d + 2*p.eps_dc;
L.off_gfm = (0:p.m-1)*L.Lg;
L.off_gfl = p.m*L.Lg + (0:p.n-1)*L.Lp;
L.b0 = p.m*L.Lg + p.n*L.Lp;          % 0-based offset
L.l0 = L.b0 + 2*p.NB;
L.r0 = L.l0 + 2*p.NL;
L.c0 = L.r0 + 2*p.NB;
L.ncpl = sum(p.cpl_flag);
L.s0 = L.c0 + 2*L.ncpl;               % 最后一个 CPL 状态之后的 0 基偏移（SOC 状态起点）
if isfield(p,'soc_mode') && p.soc_mode > 0.5
    L.nsoc = p.m * double(p.soc_mode > 1.5);
else
    L.nsoc = 0;
end
L.N = L.s0 + L.nsoc;

% 相对偏移（1-based，GFM）
L.g.delta = 1; L.g.omega = 2; L.g.Pf = 3; L.g.Qf = 4;
L.g.wh = 5;
gb = 4 + p.eps_wh;
L.g.xvd = gb+1; L.g.xvq = gb+2; L.g.xid = gb+3; L.g.xiq = gb+4;
L.g.iLd = gb+5; L.g.iLq = gb+6; L.g.vcd = gb+7; L.g.vcq = gb+8;
L.g.iod = gb+9; L.g.ioq = gb+10;
L.g.xtd = gb+11; L.g.xtq = gb+12;
% GFL
L.p.delta = 1; L.p.xipll = 2; L.p.xid = 3; L.p.xiq = 4;
L.p.iLd = 5; L.p.iLq = 6; L.p.vcd = 7; L.p.vcq = 8;
L.p.iod = 9; L.p.ioq = 10;
L.p.xtd = 11; L.p.xtq = 12;
L.p.vdc = 11 + 2*p.eps_d; L.p.xidc = 12 + 2*p.eps_d;

% 标签与缩放
lab = cell(L.N,1); sc = zeros(L.N,1);
for g = 1:p.m
    o = L.off_gfm(g); nm = sprintf('GFM%d',g);
    lab{o+L.g.delta} = [nm '.delta'];   sc(o+L.g.delta) = 1e-2;
    lab{o+L.g.omega} = [nm '.omega'];   sc(o+L.g.omega) = 1;
    lab{o+L.g.Pf}    = [nm '.Pf'];      sc(o+L.g.Pf) = 1e4;
    lab{o+L.g.Qf}    = [nm '.Qf'];      sc(o+L.g.Qf) = 1e4;
    if p.eps_wh > 0.5
        lab{o+L.g.wh} = [nm '.xwh'];    sc(o+L.g.wh) = 0.1;
    end
    lab{o+L.g.xvd} = [nm '.xi_vd'];     sc(o+L.g.xvd) = 1e-1;
    lab{o+L.g.xvq} = [nm '.xi_vq'];     sc(o+L.g.xvq) = 1e-1;
    lab{o+L.g.xid} = [nm '.xi_id'];     sc(o+L.g.xid) = 1e-2;
    lab{o+L.g.xiq} = [nm '.xi_iq'];     sc(o+L.g.xiq) = 1e-2;
    lab{o+L.g.iLd} = [nm '.i_Ld'];      sc(o+L.g.iLd) = 100;
    lab{o+L.g.iLq} = [nm '.i_Lq'];      sc(o+L.g.iLq) = 100;
    lab{o+L.g.vcd} = [nm '.v_cd'];      sc(o+L.g.vcd) = 100;
    lab{o+L.g.vcq} = [nm '.v_cq'];      sc(o+L.g.vcq) = 100;
    lab{o+L.g.iod} = [nm '.i_od'];      sc(o+L.g.iod) = 100;
    lab{o+L.g.ioq} = [nm '.i_oq'];      sc(o+L.g.ioq) = 100;
    if p.eps_d > 0.5
        lab{o+L.g.xtd} = [nm '.x_td'];  sc(o+L.g.xtd) = 100;
        lab{o+L.g.xtq} = [nm '.x_tq'];  sc(o+L.g.xtq) = 100;
    end
end
for j = 1:p.n
    o = L.off_gfl(j); nm = sprintf('GFL%d',j);
    lab{o+L.p.delta} = [nm '.delta'];   sc(o+L.p.delta) = 1e-2;
    lab{o+L.p.xipll} = [nm '.xi_pll'];  sc(o+L.p.xipll) = 1;
    lab{o+L.p.xid}   = [nm '.xi_id'];   sc(o+L.p.xid) = 1e-2;
    lab{o+L.p.xiq}   = [nm '.xi_iq'];   sc(o+L.p.xiq) = 1e-2;
    lab{o+L.p.iLd}   = [nm '.i_Ld'];    sc(o+L.p.iLd) = 100;
    lab{o+L.p.iLq}   = [nm '.i_Lq'];    sc(o+L.p.iLq) = 100;
    lab{o+L.p.vcd}   = [nm '.v_cd'];    sc(o+L.p.vcd) = 100;
    lab{o+L.p.vcq}   = [nm '.v_cq'];    sc(o+L.p.vcq) = 100;
    lab{o+L.p.iod}   = [nm '.i_od'];    sc(o+L.p.iod) = 100;
    lab{o+L.p.ioq}   = [nm '.i_oq'];    sc(o+L.p.ioq) = 100;
    if p.eps_d > 0.5
        lab{o+L.p.xtd} = [nm '.x_td'];  sc(o+L.p.xtd) = 100;
        lab{o+L.p.xtq} = [nm '.x_tq'];  sc(o+L.p.xtq) = 100;
    end
    if p.eps_dc > 0.5
        lab{o+L.p.vdc} = [nm '.v_dc'];  sc(o+L.p.vdc) = 20;
        lab{o+L.p.xidc} = [nm '.xi_dc']; sc(o+L.p.xidc) = 1;
    end
end
for z = 1:p.NB
    o = L.b0 + 2*(z-1); nm = sprintf('Bus%d',z);
    lab{o+1} = [nm '.v_d'];  sc(o+1) = 100;
    lab{o+2} = [nm '.v_q'];  sc(o+2) = 100;
end
for l = 1:p.NL
    o = L.l0 + 2*(l-1); nm = sprintf('Line%d',l);
    lab{o+1} = [nm '.i_d'];  sc(o+1) = 100;
    lab{o+2} = [nm '.i_q'];  sc(o+2) = 100;
end
for z = 1:p.NB
    o = L.r0 + 2*(z-1); nm = sprintf('Load%d',z);
    lab{o+1} = [nm '.i_d'];  sc(o+1) = 100;
    lab{o+2} = [nm '.i_q'];  sc(o+2) = 100;
end
kk = 0;
for z = 1:p.NB
    if p.cpl_flag(z) > 0.5
        o = L.c0 + 2*kk; nm = sprintf('CPL%d',z);
        lab{o+1} = [nm '.i_d']; sc(o+1) = 100;
        lab{o+2} = [nm '.i_q']; sc(o+2) = 100;
        kk = kk + 1;
    end
end
for g = 1:L.nsoc
    lab{L.s0+g} = sprintf('GFM%d.SOC',g);
    sc(L.s0+g) = 1;
end
L.labels = lab;
L.scale = sc;
end
