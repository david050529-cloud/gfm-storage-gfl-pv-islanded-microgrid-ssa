function sc = mg_eq_scale(p)
%MG_EQ_SCALE  平衡点残差各行的典型量级（仅用于 fsolve 行缩放）。
L = mg_layout(p);
sc = zeros(L.N,1);
for g = 1:p.m
    o = L.off_gfm(g);
    sc(o+L.g.delta) = 1;
    sc(o+L.g.omega) = 10;
    sc(o+L.g.Pf)    = 1e6;
    sc(o+L.g.Qf)    = 1e6;
    if p.eps_wh > 0.5, sc(o+L.g.wh) = 100; end
    sc(o+L.g.xvd) = 1;    sc(o+L.g.xvq) = 1;
    sc(o+L.g.xid) = 10;   sc(o+L.g.xiq) = 10;
    sc(o+L.g.iLd) = 1e5;  sc(o+L.g.iLq) = 1e5;
    sc(o+L.g.vcd) = 2e6;  sc(o+L.g.vcq) = 2e6;
    sc(o+L.g.iod) = 1e5;  sc(o+L.g.ioq) = 1e5;
    if p.eps_d > 0.5
        sc(o+L.g.xtd) = 1e6; sc(o+L.g.xtq) = 1e6;
    end
end
for j = 1:p.n
    o = L.off_gfl(j);
    sc(o+L.p.delta) = 1;
    sc(o+L.p.xipll) = 10;
    sc(o+L.p.xid)   = 10;
    sc(o+L.p.xiq)   = 10;
    sc(o+L.p.iLd)   = 1e5; sc(o+L.p.iLq) = 1e5;
    sc(o+L.p.vcd)   = 2e6; sc(o+L.p.vcq) = 2e6;
    sc(o+L.p.iod)   = 1e5; sc(o+L.p.ioq) = 1e5;
    if p.eps_d > 0.5
        sc(o+L.p.xtd) = 1e6; sc(o+L.p.xtq) = 1e6;
    end
    if p.eps_dc > 0.5
        sc(o+L.p.vdc) = 1e3; sc(o+L.p.xidc) = 1;
    end
end
for z = 1:p.NB
    o = L.b0 + 2*(z-1);
    sc(o+1) = 2e6; sc(o+2) = 2e6;
end
for l = 1:p.NL
    o = L.l0 + 2*(l-1);
    sc(o+1) = 5e5; sc(o+2) = 5e5;
end
for z = 1:p.NB
    o = L.r0 + 2*(z-1);
    sc(o+1) = 1e5; sc(o+2) = 1e5;
end
kk = 0;
for z = 1:p.NB
    if p.cpl_flag(z) > 0.5
        o = L.c0 + 2*kk;
        sc(o+1) = 2e4; sc(o+2) = 2e4;
        kk = kk + 1;
    end
end
if isfield(L,'nsoc') && L.nsoc > 0
    sc(L.s0+(1:L.nsoc)) = 1;
end
end
