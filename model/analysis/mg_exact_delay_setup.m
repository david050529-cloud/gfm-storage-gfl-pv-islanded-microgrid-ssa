function S = mg_exact_delay_setup(p)
%MG_EXACT_DELAY_SETUP  为精确纯延时 GNC 提取无延时状态空间与调制通道。
%   在无延时模型 A0 上，延时仅作用在“调制指令 vid_cmd/viq_cmd -> LCL 电感电压”
%   通道：A_delay(s) = A0 + B_D*(exp(-s*Td)-1)*C_cmd。
%   于是闭环特征方程等价于 det(I - Ld(s))=0，Ld=(exp(-s*Td)-1)*G(s),
%   G(s)=C_cmd*(sI-A0)^{-1}*B_D。
p0 = p; p0.eps_d = 0; p0.e2_mode = 0;
[x0,ws,info] = mg_equilibrium(p0);
p0 = info.p;
u0 = [1;1;zeros(p0.m+p0.n,1)];
A0 = mg_jacobian(p0,x0,u0,'cs');
L = mg_layout(p0); N = L.N; D = p0.m + p0.n;
B = zeros(N,2*D); C = zeros(2*D,N);
h = 1e-30;
for dev = 1:D
    if dev <= p0.m
        g = dev; off = L.off_gfm(g);
        iLd = off + L.g.iLd; iLq = off + L.g.iLq;
        cmd = cmd_gfm(x0,g,p0,L);
    else
        j = dev - p0.m; off = L.off_gfl(j);
        iLd = off + L.p.iLd; iLq = off + L.p.iLq;
        cmd = cmd_gfl(x0,j,p0,L);
    end
    B(iLd,2*dev-1) = 1/p0.L1;
    B(iLq,2*dev)   = 1/p0.L1;
    for k = 1:N
        xp = complex(x0,0); xp(k) = xp(k) + 1i*h;
        if dev <= p0.m
            cmdp = cmd_gfm(xp,dev,p0,L);
        else
            cmdp = cmd_gfl(xp,dev-p0.m,p0,L);
        end
        C(2*dev-1,k) = imag(cmdp(1))/h;
        C(2*dev,k)   = imag(cmdp(2))/h;
    end
end
S = struct('p',p0,'x0',x0,'ws',ws,'A0',A0,'B',B,'C',C,'L',L,'N',N,'D',D);
S.is_stable_open = all(real(eig(A0)) < 1e-7);
end

function cmd = cmd_gfm(x,g,p,L)
off = L.off_gfm(g); ib = p.bus_gfm(g); vb = L.b0 + 2*(ib-1);
delta=x(off+L.g.delta); om=x(off+L.g.omega); Qf=x(off+L.g.Qf);
xvd=x(off+L.g.xvd); xvq=x(off+L.g.xvq); xid=x(off+L.g.xid); xiq=x(off+L.g.xiq);
iLd=x(off+L.g.iLd); iLq=x(off+L.g.iLq); vcd=x(off+L.g.vcd); vcq=x(off+L.g.vcq);
iod=x(off+L.g.iod); ioq=x(off+L.g.ioq);
% Q-V 下垂与虚拟阻抗
Vstar = p.Vpk + p.n_q*(p.Q0(g) - Qf);
vcdv = Vstar - p.Rv*iod + om*p.Lv*ioq;
vcqv = -p.Rv*ioq - om*p.Lv*iod;
evd = vcdv - vcd; evq = vcqv - vcq;
iLdref = p.Kpvg*evd + p.Kivg*xvd + p.gamma_iff*iod - p.gamma_cdec*om*p.Cf*vcq;
iLqref = p.Kpvg*evq + p.Kivg*xvq + p.gamma_iff*ioq + p.gamma_cdec*om*p.Cf*vcd;
eid = iLdref - iLd; eiq = iLqref - iLq;
vid = p.Kpig*eid + p.Kiig*xid + p.gamma_ff*vcd - p.gamma_dec*om*p.L1*iLq;
viq = p.Kpig*eiq + p.Kiig*xiq + p.gamma_ff*vcq + p.gamma_dec*om*p.L1*iLd;
if p.k_ad ~= 0
    vid = vid - p.k_ad*(iLd - iod);
    viq = viq - p.k_ad*(iLq - ioq);
end
cmd = [vid; viq];
end

function cmd = cmd_gfl(x,j,p,L)
off = L.off_gfl(j); ib = p.bus_gfl(j); vb = L.b0 + 2*(ib-1);
delta=x(off+L.p.delta); xipll=x(off+L.p.xipll);
xid=x(off+L.p.xid); xiq=x(off+L.p.xiq);
iLd=x(off+L.p.iLd); iLq=x(off+L.p.iLq); vcd=x(off+L.p.vcd); vcq=x(off+L.p.vcq);
iod=x(off+L.p.iod); ioq=x(off+L.p.ioq);
vbd=x(vb+1); vbq=x(vb+2);
c=cos(delta); s=sin(delta);
vpd = c*vbd + s*vbq; vpq = -s*vbd + c*vbq;
wpl = p.w0 + p.Kp_pll*vpq + p.Ki_pll*xipll;
% 无 SOC 时 Ppv_eff 为常数；vpd 在平衡点邻域为正，max 不激活
vpd_safe = vpd;
Ppv_eff = p.Pp(j);
iLdref = (2/3)*Ppv_eff/vpd_safe;
iLqref = -(2/3)*p.Qp(j)/vpd_safe;
eid = iLdref - iLd; eiq = iLqref - iLq;
vid = p.Kpip*eid + p.Kiip*xid + p.gamma_ffp*vcd - p.gamma_decp*wpl*p.L1*iLq;
viq = p.Kpip*eiq + p.Kiip*xiq + p.gamma_ffp*vcq + p.gamma_decp*wpl*p.L1*iLd;
if p.k_ad ~= 0
    vid = vid - p.k_ad*(iLd - iod);
    viq = viq - p.k_ad*(iLq - ioq);
end
cmd = [vid; viq];
end
