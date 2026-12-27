function [dxg, vg] = ind_gfm_ctrl(xg, t, meas_g, par_g)
%IND_GFM_CTRL  独立物理电路对照模型的 GFM 控制器（abc 测量→dq 控制→abc 调制）。
%   与 mg_core_impl.m 无共享代码：Park/逆 Park、功率测量、VSG、Q-V 下垂、
%   电压/电流 PI 均在此独立实现；测量来自 Simscape 物理电路。
%   xg = [delta, omega, Pf, Qf, xwh, xvd, xvq, xid, xiq]
%   meas_g = [vca vcb vcc iLa iLb iLc ioa iob ioc]
%#codegen
w0=par_g(1); ws=par_g(2); V0=par_g(3); M=par_g(4); D=par_g(5); m_droop=par_g(6);
tau_wh=par_g(7); tau_P=par_g(8); tau_Q=par_g(9); n_q=par_g(10); Rv=par_g(11); Lv=par_g(12);
Kpvg=par_g(13); Kivg=par_g(14); Kpig=par_g(15); Kiig=par_g(16);
g_iff=par_g(17); g_cdec=par_g(18); g_ff=par_g(19); g_dec=par_g(20);
L1=par_g(21); Cf=par_g(23); P0=par_g(26); Q0=par_g(27); k_ad=par_g(28);

delta=xg(1); om=xg(2); Pf=xg(3); Qf=xg(4); xwh=xg(5);
xvd=xg(6); xvq=xg(7); xid=xg(8); xiq=xg(9);
th=ws*t+delta;
[vcd,vcq]=park3(meas_g(1),meas_g(2),meas_g(3),th);
[iLd,iLq]=park3(meas_g(4),meas_g(5),meas_g(6),th);
[iod,ioq]=park3(meas_g(7),meas_g(8),meas_g(9),th);

pg=1.5*(vcd*iod+vcq*ioq);
qg=1.5*(vcq*iod-vcd*ioq);
dxg=zeros(9,1);
dxg(1)=om-ws;
dxg(3)=(pg-Pf)/tau_P;
dxg(4)=(qg-Qf)/tau_Q;
dw=om-w0;
dxg(5)=(dw-xwh)/tau_wh;
dtran=dw-xwh;
dxg(2)=(P0-Pf-dw/m_droop-D*dtran)/M;
Vstar=V0+n_q*(Q0-Qf);
vcdv=Vstar-Rv*iod+om*Lv*ioq;
vcqv=-Rv*ioq-om*Lv*iod;
evd=vcdv-vcd; evq=vcqv-vcq;
dxg(6)=evd; dxg(7)=evq;
iLdref=Kpvg*evd+Kivg*xvd+g_iff*iod-g_cdec*om*Cf*vcq;
iLqref=Kpvg*evq+Kivg*xvq+g_iff*ioq+g_cdec*om*Cf*vcd;
eid=iLdref-iLd; eiq=iLqref-iLq;
dxg(8)=eid; dxg(9)=eiq;
vid=Kpig*eid+Kiig*xid+g_ff*vcd-g_dec*om*L1*iLq-k_ad*(iLd-iod);
viq=Kpig*eiq+Kiig*xiq+g_ff*vcq+g_dec*om*L1*iLd-k_ad*(iLq-ioq);
[va,vb,vc]=invpark3(vid,viq,th);
vg=[va;vb;vc];
end

function [vd,vq]=park3(va,vb,vc,th)
c1=cos(th); s1=sin(th);
c2=cos(th-2*pi/3); s2=sin(th-2*pi/3);
c3=cos(th+2*pi/3); s3=sin(th+2*pi/3);
vd=(2/3)*(va*c1+vb*c2+vc*c3);
vq=(2/3)*(-va*s1-vb*s2-vc*s3);
end

function [va,vb,vc]=invpark3(vd,vq,th)
c1=cos(th); s1=sin(th);
c2=cos(th-2*pi/3); s2=sin(th-2*pi/3);
c3=cos(th+2*pi/3); s3=sin(th+2*pi/3);
va=vd*c1-vq*s1; vb=vd*c2-vq*s2; vc=vd*c3-vq*s3;
end
