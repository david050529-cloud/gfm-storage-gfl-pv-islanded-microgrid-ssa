function [dxf, vf] = ind_gfl_ctrl(xf, t, meas_f, par_f)
%IND_GFL_CTRL  独立物理电路对照模型的 GFL 控制器（abc 测量→dq 控制→abc 调制）。
%   xf = [delta_p, xi_pll, xi_id, xi_iq]
%   meas_f = [vba vbb vbc, vca vcb vcc, iLa iLb iLc, ioa iob ioc]
%   par_f = [w0,ws,V0,Kppll,Kipll,Kpip,Kiip,g_ffp,g_decp,L1,R1,Cf,L2,R2,Pp,Qp,pv_mode,i_ref_d,i_ref_q,k_ad]
%#codegen
w0=par_f(1); ws=par_f(2); V0=par_f(3); Kppll=par_f(4); Kipll=par_f(5);
Kpip=par_f(6); Kiip=par_f(7); g_ffp=par_f(8); g_decp=par_f(9);
L1=par_f(10); Cf=par_f(12); Pp=par_f(15); Qp=par_f(16); pv_mode=par_f(17);
i_ref_d=par_f(18); i_ref_q=par_f(19); k_ad=par_f(20);
delta=xf(1); xipll=xf(2); xid=xf(3); xiq=xf(4);
th=ws*t+delta;
[vpd,vpq]=park3(meas_f(1),meas_f(2),meas_f(3),th);
[vcd,vcq]=park3(meas_f(4),meas_f(5),meas_f(6),th);
[iLd,iLq]=park3(meas_f(7),meas_f(8),meas_f(9),th);
[iod,ioq]=park3(meas_f(10),meas_f(11),meas_f(12),th);
dxf=zeros(4,1);
dxf(2)=vpq;
wpl=w0+Kppll*vpq+Kipll*xipll;
dxf(1)=wpl-ws;
if pv_mode>0.5
    vpd_safe=max(vpd,0.25*V0);
    iLdref=(2/3)*Pp/vpd_safe;
    iLqref=-(2/3)*Qp/vpd_safe;
else
    iLdref=i_ref_d; iLqref=i_ref_q;
end
eid=iLdref-iLd; eiq=iLqref-iLq;
dxf(3)=eid; dxf(4)=eiq;
vid=Kpip*eid+Kiip*xid+g_ffp*vcd-g_decp*wpl*L1*iLq-k_ad*(iLd-iod);
viq=Kpip*eiq+Kiip*xiq+g_ffp*vcq+g_decp*wpl*L1*iLd-k_ad*(iLq-ioq);
[va,vb,vc]=invpark3(vid,viq,th);
vf=[va;vb;vc];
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
