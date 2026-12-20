function z=mg_observe(u)
%#codegen
% Read-only measurement. Only real doubles cross the Simulink ports.
dv=mg_pair(3,u);
vd=u(5); vq=u(6); V2=vd^2+vq^2;
cs=cos(u(9)); sn=sin(u(9));
pd=cs*u(11)-sn*u(12); pq=sn*u(11)+cs*u(12);
er=(vq*cs-vd*sn)/sqrt(V2);
fg=50*(1+u(1));
f=fg+(vd*dv(2)-vq*dv(1))/(2*pi*V2);
fp=50+(2*.707*2*pi*12*er+u(10))/(2*pi);
IB=1e5/(sqrt(3)*400);
z=[f;fg;fp;400*sqrt(V2);IB*hypot(u(3),u(4));IB*hypot(pd,pq); ...
   102*u(3);100*(vd*pd+vq*pq);100*(vd*u(7)+vq*u(8)); ...
   100*(vq*u(7)-vd*u(8));er];
end
