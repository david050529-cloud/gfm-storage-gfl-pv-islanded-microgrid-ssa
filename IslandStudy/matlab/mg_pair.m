function y=mg_pair(k,u)
%#codegen
% u = [12 states; Ppv; D; PL]. All electrical quantities in pu.
s=u(1); a=u(2); gd=u(3); gq=u(4); vd=u(5); vq=u(6);
ld=u(7); lq=u(8); delta=u(9); xi=u(10); id=u(11); iq=u(12);
p=u(13); D=u(14); PL=u(15);
w=2*pi*50; om=w*(1+s); wn=2*pi*12;
cs=cos(delta); sn=sin(delta); V2=vd^2+vq^2; V=sqrt(V2);
% No voltage clamp. Stop outside the intended local operating region.
assert(V>0.5);
switch k
    case 1  % GFM frequency and secondary power
        y=[(.40+a-1.02*gd-D*s)/4; -64*s];
    case 2  % R-L branch
        y=[w/.08*(1.02-vd-.02*gd)+om*gq; ...
           w/.08*(-vq-.02*gq)-om*gd];
    case 3  % PCC capacitor, PV current rotated into the GFM frame
        y=[w/.04*(gd+cs*id-sn*iq-ld)+om*vq; ...
           w/.04*(gq+sn*id+cs*iq-lq)-om*vd];
    case 4  % finite-response constant-PQ load
        y=[((PL*vd+.2*vq)/V2-ld)/.005; ...
           ((PL*vq-.2*vd)/V2-lq)/.005];
    case 5  % SRF-PLL relative to GFM
        er=(vq*cs-vd*sn)/V;
        y=[2*.707*wn*er+xi-w*s; wn^2*er];
    case 6  % PV current in the PLL frame
        y=[(p/V-id)/.002; -iq/.002];
    otherwise
        y=zeros(2,1);
        assert(false);
end
end
