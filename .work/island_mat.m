function island_mat(doStep,dp,dt)
arguments
    doStep (1,1) logical = false
    dp (1,1) double {mustBeMember(dp,[0.004 0.008])} = 0.008
    dt (1,1) double {mustBeMember(dt,[25e-6 50e-6])} = 50e-6
end
root = fullfile(fileparts(mfilename('fullpath')),'mat_out');
if ~isfolder(root), mkdir(root); end
c.R=.02; c.X=.08; c.B=.04; c.E=1.02; c.W=2*pi*50;
c.PL=.8; c.QL=.2; c.H=2; c.KI=64; c.P0=.4;
c.Kp=2*.707*2*pi*12; c.Kl=(2*pi*12)^2;
c.Ti=.002; c.TL=.005; c.IB=1e5/(sqrt(3)*400);
tags=["L","M","H","M-","M+"];
pvRef=[.16 .40 .64 .40 .40]; damp=[12 12 12 8 16];
points=cell(6,8); modes=cell(61,5);
points(1,:)={'id','D','PV_kW','PCC_g_kW','emf_kW','loss_kW','U_LL_V','alpha'};
modes(1,:)={'id','sigma','omega','f_Hz','zeta'};
fig=figure('Visible','off','Position',[80 80 920 720]);
tl=tiledlayout(fig,3,1);
for k=1:5
    id=tags(k); p=pvRef(k); D=damp(k);
    x=operatingPoint(p,c);
    g=x(3)+1j*x(4); v=x(5)+1j*x(6);
    ip=(x(11)+1j*x(12))*exp(1j*x(9));
    src=c.E*conj(g); pv=v*conj(ip);
    err=src+pv+1j*c.B*abs(v)^2-(c.R+1j*c.X)*abs(g)^2-(c.PL+1j*c.QL);
    fun=@(y) rhs(y,p,D,c.PL,c);
    assert(norm(fun(x),inf)<1e-8 && abs(err)<1e-10);
    assert(abs(v)>.95 && abs(v)<1.05 && max(abs([g ip src pv]))<1);
    h=1e-5; A=zeros(12);
    for n=1:12
        e=zeros(12,1); e(n)=h;
        A(:,n)=(fun(x+e)-fun(x-e))/(2*h);
    end
    ev=eig(A);
    writematrix(A,fullfile(root,"A_"+id+".csv"));
    points(k+1,:)={id,D,100*real(pv),100*real(v*conj(g)), ...
        100*real(src),100*c.R*abs(g)^2,400*abs(v),max(real(ev))};
    for n=1:12
        z=ev(n); zeta=NaN;
        if abs(imag(z))>1e-8, zeta=-real(z)/abs(z); end
        modes(1+12*(k-1)+n,:)={id,real(z),imag(z),abs(imag(z))/(2*pi),zeta};
    end
    if k<=3
        ts=(0:1999)'*1e-4;
        rot=exp(1j*(c.W*ts+[0 -2*pi/3 2*pi/3]));
        il=x(7)+1j*x(8);
        abc=sqrt(2)*real([400/sqrt(3)*v*rot c.IB*g*rot c.IB*ip*rot c.IB*il*rot]);
        assert(max(abs(sum(abc(:,1:3).*abc(:,10:12),2)-80000))<1e-5);
        writematrix([ts abc],fullfile(root,"steady_"+id+".csv"));
        ax=nexttile(tl);
        plot(ax,1000*ts(1:401),abc(1:401,[4 7 10]));
        ylabel(ax,id+" (A)"); xlabel(ax,'Time (ms)');
        if k==1, legend(ax,'GFM','PV','Load'); end
    end
end
exportgraphics(fig,fullfile(root,'steady.png'),'Resolution',180);
close(fig);
writecell(points,fullfile(root,'points.csv'));
writecell(modes,fullfile(root,'modes.csv'));
if ~doStep, return; end
out=fullfile(root,sprintf('%dW_%dus',round(dp*1e5),round(dt*1e6)));
if ~isfolder(out), mkdir(out); end
opt=odeset('MaxStep',dt,'RelTol',1e-9,'AbsTol',1e-11);
t=(0:round(9/dt))'*dt; j0=round(1/dt)+1;
fitRows=cell(4,5); fitRows(1,:)={'id','sigma','f_Hz','zeta','RMSE_Hz'};
fig=figure('Visible','off','Position',[80 80 920 600]);
tl=tiledlayout(fig,2,1); ax1=nexttile(tl); ax2=nexttile(tl);
hold(ax1,'on'); hold(ax2,'on');
names={'t_s','PCC_Hz','GFM_Hz','PLL_Hz','U_LL_V','Ig_A','Ipv_A', ...
       'Pemf_kW','Ppv_kW','Pload_kW','Qload_kvar','PLL_error'};
sel=[4 2 5];
for m=1:3
    k=sel(m); id=tags(k); p=pvRef(k); D=damp(k); x=operatingPoint(p,c);
    [tp,Y]=ode15s(@(~,y) rhs(y,p,D,c.PL+dp,c),t(j0:end),x,opt);
    assert(numel(tp)==numel(t)-j0+1 && abs(tp(end)-9)<1e-10);
    Z=[repmat(x.',j0-1,1); Y];
    g=Z(:,3)+1j*Z(:,4); v=Z(:,5)+1j*Z(:,6); il=Z(:,7)+1j*Z(:,8);
    ip=(Z(:,11)+1j*Z(:,12)).*exp(1j*Z(:,9));
    fg=50*(1+Z(:,1));
    dv=c.W/c.B*(g+ip-il)-1j*2*pi*fg.*v;
    f=fg+imag(dv./v)/(2*pi);
    er=imag(v.*exp(-1j*Z(:,9)))./abs(v);
    fp=50+(c.Kp*er+Z(:,10))/(2*pi);
    assert(max(abs([g;ip]))<1 && min(abs(v))>.95 && max(abs(v))<1.05);
    data=[t f fg fp 400*abs(v) c.IB*abs(g) c.IB*abs(ip) ...
        100*c.E*real(g) 100*real(v.*conj(ip)) 100*real(v.*conj(il)) ...
        100*imag(v.*conj(il)) er];
    writetable(array2table(data,'VariableNames',names),fullfile(out,"step_"+id+".csv"));
    ix=(1+round(1.25/dt)):round(.001/dt):(1+round(5/dt));
    u=t(ix)-1; y=f(ix)-50;
    options=optimset('TolX',1e-8,'TolFun',1e-16,'MaxIter',1500, ...
                     'MaxFunEvals',3000,'Display','off');
    [z,val,flag]=fminsearch(@(b) loss(b,u,y),[-1.5 3.7],options);
    assert(flag>0 && val<1e6);
    fitRows(m+1,:)={id,z(1),z(2)/(2*pi),-z(1)/norm(z),sqrt(val)};
    a=t>=.995 & t<=1.1; b=t>=1.2 & t<=7;
    plot(ax1,t(a),1e3*(f(a)-50),'DisplayName',id);
    plot(ax2,t(b),1e3*(f(b)-50),'DisplayName',id);
end
for ax=[ax1 ax2]
    xlabel(ax,'Time (s)'); ylabel(ax,'PCC deviation (mHz)'); legend(ax,'show');
end
writecell(fitRows,fullfile(out,'fit.csv'));
exportgraphics(fig,fullfile(out,'step.png'),'Resolution',180);
close(fig);
end

function x=operatingPoint(p,c)
emf=@(u) u+(c.R+1j*c.X)*((c.PL-p-1j*c.QL)/u+1j*c.B*u);
U=fzero(@(u) abs(emf(u))-c.E,[.85 1.15],optimset('TolX',1e-14));
delta=-angle(emf(U)); v=U*exp(1j*delta);
g=(c.E-v)/(c.R+1j*c.X); il=(c.PL-1j*c.QL)/conj(v);
x=[0;c.E*real(g)-c.P0;real(g);imag(g);real(v);imag(v); ...
   real(il);imag(il);delta;0;p/U;0];
end

function dx=rhs(x,p,D,PL,c)
s=x(1); g=x(3)+1j*x(4); v=x(5)+1j*x(6);
il=x(7)+1j*x(8); delta=x(9); i=x(11)+1j*x(12);
om=c.W*(1+s); er=imag(v*exp(-1j*delta))/abs(v);
ds=(c.P0+x(2)-c.E*real(g)-D*s)/(2*c.H);
dg=c.W/c.X*(c.E-v-c.R*g)-1j*om*g;
dv=c.W/c.B*(g+exp(1j*delta)*i-il)-1j*om*v;
dl=((PL-1j*c.QL)/conj(v)-il)/c.TL;
di=(p/abs(v)-i)/c.Ti;
dx=[ds;-c.KI*s;real(dg);imag(dg);real(dv);imag(dv);real(dl);imag(dl); ...
    c.Kp*er+x(10)-c.W*s;c.Kl*er;real(di);imag(di)];
end

function val=loss(z,u,y)
s=z(1); w=z(2);
if s<=-20 || s>=0 || w<=.1 || w>=20
    val=1e6; return
end
r=exp(s*u);
M=[r.*cos(w*u) r.*sin(w*u) ones(size(u))];
val=mean((y-M*(M\y)).^2);
end
