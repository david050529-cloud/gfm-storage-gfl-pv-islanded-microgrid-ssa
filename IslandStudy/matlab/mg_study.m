function mg_study(mode,dp,dt)
arguments
    mode (1,1) string {mustBeMember(mode,["static","steady","step"])} = "static"
    dp (1,1) double {mustBeMember(dp,[0.004 0.008])} = 0.008
    dt (1,1) double {mustBeMember(dt,[25e-6 50e-6])} = 50e-6
end
root = fullfile(fileparts(mfilename('fullpath')),'mat_out');
if ~isfolder(root), mkdir(root); end
c.R=.02; c.X=.08; c.B=.04; c.E=1.02; c.W=2*pi*50;
c.PL=.8; c.QL=.2; c.IB=1e5/(sqrt(3)*400);
tags=["L","M","H","M-","M+"];
pvRef=[.16 .40 .64 .40 .40]; damp=[12 12 12 8 16];
points=cell(6,8); modes=cell(61,5);
points(1,:)={'id','D','PV_kW','PCC_g_kW','emf_kW','loss_kW','U_LL_V','alpha'};
modes(1,:)={'id','sigma','omega','f_Hz','zeta'};
fig=figure('Visible','off','Position',[80 80 920 720]);
tl=tiledlayout(fig,3,1);
for k=1:5
    id=tags(k); p=pvRef(k); D=damp(k);
    x=mg_init(p);
    g=x(3)+1j*x(4); v=x(5)+1j*x(6);
    ip=(x(11)+1j*x(12))*exp(1j*x(9));
    src=c.E*conj(g); pv=v*conj(ip);
    err=src+pv+1j*c.B*abs(v)^2-(c.R+1j*c.X)*abs(g)^2-(c.PL+1j*c.QL);
    fun=@(y) derivatives(y,p,D);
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
if mode=="static", return; end
names={'t_s','PCC_Hz','GFM_Hz','PLL_Hz','U_LL_V','Ig_A','Ipv_A', ...
       'Pemf_kW','Ppv_kW','Pload_kW','Qload_kvar','PLL_error'};
mdl='IslandPV12';
file=fullfile(fileparts(mfilename('fullpath')),[mdl '.slx']);
assert(isfile(file),'Run mg_build first.');
load_system(file);
assert(strcmpi(get_param(mdl,'FileName'),file),'Check the path of the loaded model.');
if mode=="steady"
    for k=1:3
        [data,states]=simulate(mdl,pvRef(k),damp(k),0,dt,2);
        t=data(:,1); theta=cumtrapz(t,c.W*(1+states(:,1)));
        idx=t>=1.8-1e-10 & t<2-1e-10;
        rot=exp(1j*(theta(idx)+[0 -2*pi/3 2*pi/3]));
        v=states(idx,5)+1j*states(idx,6);
        g=states(idx,3)+1j*states(idx,4);
        ip=(states(idx,11)+1j*states(idx,12)).*exp(1j*states(idx,9));
        il=states(idx,7)+1j*states(idx,8);
        abc=sqrt(2)*real([400/sqrt(3)*v.*rot c.IB*g.*rot c.IB*ip.*rot c.IB*il.*rot]);
        assert(max(abs(sum(abc(:,1:3).*abc(:,10:12),2)-80000))<1);
        writematrix([t(idx) abc],fullfile(root,"abc_"+tags(k)+".csv"));
        writetable(array2table(data,'VariableNames',names), ...
            fullfile(root,"hold_"+tags(k)+".csv"));
        assert(max(abs(data(:,2)-50))<1e-4 && max(abs(data(:,10)-80))<1e-3, ...
            'Steady-state drift: check initial conditions and wiring.');
    end
    return
end
out=fullfile(root,sprintf('%dW_%dus',round(dp*1e5),round(dt*1e6)));
if ~isfolder(out), mkdir(out); end
fitRows=cell(4,5); fitRows(1,:)={'id','sigma','f_Hz','zeta','RMSE_Hz'};
fig=figure('Visible','off','Position',[80 80 920 600]);
tl=tiledlayout(fig,2,1); ax1=nexttile(tl); ax2=nexttile(tl);
hold(ax1,'on'); hold(ax2,'on');
sel=[2 3 4];
for m=1:3
    k=sel(m); id=tags(k); p=pvRef(k); D=damp(k);
    data=simulate(mdl,p,D,dp,dt,9);
    t=data(:,1); f=data(:,2);
    assert(max(abs(f(t<1)-50))<1e-4,'Unexpected pre-step frequency drift.');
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

function dx=derivatives(x,p,D)
u=[x(:);p;D;.8]; dx=zeros(12,1);
for k=1:6
    dx(2*k-1:2*k)=mg_pair(k,u);
end
end

function [data,states]=simulate(mdl,p,D,dp,Ts,Tend)
in=Simulink.SimulationInput(mdl);
in=in.setVariable('x0',mg_init(p),'Workspace',mdl);
in=in.setVariable('Ppv',p,'Workspace',mdl);
in=in.setVariable('D',D,'Workspace',mdl);
in=in.setVariable('dP',dp,'Workspace',mdl);
in=in.setVariable('Ts',Ts,'Workspace',mdl);
in=in.setModelParameter('StopTime',num2str(Tend),'MaxStep',num2str(Ts,16));
out=sim(in);
if nargout>1
    st=out.get('stateLog'); states=squeeze(st.Data);
    if size(states,1)~=numel(st.Time), states=states.'; end
    assert(size(states,2)==15);
end
logdata=out.get('mgLog');
t=logdata.Time(:); y=squeeze(logdata.Data);
if size(y,1)~=numel(t), y=y.'; end
expected=(0:round(Tend/Ts))'*Ts;
assert(size(y,2)==11 && numel(t)==numel(expected) && max(abs(t-expected))<1e-9, ...
    'Check the ZOH sample time and To Workspace settings.');
assert(all(isfinite(y),'all') && max(y(:,5:6),[],'all')<1e5/(sqrt(3)*400) ...
    && min(y(:,4))>380 && max(y(:,4))<420,'Invalid data or operating limits exceeded.');
data=[t y];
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
