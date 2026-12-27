function run_p11_kjump()
%RUN_P11_KJUMP  问题报告 7：核查 η_low(k) 在 k=1.5→2 的"悬崖"跳变。
%   生成 (Sg,k) 的 alpha/Vbus/f0 地图、从高 Sg=40 kVA 连续跟踪的稳定边界、
%   以及 k=2.0/2.5 的细扫稳定区间，辨识低 Sg 的孤立非物理解支。
here=fileparts(mfilename('fullpath')); resdir=fullfile(here,'results'); figdir=fullfile(here,'figures');
if ~isfolder(resdir), mkdir(resdir); end
ks=[0.25 0.5 0.75 1 1.25 1.5 1.75 2 2.25 2.5 2.75 3];
Sgs=[0.1 0.2 0.5 0.8 1.0 1.3 1.6 1.9 2.0 2.2 2.5 3 4 5 6 7 8 9 10 11 12 14 16 18 20 23 26 30 40 60 80 100]*1e3;
rows={};
for ki=1:numel(ks)
    k=ks(ki); pe=mg_default_params('extension','Rline',[0.05;0.08]*k,'Lline',[0.4e-3;0.6e-3]*k);
    for si=1:numel(Sgs)
        Sg=Sgs(si); rr=mg_probe(mg_set_sg(pe,Sg),false,0);
        if ~rr.ok, rows(end+1,:)={k,Sg/1e3,NaN,NaN,NaN,NaN,NaN,NaN,false}; continue; end
        R=rr.R; ix=find(~R.isgauge & R.freq>0.2 & R.freq<500); [~,j]=max(real(R.lam(ix))); i=ix(j);
        V=min(rr.y0(3*rr.p.m+3*rr.p.n+(1:rr.p.NB)));
        rows(end+1,:)={k,Sg/1e3,rr.alpha,rr.npos,rr.ws/(2*pi),V/V, V/rr.p.Vpk,R.freq(i),real(R.lam(i))}; %#ok<AGROW>
        % 修正 Vbus：y 的通道偏移；上面 V/V 占位，重算并覆盖
        rows{end,6}=V;
    end
    fprintf('[k-jump] map k=%.2f done\n',k);
end
T=cell2table(rows,'VariableNames',{'line_scale_k','Sg_kVA','alpha','npos','f0_Hz','Vbus_min_V','Vmin_over_Vpk','crit_mode_freq_Hz','crit_mode_sigma'});
writetable(T,fullfile(resdir,'p11_kjump_map.csv'));
%% ---- 从高 Sg=40 kVA 连续分支向下跟踪 ----
rowsB={};
for k=ks
    pe=mg_default_params('extension','Rline',[0.05;0.08]*k,'Lline',[0.4e-3;0.6e-3]*k);
    hi=40e3; lo=NaN; S=hi;
    for q=1:80
        S=S/1.15; if S<0.08e3, break; end
        r=mg_probe(mg_set_sg(pe,S),false,0);
        if ~(r.ok && r.alpha<0), lo=S; break; end
        hi=S;
    end
    if isnan(lo), rowsB(end+1,:)={k,NaN,NaN,NaN,NaN,NaN,NaN,NaN}; continue; end
    for it=1:24
        mid=sqrt(lo*hi); r=mg_probe(mg_set_sg(pe,mid),false,0);
        if r.ok && r.alpha<0, hi=mid; else, lo=mid; end
    end
    r=mg_probe(mg_set_sg(pe,hi),false,0);
    if r.ok
        R=r.R; ix=find(~R.isgauge & R.freq>0.2 & R.freq<500); [~,j]=max(real(R.lam(ix))); i=ix(j);
        V=min(r.y0(3*r.p.m+3*r.p.n+(1:r.p.NB)));
        rowsB(end+1,:)={k,hi/1e3,2*hi/(2*hi+3*60e3),r.ws/(2*pi),V/r.p.Vpk,V,r.alpha,R.freq(i),real(R.lam(i))}; %#ok<AGROW>
    else
        rowsB(end+1,:)={k,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN};
    end
    fprintf('[k-jump] connected boundary k=%.2f: Sg=%.3f kVA\n',k,hi/1e3);
end
Tb=cell2table(rowsB,'VariableNames',{'line_scale_k','Sg_boundary_kVA','eta_boundary','f0_Hz','Vmin_over_Vpk','Vbus_min_V','alpha_near_boundary','crit_mode_freq_Hz','crit_mode_sigma'});
writetable(Tb,fullfile(resdir,'p11_kjump_connected_boundary.csv'));
%% ---- k=2.0 / 2.5 细扫，显示孤立稳定岛 ----
rowsF={};
for k=[2.0 2.5]
    pe=mg_default_params('extension','Rline',[0.05;0.08]*k,'Lline',[0.4e-3;0.6e-3]*k);
    for Sg=logspace(log10(0.15e3),log10(40e3),90)
        rr=mg_probe(mg_set_sg(pe,Sg),false,0);
        if ~rr.ok, rowsF(end+1,:)={k,Sg/1e3,NaN,NaN,NaN,NaN}; continue; end
        V=min(rr.y0(3*rr.p.m+3*rr.p.n+(1:rr.p.NB)));
        rowsF(end+1,:)={k,Sg/1e3,rr.alpha,rr.ws/(2*pi),V/rr.p.Vpk,double(rr.alpha<0 && rr.npos==0)}; %#ok<AGROW>
    end
end
Tf=cell2table(rowsF,'VariableNames',{'line_scale_k','Sg_kVA','alpha','f0_Hz','Vmin_over_Vpk','small_signal_stable'});
writetable(Tf,fullfile(resdir,'p11_kjump_fine_k2_k25.csv'));
% 稳定区间汇总（k=2.0/2.5）
rowsI={};
for k=[2.0 2.5]
    sub=Tf(Tf.line_scale_k==k,:); st=sub.small_signal_stable; d=diff([false;st;false]); i1=find(d==1); i2=find(d==-1)-1;
    for q=1:numel(i1)
        Sg_lo=sub.Sg_kVA(i1(q)); Sg_hi=sub.Sg_kVA(i2(q)); jm=round((i1(q)+i2(q))/2);
        rowsI(end+1,:)={k,Sg_lo,Sg_hi,sub.f0_Hz(jm),sub.Vmin_over_Vpk(jm),sub.alpha(jm)}; %#ok<AGROW>
    end
end
Ti=cell2table(rowsI,'VariableNames',{'line_scale_k','Sg_interval_lo_kVA','Sg_interval_hi_kVA','f0_mid_Hz','Vmin_over_Vpk_mid','alpha_mid'});
writetable(Ti,fullfile(resdir,'p11_kjump_stable_intervals.csv')); disp(Ti);
% 读旧边界用于叠加
Told=readtable(fullfile(resdir,'p6_gfm_share_boundary_vs_line.csv'));
fig=figure('Visible','off','Color','w','Position',[80 60 1150 480]);
ax1=subplot(1,2,1); Z=nan(numel(Sgs),numel(ks)); for i=1:numel(Sgs), for j=1:numel(ks), q=find(T.line_scale_k==ks(j)&abs(T.Sg_kVA-Sgs(i)/1e3)<1e-9,1); if ~isempty(q), Z(i,j)=T.alpha(q); end; end; end
Zm=sign(Z).*log10(abs(Z)+1); imagesc(ks,Sgs/1e3,Zm); set(ax1,'YScale','log'); axis xy; colorbar(ax1); colormap(ax1,parula); hold(ax1,'on');
plot(ax1,Told.line_scale,Told.Sg_critical_kVA,'wo-','LineWidth',1.2,'MarkerSize',4,'DisplayName','旧二分法首稳 Sg');
plot(ax1,Tb.line_scale_k,Tb.Sg_boundary_kVA,'r+--','LineWidth',1.2,'MarkerSize',6,'DisplayName','高 Sg 连续分支边界');
xlabel(ax1,'线路阻抗缩放 k'); ylabel(ax1,'S_g / kVA (log)'); title(ax1,'(a) sign(\alpha)log_{10}(|\alpha|+1) 地图'); legend(ax1,'Location','southwest'); set(ax1,'Color','w','FontName','Microsoft YaHei','FontSize',9);
ax2=subplot(1,2,2); F=nan(numel(Sgs),numel(ks)); for i=1:numel(Sgs), for j=1:numel(ks), q=find(T.line_scale_k==ks(j)&abs(T.Sg_kVA-Sgs(i)/1e3)<1e-9,1); if ~isempty(q), F(i,j)=T.f0_Hz(q); end; end; end
imagesc(ks,Sgs/1e3,F); set(ax2,'YScale','log'); axis xy; colorbar(ax2); caxis(ax2,[49 70]); hold(ax2,'on'); plot(ax2,Tb.line_scale_k,Tb.Sg_boundary_kVA,'r+--','LineWidth',1.2,'MarkerSize',6);
xlabel(ax2,'线路阻抗缩放 k'); ylabel(ax2,'S_g / kVA (log)'); title(ax2,'(b) 稳态频率 f_0 / Hz（>52 Hz 多为非物理支）'); set(ax2,'Color','w','FontName','Microsoft YaHei','FontSize',9);
exportgraphics(fig,fullfile(figdir,'fig_p11_kjump_map.png'),'Resolution',180); close(fig);
end
