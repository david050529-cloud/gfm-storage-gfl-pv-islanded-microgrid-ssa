function run_p11_mac_layers()
%RUN_P11_MAC_LAYERS  问题报告 8：用 MAC（模态置信准则）替代最近邻，重算 F0–F3 相对 F1 误差矩阵。
%   这里使用参与因子向量（pf=|v||w^T| 归一化后）的余弦 MAC：把两层投影到共有状态标签
%   （去掉 F0 没有的 xwh、F2/F3 新增的 Padé/DVC 状态）后计算
%   pMAC = sum(pa.*pb)/sqrt(sum(pa.^2) sum(pb.^2))。
%   说明：对非正规系统，直接使用右特征向量在截断状态上做 MAC 会把含延时状态的中频模配错
%   （本目录保留 stateMAC 诊断结果）；参与因子对状态坐标/非正规性更稳健，能正确把
%   F1 67.82 Hz(GFL d 轴)配到 F2 51.30 Hz、F1 100.34 Hz(GFL q 轴)配到 F2 199.86 Hz。
here=fileparts(mfilename('fullpath')); resdir=fullfile(here,'results');
if ~isfolder(resdir), mkdir(resdir); end
variants={'base_F0','base_version2_F0',0,0,0; 'base_F1','base_version2_F1',1,0,0; ...
          'base_F2','base_version2_F2',1,1,0; 'base_F3','base_version2_F3',1,1,1};
Rstore=cell(1,4);
for k=1:4
    pp=mg_default_params('base','eps_wh',variants{k,3},'eps_d',variants{k,4},'eps_dc',variants{k,5});
    [x0,ws,info]=mg_equilibrium(pp); pp=info.p; Rstore{k}=mg_eigs(pp,x0);
end
Rref=Rstore{2};
% 参考 F1 的正虚部振荡模（排除规范零模与纯实模）
refidx=find(~Rref.isgauge & imag(Rref.lam)>1e-9 & Rref.zeta<0.95);
bands={'low_lt20Hz',0,20; 'mid_20_200Hz',20,200; 'high_gt200Hz',200,inf};
rowsE={};
for k=1:4
    R=Rstore{k};
    tidx=find(~R.isgauge & imag(R.lam)>1e-9);
    M=mac_matrix(Rref,refidx,R,tidx);
    for bidx=1:size(bands,1)
        sel=find(Rref.freq(refidx)>=bands{bidx,2} & Rref.freq(refidx)<bands{bidx,3});
        % 同频段内做 MAC 配对：避免把参考中频模态配到模型低频模态
        tidx_b=tidx(R.freq(tidx)>=bands{bidx,2} & R.freq(tidx)<bands{bidx,3});
        fe=nan(numel(sel),1); ze=fe; le=fe; mc=fe;
        for q=1:numel(sel)
            a=sel(q); i=refidx(a);
            if isempty(tidx_b), continue; end
            row=zeros(1,numel(tidx_b));
            for bb=1:numel(tidx_b), row(bb)=mac_pair(Rref,R,i,tidx_b(bb)); end
            [mc(q),qq]=max(row); j=tidx_b(qq);
            lr=Rref.lam(i); lt=R.lam(j);
            fe(q)=abs(abs(imag(lt))/(2*pi)-Rref.freq(i))/max(Rref.freq(i),1e-9);
            zt=-real(lt)/abs(lt); ze(q)=abs(zt-Rref.zeta(i));
            le(q)=abs(lt-lr)/abs(lr);
        end
        rowsE(end+1,:)={string(variants{k,1}),string(bands{bidx,1}),numel(sel), ...
            max(fe,[],'omitnan'),median(fe,'omitnan'),max(ze,[],'omitnan'),median(ze,'omitnan'), ...
            max(le,[],'omitnan'),median(le,'omitnan'),min(mc,[],'omitnan'),median(mc,'omitnan')}; %#ok<AGROW>
    end
end
T=cell2table(rowsE,'VariableNames',{'model','band','n_modes','freq_rel_err_max','freq_rel_err_median', ...
    'zeta_abs_err_max','zeta_abs_err_median','lam_rel_err_max','lam_rel_err_median','MAC_min','MAC_median'});
writetable(T,fullfile(resdir,'p11_mac_error_matrix.csv')); disp(T);
% 关键主导模态逐层对照（MAC 配对）
targets=[34.8710 7.8930 9.0310];
rowsK={};
for k=1:4
    R=Rstore{k}; tidx=find(~R.isgauge & imag(R.lam)>1e-9);
    for t=targets
        ix=find(~Rref.isgauge & imag(Rref.lam)>1e-9 & abs(Rref.freq-t)<max(0.08,0.002*t)); [~,jj]=min(abs(Rref.freq(ix)-t)); ir=ix(jj);
        Mrow=mac_row(Rref,ir,R,tidx); [mc,b]=max(Mrow); jt=tidx(b);
        rowsK(end+1,:)={string(variants{k,1}),t,Rref.freq(ir),Rref.zeta(ir), ...
            R.freq(jt),R.zeta(jt),mc,abs(R.freq(jt)-Rref.freq(ir))/Rref.freq(ir),abs(R.zeta(jt)-Rref.zeta(ir))}; %#ok<AGROW>
    end
end
Tk=cell2table(rowsK,'VariableNames',{'model','target_ref_Hz','f_ref_Hz','zeta_ref','f_model_Hz','zeta_model','MAC','freq_rel_err','zeta_abs_err'});
writetable(Tk,fullfile(resdir,'p11_mac_key_modes.csv')); disp(Tk);
end

function M=mac_matrix(Rref,ri,Rt,ti)
nR=numel(ri); nT=numel(ti); M=zeros(nR,nT);
for a=1:nR
    for b=1:nT
        M(a,b)=mac_pair(Rref,Rt,ri(a),ti(b));
    end
end
end

function row=mac_row(Rref,ir,Rt,ti)
row=zeros(1,numel(ti)); for b=1:numel(ti), row(b)=mac_pair(Rref,Rt,ir,ti(b)); end
end

function m=mac_pair(Rref,Rt,ir,it)
[common,ia,ib]=intersect(Rref.labels,Rt.labels,'stable');
va=Rref.pf(ia,ir); vb=Rt.pf(ib,it);
m=sum(va.*vb)/sqrt(sum(va.^2)*sum(vb.^2));
end
