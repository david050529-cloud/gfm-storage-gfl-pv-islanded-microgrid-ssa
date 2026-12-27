function p = mg_set_sg(p, Sg)
%MG_SET_SG  修改 GFM 额定容量并按比例更新 M、下垂系数与 Q-V 下垂。
p.Sg = Sg;
p.M = 2*p.Hg*Sg/p.w0;
p.m_droop = 0.01*p.w0/Sg;
p.n_q = 0.02*p.Vpk/Sg;
end
