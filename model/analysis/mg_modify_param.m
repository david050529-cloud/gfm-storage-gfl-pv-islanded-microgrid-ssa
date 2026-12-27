function p = mg_modify_param(p, name, rel)
%MG_MODIFY_PARAM  对参数做相对扰动 rel（如 0.02 表示 +2%），并更新派生量。
fac = 1 + rel;
switch name
    case 'Sg'
        p.Sg = p.Sg*fac;
        p.M = 2*p.Hg*p.Sg/p.w0;
        p.m_droop = 0.01*p.w0/p.Sg;
        p.n_q = 0.02*p.Vpk/p.Sg;
    case {'Rline','Lline','Pp','P0'}
        p.(name) = p.(name)*fac;
    otherwise
        p.(name) = p.(name)*fac;
end
end
