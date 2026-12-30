function par = stage5_mcca_pack(p)
%STAGE5_MCCA_PACK  Pack Stage-5 parameters plus 12 MCCA constraint parameters.
par = stage5_pack(p);
fields = {'vi_en','I_th_pk','eps_I','K_vi_r','XR_vi','dR_max', ...
          'soc_guard_en','soc_gc_lo','K_gc_lo', ...
          'pv_sync_en','k_curt_sync','f_th_sync'};
defaults = [1, 225.0, 10.0, 0.0025, 2.0, 0.15, 1, 0.20, 60e3, 1, 3.2, 50.03];
extra = zeros(numel(fields), 1);
for k = 1:numel(fields)
    if isfield(p, fields{k})
        extra(k) = p.(fields{k});
    else
        extra(k) = defaults(k);
    end
end
par = [par; extra];
par = double(par(:));
end
