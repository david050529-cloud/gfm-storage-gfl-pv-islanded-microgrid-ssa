function p = stage5_params(varargin)
%STAGE5_PARAMS  Stage-4 SOC parameters plus grid interface and pre-sync.
%   p = stage5_params('Kp_th',0.8,...)
p = mg_default_params('extension', 'soc_mode', 2, 'soc_init', [0.75; 0.25]);
p.ws       = p.w0;             % common frame locked to the 50 Hz grid
p.Rg       = 0.020;            % grid/transformer resistance, Ohm
p.Lg       = 0.25e-3;          % grid/transformer inductance, H
p.tau_sw   = 0.010;            % STS conductance time constant, s
p.tau_off  = 0.020;            % tie-current decay time constant when open, s
p.Kp_th    = 4.00;             % pre-sync phase proportional, rad/s per rad
p.Ki_th    = 3.00;             % pre-sync phase integral
p.Kp_v     = 0.50;             % pre-sync voltage proportional, V/V
p.Ki_v     = 2.00;             % pre-sync voltage integral
p.tau_sync = 0.050;            % pre-sync output filter, s
p.tau_rel  = 0.500;            % pre-sync correction release, s
p.tau_reset= 0.200;            % integrator reset time when disabled, s
p.dw_lim   = 2*pi*0.50;        % pre-sync frequency correction limit, rad/s
p.dv_lim   = 0.10*p.Vpk;       % pre-sync voltage correction limit, V
p.Vg       = p.Vpk;            % grid phase-voltage peak, V
p.wg_grid  = p.w0;             % grid angular frequency, rad/s
p.theta_g0 = 0;                % grid d-axis phase in the common frame, rad
for k = 1:2:numel(varargin)
    f = varargin{k};
    if ~isfield(p, f)
        error('stage5_params:field', 'Unknown parameter %s', f);
    end
    p.(f) = varargin{k+1};
end
end
