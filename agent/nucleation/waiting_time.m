% ABBA - Agent-Based Boiling Analytics
% Version 2.0
% Copyright (c) 2024-2026 The ABBA authors.
% Authors: Jiajun Wang, Masahiro Iwai, Akiko Kaneko, Biao Shen
%
% Released under the MIT License; see LICENSE at the repository root.

function bubble_waiting_time = waiting_time(liquid, condition, r_d)
% WAITING_TIME  Mean waiting time from the wall thermal-recovery relation
%   of Zhang et al. (2021), Eq. (5).
%   Inputs:  liquid; condition (gravity, k_s, alpha_s, Cw_recovery,
%            tau_w_recovery_scale); r_d  mean departure radius [m]
%   Output:  bubble_waiting_time  mean waiting time [s]
    if ~all(isfield(condition,{'k_s','alpha_s','Cw_recovery'}))
        error('waiting_time: condition.k_s, alpha_s and Cw_recovery are required.');
    end
    if ~isfield(condition,'tau_w_recovery_scale')
        error(['waiting_time: condition.tau_w_recovery_scale is required. Set it in ' ...
            'parameters.condition.substrate_recovery of profile/properties.json; ' ...
            'there is no default.']);
    end
    if ~isscalar(condition.tau_w_recovery_scale) || ...
            ~isfinite(condition.tau_w_recovery_scale) || ...
            condition.tau_w_recovery_scale <= 0
        error('waiting_time: condition.tau_w_recovery_scale must be a positive finite scalar.');
    end
    scale = condition.tau_w_recovery_scale;
    nu_l = liquid.viscosity / liquid.density;
    D_d  = 2 * r_d;
    bubble_waiting_time = scale * condition.Cw_recovery^(-2) ...
        * (condition.k_s / liquid.thermal_conductivity)^2 ...
        * (condition.gravity / (nu_l * liquid.thermal_diffusivity))^(-0.5) ...
        * (1 / condition.alpha_s) ...
        * sqrt(D_d);
end
