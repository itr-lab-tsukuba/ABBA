% ABBA - Agent-Based Boiling Analytics
% Version 2.7
% Copyright (c) 2024-2026 The ABBA authors.
% Authors: Jiajun Wang, Masahiro Iwai, Akiko Kaneko, Biao Shen
%
% Released under the MIT License; see LICENSE at the repository root.

function [new_growth_sl, r_eq_new] = ...
    equivalent_bubble_size(DeltaT, h_ev, old_equivalent_radius, new_ml_radius,...
    new_dryout_radius, max_growth_sl, condition, growth_time, dt, liquid, vapor, departure_radius)
% EQUIVALENT_BUBBLE_SIZE  One-timestep growth of the equivalent bubble radius.
%   Bubble volume update, Eq. (7), with the microlayer increment, Eq. (8),
%   from the closed-form microlayer heat rate, Eq. (22), and the
%   superheated-liquid increment, Eqs. (9)-(10), attenuated by the growth
%   depletion factor, Eq. (11). The microlayer fraction f(DeltaT) is
%   interpolated linearly in the table f_table_DeltaT / f_table_f and held
%   constant beyond its end points.
%   Inputs:  DeltaT [K]; h_ev [W/m^2/K]; old_equivalent_radius [m];
%            new_ml_radius, new_dryout_radius  footprint radii [m];
%            max_growth_sl  previous superheated-liquid increment [m^3];
%            condition; growth_time  bubble growth clock [s]; dt [s];
%            liquid, vapor; departure_radius  r_d of this bubble [m]
%   Outputs: new_growth_sl  superheated-liquid increment of this step [m^3];
%            r_eq_new  new equivalent radius [m]

    f_dT = condition.f_table_DeltaT(:);
    f_vals = condition.f_table_f(:);
    contribution_ml = min(1, interp1(f_dT, f_vals, DeltaT, 'linear', 'extrap'));
    if DeltaT <= f_dT(1),   contribution_ml = min(1, f_vals(1));   end
    if DeltaT >= f_dT(end), contribution_ml = min(1, f_vals(end)); end
    contribution_sl = 1 - contribution_ml;

    tc_use = condition.growth_depletion_tc_eff;
    g_dep = 1 / sqrt(1 + growth_time / tc_use);

    new_ml_radius = max(new_ml_radius, 0);
    new_dryout_radius = max(new_dryout_radius, 0);

    if new_ml_radius >= new_dryout_radius
        C_ml  = condition.microlayer_thickness_factor;
        k_l   = liquid.thermal_conductivity;
        b     = C_ml / k_l;
        a     = 1 / h_ev;
        r_dry = new_dryout_radius;
        r_ml  = new_ml_radius;
        alpha = r_dry - a / b;

        dr = r_ml - r_dry;

        ab = a / b;
        if ab > 1e-12 * r_dry || r_dry < 1e-15
            log_term = alpha * log((r_ml - alpha) / (r_dry - alpha));
        else
            log_term = 0;
        end

        Q_ml = 2 * pi * DeltaT / b * (dr + log_term);
    else
        Q_ml = 0;
    end

    volume_growth_ml = dt * Q_ml / (vapor.density * liquid.latent_heat_of_vaporization);

    sl_base = volume_growth_ml * (contribution_sl / contribution_ml) * g_dep;

    if old_equivalent_radius < condition.growth_ratchet_gate * departure_radius
        total_volume_sl = sl_base;
    else
        total_volume_sl = max(sl_base, max_growth_sl);
    end

    volume_growth_actual = volume_growth_ml + total_volume_sl;
    new_growth_sl = total_volume_sl;

    new_volume = (4 * pi / 3) * old_equivalent_radius^3 + volume_growth_actual;
    new_volume = max(new_volume, 0);
    r_eq_new = (new_volume * (3 / (4 * pi)))^(1/3);
    r_eq_new = real(r_eq_new);

end
