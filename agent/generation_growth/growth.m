% ABBA - Agent-Based Boiling Analytics
% Version 2.7
% Copyright (c) 2024-2026 The ABBA authors.
% Authors: Jiajun Wang, Masahiro Iwai, Akiko Kaneko, Biao Shen
%
% Released under the MIT License; see LICENSE at the repository root.

function [data, r] = growth(data, r, i, DeltaT, h_ev, dt, condition, liquid, vapor, f_micro, f_dry)
% GROWTH  Advance bubble i by one timestep.
%   Updates the footprint radii, Eq. (6), the bubble shape (radius and
%   centre height), the equivalent radius, Eqs. (7)-(12), and the growth
%   and microlayer clocks, Eq. (39).
%   Inputs:  data, r  site and bubble state; i  bubble index
%            DeltaT  wall superheat [K]; h_ev  evaporation coefficient [W/m^2/K]
%            dt  timestep [s]; condition, liquid, vapor; f_micro, f_dry  tables
%   Outputs: updated data and r.
    r.ml_new(i) = r.departure(i) * f_micro(r.eq(i) / r.departure(i));
    r.dry_new(i) = r.departure(i) * f_dry(r.eq(i) / r.departure(i));
    r.base(i) = max(r.ml_new(i), r.dry_new(i));

    [r.b(i), data.h(i)] = bubble_geometry(r.eq(i), r.base(i));

    [volume_growth_sl, r.eq_new(i)] = ...
        equivalent_bubble_size(DeltaT, h_ev, r.eq(i), r.ml_new(i), r.dry_new(i), ...
        data.max_volume_growth(i), condition, r.t_g(i), dt, liquid, vapor, r.departure(i));

    r.eq(i) = r.eq_new(i);

    data.max_volume_growth(i) = volume_growth_sl;
    r.ml(i) = r.ml_new(i);
    r.dry(i) = r.dry_new(i);
    r.t_g(i) = r.t_g(i) + dt;

    if r.ml_new(i) > r.dry_new(i)
        r.t_ml(i) = r.t_ml(i) + dt;
    end
end
