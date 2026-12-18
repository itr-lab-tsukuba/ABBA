% ABBA - Agent-Based Boiling Analytics
% Version 2.0
% Copyright (c) 2024-2026 The ABBA authors.
% Authors: Jiajun Wang, Masahiro Iwai, Akiko Kaneko, Biao Shen
%
% Released under the MIT License; see LICENSE at the repository root.

function [data, r, bubble_nucleations] = generation(data, r, i, t, radius_init, bubble_nucleations, f_micro, f_dry)
% GENERATION  First bubble of site i at time t.
%   Activates the site at its fixed cavity position and sets the initial
%   equivalent radius and footprint radii, Eq. (6).
%   Inputs:  data, r  site and bubble state; i  site index; t  time [s]
%            radius_init  initial bubble radius [m]; f_micro, f_dry  tables
%   Outputs: updated data, r and nucleation count.
    data.site_status(i) = 1;
    data.initialized(i) = 1;
    data.timekeep(i) = t;
    data.x_site(i) = data.site_home_x(i);
    data.y_site(i) = data.site_home_y(i);
    bubble_nucleations = bubble_nucleations + 1;

    r.eq(i) = radius_init;
    r.ml_new(i) = r.departure(i) * f_micro(r.eq(i) / r.departure(i));
    r.dry_new(i) = r.departure(i) * f_dry(r.eq(i) / r.departure(i));
    r.base(i) = max(r.ml_new(i), r.dry_new(i));

    if isfield(data,'fate_nuc'), data.fate_nuc(i) = data.fate_nuc(i) + 1; end

end
