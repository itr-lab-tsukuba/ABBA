% ABBA - Agent-Based Boiling Analytics
% Version 2.0
% Copyright (c) 2024-2026 The ABBA authors.
% Authors: Jiajun Wang, Masahiro Iwai, Akiko Kaneko, Biao Shen
%
% Released under the MIT License; see LICENSE at the repository root.

function quenching_radius = quenching_radius(departure_radius, condition)
% QUENCHING_RADIUS  Rewetting (quenching) radius r_q = C_q,r * mean r_d,
%   used in the quenching area, Eq. (25).
%   Inputs:  departure_radius  mean departure radius [m];
%            condition (Area_of_influence = C_q,r)
%   Output:  quenching_radius [m]
    quenching_radius = departure_radius * condition.Area_of_influence;
end
