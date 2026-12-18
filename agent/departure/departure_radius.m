% ABBA - Agent-Based Boiling Analytics
% Version 2.0
% Copyright (c) 2024-2026 The ABBA authors.
% Authors: Jiajun Wang, Masahiro Iwai, Akiko Kaneko, Biao Shen
%
% Released under the MIT License; see LICENSE at the repository root.

function r_d = departure_radius(DeltaT,cal_setup,condition,vapor,liquid)
% DEPARTURE_RADIUS  Mean departure radius from the Stephan correlation,
%   Eq. (13) (the equation gives the diameter; this returns half of it).
%   Inputs:  DeltaT  wall superheat [K]; cal_setup (factor_of_departure_size);
%            condition (gravity); vapor, liquid  property structs
%   Output:  r_d     mean departure radius [m]
    laplace_length = sqrt(liquid.surface_tension / (condition.gravity * (liquid.density - vapor.density)));
    Ja = DeltaT * liquid.specific_heat_capacity * ...
        liquid.density / (vapor.density * liquid.latent_heat_of_vaporization);

    Ar = (liquid.density * condition.gravity * (liquid.density - vapor.density) / liquid.viscosity^2) * ...
        laplace_length^3;
    R_Stephan = 0.5 * 0.25 * (1.0 + (Ja / liquid.Prandtl_number)^2 * 1e5/Ar)^(1/2) * ...
        sqrt(2) * laplace_length;

    r_d_raw = R_Stephan;
    r_d = cal_setup.factor_of_departure_size * r_d_raw;
end
