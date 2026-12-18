% ABBA - Agent-Based Boiling Analytics
% Version 2.0
% Copyright (c) 2024-2026 The ABBA authors.
% Authors: Jiajun Wang, Masahiro Iwai, Akiko Kaneko, Biao Shen
%
% Released under the MIT License; see LICENSE at the repository root.

function HTC = natural_convection(DeltaT,condition,liquid)
% NATURAL_CONVECTION  Natural-convection heat-transfer coefficient h_fc,
%   Eq. (17), with the Rayleigh number on the length condition.length.
%   Inputs:  DeltaT  wall superheat [K]; condition (gravity, length); liquid
%   Output:  HTC  h_fc [W/m^2/K]
    Ra = condition.gravity*liquid.thermal_expansion_coefficient*DeltaT*condition.length^3 / (liquid.viscosity/liquid.density * liquid.thermal_diffusivity);
    if Ra < 1e7
        Nu = 0.54 * Ra^(1/4);
    else
        Nu = 0.15 * Ra^(1/3);
    end

    HTC = Nu * liquid.thermal_conductivity / condition.length;
end
