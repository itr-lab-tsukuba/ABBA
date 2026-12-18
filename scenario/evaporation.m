% ABBA - Agent-Based Boiling Analytics
% Version 2.0
% Copyright (c) 2024-2026 The ABBA authors.
% Authors: Jiajun Wang, Masahiro Iwai, Akiko Kaneko, Biao Shen
%
% Released under the MIT License; see LICENSE at the repository root.

function h_ev = evaporation(condition,vapor,liquid)
% EVAPORATION  Interfacial evaporation heat-transfer coefficient, Eq. (21).
%   Inputs:  condition (accomodation_factor); vapor, liquid
%   Output:  h_ev [W/m^2/K]
    h_ev = 2.0 * condition.accomodation_factor / ...
      (2.0 - condition.accomodation_factor) * ...
      liquid.latent_heat_of_vaporization^2 * vapor.density / ...
      (sqrt(2.0 * pi * vapor.gas_constant_specific) * liquid.saturation_temperature^(3/2)) ...
    ;
end
