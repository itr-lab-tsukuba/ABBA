% ABBA - Agent-Based Boiling Analytics
% Version 2.0
% Copyright (c) 2024-2026 The ABBA authors.
% Authors: Jiajun Wang, Masahiro Iwai, Akiko Kaneko, Biao Shen
%
% Released under the MIT License; see LICENSE at the repository root.

function critical_radius = critical_radius(DeltaT, condition, liquid, vapor)
% CRITICAL_RADIUS  Critical cavity radius R_c, Eq. (2).
%   Inputs:  DeltaT  wall superheat [K]; condition (pressure); liquid, vapor
%   Output:  critical_radius [m]
    r_c_Hibiki_1 = 2 * liquid.surface_tension * (1+vapor.density/liquid.density)/ condition.pressure / ...
     (exp(liquid.latent_heat_of_vaporization * DeltaT / ...
     (vapor.gas_constant_specific * (DeltaT + liquid.saturation_temperature) * ...
     liquid.saturation_temperature)) - 1);

    critical_radius = r_c_Hibiki_1;
end
