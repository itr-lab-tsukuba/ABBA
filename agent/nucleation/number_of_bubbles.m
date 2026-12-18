% ABBA - Agent-Based Boiling Analytics
% Version 2.7
% Copyright (c) 2024-2026 The ABBA authors.
% Authors: Jiajun Wang, Masahiro Iwai, Akiko Kaneko, Biao Shen
%
% Released under the MIT License; see LICENSE at the repository root.

function number_of_bubbles = number_of_bubbles(DeltaT,critical_radius,cal_setup,cal_domain,condition,vapor,liquid)
% NUMBER_OF_BUBBLES  Number of bubble-agent sites on the heated wall.
%   Site density from the Hibiki-Ishii relation, Eq. (1), converted to a
%   site count on the circular wall, Eq. (36).
%   Inputs:  DeltaT [K] (not used by this relation); critical_radius R_c [m];
%            cal_setup (factor_of_bubble_number); cal_domain (maximum_diameter);
%            condition (CA, hibiki_lambda); vapor, liquid
%   Output:  number_of_bubbles  N_b

    N_bar = 4.72e5;
    mu = 0.722;
    if ~isfield(condition,'hibiki_lambda')
        error(['number_of_bubbles: condition.hibiki_lambda is required. Set ' ...
            'parameters.condition.nucleation_departure.hibiki_lambda in ' ...
            'profile/properties.json; there is no default.']);
    end
    if ~isscalar(condition.hibiki_lambda) || ~isfinite(condition.hibiki_lambda) || ...
            condition.hibiki_lambda <= 0
        error(['number_of_bubbles: condition.hibiki_lambda must be a positive ' ...
            'finite scalar in metres.']);
    end
    lambda = condition.hibiki_lambda;
    rho_plus = log10((liquid.density - vapor.density) / vapor.density);
    f_rho_plus = -0.01064 + 0.48246 * rho_plus - 0.22712 * rho_plus^2 + 0.05468 * rho_plus^3;
    N_Hibiki = N_bar * (1 - exp(-condition.CA^2 / (8 * mu^2))) * (exp(f_rho_plus * lambda / critical_radius) - 1);

    N_n = N_Hibiki;

    surface_area = pi * (cal_domain.maximum_diameter / 2)^2;
    number_of_bubbles = cal_setup.factor_of_bubble_number * round(N_n * surface_area);
end
