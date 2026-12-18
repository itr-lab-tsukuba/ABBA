% ABBA - Agent-Based Boiling Analytics
% Version 2.0
% Copyright (c) 2024-2026 The ABBA authors.
% Authors: Jiajun Wang, Masahiro Iwai, Akiko Kaneko, Biao Shen
%
% Released under the MIT License; see LICENSE at the repository root.

function r_max = departure_size_init(N_b, r_max_mean, cal_setup)
% DEPARTURE_SIZE_INIT  Initial departure radius of every site, Eq. (37):
%   normal distribution with standard deviation
%   variance_departure_size [%] of the mean; non-positive samples set to eps.
%   Inputs:  N_b  number of sites; r_max_mean  mean departure radius [m]
%   Output:  r_max  N_b-by-1 departure radii [m]
   r_max_std = (cal_setup.variance_departure_size / 100) * r_max_mean;
   r_max = r_max_mean + r_max_std * randn(N_b, 1);
   r_max(r_max <= 0) = eps;
end
