% ABBA - Agent-Based Boiling Analytics
% Version 2.7
% Copyright (c) 2024-2026 The ABBA authors.
% Authors: Jiajun Wang, Masahiro Iwai, Akiko Kaneko, Biao Shen
%
% Released under the MIT License; see LICENSE at the repository root.

function departure_size = departure_size_ran(r_max_mean, cal_setup)
% DEPARTURE_SIZE_RAN  Departure radius of the next bubble cycle, Eq. (37):
%   one normal sample with standard deviation variance_departure_size [%]
%   of the mean; a non-positive sample is set to eps.
%   Inputs:  r_max_mean  mean departure radius [m]; cal_setup
%   Output:  departure_size [m]
    r_max_std = (cal_setup.variance_departure_size / 100) * r_max_mean;
    departure_size = r_max_mean + r_max_std * randn;
    if departure_size <= 0
        departure_size = eps;
    end
end
