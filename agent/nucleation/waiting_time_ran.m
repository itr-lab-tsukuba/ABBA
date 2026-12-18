% ABBA - Agent-Based Boiling Analytics
% Version 2.7
% Copyright (c) 2024-2026 The ABBA authors.
% Authors: Jiajun Wang, Masahiro Iwai, Akiko Kaneko, Biao Shen
%
% Released under the MIT License; see LICENSE at the repository root.

function waiting_time = waiting_time_ran(t_w_mean, cal_setup)
% WAITING_TIME_RAN  Waiting time of the next bubble cycle, Eq. (37):
%   one normal sample with standard deviation variance_waiting_time [%]
%   of the mean; a non-positive sample is set to eps.
%   Inputs:  t_w_mean  mean waiting time [s]; cal_setup
%   Output:  waiting_time [s]
    t_w_std = (cal_setup.variance_waiting_time / 100) * t_w_mean;
    waiting_time = t_w_mean + t_w_std * randn;
    if waiting_time <= 0
        waiting_time = eps;
    end
end
