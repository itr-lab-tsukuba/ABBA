% ABBA - Agent-Based Boiling Analytics
% Version 2.7
% Copyright (c) 2024-2026 The ABBA authors.
% Authors: Jiajun Wang, Masahiro Iwai, Akiko Kaneko, Biao Shen
%
% Released under the MIT License; see LICENSE at the repository root.

function t_w = waiting_time_init(N_b, t_w_mean, cal_setup)
% WAITING_TIME_INIT  Initial waiting time of every site, Eq. (37):
%   normal distribution with standard deviation variance_waiting_time [%]
%   of the mean; non-positive samples set to eps.
%   Inputs:  N_b  number of sites; t_w_mean  mean waiting time [s]
%   Output:  t_w  N_b-by-1 waiting times [s]
   t_w_std = (cal_setup.variance_waiting_time / 100) * t_w_mean;
   t_w = t_w_mean + t_w_std * randn(N_b, 1);
   t_w(t_w <= 0) = eps;
end
