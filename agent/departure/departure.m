% ABBA - Agent-Based Boiling Analytics
% Version 2.7
% Copyright (c) 2024-2026 The ABBA authors.
% Authors: Jiajun Wang, Masahiro Iwai, Akiko Kaneko, Biao Shen
%
% Released under the MIT License; see LICENSE at the repository root.

function [data, r, bubble_cycles, growth_time_ave, microlayer_time_ave] = departure(data, r, i, t, bubble_cycles, growth_time_ave, microlayer_time_ave, t_w_mean, cal_setup, r_max_mean)
% DEPARTURE  Detach bubble i and prepare its site for the next cycle.
%   Marks the site as detached at time t (start of quenching and of the
%   waiting period), updates the running means of growth and microlayer
%   times, and samples the next waiting time and departure radius, Eq. (37).
%   Inputs:  data, r      site and bubble state structs
%            i            bubble index;  t  current time [s]
%            bubble_cycles, growth_time_ave, microlayer_time_ave  running statistics
%            t_w_mean     mean waiting time [s];  r_max_mean  mean departure radius [m]
%            cal_setup    calculation setup (sampling spreads)
%   Outputs: updated data, r and running statistics.
    data.site_status(i) = 0;
    data.timekeep(i) = t;
    data.detached(i) = 1;

    if isfield(data,'fate_self_depart'), data.fate_self_depart(i) = data.fate_self_depart(i) + 1; end

    bubble_cycles = bubble_cycles + 1;

    growth_time_ave = (growth_time_ave * (bubble_cycles - 1) + r.t_g(i)) / bubble_cycles;
    microlayer_time_ave = (microlayer_time_ave * (bubble_cycles - 1) + r.t_ml(i)) / bubble_cycles;

    r.t_g(i) = 0;
    r.t_ml(i) = 0;

    data.t_0(i) = waiting_time_ran(t_w_mean, cal_setup);
    r.departure(i) = departure_size_ran(r_max_mean, cal_setup);
    data.max_volume_growth(i) = 0;
end
