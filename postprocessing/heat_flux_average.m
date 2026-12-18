% ABBA - Agent-Based Boiling Analytics
% Version 2.7
% Copyright (c) 2024-2026 The ABBA authors.
% Authors: Jiajun Wang, Masahiro Iwai, Akiko Kaneko, Biao Shen
%
% Released under the MIT License; see LICENSE at the repository root.

function [steady_state_mean, steady_state_std] = heat_flux_average(heatflux_data)
% HEAT_FLUX_AVERAGE  Column means and standard deviations over the last
%   80 % of the recorded frames, Eqs. (40)-(42) with f_tr = 0.2.
%   Input:   heatflux_data  frames-by-columns matrix
%   Outputs: steady_state_mean, steady_state_std  1-by-columns rows
    last_percent = 80;

    n_rows = size(heatflux_data, 1);
    start_idx = floor(n_rows * (1 - last_percent/100)) + 1;
    last_data = heatflux_data(start_idx:end, :);

    steady_state_mean = mean(last_data, 1);
    steady_state_std = std(last_data, 0, 1);
end
