% ABBA - Agent-Based Boiling Analytics
% Version 2.0
% Copyright (c) 2024-2026 The ABBA authors.
% Authors: Jiajun Wang, Masahiro Iwai, Akiko Kaneko, Biao Shen
%
% Released under the MIT License; see LICENSE at the repository root.

function [x_site, y_site] = generate_bubble_positions(N, cal_domain)
% GENERATE_BUBBLE_POSITIONS  Staggered site arrangement on the circular wall.
%   Square lattice with alternate rows offset by half a spacing, refined
%   until at least N points lie inside the heater; the N points closest
%   to the centre are returned. Deterministic (no random numbers).
%   Inputs:  N  number of sites; cal_domain (maximum_diameter)
%   Outputs: x_site, y_site  N-by-1 coordinates [m], origin at heater centre
    radius = cal_domain.maximum_diameter / 2;

    n_side = ceil(sqrt(N));
    found = false;
    while ~found
        x_spacing = 2 * radius / (n_side - 1);
        y_lin = linspace(-radius, radius, n_side);
        points = [];
        for row = 1:n_side
            x_offset = 0;
            if mod(row,2)==0
                x_offset = x_spacing/2;
            end
            x_lin = linspace(-radius, radius, n_side) + x_offset;
            [X, Y] = meshgrid(x_lin, y_lin(row));
            row_points = [X(:), Y(:)];
            mask = vecnorm(row_points, 2, 2) <= radius;
            points = [points; row_points(mask,:)];
        end
        if size(points,1) >= N
            found = true;
        else
            n_side = n_side + 1;
        end
    end
    dists = vecnorm(points, 2, 2);
    [~, idx] = sort(dists);
    sym_points = points(idx, :);
    x_site = sym_points(1:N,1);
    y_site = sym_points(1:N,2);
end
