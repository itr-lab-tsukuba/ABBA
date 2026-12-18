% ABBA - Agent-Based Boiling Analytics
% Version 2.7
% Copyright (c) 2024-2026 The ABBA authors.
% Authors: Jiajun Wang, Masahiro Iwai, Akiko Kaneko, Biao Shen
%
% Released under the MIT License; see LICENSE at the repository root.

function [bubble_radius, bubble_height] = bubble_geometry(equivalent_bubble_radius, bubble_base_radius)
% BUBBLE_GEOMETRY  Truncated-sphere shape of an attached bubble.
%   Finds the height H of the sphere centre above the wall such that a
%   sphere truncated at the wall with footprint radius bubble_base_radius
%   has the volume of a sphere of radius equivalent_bubble_radius.
%   Inputs:  equivalent_bubble_radius [m], bubble_base_radius [m]
%   Outputs: bubble_radius  sphere radius [m]; bubble_height  centre height H [m]
    volume_equation = @(H) (pi / 3) *(2 * (bubble_base_radius^2 + H^2)^(3 / 2) + ...
                            3 * H * (bubble_base_radius^2 + H^2) - H^3) - ...
                            (4 * pi / 3) * (equivalent_bubble_radius^3);

    H_lower = 0;
    H_upper = equivalent_bubble_radius;

    f0 = volume_equation(H_lower);
    f1 = volume_equation(H_upper);
    if sign(f0) == sign(f1)
        bubble_radius = equivalent_bubble_radius;
        bubble_height = bubble_radius / 2;
        return;
    end

    try
        H = fzero(volume_equation, [H_lower, H_upper]);
    catch ME
        warning('fzero failed: %s. Using the equivalent radius as the bubble radius.', ME.message);
        bubble_radius = equivalent_bubble_radius;
        bubble_height = bubble_radius / 2;
        return;
    end

    bubble_radius = sqrt(H^2 + bubble_base_radius^2);
    bubble_height = H;
end
