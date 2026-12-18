% ABBA - Agent-Based Boiling Analytics
% Version 2.0
% Copyright (c) 2024-2026 The ABBA authors.
% Authors: Jiajun Wang, Masahiro Iwai, Akiko Kaneko, Biao Shen
%
% Released under the MIT License; see LICENSE at the repository root.

function export_single_bubble_cycles_columns(attempt_folder, DeltaT, timestamp)
% EXPORT_SINGLE_BUBBLE_CYCLES_COLUMNS  Single-bubble configuration: split
%   the equivalent-radius history in active_bubble_data into bubble cycles
%   and write single_bubble_cycles_columns_<ts>_DeltaT_<dT>.csv with columns
%   time_ms, cycle1, cycle2, ..., mean_radius_mm (radii in mm).
%   A new cycle starts where r_eq drops below 0.2 times its previous value.
%   Inputs:  attempt_folder; DeltaT [K]; timestamp label

    data_dir = fullfile(attempt_folder, 'data', sprintf('DeltaT_%.2f', DeltaT));
    in_file = fullfile(data_dir, sprintf('active_bubble_data_%s_DeltaT_%.2f.csv', timestamp, DeltaT));

    if ~isfile(in_file)
        warning('[single bubble export] %s not found', in_file);
        return;
    end

    T = readtable(in_file);

    if ~all(ismember({'Time','r_eq'}, T.Properties.VariableNames))
        warning('[single bubble export] Required columns Time or r_eq not found.');
        return;
    end

    if ismember('site_id', T.Properties.VariableNames)
        ids = unique(T.site_id);
        ids = ids(~isnan(ids));
        if ~isempty(ids)
            T = T(T.site_id == ids(1), :);
        end
    end

    T = sortrows(T, 'Time');

    time = T.Time;
    req  = T.r_eq;

    valid = isfinite(time) & isfinite(req) & req > 0;
    time = time(valid);
    req  = req(valid);

    if numel(req) < 3
        warning('[single bubble export] Not enough active bubble data.');
        return;
    end

    starts = 1;
    reset_ratio = 0.2;

    for i = 2:numel(req)
        if req(i) < reset_ratio * req(i-1)
            starts(end+1) = i; %#ok<AGROW>
        end
    end

    % The last segment has no following reset and is kept as an incomplete cycle.
    n_cycles = numel(starts);
    cycles_t = cell(n_cycles, 1);
    cycles_r = cell(n_cycles, 1);

    max_len = 0;

    for k = 1:n_cycles
        s = starts(k);

        if k < n_cycles
            e = starts(k+1) - 1;
        else
            e = numel(req);
        end

        cycles_t{k} = (time(s:e) - time(s)) * 1000;
        cycles_r{k} = req(s:e) * 1000;

        max_len = max(max_len, numel(cycles_t{k}));
    end

    % Common time column: that of the longest cycle.
    len_list = cellfun(@numel, cycles_t);
    [~, i_longest] = max(len_list);

    out = table();
    out.time_ms = cycles_t{i_longest}(:);

    for k = 1:n_cycles
        col = nan(max_len, 1);
        col(1:numel(cycles_r{k})) = cycles_r{k};
        out.(sprintf('cycle%d', k)) = col;
    end

    out_file = fullfile(data_dir, sprintf('single_bubble_cycles_columns_%s_DeltaT_%.2f.csv', timestamp, DeltaT));
    writetable(out, out_file);

    n_complete = max(n_cycles - 1, 0);

    fprintf('[single bubble export] %d complete cycles and 1 incomplete cycle exported: %s\n', ...
    n_complete, out_file);
end
