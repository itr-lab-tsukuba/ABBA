% ABBA - Agent-Based Boiling Analytics
% Version 2.0
% Copyright (c) 2024-2026 The ABBA authors.
% Authors: Jiajun Wang, Masahiro Iwai, Akiko Kaneko, Biao Shen
%
% Released under the MIT License; see LICENSE at the repository root.

function heatflux_row = ...
    update_heatflux_buffers_and_files( ...
        attempt_folder, DeltaT, t, frame, ...
        Q_fc, Q_ml, Q_q, A_fc_ratio, q_ave, A_q_ratio, A_b_ratio, ...
        data, r, timestamp, postproc_setup)
% UPDATE_HEATFLUX_BUFFERS_AND_FILES  Build the heat-flux row of the current
%   timestep and write the periodic CSV output.
%   heatflux_data_<ts>_DeltaT_<dT>.csv: one row every 20 frames.
%   active_bubble_data_<ts>_DeltaT_<dT>.csv: one row per attached bubble every
%   active_bubble_data_write_interval frames (if save_active_bubble_data).
%   Inputs:  output folder and labels; heat-transfer rates [W], q_ave [W/m^2]
%            and area fractions from heat_flux_total; data, r  current state;
%            postproc_setup  output options
%   Output:  heatflux_row  1-by-11 row stored in heatflux_data(frame,:):
%            t, Q_fc, Q_ml, Q_q [W], their shares of the total [%],
%            q_ave [kW/m^2], A_fc, A_q, A_b as fractions of the heater area


    heatflux_row = [t, Q_fc, Q_ml, Q_q, ...
        Q_fc/(Q_ml+Q_q+Q_fc)*100, ...
        Q_ml/(Q_ml+Q_q+Q_fc)*100, ...
        Q_q/(Q_ml+Q_q+Q_fc)*100, ...
        q_ave/1000, A_fc_ratio, A_q_ratio, A_b_ratio];

    if mod(frame, 20) == 1
        data_dir = fullfile(attempt_folder, 'data', sprintf('DeltaT_%.2f', DeltaT));
        if ~exist(data_dir, 'dir')
            mkdir(data_dir);
        end

        heatflux_filename = fullfile(data_dir, ...
            sprintf('heatflux_data_%s_DeltaT_%.2f.csv', timestamp, DeltaT));
        row_to_write = [frame, heatflux_row];

        if frame == 1
            if exist(heatflux_filename, 'file')
                delete(heatflux_filename);
            end
            header = {'Frame','Time','Q_fc','Q_ml','Q_q', ...
                'Q_fc_ratio','Q_ml_ratio','Q_q_ratio', ...
                'q_ave','A_fc_ratio','A_q_ratio','A_b_ratio'};
            writecell(header, heatflux_filename);
        end
        writematrix(row_to_write, heatflux_filename, 'WriteMode','append');
    end

    write_active = ~isfield(postproc_setup,'save_active_bubble_data') || ...
                    postproc_setup.save_active_bubble_data;

    if write_active
        interval = 20;
        if isfield(postproc_setup,'active_bubble_data_write_interval')
            interval = postproc_setup.active_bubble_data_write_interval;
        end

        if mod(frame, interval) == 1
            data_dir = fullfile(attempt_folder, 'data', sprintf('DeltaT_%.2f', DeltaT));
            if ~exist(data_dir, 'dir')
                mkdir(data_dir);
            end

            active_bubble_filename = fullfile(data_dir, ...
                sprintf('active_bubble_data_%s_DeltaT_%.2f.csv', timestamp, DeltaT));
            if frame == 1
                if exist(active_bubble_filename, 'file')
                    delete(active_bubble_filename);
                end
                header = {'Frame','Time','x_site','y_site', ...
                    'r_b','r_dry','r_ml','r_base','h','r_eq','site_id'};
                writecell(header, active_bubble_filename);
            end

            active_idx = find(data.site_status == 1);
            if ~isempty(active_idx)
                frame_col = repmat(frame, numel(active_idx), 1);
                time_col  = repmat(t, numel(active_idx), 1);
                x_col     = data.x_site(active_idx);
                y_col     = data.y_site(active_idx);
                b_col     = r.b(active_idx);
                dry_col   = r.dry(active_idx);
                ml_col    = r.ml(active_idx);
                base_col  = r.base(active_idx);
                h_col     = data.h(active_idx);

                site_col = active_idx(:);

                eq_col = r.eq(active_idx); eq_col = eq_col(:);

active_bubble_data = [frame_col, time_col, x_col, y_col, ...
                    b_col, dry_col, ml_col, base_col, h_col, eq_col, site_col];
                writematrix(active_bubble_data, active_bubble_filename, 'WriteMode','append');
            end
        end
    end
end
