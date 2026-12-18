% ABBA - Agent-Based Boiling Analytics
% Version 2.7
% Copyright (c) 2024-2026 The ABBA authors.
% Authors: Jiajun Wang, Masahiro Iwai, Akiko Kaneko, Biao Shen
%
% Released under the MIT License; see LICENSE at the repository root.
%
% ABBA  Main script of the agent-based nucleate pool boiling model.
%   Reads profile/properties.json, runs calculation_setup.loop_number
%   independent attempts, each sweeping the wall superheats given by
%   parameters.condition.temperature_sweep, and writes the results to
%   results/attempt_<n>_<timestamp>/. Run from the folder of this file.

clc;
clear;
close all;

project_root = fileparts(mfilename('fullpath'));
addpath(genpath(project_root));

[abba_ver, abba_release_date] = abba_version();
fprintf('ABBA version %s (%s)\n', abba_ver, abba_release_date);

%% Setup: results folder
results_folder = 'results';

if ~exist(results_folder, 'dir')
    mkdir(results_folder);
end

%% Setup: Profile
disp('...Loading variables from fluid thermophysical conditions in properties.json.');
fid = fopen('profile/properties.json', 'r');
if fid == -1
    error('Cannot open the file: profile/properties.json');
end
raw = fread(fid, inf);

fclose(fid);
jsonStr = char(raw');

disp('...Contents of properties.json:');
disp(jsonStr);

props = jsondecode(jsonStr);

params = props.parameters;

% Merge the groups of parameters.condition into one flat struct.
cond_groups = params.condition;
group_names = fieldnames(cond_groups);
condition_flat = struct();
for gi = 1:numel(group_names)
    gname = group_names{gi};
    group = cond_groups.(gname);
    if ~isstruct(group)
        error('ABBA:conditionGroup', ...
            'condition.%s is not a group struct; expected nested groups.', gname);
    end
    gfields = fieldnames(group);
    for fi = 1:numel(gfields)
        fname = gfields{fi};
        if isfield(condition_flat, fname)
            error('ABBA:conditionCollision', ...
                'Duplicate condition field "%s" while flattening group "%s".', ...
                fname, gname);
        end
        condition_flat.(fname) = group.(fname);
    end
end
params.condition = condition_flat;

% Creates the workspace variables condition, vapor and liquid.
fields = fieldnames(params);
for i = 1:numel(fields)
    assignin('base', fields{i}, params.(fields{i}));
end

disp('...Loading computational setup and conditions from "properties.json".');
cal_domain = props.calculation_domain;
cal_setup = props.calculation_setup;
postproc_setup = props.postprocessing_setup;
random_setup = props.random_setup;
conv_setup = props.convergence_setup;

postproc_setup.save_merge_log = logical(postproc_setup.save_merge_log);

%% Setup: parameter checks
if ~isscalar(condition.nucleation_exclusion_departure_frac) || ...
        ~isfinite(condition.nucleation_exclusion_departure_frac) || ...
        condition.nucleation_exclusion_departure_frac < 0
    error('ABBA: condition.nucleation_exclusion_departure_frac must be a non-negative finite scalar.');
end
if ~isscalar(condition.nucleation_exclusion_radius_factor) || ...
        ~isfinite(condition.nucleation_exclusion_radius_factor) || ...
        condition.nucleation_exclusion_radius_factor <= 0
    error('ABBA: condition.nucleation_exclusion_radius_factor must be a positive finite scalar.');
end
if ~isscalar(condition.coalescence_near_departure_frac) || ...
        ~isfinite(condition.coalescence_near_departure_frac) || ...
        condition.coalescence_near_departure_frac <= 0
    error('ABBA: condition.coalescence_near_departure_frac must be a positive finite scalar.');
end

% Centroid weight of a bubble, proportional to its volume (used when two
% bubbles merge). The constant prefactor cancels in the centroid; it is the
% value used for the calculations reported in the paper, so that results
% reproduce bit for bit.
mass_volume_factor = 4 * 11 / 3;

%% Setup: footprint radius tables, Eq. (6)
disp('...Setting up microlayer and dryout radius tables.');
bubble_radius_input = props.bubble_radius;
microlayer_radius_input = props.microlayer_radius;
dryout_radius_input = props.dryout_radius;

f_micro = @(r_val) interp1(bubble_radius_input, microlayer_radius_input, min(max(r_val,0),1), 'linear', 'extrap');
f_dry   = @(r_val) interp1(bubble_radius_input, dryout_radius_input, min(max(r_val,0),1), 'linear', 'extrap');

total_time = cal_setup.total_duration;
dt = cal_setup.time_step;

%% Setup: superheat list and attempt numbering
DeltaT_values = (condition.T_w_start - condition.T_0) + (0:(condition.T_n - 1)) * condition.T_w_interval;

base_attempt = 1;

existing_attempts = dir(fullfile(results_folder, 'attempt_*'));
if ~isempty(existing_attempts)
    attempt_nums = zeros(1, length(existing_attempts));
    for i = 1:length(existing_attempts)
        name_parts = split(existing_attempts(i).name, '_');
        attempt_nums(i) = str2double(name_parts{2});
    end
    base_attempt = max(attempt_nums) + 1;
end

loop_number = cal_setup.loop_number;

global MERGE_LOG

%% Attempt loop
for attempt_index = base_attempt:(base_attempt + loop_number - 1)
    current_attempt = attempt_index;
    while true
        ts = datetime('now','Format','yyyyMMdd_HHmmss');
        timestamp = char(ts);

        attempt_folder = fullfile(results_folder, ...
            sprintf('attempt_%d_%s', current_attempt, timestamp));

        if ~isfolder(attempt_folder)
            mkdir(attempt_folder);

            % Copy of the Profile used by this attempt.
            src_profile = fullfile('profile', 'properties.json');
            dst_profile = fullfile(attempt_folder, sprintf('properties_%s.json', timestamp));
            copyfile(src_profile, dst_profile);

            fid_ver = fopen(fullfile(attempt_folder, sprintf('version_%s.json', timestamp)), 'w');
            fprintf(fid_ver, '{\n  "software": "ABBA",\n  "version": "%s",\n  "release_date": "%s"\n}\n', ...
                abba_ver, abba_release_date);
            fclose(fid_ver);

            break;
        else
            current_attempt = current_attempt + 1;
        end
    end

    % Random-number stream of this attempt, Eq. (35).
    local_attempt = attempt_index - base_attempt + 1;
    attempt_seed = random_setup.master_seed + local_attempt - 1;
    rng(attempt_seed, random_setup.generator);

    log_folder = fullfile(attempt_folder, 'log');
    if ~exist(log_folder, 'dir')
        mkdir(log_folder);
    end
    logFileName = fullfile(log_folder, ...
        sprintf('log_attempt_%d_%s.txt', current_attempt, timestamp));

    diary(logFileName);
    fprintf('ABBA version %s (%s)\n', abba_ver, abba_release_date);
    fprintf('Logging started for attempt %d. Log file: %s\n', current_attempt, logFileName);
    fprintf('Random setup: seed_label=%s, master_seed=%d, local_attempt=%d, attempt_seed=%d, generator=%s\n', ...
        random_setup.seed_label, random_setup.master_seed, local_attempt, attempt_seed, random_setup.generator);

    tic;
    deltaT_elapsed = zeros(1, length(DeltaT_values));

    %% Superheat loop
    for idx = 1:length(DeltaT_values)
        DeltaT = DeltaT_values(idx);
        deltaT_timer = tic;

        diary off;
        deltaTLogFileName = fullfile(log_folder, ...
            sprintf('log_attempt_%d_%s_DeltaT_%.2f.txt', current_attempt, timestamp, DeltaT));
        diary(deltaTLogFileName);
        fprintf('ABBA version %s (%s)\n', abba_ver, abba_release_date);
        fprintf('=== DeltaT = %.2f K (step %d/%d, attempt %d) ===\n', ...
            DeltaT, idx, length(DeltaT_values), current_attempt);

        % Superheat-dependent closures and mean quantities.
        h_fc = natural_convection(DeltaT,condition,liquid);
        h_ev = evaporation(condition,vapor,liquid);
        r_max_mean = departure_radius(DeltaT,cal_setup,condition,vapor,liquid);

        % Growth-depletion timescale, Eq. (12).
        dT_ref = condition.growth_depletion_tc_anchor_DeltaT;
        condition.growth_depletion_tc_eff = condition.growth_depletion_tc * ...
            (r_max_mean / DeltaT) / (condition.growth_depletion_tc_anchor_rd / dT_ref);

        % Prefactor of the merge transition time, Eq. (14).
        condition.merge_tau_K   = sqrt(liquid.density / liquid.surface_tension);
        r_min = critical_radius(DeltaT,condition,liquid,vapor);
        r_quenching = quenching_radius(r_max_mean,condition);
        N_b = number_of_bubbles(DeltaT,r_min,cal_setup,cal_domain,condition,vapor,liquid);
        % Single-bubble configuration: one site at the heater centre.
        if isfield(cal_setup,'single_site_center') && cal_setup.single_site_center
            N_b = 1;
        end

        % Site coordinates (staggered lattice).
        [x_site, y_site] = generate_bubble_positions(N_b, cal_domain);
        if isfield(cal_setup,'single_site_center') && cal_setup.single_site_center
            x_site = 0; y_site = 0;
        end

        % Mean waiting time, Eq. (5).
        t_w_mean = waiting_time(liquid, condition, r_max_mean);

        % Initial waiting times and departure radii, Eq. (37).
        t_w = waiting_time_init(N_b, t_w_mean,cal_setup);
        r_max = departure_size_init(N_b, r_max_mean, cal_setup);

        radius_init = condition.initial_bubble_radius;

        time = 0:dt:total_time;

        growth_time_ave = 0;
        microlayer_time_ave = 0;
        bubble_nucleations = 0;
        bubble_cycles = 0;
        bubble_merger = 0;

        % Bubble agent state.
        r = struct(...
            'b', zeros(N_b,1), ...
            'eq', zeros(N_b,1), ...
            'ml', zeros(N_b,1), ...
            'ml_new', zeros(N_b,1), ...
            'dry', zeros(N_b,1), ...
            'dry_new', zeros(N_b,1), ...
            'base', zeros(N_b,1), ...
            'eq_new', zeros(N_b,1), ...
            'departure', r_max, ...
            't_g', zeros(N_b,1), ...
            't_ml', zeros(N_b,1) ...
        );

        % Site state.
        data = struct(...
            'site_status', zeros(N_b,1), ...
            'x_site', x_site, ...
            'y_site', y_site, ...
            'h', zeros(N_b,1), ...
            'timekeep', zeros(N_b,1), ...
            't_0', t_w, ...
            'initialized', zeros(N_b,1), ...
            'mass', zeros(N_b,1), ...
            'max_volume_growth', zeros(N_b,1), ...
            'detached', zeros(N_b,1), ...
            'pending_partner', zeros(N_b,1), ...
            'pending_t0', zeros(N_b,1), ...
            'pending_tau', zeros(N_b,1) ...
        );

        % First nucleation times, Eq. (38).
        data.t_first = rand(N_b,1) .* data.t_0;

        % Fixed cavity positions; merging moves bubbles, not sites.
        data.site_home_x = x_site(:);
        data.site_home_y = y_site(:);

        % Per-site event counters for site_fate_summary.
        if isfield(postproc_setup,'save_site_fate_summary') && postproc_setup.save_site_fate_summary
            data.fate_nuc         = zeros(N_b,1);
            data.fate_self_depart = zeros(N_b,1);
            data.fate_retired     = zeros(N_b,1);
            data.fate_survivor    = zeros(N_b,1);
            data.fate_deferred    = zeros(N_b,1);
            data.site_x0 = x_site(:);
            data.site_y0 = y_site(:);
        end

        heatflux_data = zeros(length(time), 11);

        MERGE_LOG = struct('on', postproc_setup.save_merge_log, 'rows', zeros(0,12));

        %% Timestep loop
        frame = 1;
        stop_sim = false;
        while frame <= length(time) && ~stop_sim
            t = time(frame);

            if mod(frame, 200) == 1 || frame == length(time)
                fprintf('DeltaT = %.2f K | Frame = %d/%d | Time = %.4f/%.4f s | Bubble nucleations = %d | Bubble cycles = %d | Bubble mergers = %d | Growth time ave = %.4f s\n', ...
                    DeltaT, frame, length(time), t, total_time, bubble_nucleations, bubble_cycles, bubble_merger, growth_time_ave);
            end

            % Generation candidates: temporal eligibility, Eq. (3).
            gen_idx  = find(data.initialized == 0 & data.t_first <= t);
            regen_idx = find(data.site_status == 0 & data.initialized == 1 & ...
                             data.detached == 1 & (t - data.timekeep) >= data.t_0);
            active_idx = find(data.site_status == 1);
            for i = active_idx'
                data.mass(i) = vapor.density * mass_volume_factor * (r.eq(i)^3);
            end

            % Spatial availability, Eq. (4): a candidate site inside the
            % footprint of an attached bubble waits until it is uncovered.
            if ~isempty(active_idx)
                dep_frac = condition.nucleation_exclusion_departure_frac;
                rad_fac = condition.nucleation_exclusion_radius_factor;
                cover_idx = active_idx(r.b(active_idx) >= dep_frac * r.departure(active_idx));
                cand = [gen_idx(:); regen_idx(:)];
                if ~isempty(cover_idx) && ~isempty(cand)
                    xa = data.x_site(cover_idx(:)).';
                    ya = data.y_site(cover_idx(:)).';
                    ba = rad_fac * r.base(cover_idx(:)).';
                    xc = data.x_site(cand);
                    yc = data.y_site(cand);
                    covered = any((xc - xa).^2 + (yc - ya).^2 <= ba.^2, 2);
                    blocked = cand(covered);
                    if ~isempty(blocked)
                        if isfield(data,'fate_deferred')
                            data.fate_deferred(blocked) = data.fate_deferred(blocked) + 1;
                        end
                        gen_idx   = gen_idx(  ~ismember(gen_idx,   blocked));
                        regen_idx = regen_idx(~ismember(regen_idx, blocked));
                    end
                end
            end

            % Generation (first bubble of a site).
            for i = gen_idx'
                [data, r, bubble_nucleations] = generation(data, r, i, t, radius_init, bubble_nucleations, f_micro, f_dry);
            end
            % Generation (subsequent cycles).
            for i = regen_idx'
                [data, r, bubble_nucleations] = regeneration(data, r, i, t, radius_init, bubble_nucleations, f_micro, f_dry);
            end

            % Growth, departure and coalescence of attached bubbles.
            for i = active_idx'
                [data, r] = growth(data, r, i, DeltaT, h_ev, dt, condition, liquid, vapor, f_micro, f_dry);

                if r.eq_new(i) >= r.departure(i)
                    [data, r, bubble_cycles, growth_time_ave, microlayer_time_ave] = departure(data, r, i, t, bubble_cycles, ...
                        growth_time_ave, microlayer_time_ave, t_w_mean, cal_setup, r_max_mean);
                end

                bm_before = bubble_merger;
                [r, data, bubble_merger] = ...
                    coalescence_delay(r, data, i, r_max_mean, t, f_micro, f_dry, bubble_merger, condition);
                % A merged bubble that has reached its departure radius
                % departs in the same timestep.
                if bubble_merger > bm_before && data.site_status(i) == 1 ...
                        && r.eq_new(i) >= r.departure(i)
                    [data, r, bubble_cycles, growth_time_ave, microlayer_time_ave] = departure(data, r, i, t, bubble_cycles, ...
                        growth_time_ave, microlayer_time_ave, t_w_mean, cal_setup, r_max_mean);
                end
            end

            % Wall heat transfer.
            [Q_fc, Q_ml, Q_q, A_fc_ratio, q_ave, A_q_ratio, A_b_ratio] = ...
                heat_flux_total(h_fc, h_ev, liquid.thermal_conductivity, liquid.thermal_diffusivity, condition.microlayer_thickness_factor, ...
                r_quenching, t, cal_domain.maximum_diameter, r, data, condition, DeltaT);

            % Output: heat-flux row and periodic CSV writes.
            heatflux_data(frame, :) = ...
                update_heatflux_buffers_and_files( ...
                    attempt_folder, DeltaT, t, frame, ...
                    Q_fc, Q_ml, Q_q, A_fc_ratio, q_ave, A_q_ratio, A_b_ratio, ...
                    data, r, timestamp, postproc_setup);

            % Stopping criterion.
            if frame > 1 && (mod(frame, conv_setup.check_interval_frames) == 1 || frame == length(time))
                nucleate_stop = (bubble_nucleations / max(N_b,1)) >= conv_setup.min_cycles_per_site;
                if nucleate_stop && t > conv_setup.min_time_frac * total_time
                    stop_sim = true;
                    fprintf(['Stopping: criterion=cycles_per_site cyc/site=%.3f>=%.2f | ' ...
                             't=%.3f>%.2f*total\n'], ...
                        bubble_nucleations / max(N_b,1), conv_setup.min_cycles_per_site, ...
                        t, conv_setup.min_time_frac);
                end
            end

            frame = frame + 1;
        end

        %% Output for this superheat

        save_attempt_results( ...
            attempt_folder, DeltaT, DeltaT_values, frame, ...
            heatflux_data, ...
            vapor, liquid, condition, ...
            bubble_nucleations, bubble_cycles, bubble_merger, ...
            growth_time_ave, microlayer_time_ave, ...
            timestamp);


        % Per-site summary: one row per site.
        if isfield(postproc_setup,'save_site_fate_summary') && postproc_setup.save_site_fate_summary ...
                && isfield(data,'fate_nuc')
            n_active_end = double(data.site_status(1:N_b) == 1);
            % Each nucleation should end in exactly one outcome (residual zero).
            fate_residual = data.fate_nuc(1:N_b) ...
                - (data.fate_self_depart(1:N_b) + data.fate_retired(1:N_b) ...
                   + n_active_end(:));
            n_unbalanced = sum(fate_residual ~= 0);
            if n_unbalanced > 0
                fprintf(['Site fate ledger: %d/%d sites unbalanced at DeltaT=%.2f K ' ...
                         '(event counters only, results unaffected)\n'], ...
                        n_unbalanced, N_b, DeltaT);
            end
            fate_tbl = table((1:N_b)', repmat(DeltaT,N_b,1), ...
                data.site_x0(1:N_b), data.site_y0(1:N_b), ...
                data.x_site(1:N_b),  data.y_site(1:N_b), ...
                data.fate_nuc(1:N_b), data.fate_self_depart(1:N_b), ...
                data.fate_retired(1:N_b), ...
                data.fate_survivor(1:N_b), data.fate_deferred(1:N_b), n_active_end, ...
                fate_residual, ...
                'VariableNames', {'site_id','DeltaT','x0','y0','x_last','y_last', ...
                    'n_nucleation','n_self_depart','n_retired', ...
                    'n_survivor','n_deferred','n_active_end','fate_residual'});
            fate_file = fullfile(attempt_folder, sprintf('site_fate_summary_%s.csv', timestamp));
            writetable(fate_tbl, fate_file, 'WriteMode','append', ...
                'WriteVariableNames', ~isfile(fate_file));
        end

        % Single-bubble configuration: growth curves of all cycles.
        if isfield(cal_setup, 'single_site_center') && cal_setup.single_site_center
            if ~isfield(postproc_setup, 'save_active_bubble_data') || postproc_setup.save_active_bubble_data
                export_single_bubble_cycles_columns(attempt_folder, DeltaT, timestamp);
            end
        end

        deltaT_elapsed(idx) = toc(deltaT_timer);
        fprintf('--- DeltaT = %.2f K computed in %.2f seconds (step %d/%d) ---\n', ...
            DeltaT, deltaT_elapsed(idx), idx, length(DeltaT_values));

        % Optional log of pairwise merges.
        if postproc_setup.save_merge_log
            ml_file = fullfile(attempt_folder, sprintf('merge_log_%s.csv', timestamp));
            ml_new  = ~isfile(ml_file);
            ml_fid  = fopen(ml_file, 'a');
            if ml_new
                fprintf(ml_fid, ['DeltaT,t,surv,ret,r_eq_surv,r_eq_ret,r_d_surv,r_d_ret,' ...
                    'r_eq_full,r_d_new,dist_xy,dh,t_g_surv\n']);
            end
            nml = size(MERGE_LOG.rows, 1);
            if nml > 0
                fprintf(ml_fid, '%.4f,%.6f,%d,%d,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e\n', ...
                    [repmat(DeltaT, nml, 1), MERGE_LOG.rows].');
            end
            fclose(ml_fid);
            fprintf('  Merge log: DeltaT=%.2f | pairwise merges logged=%d\n', DeltaT, nml);
        end

        fprintf('=== DeltaT = %.2f K log ended ===\n', DeltaT);
        diary off;
        diary(logFileName);
    end

    elapsed_time = toc;
    fprintf('Attempt %d completed. Computational time: %.2f seconds\n', attempt_index, elapsed_time);

    fprintf('--- Per-DeltaT timing summary (attempt %d) ---\n', attempt_index);
    for idx = 1:length(DeltaT_values)
        fprintf('    DeltaT = %.2f K : %.2f s\n', DeltaT_values(idx), deltaT_elapsed(idx));
    end
    fprintf('    Sum of per-DeltaT times: %.2f s | Attempt total (incl. overhead): %.2f s\n', ...
        sum(deltaT_elapsed), elapsed_time);

    fprintf('Logging ended for attempt %d.\n\n', attempt_index);
end

fprintf('All attempts completed.\n');

diary off;
fprintf('Logging ended. Output saved to: %s\n', logFileName);
