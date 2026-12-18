% ABBA - Agent-Based Boiling Analytics
% Version 2.0
% Copyright (c) 2024-2026 The ABBA authors.
% Authors: Jiajun Wang, Masahiro Iwai, Akiko Kaneko, Biao Shen
%
% Released under the MIT License; see LICENSE at the repository root.

function [r, data, bubble_merger] = coalescence_delay( ...
    r, data, i, r_max, t, f_micro, f_dry, bubble_merger, condition)
% COALESCENCE_DELAY  Pairwise coalescence of attached bubbles with a
%   finite merge transition time, Eqs. (14)-(15).
%   On contact, bubbles i and j are registered as a pending pair; they
%   merge only if they are still attached and in contact after the
%   transition time tau_merge. A bubble close to its departure radius
%   (r_b >= coalescence_near_departure_frac * r_d) does not start a merge.
%   Inputs:  r, data      bubble and site state structs
%            i            index of the bubble being processed
%            r_max        mean departure radius (neighbour search range)
%            t            current time [s]
%            f_micro, f_dry  footprint radius tables, Eq. (6)
%            bubble_merger   running count of merges
%            condition    flattened Profile parameters
%   Outputs: updated r, data and bubble_merger.

    if data.site_status(i) ~= 1
        return;
    end

    near_dep_frac = condition.coalescence_near_departure_frac;

    % Resolve the pending partner of i first; i starts no new merge while pending.
    j0 = data.pending_partner(i);
    if j0 ~= 0
        valid = (j0 >= 1) && (j0 <= numel(data.site_status)) && ...
                data.site_status(j0) == 1;
        in_contact = false;
        if valid
            d0 = hypot(data.x_site(i) - data.x_site(j0), ...
                       data.y_site(i) - data.y_site(j0));
            in_contact = d0 < (r.b(i) + r.b(j0));
        end

        if ~valid || ~in_contact
            data = local_clear_pending(data, i);
            data = local_clear_pending(data, j0);
        elseif (t - data.pending_t0(i)) >= data.pending_tau(i)
            [r, data, bubble_merger] = local_commit_pairwise( ...
                i, j0, r, data, f_micro, f_dry, t, bubble_merger);
            data = local_clear_pending(data, i);
            data = local_clear_pending(data, j0);
            return;
        else
            return;
        end
    end

    xi = data.x_site(i);
    yi = data.y_site(i);

    % Candidate neighbours: attached bubbles within 2*r_max in x and y.
    real_active = find(data.site_status(:)' == 1);
    real_active(real_active == i) = [];
    if isempty(real_active), return; end

    xj_all = data.x_site(real_active);
    yj_all = data.y_site(real_active);
    mask   = abs(xj_all(:)' - xi) <= 2*r_max & abs(yj_all(:)' - yi) <= 2*r_max;
    candidates = real_active(mask);

    for c = 1:numel(candidates)
        j = candidates(c);
        if j <= i,                   continue; end
        if data.site_status(j) ~= 1, continue; end

        % Contact: horizontal distance between the bubble centres.
        dist = hypot(xi - data.x_site(j), yi - data.y_site(j));
        if dist >= (r.b(i) + r.b(j)), continue; end

        if r.b(i) >= near_dep_frac * r.departure(i) || ...
           r.b(j) >= near_dep_frac * r.departure(j)
            continue;
        end

        if data.pending_partner(j) ~= 0
            continue;
        end

        tau = local_merge_tau(r.eq(i), r.eq(j), condition);
        if tau <= 0
            [r, data, bubble_merger] = local_commit_pairwise( ...
                i, j, r, data, f_micro, f_dry, t, bubble_merger);
        else
            data.pending_partner(i) = j;
            data.pending_t0(i)      = t;
            data.pending_tau(i)     = tau;
            data.pending_partner(j) = i;
            data.pending_t0(j)      = t;
            data.pending_tau(j)     = tau;
        end
        break;
    end
end

function tau = local_merge_tau(Ri, Rj, cond)
% Merge transition time, Eq. (14):
%   tau = C_merge * sqrt(rho_l/sigma) * R_red^1.5,  R_red = Ri*Rj/(Ri+Rj).
%   Returns 0 (immediate merge) when C_merge <= 0. Capped at
%   merge_tau_max, the value for R_red equal to the mean departure radius.
    C = cond.merge_transition_coefficient;
    if C <= 0
        tau = 0; return;
    end
    Rred = (Ri * Rj) / max(Ri + Rj, eps);
    tau  = C * cond.merge_tau_K * Rred^1.5;
    if cond.merge_tau_max > 0
        tau = min(tau, cond.merge_tau_max);
    end
end

function data = local_clear_pending(data, k)
    if k >= 1 && k <= numel(data.pending_partner)
        data.pending_partner(k) = 0;
        data.pending_t0(k)      = 0;
        data.pending_tau(k)     = 0;
    end
end

function [r, data, bubble_merger] = local_commit_pairwise(surv, ret, r, data, f_micro, f_dry, t, bubble_merger)
% Merge of two attached bubbles, Eq. (15), with the merged equivalent
% radius capped at 0.95 of the departure radius. The merged bubble keeps
% index surv at the mass-weighted centroid; ret is retired and its site
% starts a new waiting period.
    xi = data.x_site(surv); yi = data.y_site(surv);

    new_r_max = max(r.departure(surv), r.departure(ret));
    new_r_eq  = (r.eq(surv)^3 + r.eq(ret)^3)^(1/3);

    % Optional merge log (postprocessing_setup.save_merge_log).
    global MERGE_LOG
    if isstruct(MERGE_LOG) && MERGE_LOG.on
        MERGE_LOG.rows(end+1,:) = [t, surv, ret, r.eq(surv), r.eq(ret), ...
            r.departure(surv), r.departure(ret), new_r_eq, new_r_max, ...
            hypot(xi - data.x_site(ret), yi - data.y_site(ret)), ...
            data.h(surv) - data.h(ret), r.t_g(surv)];
    end
    % The merge log above records the uncapped radius (r_eq_full).
    new_r_eq  = min(new_r_eq, 0.95 * new_r_max);
    new_r_ml  = new_r_max * f_micro(new_r_eq / new_r_max);
    new_r_dry = new_r_max * f_dry(new_r_eq / new_r_max);
    new_r_base = max(min(max(new_r_ml, new_r_dry), new_r_eq), 0);
    [new_r_b, new_h] = bubble_geometry(new_r_eq, new_r_base);

    mi = data.mass(surv); mj = data.mass(ret);
    if (mi + mj) > 0
        new_x = (mi*xi + mj*data.x_site(ret)) / (mi + mj);
        new_y = (mi*yi + mj*data.y_site(ret)) / (mi + mj);
    else
        new_x = 0.5*(xi + data.x_site(ret));
        new_y = 0.5*(yi + data.y_site(ret));
    end

    r.eq(surv)        = new_r_eq;
    r.ml(surv)        = new_r_ml;  r.ml_new(surv)  = new_r_ml;
    r.dry(surv)       = new_r_dry; r.dry_new(surv) = new_r_dry;
    r.base(surv)      = new_r_base;
    r.b(surv)         = new_r_b;
    r.eq_new(surv)    = new_r_eq;
    r.departure(surv) = new_r_max;

    data.x_site(surv) = new_x;
    data.y_site(surv) = new_y;
    data.h(surv)      = new_h;
    data.mass(surv)   = mi + mj;

    data.site_status(ret) = 0;
    data.detached(ret)    = 1;
    data.timekeep(ret)    = t;

    if isfield(data,'fate_retired'),  data.fate_retired(ret)   = data.fate_retired(ret)   + 1; end
    if isfield(data,'fate_survivor'), data.fate_survivor(surv) = data.fate_survivor(surv) + 1; end

    bubble_merger = bubble_merger + 1;
end
