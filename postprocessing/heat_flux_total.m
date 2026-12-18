% ABBA - Agent-Based Boiling Analytics
% Version 2.0
% Copyright (c) 2024-2026 The ABBA authors.
% Authors: Jiajun Wang, Masahiro Iwai, Akiko Kaneko, Biao Shen
%
% Released under the MIT License; see LICENSE at the repository root.

function [Q_fc, Q_ml, Q_q, A_fc_ratio, q_ave, A_q_ratio, A_b_ratio] = ...
    heat_flux_total(h_fc, h_ev, k_l, a_l, C_ml, r_q, t, max_diameter, r, data, cond, DeltaT)
% HEAT_FLUX_TOTAL  Wall heat-transfer rates and area partition at time t.
%   Quenching flux of each departure event, Eqs. (23)-(25); area partition
%   between bubble footprints, quenching discs (age priority) and free
%   wall with random overlap (version 2.0, see below); natural
%   convection, Eqs. (16)-(18); microlayer,
%   Eq. (22) assembled by Eq. (32); quenching, Eq. (33); total, Eq. (34).
%   Inputs:  h_fc  natural-convection coefficient [W/m^2/K]
%            h_ev  evaporation coefficient [W/m^2/K]
%            k_l, a_l  liquid conductivity [W/m/K] and diffusivity [m^2/s]
%            C_ml  microlayer wedge coefficient; r_q  quenching radius [m]
%            t  time [s]; max_diameter  heater diameter [m]
%            r, data  bubble and site state; cond  Profile parameters
%            DeltaT  wall superheat [K]
%   Outputs: Q_fc, Q_ml, Q_q  heat-transfer rates [W]; q_ave  wall heat flux [W/m^2];
%            A_fc_ratio, A_q_ratio, A_b_ratio  area fractions of the heater.

    A_total = pi * (max_diameter/2)^2;

    % Quenching events: departed sites still in their waiting period whose
    % transient flux exceeds natural convection, Eqs. (23)-(24).
    A_q_single = 0;
    detached_idx = find(data.detached == 1 & data.site_status == 0);
    agp_q = []; agp_a = []; agp_age = [];
    for i = detached_idx'
        t_elapsed = t - data.timekeep(i);
        if t_elapsed > 0
            q_q  = cond.quench_flux_coefficient * k_l * DeltaT / ...
                   sqrt(pi * a_l * t_elapsed);
            q_fc = h_fc * DeltaT;
            if q_q > q_fc
                A_q_i = pi * r_q^2;
                A_q_single = A_q_single + A_q_i;
                agp_q(end+1) = q_q; agp_a(end+1) = A_q_i; agp_age(end+1) = t_elapsed; %#ok<AGROW>
            end
        end
    end

    % Attached bubbles and their footprint area, Eq. (26).
    isolated_idx = find(data.site_status(:) == 1);

    A_b = 0;
    for j = isolated_idx'
        A_b = A_b + pi * r.base(j)^2;
    end

    % Area partition (version 2.0): bubble footprints and quenching discs
    % are laid on the heater with random (Poisson) overlap. The footprints
    % are laid first, and their mutual overlap scales the microlayer heat
    % by phi_b = A_b / A_b_raw; the quenching discs follow from the
    % youngest to the oldest event.
    A_free = A_total;
    A_b_raw = A_b;
    A_pois = A_b_raw + A_q_single;
    if A_pois > 0
        lam_pois = A_pois / A_free;
        A_fc = A_free * exp(-lam_pois);
    else
        A_fc = A_free;
    end
    A_b = A_free * (1 - exp(-A_b_raw / A_free));
    share_ml = 1; if A_b_raw > 0, share_ml = A_b / A_b_raw; end
    if isempty(agp_a)
        Q_q = 0; A_q = 0;
    else
        [~, agp_ord] = sort(agp_age);
        a_srt = agp_a(agp_ord);
        c_hi  = A_b_raw + cumsum(a_srt);
        c_lo  = [A_b_raw, c_hi(1:end-1)];
        A_eff = A_free * (exp(-c_lo/A_free) - exp(-c_hi/A_free));
        Q_q = sum(agp_q(agp_ord) .* A_eff);
        A_q = sum(A_eff);
    end

    % Natural convection, Eq. (18).
    Q_fc = h_fc * DeltaT * A_fc;

    % Microlayer heat of attached bubbles, Eqs. (22) and (32).
    b_ml  = C_ml / k_l;
    ab_ml = k_l / (h_ev * C_ml);
    Q_ml = 0;
    for i = isolated_idx'
        if r.ml(i) >= r.dry(i)
            r_dry = r.dry(i);
            r_ml  = r.ml(i);
            dr    = r_ml - r_dry;
            alpha = r_dry - ab_ml;
            if ab_ml > 1e-12 * r_dry || r_dry < 1e-15
                log_term = alpha * log((r_ml - alpha) / (r_dry - alpha));
            else
                log_term = 0;
            end
            Q_ml_i = 2 * pi * DeltaT / b_ml * (dr + log_term);
            Q_ml = Q_ml + Q_ml_i;
        end
    end
    Q_ml = Q_ml * share_ml;

    % Wall heat flux, Eq. (34), and area fractions.
    q_ave      = (Q_fc + Q_ml + Q_q) / A_total;
    A_fc_ratio = A_fc / A_total;
    A_q_ratio     = A_q     / A_total;
    A_b_ratio     = A_b     / A_total;
end
