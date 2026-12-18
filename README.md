# ABBA — Agent-Based Boiling Analytics

ABBA computes the wall heat flux of saturated nucleate pool boiling from individual
bubble events. Each nucleation site is an agent that waits, nucleates, grows, merges
with its neighbours and departs; the heat removed by natural convection, microlayer
evaporation and transient conduction after departure is summed over the heater at
every timestep.

This is version 2.0, used in

J. Wang, M. Iwai, A. Kaneko, B. Shen, Agent-based modeling of nucleate pool boiling
(Parametric study of the effects of nucleation site density and bubble waiting time
on heat transfer performance), *Mechanical Engineering Letters* 12 (2026) 26-00412,
https://doi.org/10.1299/mel.26-00412

The code contains the parts that these calculations use. Comments are in English,
and each file starts with a short description and the equation numbers of the
article on version 2.7 (J. Wang, M. Iwai, A. Kaneko, B. Shen, *International Journal
of Heat and Mass Transfer* (2026) 130028,
https://doi.org/10.1016/j.ijheatmasstransfer.2026.130028), which describes the
model in full.

## Differences from version 2.7

Version 2.0 computes the same model as version 2.7 except for the following:

- **Area partition.** Bubble footprints and quenching discs overlap at random on the
  heater, and the overlap of the footprints with each other reduces the microlayer
  heat by the factor A_b / A_b,raw (`postprocessing/heat_flux_total.m`). In version
  2.7 the footprints exclude each other.
- **Coalescence.** Two bubbles touch when their horizontal distance is less than the
  sum of their radii; the merged equivalent radius is capped at 0.95 of the
  departure radius; and the merge transition time is capped at its value for the
  mean departure radius (`agent/coalescence/coalescence_delay.m`). Version 2.7
  measures the distance between the sphere centres, conserves the merged volume and
  lets a merged bubble that has reached its departure radius depart in the same
  timestep.
- **Profile values.** λ′ = 1.2 μm, C_q,r = 1.5, C_ml = 0.00443 and a characteristic
  length of 0.03 m for natural convection; a site does not nucleate under a bubble
  that has reached 0.9 of its departure radius, and such a bubble does not merge;
  an attempt stops after three nucleations per site and 40 % of the simulated time.

## Requirements

MATLAB R2020a or later, base product only.

## Layout

```
ABBA.m                     main script: attempt loop, superheat loop, timestep loop
abba_version.m             version string
profile/properties.json    input: fluid properties, model values and run settings
agent/                     nucleation, growth, departure, coalescence, bubble geometry
scenario/                  natural convection, evaporation coefficient, quenching radius
postprocessing/            wall heat transfer and area partition, statistics, output files
```

## Running

Run `ABBA` in MATLAB in this folder, or `matlab -batch "ABBA"` from a shell. The
output is written to `results/attempt_<n>_<timestamp>/`, with `n` counting on from
the attempts already in `results/`.

Settings in `profile/properties.json`:

- `parameters.condition.temperature_sweep`: `T_w_start` and `T_w_interval` (K) and
  the number of superheats `T_n`; the superheat is `T_w − 373.15 K`.
- `calculation_setup.loop_number`: the number of attempts;
  `random_setup.master_seed`: the seed of the first attempt.
- `parameters.condition.nucleation_departure.hibiki_lambda`: λ′, which sets the
  nucleation site density.
- `parameters.condition.substrate_recovery`: `k_s` and `alpha_s`, the thermal
  conductivity and diffusivity of the heater, which set the waiting time.

As delivered, five attempts each run the nine superheats from 5.0 K to 18.0 K in
turn, on water at atmospheric pressure on a copper heater 70 mm in diameter. In the
article, each attempt covered a single superheat: attempt `a` at a superheat
corresponds to `T_w_start` = 373.15 K + superheat, `T_n` = 1, `loop_number` = 1
and `master_seed` = `a − 1`.

## Output

| File | Content |
|---|---|
| `steady_state_results_<ts>.csv` | time-averaged wall heat flux and its partition at each superheat |
| `data/DeltaT_<dT>/heatflux_data_<ts>_DeltaT_<dT>.csv` | wall heat flux and area fractions at each timestep |
| `data/DeltaT_<dT>/active_bubble_data_<ts>_DeltaT_<dT>.csv` | position and size of the attached bubbles |
| `site_fate_summary_<ts>.csv` | nucleations, departures and merges at each site |
| `data/DeltaT_<dT>/single_bubble_cycles_columns_<ts>_DeltaT_<dT>.csv` | bubble cycles in the single-bubble configuration |
| `properties_<ts>.json` | the Profile as run |

## Licence

MIT; see `LICENSE`. ABBA originates from Masahiro Iwai's undergraduate project,
"Numerical simulation of nucleate boiling using bubble tracking method" (University
of Tsukuba).

## Citation

Please cite the article above; see `CITATION.cff`.
