# ABBA — Agent-Based Boiling Analytics

ABBA computes the wall heat flux of saturated nucleate pool boiling from individual
bubble events. Each nucleation site is an agent that waits, nucleates, grows, merges
with its neighbours and departs; the heat removed by natural convection, microlayer
evaporation and transient conduction after departure is summed over the heater at
every timestep.

This repository holds two versions, each under its own tag:

| Tag | Used in | Archive |
|---|---|---|
| `v2.7` (this version) | J. Wang, M. Iwai, A. Kaneko, B. Shen, A bubble-agent framework for nucleate pool boiling with a traceable chain from individual bubble events to the wall heat flux, *International Journal of Heat and Mass Transfer* 277 (2027) 130028, https://doi.org/10.1016/j.ijheatmasstransfer.2026.130028 | https://doi.org/10.5281/zenodo.25368512 |
| `v2.0` | J. Wang, M. Iwai, A. Kaneko, B. Shen, Agent-based modeling of nucleate pool boiling (Parametric study of the effects of nucleation site density and bubble waiting time on heat transfer performance), *Mechanical Engineering Letters* 12 (2026) 26-00412, https://doi.org/10.1299/mel.26-00412 | https://doi.org/10.5281/zenodo.25368505 |

The code contains the parts that the calculations of these articles use. Comments
are in English, and each file starts with a short description and the equation
numbers of the *International Journal of Heat and Mass Transfer* article that it
implements.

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
  `random_setup.master_seed`: the seed of the first attempt, Eq. (35).
- `calculation_setup.single_site_center`: `true` for a single bubble at the centre
  of the heater.
- `postprocessing_setup`: which per-bubble and per-site files are written.

As delivered, each attempt runs the nine superheats from 5.0 K to 18.0 K in turn,
on water at atmospheric pressure on a copper heater 70 mm in diameter. In the
article, each attempt covered a single superheat, so that the superheats could be
computed in parallel: attempt `a` at a superheat corresponds to `T_w_start` =
373.15 K + superheat, `T_n` = 1, `loop_number` = 1 and `master_seed` = `a − 1`.
A single run took 5 to 17 minutes, depending on the superheat.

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

Please cite the article that used the version you run; see the table above and
`CITATION.cff`. To refer to the code itself, use the Zenodo DOI of that version.
