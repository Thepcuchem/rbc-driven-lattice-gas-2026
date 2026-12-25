# Data Dictionary

All production simulations were run on a `30 x 30 x 100` simple cubic lattice (`A = 900` sites per layer, `N_sites = 90,000`) for `t_max = 10^6` Monte Carlo steps (MCS), with asymptotic observables averaged over `t in [0.8 x 10^6, 1.0 x 10^6]` MCS (`2 x 10^5` steps per realization).

## 1. Raw Run Files (`data/raw/<medium>/Ez<Ez>/T<T>/`)

There are **66** production run directories:
- `neutral_eAD0.0/`: 36 runs (`E_z in {0.0, 1.0, 2.0, 3.0}`, `T in {1, 2, 3, 4, 5, 7, 15, 20, 25}`, `n = 20` independent realizations each).
- `repulsive_eAD3.0/`: 30 runs (`E_z in {0.0, 1.0, 2.0}`, `T in {1, 2, 3, 4, 5, 7, 10, 15, 20, 25}`; `n = 20` for `T in {1, 2, 3, 4, 5, 10}`, `n = 50` for `T in {7, 15, 20, 25}`).

Each run directory contains 5 CSV files:

| File | Key Columns Used | Units / Description |
|---|---|---|
| `asymptotic_flux.csv` | `sample`, `in_A`, `out_A`, `net_A` | Per-realization inflow rate `j_in` (`z=1->2`), outflow rate `j_out` (`z=100->101`), and net current `j_A = (j_in + j_out)/2` in `cells/MCS` over `t in [0.8e6, 1.0e6]`. |
| `density_profiles.csv` | `sample`, `z`, `rho_A` | Asymptotic layer occupancy `rho_A(z) = <N_A(z)> / 900` for `z = 1..100` (dimensionless, capped at `<= 0.45`). |
| `cluster_summary.csv` | `sample`, `step`, `top1_m`, `top1_rg` | Largest nearest-neighbor A-cluster mass `M_1` (cells) and periodically unwrapped radius of gyration `R_{g,1}` (lattice units) across 10 equally spaced snapshots in `[0.8e6, 1.0e6]`. |
| `flux_vs_time.csv` | `step`, `sample`, ... | Time-resolved boundary flux trajectories across `10^6` MCS. |
| `rms_displacements.csv` | `step`, `sample`, `rms_A_x`, `rms_A_y`, `rms_A_z`, `rms_A_tot`, `cm_A_z`, `cm_A_tot` | Uncentered resident-particle RMS displacements and cumulative collective displacement `Delta R_CM(t)` (lattice units) at 466 sampling times from `t = 1` to `10^6` MCS. |

## 2. Processed Summary Tables (`data/processed/`)

Generated deterministically by `python scripts/verify_all.py`:
- `table1_representative_16runs.csv`: Matches Table 1 of the manuscript (16 stationary conditions, all `< 0.35%` inflow-outflow imbalance).
- `tableS1_all66_runs_stationarity.csv`: Matches Table S1 of the Supplementary Material (all 66 runs, unrounded relative imbalance `100 * |j_in - j_out| / j_A`, and stationarity flags for the 7 low-T repulsive cases with imbalance `>= 0.5%`).
- `tableS2_neutral36_meanfield.csv`: Matches Table S2 (all 36 neutral runs comparing simulated `j_A` against Eq. (6) at fixed `rho_b = 0.419`, Eq. (6) at per-run plateau `rho_b`, and Eq. (5) local layer-to-layer consistency check over `z in [50, 85]`).
- `cm_drift_validation_6runs.csv`: Compares cumulative longitudinal drift slope `v_CM = d(Delta R_{CM,z})/dt` against `L_z * j_A / <N_A>` over `t in [0.8e6, 1.0e6]` MCS for `e_AD = 3.0`, `T in {7.0, 15.0}`, `E_z in {0.0, 1.0, 2.0}`.
