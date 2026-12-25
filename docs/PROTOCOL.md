# Simulation Protocol & Model Specification

## 1. Geometry & Species
- Simple cubic lattice: `L_x x L_y x L_z = 30 x 30 x 100` (`N_sites = 90,000`, cross-sectional area `A = 900`).
- Hard-core exclusion (at most one particle per site): species A (RBC-inspired active particle, initial volume fraction `v_A = 0.45`, 405 particles per layer, `N_0 = 40,500`) and unoccupied plasma sites D (`v_D = 0.55`). White blood cells (`v_B = 0`) and platelets (`v_C = 0`) are disabled.

## 2. Interactions & Equilibrium Ising Reference
- Intra-species couplings `e_AA = e_DD = 0.0`; A-D interfacial coupling `e_AD in {0.0, 3.0}` (stored as integer `E_INT_10 = 10 * e_AD` in C++).
- Exact nearest-neighbor exchange energy change: `Delta V_AD = 2 * e_AD * [n_A(i) - n_A(j)]`.
- Static Ising mapping `J = e_AD / 2`: for `e_AD = 3.0` (`J = 1.5`), the equilibrium 3D simple cubic Ising critical temperature reference is `T_c^{eq} = 4.511524 * 1.5 ~= 6.77` (`k_B = 1`).

## 3. Dynamics, Boundaries & Layer-Cap Rule
- Directional bias `E_z` along `+z`: `Delta E = Delta V_AD - E_z * Delta z`, Metropolis probability `P = min[1, exp(-Delta E / T)]`.
- Random sequential updates with Xoshiro256++ PRNG: `N(t)` move attempts per MCS.
- Periodic boundaries in `x, y`; rigid impenetrable wall at `z < 1`; absorbing open sink at `z = 100 -> 101`.
- Source replenishment: every accepted `z = 1 -> 2` hop immediately replenishes the vacated site at `z = 1` (subject to layer cap and nominal global limit `N_max = 41,400`).
- Per-layer occupancy cap (`N_A(z_target) < 405`, i.e., `rho_A(z) <= 0.45`): checked on every internal move before Metropolis acceptance. Consequently:
  1. Total occupancy cannot exceed `100 x 405 = 40,500`, so `N_max = 41,400` is non-binding under the `0.45` cap (it would activate only if the layer cap exceeded `0.46`).
  2. Lateral hops (`Delta z = 0`) inside any full layer (`N_A(z) = 405`) are also rejected.

## 4. Stationarity Audit Categories (All 66 Runs at 10^6 MCS)
Using unrounded rates `100 * |j_in - j_out| / j_A`:
- **59 / 66** runs satisfy `< 0.5%` imbalance (**61 / 66** satisfy `< 1.0%`).
- **7 flagged low-temperature repulsive runs (`e_AD = 3.0, T <= 4.0`)**:
  - *Ongoing evaporation transients* (`j_out > j_in`): `E_z = 0.0` at `T = 1.0` (`135.80%`), `T = 2.0` (`134.36%`), `T = 3.0` (`51.12%`), `T = 4.0` (`4.06%`).
  - *Rare-event counting noise*: `E_z = 1.0, T = 1.0` (`2.76%`; 250 vs. 257 events).
  - *Small residual drift*: `E_z = 1.0, T = 2.0` (`0.73%`) and `E_z = 2.0, T = 2.0` (`0.88%`).
