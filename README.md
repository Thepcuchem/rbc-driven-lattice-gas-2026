# Nonlinear Transport and Cluster Morphology in a Driven Interacting Lattice Gas

Reproducibility package (data, simulation source code, verification scripts, and figure generators) supporting the *Physica A* manuscript:

> **Nonlinear transport and cluster morphology in a driven interacting lattice gas inspired by red blood cell suspensions**
> Pisit Lerttanakij¹, Brian Olson², Ras B. Pandey², and Pornthep Sompornpisut¹*
> ¹ Center of Excellence in Computational Chemistry, Department of Chemistry, Faculty of Science, Chulalongkorn University, Bangkok, Thailand
> ² School of Mathematics and Natural Sciences, University of Southern Mississippi, Hattiesburg, Mississippi, United States
> * Corresponding author: `pornthep.s@chula.ac.th`

---

## Repository Contents

- `src/` — Original C++17/OpenMP kinetic Monte Carlo simulation code (`blood_cells_simulation_51_eAD0.0.cpp` and `blood_cells_simulation_51_eAD3.0.cpp`) and `Makefile`.
- `data/raw/` — All **66** verified `10^6` MCS production datasets (330 CSV files: 36 neutral `e_AD = 0.0` runs + 30 repulsive `e_AD = 3.0` runs).
- `data/processed/` — Reproducible summary CSV tables corresponding to Manuscript Table 1, Supplementary Tables S1 & S2, and cumulative CM drift validation.
- `data/data_dictionary.md` — Complete column definitions, units, and stationarity audit rules.
- `scripts/` — Self-contained, relative-path Python scripts for numerical verification (`verify_all.py`), figure regeneration (`reproduce_figures.py`), and checksum validation (`verify_checksums.py`).
- `figures/` — Author-provided 3D largest-cluster visualization (`FigS4_cluster_snapshots_3D.png`, `2684 x 948 px`) and instructions for regenerating `Figs. 1-7` and `S1-S3`.
- `docs/PROTOCOL.md` — Model Hamiltonian, Ising reference mapping, boundary/layer-cap rules, and stationarity categories.
- `SHA256SUMS.txt` & `VERIFICATION_REPORT.md` — Integrity checksums and clean-room audit log.

---

## Quickstart: Clean-Room Reproduction

### 1. Environment Setup
```bash
python -m pip install -r requirements.txt
```

### 2. Verify Data Integrity (SHA-256)
```bash
python scripts/verify_checksums.py
```

### 3. Recompute Summary Tables & Assert All Manuscript Numbers
```bash
python scripts/verify_all.py
```
This recomputes `data/processed/*.csv` directly from `data/raw/` and verifies:
- 66/66 production runs loaded (`59/66 < 0.5%`, `61/66 < 1.0%` imbalance, 7 flagged low-T runs).
- 16/16 Table 1 rows match Table S1 identically.
- 36/36 neutral runs in Table S2 (Eq. (5) local consistency check max deviation `0.35%`; Eq. (6) at fixed `rho_b = 0.419` max error `1.54%` over `0.20 <= xi <= 2.00`).
- Repulsive current maxima at sampled `T = 10.0` (`1.9550` at `E_z = 1.0`, `3.7845` at `E_z = 2.0`) and half-density front shift at `T = 5.0` (`z_{1/2} = 54 -> 88 -> 95`).
- Cumulative longitudinal CM drift agrees with `L_z * j_A / <N_A>` within `0.034%` over `t in [0.8e6, 1.0e6]` MCS.

### 4. Regenerate All 10 Scripted Figures (PNG 300 DPI + Vector PDF + Vector EPS)
```bash
python scripts/reproduce_figures.py
```
Outputs are written to `figures/generated/`.

### 5. Compile C++17 / OpenMP Simulation Code (Optional)
```bash
cd src && make
```

---

## Licensing

- **Code** (`src/`, `scripts/`): MIT License (see [`LICENSE`](LICENSE)).
- **Data & Figure Assets** (`data/`, `figures/`): Creative Commons Attribution 4.0 International — CC BY 4.0 (see [`DATA_LICENSE`](DATA_LICENSE)).

## Citation

See [`CITATION.cff`](CITATION.cff) and [`.zenodo.json`](.zenodo.json). Once archived on Zenodo, the persistent Zenodo DOI will be linked here and in the *Physica A* Data Availability statement.
