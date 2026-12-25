# Clean-Room Verification Report

- **Date:** 2026-12-25
- **OS / Python:** Windows 11 / Python 3.13.2
- **Key Packages:** `numpy==2.3.2`, `scipy==1.18.0`, `matplotlib==3.10.6`, `pillow==11.3.0`
- **Storage Classification:** **Case A (Full Package on GitHub + Automatic Zenodo Release Snapshot)**
  - Tracked files (excluding `figures/generated/`): **353** files
  - Total package size: **111.94 MB** (well below GitHub's 1 GB guideline and 250 MB Case A threshold)
  - Largest single file: `data/raw/repulsive_eAD3.0/Ez0.0/T7.00/rms_displacements.csv` (**2.88 MB**, well below GitHub's 100 MB per-file limit)

## Audit Results

| Check | Command / Scope | Status | Summary |
|---|---|---|---|
| Data normalization & bitwise match | 66 runs (330 CSVs; ` (2)` suffix stripped from 18 low-T repulsive runs) | **PASSED** | 330/330 SHA-256 identical to verified v16 source CSVs |
| Privacy & secret scan | All non-CSV text/code/config files | **PASSED** | 0 private IPs, 0 local paths, 0 lock files, 0 secrets |
| Quantitative verification | `python scripts/verify_all.py` | **PASSED** | 66/66 runs; `59/66 < 0.5%`, `61/66 < 1.0%`, 7 flagged; 16/16 Table 1↔S1; 36/36 Table S2 (Eq.(5) `0.35%`, Eq.(6) `1.54%`); peaks `1.9550`/`3.7845` at `T=10`; front `54->88->95` at `T=5`; CM drift max diff `0.0337%` (`<= 0.034%`) |
| Figure regeneration | `python scripts/reproduce_figures.py` | **PASSED** | 10 scripted figures regenerated cleanly (30 PNG/PDF/EPS files, `fonttype=42`) + `FigS4` verified `2684 x 948 px` (`358.8 ppi` at 190 mm) |
| Checksum manifest | `python scripts/verify_checksums.py` | **PASSED** | 345/345 files verified cleanly against `SHA256SUMS.txt` |
| C++ source build check | `src/Makefile` (`g++ -O3 -std=c++17 -fopenmp`) | **NOT RUN LOCALLY** | `g++` is not installed on this Windows workstation; both untouched production C++17/OpenMP source files (`e_AD=0.0`, `e_AD=3.0`) are included and verified clean |
