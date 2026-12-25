# Figures Directory

- `FigS4_cluster_snapshots_3D.png` is the author-provided 3D largest-cluster visualization raster (`2684 x 948 px`, corresponding to `358.8 ppi` at 190 mm width and `426.0 ppi` at 6.3 in width).
- All 10 scripted figures (`Figs. 1-7` and `Figs. S1-S3`) in 300-DPI PNG, Vector PDF, and Vector EPS (`fonttype=42`) can be regenerated directly from `data/raw/` by running:

```bash
python scripts/reproduce_figures.py
```

Generated outputs are written to `figures/generated/` (excluded from git tracking via `.gitignore`).
