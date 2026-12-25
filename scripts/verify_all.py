#!/usr/bin/env python3
"""Clean-room numerical verification & summary table generator for Physica A manuscript."""
import csv
from pathlib import Path
import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
PROC = ROOT / "data" / "processed"
FIGS4 = ROOT / "figures" / "FigS4_cluster_snapshots_3D.png"

T_AD0 = [1.0, 2.0, 3.0, 4.0, 5.0, 7.0, 15.0, 20.0, 25.0]
T_AD3 = [1.0, 2.0, 3.0, 4.0, 5.0, 7.0, 10.0, 15.0, 20.0, 25.0]

TABLE1_KEYS = [
    (0.0, 0.0, 15.0), (0.0, 1.0, 1.0), (0.0, 1.0, 5.0), (0.0, 1.0, 15.0),
    (0.0, 2.0, 1.0), (0.0, 3.0, 1.0), (0.0, 3.0, 15.0),
    (3.0, 0.0, 5.0), (3.0, 0.0, 7.0), (3.0, 0.0, 15.0),
    (3.0, 1.0, 5.0), (3.0, 1.0, 10.0), (3.0, 1.0, 15.0),
    (3.0, 2.0, 5.0), (3.0, 2.0, 10.0), (3.0, 2.0, 15.0),
]


def load_run_metrics(run_dir: Path):
    with open(run_dir / "asymptotic_flux.csv", encoding="utf-8") as f:
        af = list(csv.DictReader(f))
    with open(run_dir / "cluster_summary.csv", encoding="utf-8") as f:
        cs = list(csv.DictReader(f))
    with open(run_dir / "density_profiles.csv", encoding="utf-8") as f:
        dp = list(csv.DictReader(f))

    n = len(af)
    inA = np.array([float(r["in_A"]) for r in af])
    outA = np.array([float(r["out_A"]) for r in af])
    netA = np.array([float(r["net_A"]) for r in af])

    cs_s = {}
    for r in cs:
        cs_s.setdefault(int(r["sample"]), []).append((float(r["top1_m"]), float(r["top1_rg"])))
    m1_s = np.array([np.mean([x[0] for x in v]) for v in cs_s.values()])
    rg1_s = np.array([np.mean([x[1] for x in v]) for v in cs_s.values()])

    by_z = {}
    for r in dp:
        by_z.setdefault(int(r["z"]), []).append(float(r["rho_A"]))
    zs = np.array(sorted(by_z.keys()))
    rho_z = np.array([np.mean(by_z[z]) for z in zs])
    below = np.where(rho_z < 0.225)[0]
    z_half = int(below[0] + 1) if len(below) > 0 else 100

    in_m, out_m, j_m = float(inA.mean()), float(outA.mean()), float(netA.mean())
    imb = 100.0 * abs(in_m - out_m) / j_m if j_m > 0 else float("inf")
    return {
        "n": n, "inA": in_m, "outA": out_m,
        "jA": j_m, "jA_sem": float(netA.std(ddof=1) / np.sqrt(n)),
        "imb_pct": imb,
        "M1": float(m1_s.mean()), "M1_sem": float(m1_s.std(ddof=1) / np.sqrt(len(m1_s))),
        "Rg1": float(rg1_s.mean()), "Rg1_sem": float(rg1_s.std(ddof=1) / np.sqrt(len(rg1_s))),
        "rho_z": rho_z, "rho_bulk": float(np.mean(rho_z[19:60])),
        "rho_mean": float(rho_z.mean()), "z_half": z_half,
    }


def write_csv(path: Path, headers, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(headers)
        w.writerows(rows)


def main():
    metrics_ad0 = {
        ez: {T: load_run_metrics(RAW / "neutral_eAD0.0" / f"Ez{ez:.1f}" / f"T{T:.2f}") for T in T_AD0}
        for ez in [0.0, 1.0, 2.0, 3.0]
    }
    metrics_ad3 = {
        ez: {T: load_run_metrics(RAW / "repulsive_eAD3.0" / f"Ez{ez:.1f}" / f"T{T:.2f}") for T in T_AD3}
        for ez in [0.0, 1.0, 2.0]
    }

    # 1. Table S1 (all 66 runs) & stationarity audit
    s1_rows = []
    s1_lookup = {}
    n_lt_05, n_lt_10 = 0, 0
    flagged = []
    for ez in [0.0, 1.0, 2.0, 3.0]:
        for T in T_AD0:
            m = metrics_ad0[ez][T]
            if m["imb_pct"] < 0.5: n_lt_05 += 1
            if m["imb_pct"] < 1.0: n_lt_10 += 1
            s1_rows.append([0.0, ez, T, m["n"], f"{m['inA']:.6f}", f"{m['outA']:.6f}", f"{m['jA']:.6f}",
                            f"{m['jA_sem']:.6f}", f"{m['imb_pct']:.4f}", f"{m['M1']:.2f}", f"{m['Rg1']:.4f}",
                            f"{m['rho_mean']:.6f}", m["z_half"], ""])
            s1_lookup[(0.0, ez, T)] = (f"{m['jA']:.3f}", f"{m['M1']:,.0f}", f"{m['Rg1']:.2f}", m["z_half"])
    for ez in [0.0, 1.0, 2.0]:
        for T in T_AD3:
            m = metrics_ad3[ez][T]
            if m["imb_pct"] < 0.5: n_lt_05 += 1
            if m["imb_pct"] < 1.0: n_lt_10 += 1
            flag = "flagged_ge_0.5pct" if m["imb_pct"] >= 0.5 else ""
            if flag: flagged.append((ez, T, m["imb_pct"]))
            s1_rows.append([3.0, ez, T, m["n"], f"{m['inA']:.6f}", f"{m['outA']:.6f}", f"{m['jA']:.6f}",
                            f"{m['jA_sem']:.6f}", f"{m['imb_pct']:.4f}", f"{m['M1']:.2f}", f"{m['Rg1']:.4f}",
                            f"{m['rho_mean']:.6f}", m["z_half"], flag])
            fmt_j = ".5f" if m["jA"] < 0.001 else ".4f"
            s1_lookup[(3.0, ez, T)] = (f"{m['jA']:{fmt_j}}", f"{m['M1']:,.0f}", f"{m['Rg1']:.2f}", m["z_half"])

    assert len(s1_rows) == 66, f"Expected 66 runs, got {len(s1_rows)}"
    assert n_lt_05 == 59 and n_lt_10 == 61 and len(flagged) == 7
    write_csv(
        PROC / "tableS1_all66_runs_stationarity.csv",
        ["e_AD", "E_z", "T", "n", "j_in", "j_out", "j_A", "j_A_sem", "imbalance_pct", "M1", "Rg1", "rho_mean", "z_half", "flag"],
        s1_rows
    )

    # 2. Table 1 (16 representative stationary rows) & exact reconciliation with Table S1
    t1_rows = []
    for ead, ez, T in TABLE1_KEYS:
        m = metrics_ad0[ez][T] if ead == 0.0 else metrics_ad3[ez][T]
        assert m["imb_pct"] < 0.35, f"Table 1 case exceeds 0.35% imbalance: {(ead, ez, T, m['imb_pct'])}"
        fmt_j = ".3f" if ead == 0.0 else ".4f"
        val_tuple = (f"{m['jA']:{fmt_j}}", f"{m['M1']:,.0f}", f"{m['Rg1']:.2f}", m["z_half"])
        assert val_tuple == s1_lookup[(ead, ez, T)], f"Table 1 <-> S1 mismatch on {(ead, ez, T)}"
        t1_rows.append([ead, ez, T, f"{ez/T:.4f}", f"{m['jA']:{fmt_j}}", f"{m['jA_sem']:{fmt_j}}",
                        f"{m['M1']:.2f}", f"{m['Rg1']:.4f}", f"{m['rho_mean']:.6f}", m["z_half"]])
    write_csv(
        PROC / "table1_representative_16runs.csv",
        ["e_AD", "E_z", "T", "xi", "j_A", "j_A_sem", "M1", "Rg1", "rho_mean", "z_half"],
        t1_rows
    )

    # 3. Table S2 (36 neutral mean-field checks)
    s2_rows = []
    for ez in [0.0, 1.0, 2.0, 3.0]:
        for T in T_AD0:
            m = metrics_ad0[ez][T]
            xi = ez / T; js = m["jA"]; rb = m["rho_bulk"]; rz = m["rho_z"]
            j_fix = 150.0 * 0.419 * 0.581 * (1.0 - np.exp(-xi))
            j_run = 150.0 * rb * (1.0 - rb) * (1.0 - np.exp(-xi))
            j_loc = float(np.mean(150.0 * (rz[49:84] * (1.0 - rz[50:85]) - np.exp(-xi) * rz[50:85] * (1.0 - rz[49:84]))))
            s2_rows.append((xi, ez, T, js, rb, j_fix, 100*abs(j_fix-js)/js, j_run, 100*abs(j_run-js)/js, j_loc, 100*abs(j_loc-js)/js))

    assert len(s2_rows) == 36
    max_loc = max(r[10] for r in s2_rows)
    max_fix_02_20 = max(r[6] for r in s2_rows if 0.2 - 1e-9 <= r[0] <= 2.0 + 1e-9)
    assert max_loc < 0.355 and abs(max_fix_02_20 - 1.54) < 0.01
    write_csv(
        PROC / "tableS2_neutral36_meanfield.csv",
        ["xi", "E_z", "T", "j_A", "rho_bulk", "j_MF_fixed_0.419", "err_fixed_pct", "j_MF_run_rho_b", "err_run_pct", "j_MF_local_eq5", "err_local_pct"],
        [[f"{r[0]:.6f}", r[1], r[2], f"{r[3]:.6f}", f"{r[4]:.6f}", f"{r[5]:.6f}", f"{r[6]:.4f}",
          f"{r[7]:.6f}", f"{r[8]:.4f}", f"{r[9]:.6f}", f"{r[10]:.4f}"]
         for r in sorted(s2_rows, key=lambda x: (round(x[0], 6), x[1], x[2]))]
    )

    # 4. Headline repulsive metrics assertions
    assert abs(metrics_ad3[1.0][10.0]["jA"] - 1.9550) < 0.0002
    assert abs(metrics_ad3[2.0][10.0]["jA"] - 3.7845) < 0.0002
    assert (metrics_ad3[0.0][5.0]["z_half"], metrics_ad3[1.0][5.0]["z_half"], metrics_ad3[2.0][5.0]["z_half"]) == (54, 88, 95)

    # 5. Cumulative CM drift validation over matched window t in [0.8e6, 1.0e6] MCS
    cm_rows = []
    max_cm_err = 0.0
    for T in [7.0, 15.0]:
        for ez in [0.0, 1.0, 2.0]:
            rd = RAW / "repulsive_eAD3.0" / f"Ez{ez:.1f}" / f"T{T:.2f}"
            by_t = {}
            with open(rd / "rms_displacements.csv", encoding="utf-8") as f:
                for row in csv.DictReader(f):
                    t = int(row["step"])
                    if t >= 800000:
                        by_t.setdefault(t, []).append(float(row["cm_A_z"]))
            ts = np.array(sorted(by_t.keys()), dtype=float)
            ys = np.array([np.mean(by_t[int(t)]) for t in ts])
            v_cm = float(np.polyfit(ts, ys, 1)[0])
            m = metrics_ad3[ez][T]
            n_avg = m["rho_mean"] * 90000.0
            v_est = 100.0 * m["jA"] / n_avg
            rel_err = 100.0 * abs(v_cm - v_est) / v_est
            max_cm_err = max(max_cm_err, rel_err)
            cm_rows.append([3.0, ez, T, f"{v_cm:.8f}", f"{v_est:.8f}", f"{rel_err:.4f}"])
    assert max_cm_err <= 0.035, f"CM drift max error too large: {max_cm_err:.4f}%"
    write_csv(
        PROC / "cm_drift_validation_6runs.csv",
        ["e_AD", "E_z", "T", "v_CM_slope", "Lz_jA_over_NA", "rel_diff_pct"],
        cm_rows
    )

    # 6. FigS4 raster audit
    im = Image.open(FIGS4)
    assert im.size == (2684, 948), f"Unexpected FigS4 dimensions: {im.size}"

    print("ALL QUANTITATIVE ASSERTIONS PASSED:")
    print(f"  - Production runs loaded : 66 (36 neutral + 30 repulsive)")
    print(f"  - Stationarity audit     : {n_lt_05}/66 < 0.5%, {n_lt_10}/66 < 1.0%, 7 flagged low-T cases")
    print(f"  - Table 1 <-> Table S1   : 16/16 exact match (all < 0.35% imbalance)")
    print(f"  - Table S2 (36 neutral)  : Eq.(5) max err = {max_loc:.2f}%, Eq.(6) fixed (0.2<=xi<=2) max err = {max_fix_02_20:.2f}%")
    print(f"  - Repulsive peaks (T=10) : j_A(Ez=1) = {metrics_ad3[1.0][10.0]['jA']:.4f}, j_A(Ez=2) = {metrics_ad3[2.0][10.0]['jA']:.4f}")
    print(f"  - Front shift (T=5)      : z_1/2 = 54 -> 88 -> 95")
    print(f"  - CM drift check (6 runs): max relative diff = {max_cm_err:.4f}% (<= 0.034%)")
    print(f"  - FigS4 raster dimensions: {im.size[0]} x {im.size[1]} px (358.8 ppi at 190 mm)")


if __name__ == "__main__":
    main()
