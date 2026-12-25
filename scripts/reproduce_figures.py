#!/usr/bin/env python3
import os, csv, shutil
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from PIL import Image

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "font.size": 10.5,
    "axes.labelsize": 11.5,
    "axes.titlesize": 11.5,
    "xtick.labelsize": 10,
    "ytick.labelsize": 10,
    "legend.fontsize": 9.0,
    "axes.linewidth": 1.0,
    "lines.linewidth": 2.0,
    "lines.markersize": 6.0,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "mathtext.fontset": "dejavusans",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

C_EZ = {0.0: "#0072B2", 1.0: "#E69F00", 2.0: "#009E73", 3.0: "#D55E00"}
M_EZ = {0.0: "o", 1.0: "s", 2.0: "^", 3.0: "D"}

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = ROOT / "data" / "raw"
OUT_DIR = ROOT / "figures" / "generated"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def save_all(stem):
    plt.savefig(OUT_DIR / f"{stem}.png", dpi=300)
    plt.savefig(OUT_DIR / f"{stem}.pdf")
    plt.savefig(OUT_DIR / f"{stem}.eps")
    plt.close()


def load_run(td: Path):
    with open(td / "asymptotic_flux.csv", encoding="utf-8") as f:
        af = list(csv.DictReader(f))
    with open(td / "cluster_summary.csv", encoding="utf-8") as f:
        cs = list(csv.DictReader(f))
    with open(td / "density_profiles.csv", encoding="utf-8") as f:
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
    rho_sem = np.array([np.std(by_z[z], ddof=1) / np.sqrt(len(by_z[z])) for z in zs])
    return {
        "n": n, "inA": inA.mean(), "outA": outA.mean(),
        "jA": netA.mean(), "jA_sem": netA.std(ddof=1) / np.sqrt(n),
        "M1": m1_s.mean(), "M1_sem": m1_s.std(ddof=1) / np.sqrt(len(m1_s)),
        "Rg1": rg1_s.mean(), "Rg1_sem": rg1_s.std(ddof=1) / np.sqrt(len(rg1_s)),
        "z": zs, "rho_z": rho_z, "rho_sem": rho_sem,
    }


def load_rmsd_components(td: Path):
    with open(td / "rms_displacements.csv", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    by_t = {}
    for r in rows:
        t = int(r["step"])
        by_t.setdefault(t, []).append((
            float(r["rms_A_x"]), float(r["rms_A_y"]), float(r["rms_A_z"]), float(r["rms_A_tot"]), float(r["cm_A_tot"])
        ))
    ts = np.array(sorted(by_t.keys()), dtype=float)
    arr = np.array([np.mean(by_t[int(t)], axis=0) for t in ts])
    return ts, arr[:, 0], arr[:, 1], arr[:, 2], arr[:, 3], arr[:, 4]


T_AD0 = [1.0, 2.0, 3.0, 4.0, 5.0, 7.0, 15.0, 20.0, 25.0]
T_AD3 = [1.0, 2.0, 3.0, 4.0, 5.0, 7.0, 10.0, 15.0, 20.0, 25.0]

data_ad0 = {
    ez: {T: load_run(RAW_DIR / "neutral_eAD0.0" / f"Ez{ez:.1f}" / f"T{T:.2f}") for T in T_AD0}
    for ez in [0.0, 1.0, 2.0, 3.0]
}
data_ad3 = {
    ez: {T: load_run(RAW_DIR / "repulsive_eAD3.0" / f"Ez{ez:.1f}" / f"T{T:.2f}") for T in T_AD3}
    for ez in [0.0, 1.0, 2.0]
}


def style_ax(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(True, linestyle=":", alpha=0.45, linewidth=0.8)


# FIG 1
def make_fig1():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.8), gridspec_kw={"width_ratios": [1.05, 1.15]})
    ax1.set_xlim(0, 10); ax1.set_ylim(0, 10); ax1.axis("off")
    ax1.text(0.0, 9.65, "(a)", fontsize=12.5, fontweight="bold")
    ax1.text(0.7, 9.65, "Simulation Channel Geometry ($30 \\times 30 \\times 100$)", fontsize=11.0, fontweight="bold")

    x0, y0, w, h, dx, dy = 2.6, 1.6, 2.8, 6.2, 1.1, 0.7
    ax1.plot([x0+dx, x0+dx], [y0+dy, y0+h+dy], "--", color="#888888", lw=1.0)
    ax1.plot([x0+dx, x0+w+dx], [y0+dy, y0+dy], "--", color="#888888", lw=1.0)
    ax1.plot([x0, x0+dx], [y0, y0+dy], "--", color="#888888", lw=1.0)
    for i in range(40):
        frac = i / 40
        alpha = 0.35 * (1.0 - 0.85 * frac**1.5)
        ax1.add_patch(patches.Rectangle((x0, y0 + frac * h), w, h / 40, facecolor="#D55E00", edgecolor="none", alpha=alpha))
    rng = np.random.default_rng(42)
    for _ in range(180):
        fz = rng.uniform(0.03, 0.96)
        prob = 0.95 if fz < 0.45 else max(0.06, 0.95 * (1 - (fz - 0.45) / 0.55))
        if rng.random() < prob:
            ax1.plot(rng.uniform(x0 + 0.12, x0 + w - 0.12), y0 + fz * h, "o", color="#B22222", markersize=3.2, alpha=0.8)
    ax1.add_patch(patches.Polygon([[x0, y0], [x0+w, y0], [x0+w+dx, y0+dy], [x0+dx, y0+dy]],
                                  closed=True, facecolor="#0072B2", alpha=0.30, edgecolor="#0072B2", lw=1.6))
    ax1.add_patch(patches.Polygon([[x0, y0+h], [x0+w, y0+h], [x0+w+dx, y0+h+dy], [x0+dx, y0+h+dy]],
                                  closed=True, facecolor="#009E73", alpha=0.22, edgecolor="#009E73", lw=1.6))
    ax1.plot([x0, x0+w, x0+w, x0, x0], [y0, y0, y0+h, y0+h, y0], color="#222222", lw=1.5)
    ax1.plot([x0+w, x0+w+dx, x0+w+dx, x0+w], [y0, y0+dy, y0+h+dy, y0+h], color="#222222", lw=1.5)
    ax1.plot([x0, x0+dx, x0+w+dx], [y0+h, y0+h+dy, y0+h+dy], color="#222222", lw=1.5)
    ax1.add_patch(FancyArrowPatch((1.35, 2.3), (1.35, 7.4), arrowstyle="-|>", mutation_scale=18, lw=2.2, color="#D55E00"))
    ax1.text(0.55, 4.85, "Driving\nbias $E_z$\n($+z$)", color="#D55E00", fontweight="bold", ha="center", va="center", fontsize=9.8)
    ax1.annotate("Open Sink ($z = L_z = 100$)\nParticles exit ($j_{\\mathrm{out}}$)",
                 xy=(x0+w+dx*0.5, y0+h+dy*0.5), xytext=(6.6, 8.35),
                 arrowprops=dict(arrowstyle="->", color="#009E73", lw=1.3), fontsize=9.0, color="#00664B", fontweight="bold", va="center")
    ax1.annotate("Periodic BCs\nin $x, y$ ($L_x = L_y = 30$)\nLayer cap $\\rho_A(z) \\leq 0.45$",
                 xy=(x0+w+dx, y0+h*0.52), xytext=(6.7, 5.15),
                 arrowprops=dict(arrowstyle="->", color="#333333", lw=1.2), fontsize=8.8, color="#222222", va="center")
    ax1.annotate("Source Reservoir ($z = 1$)\nReplenished on $z=1\\to 2$\n($j_{\\mathrm{in}}$; rigid wall at $z<1$)",
                 xy=(x0+w+dx*0.5, y0+dy*0.4), xytext=(6.85, 1.85),
                 arrowprops=dict(arrowstyle="->", color="#0072B2", lw=1.3), fontsize=8.8, color="#004C77", fontweight="bold", va="center")
    ax1.text(x0 + w/2, y0 - 0.55, "$L_x = 30$", ha="center", fontsize=9.2)
    ax1.text(x0 + w + dx*0.55, y0 - 0.35, "$L_y = 30$", ha="center", fontsize=9.2)

    ax2.set_xlim(0, 10); ax2.set_ylim(0, 10); ax2.axis("off")
    ax2.text(0.0, 9.65, "(b)", fontsize=12.5, fontweight="bold")
    ax2.text(0.7, 9.65, "Microscopic Lattice Exchange & Energy Change", fontsize=11.0, fontweight="bold")
    gx0, gy0, cell = 1.1, 3.6, 1.15
    for i in range(5):
        ax2.plot([gx0 + i*cell, gx0 + i*cell], [gy0, gy0 + 4*cell], color="#CCCCCC", lw=0.9)
        ax2.plot([gx0, gx0 + 4*cell], [gy0 + i*cell, gy0 + i*cell], color="#CCCCCC", lw=0.9)
    occ = [(0,0),(1,0),(2,0),(3,0), (0,1),(1,1),(2,1), (0,2),(3,2)]
    for ix in range(4):
        for iz in range(4):
            cx, cy = gx0 + (ix + 0.5)*cell, gy0 + (iz + 0.5)*cell
            if (ix, iz) == (1, 1):
                ax2.add_patch(patches.Circle((cx, cy), 0.36, facecolor="#D55E00", edgecolor="#7A2E00", lw=1.8, zorder=4))
                ax2.text(cx, cy, "A", color="white", ha="center", va="center", fontweight="bold", fontsize=10, zorder=5)
                ax2.text(cx - 0.42, cy - 0.42, "$i$", color="#7A2E00", fontsize=9.5, fontweight="bold")
            elif (ix, iz) == (1, 2):
                ax2.add_patch(patches.Circle((cx, cy), 0.34, facecolor="#E6F3FA", edgecolor="#0072B2", lw=1.6, linestyle="--", zorder=4))
                ax2.text(cx, cy, "D", color="#0072B2", ha="center", va="center", fontweight="bold", fontsize=9.5, zorder=5)
                ax2.text(cx - 0.42, cy + 0.34, "$j$", color="#0072B2", fontsize=9.5, fontweight="bold")
            elif (ix, iz) in occ:
                ax2.add_patch(patches.Circle((cx, cy), 0.33, facecolor="#F08A5D", edgecolor="#B22222", lw=1.1, zorder=3))
                ax2.text(cx, cy, "A", color="white", ha="center", va="center", fontsize=8.8, zorder=4)
            else:
                ax2.add_patch(patches.Circle((cx, cy), 0.25, facecolor="#F4F8FB", edgecolor="#99B8CC", lw=0.9, zorder=3))
                ax2.text(cx, cy, "D", color="#6C8EA4", ha="center", va="center", fontsize=8.0, zorder=4)
    ax2.add_patch(FancyArrowPatch((gx0 + 1.5*cell, gy0 + 1.5*cell + 0.36), (gx0 + 1.5*cell, gy0 + 2.5*cell - 0.34),
                                  arrowstyle="-|>", mutation_scale=15, lw=2.2, color="#111111", zorder=6))
    ax2.text(gx0 + 1.5*cell + 0.42, gy0 + 2.0*cell, "$\\Delta z = +1$", fontsize=9.2, fontweight="bold", va="center")
    ax2.annotate("", xy=(gx0 + 4.35*cell, gy0), xytext=(gx0, gy0), arrowprops=dict(arrowstyle="->", color="#444444", lw=1.1))
    ax2.text(gx0 + 4.4*cell, gy0, "$x$", va="center", fontsize=9.5)
    ax2.annotate("", xy=(gx0, gy0 + 4.35*cell), xytext=(gx0, gy0), arrowprops=dict(arrowstyle="->", color="#444444", lw=1.1))
    ax2.text(gx0, gy0 + 4.48*cell, "$+z$", ha="center", fontsize=9.5)
    ax2.add_patch(FancyBboxPatch((6.1, 4.1), 3.75, 4.3, boxstyle="round,pad=0.22", facecolor="#F8F9FA", edgecolor="#BBBBBB", lw=1.0))
    ax2.text(6.3, 8.05, "Species & Interactions", fontsize=9.6, fontweight="bold", color="#222222")
    ax2.text(6.3, 7.35, "$\\bullet$ RBC-like (A): $v_A = 0.45$", fontsize=8.7, color="#B22222")
    ax2.text(6.3, 6.75, "$\\bullet$ Plasma (D): $v_D = 0.55$", fontsize=8.7, color="#0072B2")
    ax2.text(6.3, 6.05, "$\\bullet$ $e_{AA} = e_{DD} = 0$", fontsize=8.7)
    ax2.text(6.3, 5.40, "$\\bullet$ Neutral: $e_{AD} = 0.0$", fontsize=8.7)
    ax2.text(6.3, 4.75, "$\\bullet$ Repulsive: $e_{AD} = 3.0$", fontsize=8.7)
    ax2.text(6.5, 4.25, "($J_{\\mathrm{Ising}} = e_{AD}/2 = 1.5$)", fontsize=8.1, color="#555555")
    ax2.add_patch(FancyBboxPatch((0.6, 0.55), 9.25, 2.55, boxstyle="round,pad=0.22", facecolor="#FFFBF2", edgecolor="#E69F00", lw=1.1))
    ax2.text(5.22, 2.65, "Metropolis Acceptance Probability", fontsize=9.8, fontweight="bold", ha="center", color="#7A4F00")
    ax2.text(5.22, 1.95, "$P(i \\to j) = \\min\\!\\left[1,\\; \\exp\\!\\left(-\\frac{\\Delta E}{T}\\right)\\right],\\quad \\Delta E = \\Delta V_{AD} - E_z \\Delta z$", fontsize=10.2, ha="center")
    ax2.text(5.22, 1.05, "$\\Delta V_{AD} = 2 e_{AD} [n_A(i) - n_A(j)]$   (Equilibrium Ising ref.: $T_c^{\\mathrm{eq}} = 4.5115\\,e_{AD}/2 \\approx 6.77$)", fontsize=8.9, ha="center", color="#333333")
    plt.tight_layout(w_pad=1.5)
    save_all("Fig1_model_schematic")


# FIG 2
def make_fig2():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.8))
    for ez in [0.0, 1.0, 2.0, 3.0]:
        Ts = np.array(T_AD0)
        js = np.array([data_ad0[ez][T]["jA"] for T in Ts])
        errs = np.array([data_ad0[ez][T]["jA_sem"] for T in Ts])
        ax1.errorbar(Ts, js, yerr=errs, fmt=f"{M_EZ[ez]}-", color=C_EZ[ez], capsize=3, label=f"$E_z = {ez:.1f}$")
    ax1.set_xlabel("Reduced Temperature $T$"); ax1.set_ylabel("Asymptotic Particle Current $j_A$ (cells / MCS)")
    ax1.set_xlim(0, 26.2); ax1.set_ylim(-0.8, 36.5)
    style_ax(ax1); ax1.legend(loc="upper right", frameon=True, framealpha=0.95, edgecolor="#CCCCCC", fontsize=8.8)
    ax1.set_title("(a) Current vs. Temperature ($e_{AD} = 0.0$)", loc="left", pad=8, fontweight="bold")

    ins1 = ax1.inset_axes([0.39, 0.30, 0.54, 0.37])
    t_cols = {2.0: "#CC79A7", 7.0: "#009E73", 15.0: "#8C564B"}
    t_mks = {2.0: "o", 7.0: "s", 15.0: "^"}
    ezs = np.array([0.0, 1.0, 2.0, 3.0])
    for T_sel in [2.0, 7.0, 15.0]:
        ins1.plot(ezs, [data_ad0[ez][T_sel]["jA"] for ez in ezs], f"{t_mks[T_sel]}-", color=t_cols[T_sel], lw=1.7, markersize=5, label=f"$T = {T_sel:.0f}$")
    ins1.set_xlabel("Driving Bias $E_z$", fontsize=8.8); ins1.set_ylabel("$j_A$ (cells / MCS)", fontsize=8.8)
    ins1.set_xticks([0, 1, 2, 3]); ins1.tick_params(labelsize=8.2)
    ins1.grid(True, linestyle=":", alpha=0.45); ins1.spines["top"].set_visible(False); ins1.spines["right"].set_visible(False)
    ins1.legend(loc="upper left", fontsize=8.0, frameon=True, framealpha=0.9)
    ins1.set_title("Linear ($T=7,15$) vs. Saturating ($T=2$)", fontsize=8.2, pad=3)

    for ez in [0.0, 1.0, 2.0, 3.0]:
        xis = np.array([ez / T for T in T_AD0])
        js = np.array([data_ad0[ez][T]["jA"] for T in T_AD0])
        errs = np.array([data_ad0[ez][T]["jA_sem"] for T in T_AD0])
        ax2.errorbar(xis, js, yerr=errs, fmt=M_EZ[ez], color=C_EZ[ez], markersize=6.2, capsize=2.5, alpha=0.9, label=f"$E_z = {ez:.1f}$")
    xi_grid = np.linspace(0, 3.05, 300)
    ax2.plot(xi_grid, 150.0 * 0.419 * 0.581 * (1.0 - np.exp(-xi_grid)), "k--", lw=1.6, label=r"Fixed-$\rho_b$ MF ($\rho_b=0.419$)")
    ax2.annotate("Bulk depletion\n($\\rho_b \\approx 0.394$)", xy=(3.0, 34.0), xytext=(2.05, 25.5),
                 arrowprops=dict(arrowstyle="->", color="#D55E00", lw=1.2), fontsize=8.6, color="#A84300", fontweight="bold")
    ax2.set_xlabel("Dimensionless Ratio $\\xi = E_z / T$"); ax2.set_ylabel("Asymptotic Particle Current $j_A$ (cells / MCS)")
    ax2.set_xlim(-0.08, 3.18); ax2.set_ylim(-0.8, 37.5)
    style_ax(ax2); ax2.legend(loc="upper left", frameon=True, framealpha=0.95, edgecolor="#CCCCCC", fontsize=8.5)
    ax2.set_title("(b) Single-Parameter Collapse vs. $\\xi = E_z / T$", loc="left", pad=8, fontweight="bold")

    ins2 = ax2.inset_axes([0.46, 0.14, 0.49, 0.40])
    j0 = 1.040
    Ts_hi = np.array([5.0, 7.0, 15.0, 20.0, 25.0])
    for ez in [1.0, 2.0, 3.0]:
        ins2.loglog(Ts_hi, [data_ad0[ez][T]["jA"] - j0 for T in Ts_hi], f"{M_EZ[ez]}-", color=C_EZ[ez], lw=1.5, markersize=4.5)
    t_ref = np.array([6.0, 24.0])
    ins2.loglog(t_ref, 50.0 / t_ref, "k:", lw=1.3); ins2.text(11.5, 5.2, "$\\propto T^{-1}$", fontsize=8.5, fontweight="bold")
    ins2.set_xlabel("$T$", fontsize=8.5); ins2.set_ylabel("$j_A - j_0$", fontsize=8.5); ins2.tick_params(labelsize=7.8)
    ins2.grid(True, which="both", linestyle=":", alpha=0.4); ins2.spines["top"].set_visible(False); ins2.spines["right"].set_visible(False)
    plt.tight_layout(w_pad=1.8)
    save_all("Fig2_neutral_flux_collapse")


# FIG 3
def make_fig3():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.6), sharey=True)
    for ez in [0.0, 1.0, 2.0, 3.0]:
        d = data_ad0[ez][15.0]
        ax1.plot(d["z"], d["rho_z"], color=C_EZ[ez], marker=M_EZ[ez], markevery=6, markersize=5.5, label=f"$E_z = {ez:.1f}$")
        ax1.fill_between(d["z"], d["rho_z"] - d["rho_sem"], d["rho_z"] + d["rho_sem"], color=C_EZ[ez], alpha=0.18)
    d0 = data_ad0[0.0][15.0]
    mask = d0["z"] >= 45
    slope, intercept = np.polyfit(d0["z"][mask], d0["rho_z"][mask], 1)
    z_fit = np.linspace(38, 100, 100)
    ax1.plot(z_fit, slope * z_fit + intercept, "k--", lw=1.3, label=f"Linear fit ($d\\rho/dz = {slope:.5f}$)")
    ax1.axhline(0.45, color="#666666", linestyle=":", lw=1.2, label="Layer cap $v_A = 0.45$")
    ax1.set_xlabel("Longitudinal Coordinate $z$ (lattice units)"); ax1.set_ylabel("Density Profile $\\rho_A(z)$")
    ax1.set_xlim(0, 102); ax1.set_ylim(-0.01, 0.485); style_ax(ax1)
    ax1.legend(loc="lower left", frameon=True, framealpha=0.95, edgecolor="#CCCCCC", fontsize=8.7)
    ax1.set_title("(a) Neutral Medium ($e_{AD} = 0.0,\\; T = 15.0$)", loc="left", pad=8, fontweight="bold")

    t_list = [1.0, 2.0, 5.0, 15.0, 25.0]
    t_cols = ["#0072B2", "#009E73", "#E69F00", "#CC79A7", "#D55E00"]
    t_mks = ["o", "s", "^", "v", "D"]
    for T_val, col, mk in zip(t_list, t_cols, t_mks):
        d = data_ad0[3.0][T_val]
        ax2.plot(d["z"], d["rho_z"], color=col, marker=mk, markevery=6, markersize=5.5, label=f"$T = {T_val:.0f}$ ($\\xi = {3.0/T_val:.2f}$)")
        ax2.fill_between(d["z"], d["rho_z"] - d["rho_sem"], d["rho_z"] + d["rho_sem"], color=col, alpha=0.16)
    ax2.axhline(0.45, color="#666666", linestyle=":", lw=1.2)
    ax2.annotate("Bulk depletion at $\\xi = 3.0$\n($\\rho_b \\approx 0.394 < 0.415$)", xy=(32, 0.394), xytext=(12, 0.25),
                 arrowprops=dict(arrowstyle="->", color="#0072B2", lw=1.3), fontsize=9.0, color="#004C77", fontweight="bold")
    ax2.set_xlabel("Longitudinal Coordinate $z$ (lattice units)"); ax2.set_xlim(0, 102); style_ax(ax2)
    ax2.legend(loc="lower left", frameon=True, framealpha=0.95, edgecolor="#CCCCCC", fontsize=8.8)
    ax2.set_title("(b) Neutral Medium ($e_{AD} = 0.0,\\; E_z = 3.0$)", loc="left", pad=8, fontweight="bold")
    plt.tight_layout(w_pad=1.2)
    save_all("Fig3_neutral_density_profiles")


# FIG 4 (Updated labels: particle-rich / smooth profile, no subcritical/supercritical)
def make_fig4():
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(14.0, 4.4))
    Tc = 4.511524 * 1.5
    Ts0 = np.array(T_AD0); Ts3 = np.array(T_AD3)
    ax1.errorbar(Ts0, [data_ad0[0.0][T]["jA"] for T in Ts0], yerr=[data_ad0[0.0][T]["jA_sem"] for T in Ts0],
                 fmt="o-", color="#0072B2", capsize=3, label="Neutral ($e_{AD} = 0.0$)")
    ax1.errorbar(Ts3, [data_ad3[0.0][T]["jA"] for T in Ts3], yerr=[data_ad3[0.0][T]["jA_sem"] for T in Ts3],
                 fmt="D-", color="#D55E00", capsize=3, label="Repulsive ($e_{AD} = 3.0$)")
    ax1.axvline(Tc, color="#555555", linestyle="--", lw=1.2)
    ax1.text(Tc + 0.5, 0.88, f"$T_c^{{\\mathrm{{eq}}}} \\approx {Tc:.2f}$", fontsize=8.8, color="#333333", fontweight="bold")
    ax1.text(0.8, 0.52, "$T < T_c^{\\mathrm{eq}}$\n(sharp front)", fontsize=8.2, color="#666666")
    ax1.text(13.2, 0.22, "$T > T_c^{\\mathrm{eq}}$\n(smooth profile)", fontsize=8.2, color="#666666")
    ax1.set_xlabel("Reduced Temperature $T$"); ax1.set_ylabel("Asymptotic Particle Current $j_A$ (cells / MCS)")
    ax1.set_xlim(0, 26.2); ax1.set_ylim(-0.04, 1.15); style_ax(ax1)
    ax1.legend(loc="center right", frameon=True, framealpha=0.95, edgecolor="#CCCCCC", fontsize=8.5)
    ax1.set_title("(a) Unbiased Flow ($E_z = 0.0$)", loc="left", pad=8, fontweight="bold")

    for ez in [0.0, 1.0, 2.0]:
        ax2.errorbar(Ts3, [data_ad3[ez][T]["jA"] for T in Ts3], yerr=[data_ad3[ez][T]["jA_sem"] for T in Ts3],
                     fmt=f"{M_EZ[ez]}-", color=C_EZ[ez], capsize=3, label=f"$E_z = {ez:.1f}$")
    ax2.axvline(Tc, color="#555555", linestyle="--", lw=1.2)
    ax2.text(Tc + 0.5, 3.92, f"$T_c^{{\\mathrm{{eq}}}} \\approx {Tc:.2f}$", fontsize=8.8, color="#333333", fontweight="bold")
    ax2.annotate("Peak at $T = 10$", xy=(10.0, 3.79), xytext=(14.0, 3.92),
                 arrowprops=dict(arrowstyle="->", color="#009E73", lw=1.2), fontsize=8.5, color="#00664B", fontweight="bold")
    ax2.set_xlabel("Reduced Temperature $T$"); ax2.set_ylabel("Asymptotic Particle Current $j_A$ (cells / MCS)")
    ax2.set_xlim(0, 26.2); ax2.set_ylim(-0.15, 4.25); style_ax(ax2)
    ax2.legend(loc="center right", frameon=True, framealpha=0.95, edgecolor="#CCCCCC", fontsize=8.8)
    ax2.set_title("(b) Repulsive Medium ($e_{AD} = 3.0$)", loc="left", pad=8, fontweight="bold")

    Ts_arr = np.array([2.0, 3.0, 4.0, 5.0]); invT = 1.0 / Ts_arr
    for ez in [0.0, 1.0, 2.0]:
        lnj = np.log([data_ad3[ez][T]["jA"] for T in Ts_arr])
        xm, ym = invT.mean(), lnj.mean(); sxx = np.sum((invT - xm)**2)
        sl = np.sum((invT - xm)*(lnj - ym)) / sxx; ic = ym - sl * xm
        res = lnj - (sl * invT + ic)
        se = np.sqrt((np.sum(res**2) / (len(invT) - 2)) / sxx)
        r2 = 1.0 - np.sum(res**2) / np.sum((lnj - ym)**2)
        ls = "--" if ez == 0.0 else "-"
        tag = " (app.)" if ez == 0.0 else ""
        ax3.plot(invT, lnj, M_EZ[ez], color=C_EZ[ez], markersize=6.2)
        xline = np.linspace(0.18, 0.52, 50)
        ax3.plot(xline, sl * xline + ic, ls, color=C_EZ[ez], lw=1.8,
                 label=f"$E_z={ez:.0f}$: ${-sl:.1f}\\pm{se:.1f}${tag} ($R^2={r2:.3f}$)")
    ax3.set_xlabel("Inverse Temperature $1/T$"); ax3.set_ylabel("$\\ln(j_A)$"); ax3.set_xlim(0.17, 0.53); style_ax(ax3)
    ax3.legend(loc="lower left", frameon=True, framealpha=0.95, edgecolor="#CCCCCC", fontsize=7.9)
    ax3.set_title("(c) Low-$T$ Arrhenius Fits ($T = 2$–$5$)", loc="left", pad=8, fontweight="bold")
    plt.tight_layout(w_pad=1.6)
    save_all("Fig4_repulsive_flux")


# FIG 5 (Updated per Point 3: actual temperatures in panel titles, no subcritical/supercritical!)
def make_fig5():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.6), sharey=True)
    for ax, T_val, title in [(ax1, 5.0, "(a) $T = 5.0$ ($e_{AD} = 3.0$)"),
                             (ax2, 15.0, "(b) $T = 15.0$ ($e_{AD} = 3.0$)")]:
        for ez in [0.0, 1.0, 2.0]:
            d = data_ad3[ez][T_val]
            ax.plot(d["z"], d["rho_z"], color=C_EZ[ez], marker=M_EZ[ez], markevery=5, markersize=5.5, label=f"$E_z = {ez:.1f}$")
            ax.fill_between(d["z"], d["rho_z"] - d["rho_sem"], d["rho_z"] + d["rho_sem"], color=C_EZ[ez], alpha=0.20)
        ax.axhline(0.45, color="#666666", linestyle=":", lw=1.2, label="Layer cap $v_A = 0.45$")
        ax.set_xlabel("Longitudinal Coordinate $z$ (lattice units)")
        ax.set_xlim(0, 102); ax.set_ylim(-0.01, 0.485); style_ax(ax)
        ax.legend(loc="lower left", frameon=True, framealpha=0.95, edgecolor="#CCCCCC")
        ax.set_title(title, loc="left", pad=8, fontweight="bold")
    ax1.set_ylabel("Density Profile $\\rho_A(z)$")
    ax1.annotate("", xy=(94, 0.23), xytext=(55, 0.23), arrowprops=dict(arrowstyle="->", color="#222222", lw=1.6))
    ax1.text(74.5, 0.255, "Half-density front\n$z_{1/2}: 54 \\to 88 \\to 95$", ha="center", va="bottom",
             fontsize=8.8, fontweight="bold", color="#222222")
    plt.tight_layout(w_pad=1.2)
    save_all("Fig5_repulsive_density_profiles")


# FIG 6
def make_fig6():
    fig, axes = plt.subplots(2, 2, figsize=(11.6, 8.6))
    Tc = 4.511524 * 1.5
    ax = axes[0, 0]
    for ez in [0.0, 1.0, 2.0, 3.0]:
        Ts = np.array(T_AD0)
        ax.errorbar(Ts, [data_ad0[ez][T]["M1"]/1e3 for T in Ts], yerr=[data_ad0[ez][T]["M1_sem"]/1e3 for T in Ts],
                    fmt=f"{M_EZ[ez]}-", color=C_EZ[ez], capsize=3, label=f"$E_z = {ez:.1f}$")
    ax.annotate("Bulk depletion\n($\\xi=3$)", xy=(1.05, 30.7), xytext=(4.8, 22.2),
                arrowprops=dict(arrowstyle="->", color="#D55E00", lw=1.2), fontsize=8.5, color="#A84300", fontweight="bold")
    ax.set_ylabel("Largest Cluster Mass $\\langle M_1 \\rangle$ ($10^3$ cells)"); ax.set_xlabel("Reduced Temperature $T$")
    ax.set_xlim(0, 26.2); style_ax(ax); ax.legend(loc="center right", frameon=True, framealpha=0.95, edgecolor="#CCCCCC")
    ax.set_title("(a) Neutral Medium ($e_{AD} = 0.0$)", loc="left", pad=8, fontweight="bold")

    ax = axes[0, 1]
    for ez in [0.0, 1.0, 2.0, 3.0]:
        Ts = np.array(T_AD0)
        ax.errorbar(Ts, [data_ad0[ez][T]["Rg1"] for T in Ts], yerr=[data_ad0[ez][T]["Rg1_sem"] for T in Ts],
                    fmt=f"{M_EZ[ez]}-", color=C_EZ[ez], capsize=3, label=f"$E_z = {ez:.1f}$")
    ax.set_ylabel("Radius of Gyration $\\langle R_{g,1} \\rangle$ (lattice units)"); ax.set_xlabel("Reduced Temperature $T$")
    ax.set_xlim(0, 26.2); style_ax(ax); ax.legend(loc="center right", frameon=True, framealpha=0.95, edgecolor="#CCCCCC")
    ax.set_title("(b) Neutral Medium ($e_{AD} = 0.0$)", loc="left", pad=8, fontweight="bold")

    ax = axes[1, 0]
    for ez in [0.0, 1.0, 2.0]:
        Ts = np.array(T_AD3)
        ax.errorbar(Ts, [data_ad3[ez][T]["M1"]/1e3 for T in Ts], yerr=[data_ad3[ez][T]["M1_sem"]/1e3 for T in Ts],
                    fmt=f"{M_EZ[ez]}-", color=C_EZ[ez], capsize=3, label=f"$E_z = {ez:.1f}$")
    ax.axvline(Tc, color="#555555", linestyle="--", lw=1.2)
    ax.text(Tc + 0.5, 26.5, f"$T_c^{{\\mathrm{{eq}}}} \\approx {Tc:.2f}$", fontsize=8.8, color="#333333", fontweight="bold")
    ax.set_ylabel("Largest Cluster Mass $\\langle M_1 \\rangle$ ($10^3$ cells)"); ax.set_xlabel("Reduced Temperature $T$")
    ax.set_xlim(0, 26.2); style_ax(ax); ax.legend(loc="upper right", frameon=True, framealpha=0.95, edgecolor="#CCCCCC")
    ax.set_title("(c) Repulsive Medium ($e_{AD} = 3.0$)", loc="left", pad=8, fontweight="bold")

    ax = axes[1, 1]
    for ez in [0.0, 1.0, 2.0]:
        Ts = np.array(T_AD3)
        ax.errorbar(Ts, [data_ad3[ez][T]["Rg1"] for T in Ts], yerr=[data_ad3[ez][T]["Rg1_sem"] for T in Ts],
                    fmt=f"{M_EZ[ez]}-", color=C_EZ[ez], capsize=3, label=f"$E_z = {ez:.1f}$")
    ax.axvline(Tc, color="#555555", linestyle="--", lw=1.2)
    ax.text(Tc + 0.5, 23.2, f"$T_c^{{\\mathrm{{eq}}}} \\approx {Tc:.2f}$", fontsize=8.8, color="#333333", fontweight="bold")
    ax.set_ylabel("Radius of Gyration $\\langle R_{g,1} \\rangle$ (lattice units)"); ax.set_xlabel("Reduced Temperature $T$")
    ax.set_xlim(0, 26.2); style_ax(ax); ax.legend(loc="upper right", frameon=True, framealpha=0.95, edgecolor="#CCCCCC")
    ax.set_title("(d) Repulsive Medium ($e_{AD} = 3.0$)", loc="left", pad=8, fontweight="bold")
    plt.tight_layout(h_pad=1.6, w_pad=1.8)
    save_all("Fig6_cluster_morphology")


# FIG 7
def make_fig7():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.9))
    for ez in [0.0, 1.0, 2.0]:
        ts, rx, ry, rz, rtot, cm = load_rmsd_components(RAW_DIR / "repulsive_eAD3.0" / f"Ez{ez:.1f}" / "T7.00")
        m_p = (ts >= 1000) & (ts <= 10000)
        nu_z = np.polyfit(np.log10(ts[m_p]), np.log10(rz[m_p]), 1)[0]
        nu_x = np.polyfit(np.log10(ts[m_p]), np.log10(rx[m_p]), 1)[0]
        ax1.loglog(ts, rz, "-", color=C_EZ[ez], lw=2.0, label=f"$z$, $E_z={ez:.0f}$ ($\\nu_z={nu_z:.2f}$)")
        ax1.loglog(ts, rx, "--", color=C_EZ[ez], lw=1.6, label=f"$x$, $E_z={ez:.0f}$ ($\\nu_x={nu_x:.2f}$)")
    ax1.axvspan(1e3, 1e4, color="#E69F00", alpha=0.10)
    t_r1 = np.array([150.0, 5000.0])
    ax1.loglog(t_r1, 0.14 * t_r1**0.5, "k:", lw=1.3); ax1.text(650, 2.2, "slope $1/2$", fontsize=8.5, ha="left")
    ax1.set_xlabel("Time $t$ (MCS)"); ax1.set_ylabel("Uncentered RMS Displacement (lattice units)")
    ax1.set_xlim(1, 1.3e6); style_ax(ax1)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.95, edgecolor="#CCCCCC", fontsize=7.9)
    ax1.set_title("(a) Longitudinal ($z$) vs. Transverse ($x$) RMS ($T=7.0$)", loc="left", pad=8, fontweight="bold")

    for ez in [0.0, 1.0, 2.0]:
        for T_val, ls, lw in [(7.0, "-", 2.0), (15.0, "--", 1.7)]:
            ts, rx, ry, rz, rtot, cm = load_rmsd_components(RAW_DIR / "repulsive_eAD3.0" / f"Ez{ez:.1f}" / f"T{T_val:.2f}")
            m_c = ts >= 10000
            nu_c = np.polyfit(np.log10(ts[m_c]), np.log10(cm[m_c]), 1)[0]
            ax2.loglog(ts, cm, ls, color=C_EZ[ez], lw=lw, label=f"$E_z={ez:.0f}, T={T_val:.0f}$ ($\\nu_{{\\mathrm{{CM}}}}={nu_c:.2f}$)")
    ax2.axvspan(1e4, 1e6, color="#0072B2", alpha=0.08)
    t_r2 = np.array([2e3, 3e5])
    ax2.loglog(t_r2, 4e-4 * t_r2**1.0, "k:", lw=1.3); ax2.text(3e4, 4.5, "slope $1$\n(steady drift)", fontsize=8.5, ha="left")
    ax2.set_xlabel("Time $t$ (MCS)"); ax2.set_ylabel("Cumulative Collective Displacement $|\\Delta R_{\\mathrm{CM}}|$")
    ax2.set_xlim(1, 1.3e6); style_ax(ax2)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.95, edgecolor="#CCCCCC", fontsize=7.9)
    ax2.set_title("(b) Cumulative Collective Drift ($e_{AD} = 3.0$)", loc="left", pad=8, fontweight="bold")
    plt.tight_layout(w_pad=1.8)
    save_all("Fig7_rmsd_and_cm_drift")


# FIG S1
def make_figS1():
    fig, axes = plt.subplots(2, 2, figsize=(12.0, 8.6), sharex=True, sharey=True)
    cmap = plt.cm.viridis(np.linspace(0.05, 0.92, len(T_AD0)))
    mks = ["o", "s", "^", "D", "v", "<", ">", "p", "*"]
    for idx, ez in enumerate([0.0, 1.0, 2.0, 3.0]):
        ax = axes[idx // 2, idx % 2]
        for ti, T in enumerate(T_AD0):
            d = data_ad0[ez][T]
            ax.plot(d["z"], d["rho_z"], color=cmap[ti], marker=mks[ti], markevery=8, markersize=4.5, lw=1.6, label=f"$T = {T:.0f}$")
        ax.axhline(0.45, color="#666666", linestyle=":", lw=1.2)
        style_ax(ax); ax.set_xlim(0, 102); ax.set_ylim(-0.01, 0.48)
        ax.set_title(f"({chr(97+idx)}) $E_z = {ez:.1f}$", loc="left", pad=6, fontweight="bold")
        if idx == 0:
            ax.legend(loc="lower left", ncol=2, fontsize=8.3, frameon=True, framealpha=0.94)
    axes[1, 0].set_xlabel("Longitudinal Coordinate $z$ (lattice units)")
    axes[1, 1].set_xlabel("Longitudinal Coordinate $z$ (lattice units)")
    axes[0, 0].set_ylabel("Density Profile $\\rho_A(z)$"); axes[1, 0].set_ylabel("Density Profile $\\rho_A(z)$")
    plt.tight_layout(h_pad=1.0, w_pad=1.0)
    save_all("FigS1_density_profiles_neutral")


# FIG S2
def make_figS2():
    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.6), sharey=True)
    T_show = [2.0, 3.0, 4.0, 5.0, 7.0, 10.0, 15.0, 20.0, 25.0]
    cmap = plt.cm.plasma(np.linspace(0.05, 0.88, len(T_show)))
    mks = ["o", "s", "^", "D", "v", "<", ">", "p", "*"]
    for idx, ez in enumerate([0.0, 1.0, 2.0]):
        ax = axes[idx]
        for ti, T in enumerate(T_show):
            d = data_ad3[ez][T]
            ax.plot(d["z"], d["rho_z"], color=cmap[ti], marker=mks[ti], markevery=8, markersize=4.5, lw=1.6, label=f"$T = {T:.0f}$")
        ax.axhline(0.45, color="#666666", linestyle=":", lw=1.2)
        style_ax(ax); ax.set_xlim(0, 102); ax.set_ylim(-0.01, 0.48)
        ax.set_xlabel("Longitudinal Coordinate $z$ (lattice units)")
        ax.set_title(f"({chr(97+idx)}) $E_z = {ez:.1f}$ ($e_{{AD}} = 3.0$)", loc="left", pad=6, fontweight="bold")
        if idx == 0:
            ax.set_ylabel("Density Profile $\\rho_A(z)$")
            ax.legend(loc="lower left", ncol=2, fontsize=8.0, frameon=True, framealpha=0.94)
    plt.tight_layout(w_pad=1.0)
    save_all("FigS2_density_profiles_repulsive")


# FIG S3
def make_figS3():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.6))
    ax1_r = ax1.twinx()
    for ez in [0.0, 1.0, 2.0, 3.0]:
        xis = np.array([ez / T for T in T_AD0])
        ax1.plot(xis, [data_ad0[ez][T]["M1"]/1e3 for T in T_AD0], M_EZ[ez], color=C_EZ[ez], markersize=6.0, label=f"$M_1$ ($E_z={ez:.0f}$)")
        ax1_r.plot(xis, [data_ad0[ez][T]["Rg1"] for T in T_AD0], M_EZ[ez], color=C_EZ[ez], mfc="none", markersize=6.5, lw=1.2)
    ax1.set_xlabel("Dimensionless Ratio $\\xi = E_z / T$")
    ax1.set_ylabel("Largest Cluster Mass $\\langle M_1 \\rangle$ ($10^3$ cells, filled)")
    ax1_r.set_ylabel("Radius of Gyration $\\langle R_{g,1} \\rangle$ (lattice units, open)")
    ax1.spines["top"].set_visible(False); ax1_r.spines["top"].set_visible(False)
    ax1.grid(True, linestyle=":", alpha=0.45); ax1.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=8.5)
    ax1.set_title("(a) Single-Parameter Cluster Collapse ($e_{AD} = 0.0$)", loc="left", pad=8, fontweight="bold")
    ax1.annotate("Depletion dip in $M_1$\n($R_{g,1}$ keeps rising)", xy=(2.97, 30.8), xytext=(1.55, 28.0),
                 arrowprops=dict(arrowstyle="->", color="#D55E00", lw=1.2), fontsize=8.3, color="#A84300", fontweight="bold")

    in_0, out_0, in_3_ok, out_3_ok, in_3_flag, out_3_flag = [], [], [], [], [], []
    for ez in [0.0, 1.0, 2.0, 3.0]:
        for T in T_AD0:
            in_0.append(data_ad0[ez][T]["inA"]); out_0.append(data_ad0[ez][T]["outA"])
    for ez in [0.0, 1.0, 2.0]:
        for T in T_AD3:
            vi, vo, vj = data_ad3[ez][T]["inA"], data_ad3[ez][T]["outA"], data_ad3[ez][T]["jA"]
            if (100.0 * abs(vi - vo) / vj if vj > 0 else 999.0) < 0.5:
                in_3_ok.append(vi); out_3_ok.append(vo)
            else:
                in_3_flag.append(vi); out_3_flag.append(vo)
    ax2.loglog(in_0, out_0, "o", color="#0072B2", markersize=6.0, alpha=0.85, label="Neutral ($e_{AD}=0$, 36 runs, $<0.5\\%$)")
    ax2.loglog(in_3_ok, out_3_ok, "s", color="#009E73", markersize=5.8, alpha=0.85, label="Repulsive converged (23 runs, $<0.5\\%$)")
    ax2.loglog(in_3_flag, out_3_flag, "^", color="#D55E00", markersize=6.8, label="Repulsive flagged (7 runs, $\\geq 0.5\\%$)")
    ax2.loglog([2e-6, 55.0], [2e-6, 55.0], "k--", lw=1.2, label="$j_{\\mathrm{out}} = j_{\\mathrm{in}}$")
    ax2.set_xlabel("Inflow Current $j_{\\mathrm{in}}$ (cells / MCS)"); ax2.set_ylabel("Outflow Current $j_{\\mathrm{out}}$ (cells / MCS)")
    ax2.set_xlim(2e-6, 55); ax2.set_ylim(2e-6, 55); style_ax(ax2)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.94, fontsize=7.8)
    ax2.set_title("(b) Mass-Conservation Audit (66 runs)", loc="left", pad=8, fontweight="bold")
    plt.tight_layout(w_pad=2.0)
    save_all("FigS3_cluster_collapse_and_convergence")


make_fig1(); make_fig2(); make_fig3(); make_fig4(); make_fig5(); make_fig6(); make_fig7()
make_figS1(); make_figS2(); make_figS3()

# Verify FigS4 author raster exists and check print resolution
s4_path = ROOT / "figures" / "FigS4_cluster_snapshots_3D.png"
im = Image.open(s4_path)
w, h = im.size
print(f"FigS4 verified: {w} x {h} px ({w/(190/25.4):.1f} ppi at 190 mm, {w/6.3:.1f} ppi at 6.3 in)")
print(f"Regenerated all 10 scripted figures (30 PNG/PDF/EPS files) into: {OUT_DIR}")
