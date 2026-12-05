#!/usr/bin/env python3
"""Generate simulation_overview.png from committed simulation and screening JSON outputs.

Reads:
  - results.json (simulate.py, N=20,000 paired Monte Carlo scenarios)
  - cycle7/cycle7_results.json (cycle7/alternative_mechanisms.py, N=10,000 patients)
  - BGOX1_guest_screen/pose_results.json (pose_screen.py, 96,000 poses/guest)
  - reference_data/reference_ions_metadata.json (physiological concentration bounds)
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent


def generate_overview(output_path: Path | None = None) -> Path:
    """Plot the 4-panel simulation and benchmark overview figure."""
    out = output_path or (ROOT / "simulation_overview.png")
    mc = json.loads((ROOT / "results.json").read_text(encoding="utf-8"))
    c7 = json.loads((ROOT / "cycle7" / "cycle7_results.json").read_text(encoding="utf-8"))
    poses = json.loads((ROOT / "BGOX1_guest_screen" / "pose_results.json").read_text(encoding="utf-8"))
    ions = json.loads((ROOT / "reference_data" / "reference_ions_metadata.json").read_text(encoding="utf-8"))

    fig, axes = plt.subplots(2, 2, figsize=(14, 10), facecolor="white")
    fig.suptitle(
        "Competitive Oxalate Sequestration vs. Enzymatic Degradation: Simulations & Literature Anchors",
        fontsize=13.5,
        fontweight="bold",
        y=0.98,
    )

    # Panel A: Primary 20,000-scenario Monte Carlo (simulate.py) + clinical comparators
    ax = axes[0, 0]
    mc_keys = [
        ("baseline", "Baseline Binder"),
        ("fast_access_only", "Fast Access (0.5x tau)"),
        ("selectivity_10x_with_penalties", "Selectivity (10x)"),
        ("double_capacity", "Double Capacity (2x)"),
        ("combined", "Combined Lead (1.6x, 10x)"),
    ]
    labels = [lbl for _, lbl in mc_keys]
    p10 = np.array([mc[k]["urinary_reduction_percent_p10_p50_p90"][0] for k, _ in mc_keys])
    p50 = np.array([mc[k]["urinary_reduction_percent_p10_p50_p90"][1] for k, _ in mc_keys])
    p90 = np.array([mc[k]["urinary_reduction_percent_p10_p50_p90"][2] for k, _ in mc_keys])
    y_pos = np.arange(len(mc_keys))
    bars = ax.barh(y_pos, p50, color=["#64748b", "#38bdf8", "#0ea5e9", "#0284c7", "#0369a1"], height=0.58)
    ax.errorbar(
        p50,
        y_pos,
        xerr=[p50 - p10, p90 - p50],
        fmt="none",
        ecolor="#0f172a",
        elinewidth=1.4,
        capsize=4,
    )
    ax.axvline(16.7, color="#d97706", linestyle="--", linewidth=1.4, label="Sevelamer HCl 3.2 g/d (~16.7%, n.s.)")
    ax.axvline(22.6, color="#dc2626", linestyle=":", linewidth=1.6, label="URIROX-1 Reloxaliase (22.6% median)")
    for i, val in enumerate(p50):
        ax.text(p90[i] + 1.2, i, f"{val:.2f}% [{p10[i]:.1f}-{p90[i]:.1f}]", va="center", fontsize=8.5)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=9)
    ax.set_xlim(0, 76)
    ax.set_ylim(-0.6, 5.45)
    ax.set_xlabel("Urinary Oxalate Reduction (%): Median & p10-p90")
    ax.set_title("A. Primary Monte Carlo Design Space (N=20,000, simulate.py)", fontsize=10.5, fontweight="bold")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 0.99), ncol=2, fontsize=7.6, framealpha=0.95)
    ax.grid(axis="x", alpha=0.25)

    # Panel B: Cycle 7 Head-to-Head Mechanisms (Nominal vs Stress, N=10,000)
    ax = axes[0, 1]
    c7_keys = [
        ("enzyme", "Enzyme WT\n(URIROX-1 cal.)"),
        ("enzyme_engineered", "Enzyme\n(pH-eng.)"),
        ("polymer_best", "Binder\n(best-in-repo)"),
        ("binder_optimized", "Binder\n(low fouling)"),
        ("dual", "Dual\n(Binder+Enz)"),
        ("dual_optimized", "Dual\n(Both Eng.)"),
    ]
    mech = c7["mechanisms"]
    nom_med = [mech[k]["urinary_reduction_percent_p10_p50_p90"][1] for k, _ in c7_keys]
    str_med = [mech[k]["stress"]["urinary_reduction_percent_p10_p50_p90"][1] for k, _ in c7_keys]
    x = np.arange(len(c7_keys))
    w = 0.36
    ax.bar(x - w / 2, nom_med, width=w, color="#2563eb", label="Nominal median (%)")
    ax.bar(x + w / 2, str_med, width=w, color="#ef4444", label="Stress median (%)")
    ax.axhline(50.0, color="#16a34a", linestyle="--", linewidth=1.4, label="Robustness target (stress >=50%)")
    for idx, (nv, sv) in enumerate(zip(nom_med, str_med)):
        ax.text(idx - w / 2, nv + 1.5, f"{nv:.1f}", ha="center", va="bottom", fontsize=7.8)
        ax.text(idx + w / 2, sv + 1.5, f"{sv:.1f}", ha="center", va="bottom", fontsize=7.8)
    ext = c7["external_validation"]["URIROX-1 reloxaliase 7500U TID"]
    ax.text(
        0.02,
        0.58,
        f"URIROX-1 check:\n>=20% responders\n{ext['observed_ge_20pct_responders']*100:.1f}% obs vs {ext['model_ge_20pct_responders']*100:.1f}% model",
        transform=ax.transAxes,
        va="center",
        fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#f8fafc", edgecolor="#cbd5e1"),
    )
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, lbl in c7_keys], fontsize=8)
    ax.set_ylim(0, 126)
    ax.set_ylabel("Median Urinary Oxalate Reduction (%)")
    ax.set_title("B. Cycle 7 3-Compartment Lumen Model (N=10,000 Patients)", fontsize=10.5, fontweight="bold")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 0.99), ncol=2, fontsize=7.8, framealpha=0.95)
    ax.grid(axis="y", alpha=0.25)

    # Panel C: Stress-case selectivity requirement (cycle7)
    ax = axes[1, 0]
    sel = c7["selectivity_requirement"]
    mults = np.array([r["competitor_Kd_multiplier"] for r in sel], dtype=float)
    s_med = np.array([r["stress_median_reduction_percent"] for r in sel], dtype=float)
    s_pass = np.array([r["stress_fraction_patients_ge_50pct"] * 100.0 for r in sel], dtype=float)
    ax.semilogx(mults, s_med, marker="o", linewidth=2.0, color="#0f766e", label="Stress median reduction (%)")
    ax.semilogx(mults, s_pass, marker="s", linewidth=2.0, linestyle="--", color="#7c3aed", label="Patients >=50% reduction (%)")
    ax.axhline(50.0, color="#16a34a", linestyle=":", linewidth=1.3, label="50% robustness threshold")
    ax.axvline(10.0, color="#475569", linestyle="-.", linewidth=1.1)
    ax.annotate("10x clears bar\n(68.5% med, 78.0% >=50%)", xy=(10, 68.5), xytext=(28, 34), arrowprops=dict(arrowstyle="->", lw=1.0), fontsize=8)
    ax.annotate("~100x saturates\n(84.8% -> 89.1%)", xy=(100, 84.8), xytext=(400, 74), arrowprops=dict(arrowstyle="->", lw=1.0), fontsize=8)
    ax.set_xlabel("Oxalate-over-Competitor Kd Selectivity Multiplier (log scale)")
    ax.set_ylabel("Percentage (%)")
    ax.set_ylim(0, 108)
    ax.set_title("C. Stress-Case Selectivity Requirement (4 mmol/meal, tau=0.5 h)", fontsize=10.5, fontweight="bold")
    ax.legend(loc="lower right", fontsize=8, framealpha=0.95)
    ax.grid(True, which="both", alpha=0.22)

    # Panel D: Rigid Geometric Pose Screen vs Lumen Anion Concentrations
    ax = axes[1, 1]
    pr = poses["results"]
    guest_specs = [
        ("citrate", f"Citrate (-3)\n{ions['Citrate Trianion']['target_concentration_mM']} mM", "#dc2626"),
        ("oxalate", f"Oxalate (-2) [Target]\n{ions['Oxalate Dianion']['target_concentration_mM']} mM", "#16a34a"),
        ("hydrogen_phosphate", f"HPO4^2- (-2)\n{ions['Hydrogen Phosphate Dianion']['target_concentration_mM']} mM", "#d97706"),
        ("sulfate", f"Sulfate (-2)\n{ions['Sulfate Dianion']['target_concentration_mM']} mM", "#ca8a04"),
        ("chloride", "Chloride (-1)\n50 - 150 mM", "#64748b"),
    ]
    g_labels = [lbl for _, lbl, _ in guest_specs]
    counts = [pr[k]["both_arm_proximity"] for k, _, _ in guest_specs]
    colors = [col for _, _, col in guest_specs]
    gy = np.arange(len(guest_specs))
    ax.barh(gy, counts, color=colors, height=0.58)
    for i, c in enumerate(counts):
        ax.text(c + 20, i, f"{c:,} / 96,000", va="center", fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlim(0, 1480)
    ax.set_yticks(gy)
    ax.set_yticklabels(g_labels, fontsize=8.5)
    ax.set_xlabel("Dual-Arm Proximity Poses (2.5-3.5 A; geometry only, not Delta-G)")
    ax.set_title("D. BGOX-1 Guest Pose Screen vs. Intestinal Ion Pools", fontsize=10.5, fontweight="bold")
    ax.grid(axis="x", alpha=0.25)

    fig.text(
        0.5,
        0.01,
        "Data sources: results.json, cycle7/cycle7_results.json, BGOX1_guest_screen/pose_results.json, reference_data/reference_ions_metadata.json. Enzyme calibrated to URIROX-1 (22.6%); all binder affinities remain in silico until synthesized.",
        ha="center",
        fontsize=8,
        color="#334155",
    )
    fig.tight_layout(rect=[0, 0.03, 1, 0.95])
    fig.savefig(out, dpi=160)
    plt.close(fig)
    return out


if __name__ == "__main__":
    p = generate_overview()
    print(f"Wrote {p}")
