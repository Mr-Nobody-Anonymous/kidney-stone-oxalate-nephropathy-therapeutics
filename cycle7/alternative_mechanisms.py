"""Cycle 7 — head-to-head test of three gut-lumen oxalate-interception mechanisms.

Motivation: cycles 3-6 all model the SAME mechanism (stoichiometric anionic
polymer binding) and all conclude that >=80% capture needs a ~1e8-fold
competitor-selectivity advantage, which no real guanidinium/polyamine chemistry
provides. Cycle 7 asks whether a *different* mechanism escapes that ceiling, and
what a polymer would actually need if binding is not assumed instantaneous.

Mechanisms simulated on the same patients (paired scenarios):
  A  polymer_best   stoichiometric binder, best-in-repo parameters
  B  enzyme         catalytic intraluminal oxalate decarboxylase (OxDC)
  C  dual           A + B together
  D  polymer_ideal  polymer with the 1e8 selectivity cycle6 demanded (bound)

Physics: 3 sequential lumen compartments (stomach -> small intestine -> colon)
with per-compartment pH-dependent enzyme activity, first-order absorption,
competitive Langmuir binding with finite access kinetics, and Michaelis-Menten
catalysis. Explicit mass balance is asserted every run.

NOT a clinical prediction. The enzyme capacity is calibrated to the URIROX-1
trial; everything else is literature-anchored but hypothetical.

Run: python cycle7/alternative_mechanisms.py
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

P = Path(__file__).parent
SEED = 20261130
N = 10000
STEPS = 40

# Literature anchors (citations in SOLUTION_REPORT.md):
#  - OxDC (B. subtilis): kcat ~50-60 s^-1, Km ~1-4 mM, activity maximal at pH
#    4-5 and negligible above pH 7.5 => gastric activity >> intestinal activity.
#  - Reloxaliase 7,500 U PO TID (URIROX-1): median 24h UOx reduction 22.6%
#    (placebo 9.7%); >=20% responders 48.3% (placebo 31.6%).
#  - Sevelamer HCl 3.2 g/day in enteric hyperoxaluria: 0.84->0.70 mmol/day,
#    not significant.
PH_ACTIVITY = np.array([0.55, 0.20, 0.10])   # stomach, small intestine, colon
KM_OXALATE_mM = 2.5                          # midpoint of the 1-4 mM range

DESIGNS = {
    # sites_mmol: accessible pockets per meal; kd_mM: intrinsic oxalate Kd;
    # comp_mult: competitor-Kd multiplier (>1 = more oxalate-selective);
    # tau_h: characteristic diffusion/access time into the gel;
    # cap_mmol_per_h: enzyme catalytic capacity per meal (None = no enzyme)
    "polymer_best": dict(sites_mmol=4.0, kd_mM=0.05, comp_mult=10.0, tau_h=0.5, cap_mmol_per_h=None),
    "enzyme": dict(sites_mmol=0.0, kd_mM=0.05, comp_mult=1.0, tau_h=0.5, cap_mmol_per_h=1.0),
    "dual": dict(sites_mmol=4.0, kd_mM=0.05, comp_mult=10.0, tau_h=0.5, cap_mmol_per_h=1.0),
    "polymer_ideal": dict(sites_mmol=10.404, kd_mM=0.0005, comp_mult=1e8, tau_h=0.1, cap_mmol_per_h=None),
    # --- engineered variants: what would a design have to look like? ---
    # Fouling-resistant binder: same capacity/selectivity, but site loss per
    # compartment cut to 30% (PEG brush / crosslink-density engineering).
    "binder_optimized": dict(sites_mmol=4.0, kd_mM=0.05, comp_mult=10.0, tau_h=0.5,
                             cap_mmol_per_h=None, release_scale=0.3),
    # pH-engineered enzyme: activity retained at intestinal pH instead of only
    # in the stomach (protein engineering or enteric delivery to the ileum).
    "enzyme_engineered": dict(sites_mmol=0.0, kd_mM=0.05, comp_mult=1.0, tau_h=0.5,
                              cap_mmol_per_h=1.0, ph_profile=(0.55, 0.55, 0.40)),
    # Both engineered mechanisms together.
    "dual_optimized": dict(sites_mmol=4.0, kd_mM=0.05, comp_mult=10.0, tau_h=0.5,
                           cap_mmol_per_h=1.0, release_scale=0.3,
                           ph_profile=(0.55, 0.55, 0.40)),
}


def scenarios(n=N, seed=SEED):
    r = np.random.default_rng(seed)

    def lu(a, b, size=n):
        return np.exp(r.uniform(np.log(a), np.log(b), size))

    return dict(
        ox_mmol=lu(0.3, 3.0),
        volume_L=r.uniform(0.3, 1.0),
        sites_scale=lu(0.5, 2.0),
        kd_scale=lu(0.3, 3.0),
        tau_scale=lu(0.5, 2.0),
        enzyme_scale=lu(0.3, 3.0),
        chloride_mM=r.uniform(50, 150),
        phosphate_mM=lu(1, 20),
        citrate_mM=lu(0.1, 5),
        kd_cl_mM=lu(10, 1000),
        kd_p_mM=lu(0.1, 10),
        kd_cit_mM=lu(0.1, 10),
        t=np.array([r.uniform(0.5, 2, n), r.uniform(1, 4, n), r.uniform(2, 12, n)]),
        ka=np.array([np.zeros(n), lu(0.03, 0.4, n), lu(0.01, 0.15, n)]),  # 1/h
        release=r.uniform(0, 0.1, n),   # site fouling per compartment
    )


def stressed(d, comp_factor=10.0, tau_factor=2.0, fouling_factor=2.0, enzyme_factor=0.5):
    """Pessimistic envelope: competitors bind 10x tighter, sites foul twice as
    fast, diffusion is twice as slow, enzyme loses half its activity."""
    s = dict(d)
    s["kd_cl_mM"] = d["kd_cl_mM"] / comp_factor
    s["kd_p_mM"] = d["kd_p_mM"] / comp_factor
    s["kd_cit_mM"] = d["kd_cit_mM"] / comp_factor
    s["tau_scale"] = d["tau_scale"] * tau_factor
    s["release"] = np.minimum(0.45, d["release"] * fouling_factor)
    s["enzyme_scale"] = d["enzyme_scale"] * enzyme_factor
    return s


def _free_amount(total, capacity, k_eff):
    """Free oxalate amount from O = x + S*x/(Keff+x); cancellation-safe root (mmol)."""
    b = k_eff + capacity - total
    return 2 * total * k_eff / (np.sqrt(b * b + 4 * total * k_eff) + b)


def run(d, design, cap_scale=None):
    """Simulate one mechanism for every patient; returns per-patient amounts."""
    n = len(d["ox_mmol"])
    O = d["ox_mmol"].copy()
    F = O.copy()     # free oxalate (mmol)
    B = np.zeros(n)  # polymer-bound
    D = np.zeros(n)  # enzymatically degraded
    A = np.zeros(n)  # absorbed
    V = d["volume_L"]
    comp = (d["chloride_mM"] / d["kd_cl_mM"]
            + d["phosphate_mM"] / d["kd_p_mM"]
            + d["citrate_mM"] / d["kd_cit_mM"])
    S0 = design["sites_mmol"] * d["sites_scale"]
    kd0 = design["kd_mM"] * d["kd_scale"]
    tau = design["tau_h"] * d["tau_scale"]
    release = d["release"] * design.get("release_scale", 1.0)
    ph = np.asarray(design.get("ph_profile", PH_ACTIVITY), dtype=float)
    kap = None
    if design["cap_mmol_per_h"] is not None:
        kap = design["cap_mmol_per_h"] * d["enzyme_scale"] * (1.0 if cap_scale is None else cap_scale)

    for j in range(3):
        dt = d["t"][j] / STEPS
        Vj = V * (1.0 + 0.5 * j)                       # dilution along the tract
        Sj = S0 * (1.0 - j * release)
        k_eff = kd0 * (1.0 + comp / design["comp_mult"]) * Vj
        relax = -np.expm1(-dt / tau)
        for _ in range(STEPS):
            # 1. Binding: move toward the competitive-Langmuir equilibrium,
            #    limited by finite access kinetics (not assumed instantaneous).
            if design["sites_mmol"] > 0:
                total = F + B
                target_free = _free_amount(total, Sj, k_eff)
                F = F + (target_free - F) * relax
                B = total - F
            # 2. Catalysis: Michaelis-Menten in amount form, pH-gated.
            if kap is not None:
                C = F / Vj
                v = kap * ph[j] * C / (KM_OXALATE_mM + C)   # mmol/h
                deg = np.minimum(F, v * dt)
                F -= deg
                D += deg
            # 3. Absorption of the remaining free oxalate.
            ab = F * (-np.expm1(-d["ka"][j] * dt))
            F -= ab
            A += ab

    mass_err = float(np.max(np.abs(F + B + D + A - O)))
    assert mass_err < 1e-9, mass_err
    assert min(F.min(), B.min(), D.min(), A.min()) > -1e-12
    return dict(absorbed=A, free=F, bound=B, degraded=D, ox=O, mass_err=mass_err)


def baseline_absorption(d):
    zero = dict(sites_mmol=0.0, kd_mM=0.05, comp_mult=1.0, tau_h=0.5, cap_mmol_per_h=None)
    return run(d, zero)["absorbed"]


def summarize(z, A0):
    red = np.clip(1.0 - z["absorbed"] / A0, 0, 1)
    cap = np.clip((z["bound"] + z["degraded"]) / z["ox"], 0, 1)
    return {
        "intercepted_percent_p10_p50_p90": np.round(np.percentile(cap, [10, 50, 90]) * 100, 2).tolist(),
        "urinary_reduction_percent_p10_p50_p90": np.round(np.percentile(red, [10, 50, 90]) * 100, 2).tolist(),
        "fraction_patients_ge_20pct": round(float(np.mean(red >= 0.2)), 4),
        "fraction_patients_ge_50pct": round(float(np.mean(red >= 0.5)), 4),
        "fraction_patients_ge_70pct": round(float(np.mean(red >= 0.7)), 4),
        "mass_error_mmol": z["mass_err"],
    }


def calibrate_enzyme(d, A0, target_median=0.226):
    """Find the enzyme capacity whose predicted median matches URIROX-1 (22.6%)."""
    lo, hi = 1e-3, 1e3
    for _ in range(50):
        mid = np.sqrt(lo * hi)
        med = np.median(np.clip(1 - run(d, DESIGNS["enzyme"], cap_scale=mid)["absorbed"] / A0, 0, 1))
        lo, hi = (mid, hi) if med < target_median else (lo, mid)
    return float(np.sqrt(lo * hi))


def polymer_frontier(d, A0, sites_grid, tau_grid):
    """Median urinary reduction for a grid of pocket capacity x access time."""
    rows = []
    for s in sites_grid:
        row = []
        for tau in tau_grid:
            design = dict(sites_mmol=s, kd_mM=0.05, comp_mult=10.0, tau_h=tau,
                          cap_mmol_per_h=None)
            red = np.clip(1 - run(d, design)["absorbed"] / A0, 0, 1)
            row.append(round(float(np.median(red)) * 100, 1))
        rows.append({"sites_mmol": s, "median_reduction_percent_by_tau_h": row})
    return {"tau_h": tau_grid, "rows": rows}


def selectivity_requirement(d, A0, comp_mults, sites_mmol=4.0, tau_h=0.5):
    """Stress-case performance of a binder as a function of oxalate selectivity."""
    ds = stressed(d)
    A0s = baseline_absorption(ds)
    rows = []
    for cm in comp_mults:
        design = dict(sites_mmol=sites_mmol, kd_mM=0.05, comp_mult=cm, tau_h=tau_h,
                      cap_mmol_per_h=None)
        red = np.clip(1 - run(ds, design)["absorbed"] / A0s, 0, 1)
        rows.append({
            "competitor_Kd_multiplier": cm,
            "stress_median_reduction_percent": round(float(np.median(red)) * 100, 2),
            "stress_fraction_patients_ge_50pct": round(float(np.mean(red >= 0.5)), 4),
        })
    return rows


def main():
    d = scenarios()
    A0 = baseline_absorption(d)
    out = {
        "scope": ("Mechanism comparison. Only the enzyme capacity is calibrated (to the "
                  "URIROX-1 median); all material parameters are hypothetical. Not a "
                  "clinical prediction."),
        "scenarios": N, "seed": SEED, "steps_per_compartment": STEPS,
        "baseline_median_fraction_of_dose_absorbed": round(float(np.median(A0 / d["ox_mmol"])), 4),
        "mechanisms": {},
    }
    cap = calibrate_enzyme(d, A0)
    ds = stressed(d)
    A0s = baseline_absorption(ds)
    out["stress_definition"] = ("competitor Kds /10, site fouling x2, access tau x2, "
                                "enzyme activity x0.5")
    for name, design in DESIGNS.items():
        z = run(d, design, cap_scale=cap if design["cap_mmol_per_h"] is not None else None)
        entry = summarize(z, A0)
        zs = run(ds, design, cap_scale=cap if design["cap_mmol_per_h"] is not None else None)
        entry["stress"] = summarize(zs, A0s)
        out["mechanisms"][name] = entry

    out["enzyme_calibration"] = {
        "calibrated_capacity_mmol_per_h_per_meal": round(cap, 4),
        "calibration_target": "URIROX-1 median 24h urinary oxalate reduction of 22.6%",
        "out_of_sample_check": "fraction of patients reaching >=20% reduction",
    }
    out["selectivity_requirement"] = selectivity_requirement(
        d, A0, comp_mults=[1, 3, 10, 30, 100, 1e3, 1e4, 1e6, 1e8]
    )
    out["polymer_access_frontier"] = polymer_frontier(
        d, A0, sites_grid=[1, 4, 10, 25], tau_grid=[0.1, 0.5, 1.0, 2.0, 4.0]
    )
    enz = out["mechanisms"]["enzyme"]
    out["external_validation"] = {
        "URIROX-1 reloxaliase 7500U TID": {
            "observed_median_reduction_percent": 22.6,
            "model_median_reduction_percent": enz["urinary_reduction_percent_p10_p50_p90"][1],
            "observed_ge_20pct_responders": 0.483,
            "model_ge_20pct_responders": enz["fraction_patients_ge_20pct"],
        },
        "URIROX-2 phase 3 (NCT03847090)": "terminated March 2022 for futility at interim analysis",
        "sevelamer 3.2 g/day, enteric hyperoxaluria": "0.84 -> 0.70 mmol/day, not significant",
    }
    # Which design actually clears a pre-declared robustness target?
    # Target fixed BEFORE looking at results: under the stress case, median
    # urinary oxalate reduction >= 50% AND >= 50% of patients >= 50%.
    target = {"median_reduction_percent_ge": 50.0, "fraction_patients_ge_50pct_min": 0.50}
    out["robustness_target"] = target
    out["target_clearance"] = {
        name: {
            "stress_median_reduction_percent": v["stress"]["urinary_reduction_percent_p10_p50_p90"][1],
            "stress_fraction_patients_ge_50pct": v["stress"]["fraction_patients_ge_50pct"],
            "passes": bool(
                v["stress"]["urinary_reduction_percent_p10_p50_p90"][1] >= target["median_reduction_percent_ge"]
                and v["stress"]["fraction_patients_ge_50pct"] >= target["fraction_patients_ge_50pct_min"]
            ),
        }
        for name, v in out["mechanisms"].items()
    }

    # Competitor invariance: catalytic interception should be blind to how
    # tightly the polymer-competitor anions bind, because enzymes act on the
    # substrate's own chemistry. Verified numerically, not assumed.
    d_comp = dict(d)
    d_comp["kd_cl_mM"] = d["kd_cl_mM"] / 100.0
    d_comp["kd_p_mM"] = d["kd_p_mM"] / 100.0
    d_comp["kd_cit_mM"] = d["kd_cit_mM"] / 100.0
    enz_base = np.median(np.clip(1 - run(d, DESIGNS["enzyme"], cap_scale=cap)["absorbed"] / A0, 0, 1))
    enz_comp = np.median(np.clip(1 - run(d_comp, DESIGNS["enzyme"], cap_scale=cap)["absorbed"] / A0, 0, 1))
    pol_base = np.median(np.clip(1 - run(d, DESIGNS["polymer_best"])["absorbed"] / A0, 0, 1))
    pol_comp = np.median(np.clip(1 - run(d_comp, DESIGNS["polymer_best"])["absorbed"] / A0, 0, 1))
    out["competitor_sensitivity"] = {
        "competitor_Kd_divided_by_100": True,
        "enzyme_median_reduction_percent_nominal_vs_shifted": [round(enz_base * 100, 2), round(enz_comp * 100, 2)],
        "polymer_median_reduction_percent_nominal_vs_shifted": [round(pol_base * 100, 2), round(pol_comp * 100, 2)],
    }
    (P / "cycle7_results.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
