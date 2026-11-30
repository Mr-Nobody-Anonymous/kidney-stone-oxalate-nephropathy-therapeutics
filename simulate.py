"""Hypothetical design-space exploration, NOT fitted pharmacology or clinical prediction.

Run: python simulate.py [--output-dir DIR] [--no-write]
Requires numpy. All input distributions are assumptions.
Concentrations are mol/L; Kd are mol/L; time is hours.

Model (reservoir-competitor form, see README §6):
  Keff = Kd * (1 + sum(Ci / Kdi))          competitors fixed as reservoirs
  O = x + S*x/(Keff + x)                    mass balance, solved analytically
  capture = ((O-x)/O) * (1 - exp(-transit/tau))
  urinary_reduction = capture * f_enteric

This is ONE of three model forms in the repo. cycle4/5/6 use a finite-pool
shared-pocket equilibrium; next_steps/simulate_v2.py uses a sequential
digestion ODE. Results across forms are NOT interchangeable — see
SOLUTION_REPORT.md. Do not cite simulate.py numbers as clinical predictions.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

SEED = 20261110
N = 20000

VARIANTS = {
    "baseline": (1, 1, 1),
    "double_capacity": (2, 1, 1),
    "selectivity_10x_with_penalties": (0.8, 0.1, 2),
    "combined": (1.6, 0.1, 2),
    "fast_access_only": (1, 1, 0.5),
}


def generate_scenarios(n: int = N, seed: int = SEED):
    """Generate the shared paired scenario arrays. RNG order is frozen for
    reproducibility — do not reorder these draws."""
    rng = np.random.default_rng(seed)

    def logu(a, b):
        return np.exp(rng.uniform(np.log(a), np.log(b), n))

    ox = logu(0.0001, 0.002)  # accessible soluble oxalate, not total dietary
    sites = logu(0.0002, 0.004)  # accessible pocket conc.; NOT a dose
    kd = logu(0.00001, 0.001)
    chloride = rng.uniform(0.05, 0.15, n)
    phosphate = logu(0.001, 0.02)
    citrate = logu(0.0001, 0.005)
    kcl = logu(0.01, 1)
    kp = logu(0.0001, 0.01)
    kcit = logu(0.0001, 0.01)
    competition = chloride / kcl + phosphate / kp + citrate / kcit
    transit = rng.uniform(1, 6, n)
    tau = logu(0.1, 5)
    fenteric = rng.uniform(0.2, 0.8, n)
    return {
        "ox": ox, "sites": sites, "kd": kd, "competition": competition,
        "transit": transit, "tau": tau, "fenteric": fenteric,
    }


def solve_free_oxalate(ox, sites, keff):
    """Stable positive quadratic root for free oxalate x in O = x + S*x/(Keff+x)."""
    b = keff + sites - ox
    return 2 * ox * keff / (np.sqrt(b * b + 4 * ox * keff) + b)


def model(scenarios, cap_factor=1, comp_factor=1, tau_factor=1):
    """Return (capture_fraction, urinary_reduction_fraction) arrays."""
    ox = scenarios["ox"]
    sites = scenarios["sites"]
    kd = scenarios["kd"]
    competition = scenarios["competition"]
    transit = scenarios["transit"]
    tau = scenarios["tau"]
    fenteric = scenarios["fenteric"]
    S = sites * cap_factor
    keff = kd * (1 + competition * comp_factor)
    free = solve_free_oxalate(ox, S, keff)
    eq = (ox - free) / ox
    captured = eq * (-np.expm1(-transit / (tau * tau_factor)))
    return captured, captured * fenteric


def run(n: int = N, seed: int = SEED):
    """Run all variants on shared scenarios. Returns (summary, arrays)."""
    scenarios = generate_scenarios(n, seed)
    summary = {}
    arrays = {}
    for name, pars in VARIANTS.items():
        c, u = model(scenarios, *pars)
        arrays[name] = u
        summary[name] = {
            "capture_percent_p10_p50_p90": (100 * np.percentile(c, [10, 50, 90])).round(2).tolist(),
            "urinary_reduction_percent_p10_p50_p90": (100 * np.percentile(u, [10, 50, 90])).round(2).tolist(),
            "fraction_scenarios_at_least_20pct_urinary_reduction": round(float(np.mean(u >= 0.2)), 4),
        }
    for name in arrays:
        summary[name]["fraction_better_than_paired_baseline"] = round(
            float(np.mean(arrays[name] > arrays["baseline"])), 4
        )
    # Numerical checks: equilibrium mass conservation and physical bounds.
    ox = scenarios["ox"]
    S = scenarios["sites"]
    keff = scenarios["kd"] * (1 + scenarios["competition"])
    x = solve_free_oxalate(ox, S, keff)
    res = float(np.max(np.abs(x + S * x / (keff + x) - ox)))
    assert res < 1e-12, f"mass-balance residual {res}"
    for a in arrays.values():
        assert np.all((a >= 0) & (a <= scenarios["fenteric"] + 1e-12))
    summary["checks"] = {
        "maximum_mass_balance_error_M": res,
        "scenarios": n,
        "seed": seed,
    }
    return summary, arrays


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).parent)
    parser.add_argument("--no-write", action="store_true", help="print only, do not write files")
    args = parser.parse_args(argv)
    summary, arrays = run()
    if not args.no_write:
        (args.output_dir / "results.json").write_text(json.dumps(summary, indent=2))
        np.savetxt(
            args.output_dir / "scenario_results.csv",
            np.column_stack([arrays[k] * 100 for k in arrays]),
            delimiter=",",
            header=",".join(k + "_urinary_reduction_percent" for k in arrays),
            comments="",
        )
    print(json.dumps(summary, indent=2))
    return summary


if __name__ == "__main__":
    main()
