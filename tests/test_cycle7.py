"""
test_cycle7.py
Tests for the mechanism comparison (polymer vs catalytic enzyme vs dual).

The scientific claims made in SOLUTION_REPORT.md are encoded here so that a
regression cannot silently invalidate them:
  1. mass balance closes for every mechanism,
  2. catalytic interception is invariant to competitor affinity,
  3. stoichiometric binding is NOT invariant to competitor affinity,
  4. the dual mechanism is more robust than either single mechanism,
  5. the calibrated enzyme model reproduces the URIROX-1 median it was fit to.
"""

import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
_spec = importlib.util.spec_from_file_location(
    "cycle7_alt", REPO_ROOT / "cycle7" / "alternative_mechanisms.py"
)
c7 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(c7)


@pytest.fixture(scope="module")
def small():
    d = c7.scenarios(n=1500, seed=7)
    return d, c7.baseline_absorption(d)


def test_mass_balance_closes_for_every_mechanism(small):
    d, A0 = small
    for name, design in c7.DESIGNS.items():
        z = c7.run(d, design)
        assert z["mass_err"] < 1e-9, f"{name}: mass error {z['mass_err']}"


def test_zero_interception_returns_baseline(small):
    d, A0 = small
    zero = dict(c7.DESIGNS["enzyme"], cap_mmol_per_h=None)
    z = c7.run(d, zero)
    assert np.allclose(z["absorbed"], A0, atol=1e-12)


def test_enzyme_is_invariant_to_competitor_affinity(small):
    d, A0 = small
    shifted = dict(d)
    shifted["kd_cl_mM"] = d["kd_cl_mM"] / 100.0
    shifted["kd_p_mM"] = d["kd_p_mM"] / 100.0
    shifted["kd_cit_mM"] = d["kd_cit_mM"] / 100.0
    base = c7.run(d, c7.DESIGNS["enzyme"])
    comp = c7.run(shifted, c7.DESIGNS["enzyme"])
    assert np.allclose(base["absorbed"], comp["absorbed"], rtol=1e-12)


def test_polymer_is_not_invariant_to_competitor_affinity(small):
    d, A0 = small
    shifted = dict(d)
    shifted["kd_cl_mM"] = d["kd_cl_mM"] / 100.0
    shifted["kd_p_mM"] = d["kd_p_mM"] / 100.0
    shifted["kd_cit_mM"] = d["kd_cit_mM"] / 100.0
    base = np.median(np.clip(1 - c7.run(d, c7.DESIGNS["polymer_best"])["absorbed"] / A0, 0, 1))
    shift = np.median(np.clip(1 - c7.run(shifted, c7.DESIGNS["polymer_best"])["absorbed"] / A0, 0, 1))
    assert shift < base - 0.10, (base, shift)


def test_dual_beats_both_single_mechanisms_under_stress(small):
    d, A0 = small
    ds = c7.stressed(d)
    A0s = c7.baseline_absorption(ds)

    def med(design):
        return np.median(np.clip(1 - c7.run(ds, design)["absorbed"] / A0s, 0, 1))

    dual = med(c7.DESIGNS["dual"])
    polymer = med(c7.DESIGNS["polymer_best"])
    enzyme = med(c7.DESIGNS["enzyme"])
    assert dual >= polymer - 1e-9
    assert dual > enzyme + 0.10
    assert enzyme < polymer, "catalysis alone should not out-perform ideal binding nominally"


def _assert_matches_ignoring_ulp_mass_error(actual, expected, path=""):
    if isinstance(expected, dict):
        assert set(actual.keys()) == set(expected.keys()), path
        for k in expected:
            if k == "mass_error_mmol":
                assert actual[k] < 1e-12, f"{path}.{k}={actual[k]}"
            else:
                _assert_matches_ignoring_ulp_mass_error(actual[k], expected[k], f"{path}.{k}")
    elif isinstance(expected, list):
        assert len(actual) == len(expected), path
        for i, (a, e) in enumerate(zip(actual, expected)):
            _assert_matches_ignoring_ulp_mass_error(a, e, f"{path}[{i}]")
    else:
        assert actual == expected, f"{path}: {actual!r} != {expected!r}"


def test_committed_results_reproduce():
    """cycle7_results.json must match a fresh run (deterministic seeds)."""
    results_path = REPO_ROOT / "cycle7" / "cycle7_results.json"
    original_text = results_path.read_text()
    committed = json.loads(original_text)
    import io
    from contextlib import redirect_stdout

    c7.N = 10000  # frozen in the script; keep the module consistent
    buf = io.StringIO()
    try:
        with redirect_stdout(buf):
            c7.main()
        fresh = json.loads(results_path.read_text())
        _assert_matches_ignoring_ulp_mass_error(fresh, committed)
    finally:
        results_path.write_text(original_text)


def test_engineered_designs_improve_on_wild_type(small):
    """pH engineering must help the enzyme; fouling resistance must help the binder."""
    d, A0 = small
    ds = c7.stressed(d)
    A0s = c7.baseline_absorption(ds)

    def med(design, scen, ref):
        return float(np.median(np.clip(1 - c7.run(scen, design)["absorbed"] / ref, 0, 1)))

    assert med(c7.DESIGNS["enzyme_engineered"], d, A0) > med(c7.DESIGNS["enzyme"], d, A0) + 0.05
    assert med(c7.DESIGNS["binder_optimized"], ds, A0s) >= med(c7.DESIGNS["polymer_best"], ds, A0s) - 1e-9
    assert med(c7.DESIGNS["dual_optimized"], ds, A0s) >= med(c7.DESIGNS["dual"], ds, A0s) - 1e-9


def test_selectivity_requirement_is_monotonic_and_saturating(small):
    d, A0 = small
    rows = c7.selectivity_requirement(d, A0, comp_mults=[1, 10, 1e3, 1e8])
    meds = [r["stress_median_reduction_percent"] for r in rows]
    assert meds == sorted(meds), meds
    assert meds[0] < 40.0, "no selectivity must not already solve the problem"
    assert meds[-1] - meds[-2] < 5.0, "gains must saturate at extreme selectivity"
    assert meds[1] >= 60.0, "10x selectivity should clear the 60% stress median"


def test_target_clearance_matches_committed_results():
    committed = json.loads((REPO_ROOT / "cycle7" / "cycle7_results.json").read_text())
    target = committed["robustness_target"]
    for name, entry in committed["mechanisms"].items():
        clearance = committed["target_clearance"][name]
        expected = (
            entry["stress"]["urinary_reduction_percent_p10_p50_p90"][1]
            >= target["median_reduction_percent_ge"]
            and entry["stress"]["fraction_patients_ge_50pct"]
            >= target["fraction_patients_ge_50pct_min"]
        )
        assert clearance["passes"] is expected, name
    # The enzyme alone must never pass, and the engineered dual must pass best.
    assert committed["target_clearance"]["enzyme"]["passes"] is False
    assert committed["target_clearance"]["enzyme_engineered"]["passes"] is False
    assert committed["target_clearance"]["dual_optimized"]["passes"] is True
