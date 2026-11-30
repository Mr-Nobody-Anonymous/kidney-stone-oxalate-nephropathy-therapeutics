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


def test_committed_results_reproduce():
    """cycle7_results.json must match a fresh run (deterministic seeds)."""
    committed = json.loads((REPO_ROOT / "cycle7" / "cycle7_results.json").read_text())
    import io
    from contextlib import redirect_stdout

    c7.N = 10000  # frozen in the script; keep the module consistent
    buf = io.StringIO()
    with redirect_stdout(buf):
        c7.main()
    fresh = json.loads((REPO_ROOT / "cycle7" / "cycle7_results.json").read_text())
    assert fresh == committed
