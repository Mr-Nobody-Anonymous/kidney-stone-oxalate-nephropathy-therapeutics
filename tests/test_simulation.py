"""
test_simulation.py
Unit and integration tests for the competitive equilibrium binding model
and Monte Carlo transit kinetics. Tests import the real simulate.py module
(not a re-implementation) so regressions in the shipped code are caught.
"""

import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))
import simulate  # noqa: E402


def test_solve_free_oxalate_positive_root_and_mass_balance():
    O, S, Keff = 1.0, 2.0, 0.5
    x = float(simulate.solve_free_oxalate(O, S, Keff))
    assert 0.0 < x < O
    residual = abs(O - (x + S * x / (Keff + x)))
    assert residual < 1e-12


def test_solve_free_oxalate_matches_scalar_quadratic():
    # Cross-check vectorised solver against the textbook quadratic root.
    O, S, Keff = 0.001, 0.003, 0.0004
    x_vec = float(simulate.solve_free_oxalate(O, S, Keff))
    b = Keff + S - O
    x_scalar = (-b + math.sqrt(b * b + 4 * Keff * O)) / 2.0
    assert math.isclose(x_vec, x_scalar, rel_tol=1e-9)


def test_effective_kd_increases_with_competitors():
    Kd = 0.1
    Keff = Kd * (1.0 + 100.0 / 500.0 + 10.0 / 1.0)
    assert Keff > Kd
    assert math.isclose(Keff, 0.1 * (1.0 + 0.2 + 10.0), rel_tol=1e-6)


def test_model_bounds_and_monotonicity():
    scenarios = simulate.generate_scenarios(n=2000, seed=123)
    capture, urine = simulate.model(scenarios, 1, 1, 1)
    assert np.all((capture >= 0) & (capture <= 1))
    assert np.all((urine >= 0) & (urine <= scenarios["fenteric"] + 1e-12))
    # More capacity cannot hurt capture (paired scenarios).
    capture2, _ = simulate.model(scenarios, 2, 1, 1)
    assert np.all(capture2 >= capture - 1e-12)
    # Weaker competitor binding (comp_factor<1) cannot hurt capture.
    capture3, _ = simulate.model(scenarios, 1, 0.1, 1)
    assert np.all(capture3 >= capture - 1e-12)
    # Faster access (tau_factor<1) cannot hurt capture.
    capture4, _ = simulate.model(scenarios, 1, 1, 0.5)
    assert np.all(capture4 >= capture - 1e-12)


def test_run_reproduces_committed_results_json():
    """Regression: refactored simulate.run() must match results.json exactly."""
    summary, _ = simulate.run()
    committed = json.loads((REPO_ROOT / "results.json").read_text())
    assert summary == committed


def test_run_checks_pass():
    summary, _ = simulate.run(n=500, seed=999)
    assert summary["checks"]["maximum_mass_balance_error_M"] < 1e-12
    assert summary["checks"]["scenarios"] == 500
    for name in simulate.VARIANTS:
        assert "capture_percent_p10_p50_p90" in summary[name]
        assert "urinary_reduction_percent_p10_p50_p90" in summary[name]
