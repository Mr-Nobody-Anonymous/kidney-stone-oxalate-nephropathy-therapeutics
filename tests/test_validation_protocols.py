"""
test_validation_protocols.py
Tests verifying pre-registered laboratory validation templates and simulation summary results.
"""

import json
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent

EXPECTED_DESIGNS = {
    "baseline",
    "double_capacity",
    "selectivity_10x_with_penalties",
    "combined",
    "fast_access_only",
}


def test_laboratory_measurement_template_schema():
    template_file = REPO_ROOT / "next_steps" / "laboratory_measurements_BLANK.csv"
    assert template_file.exists()
    lines = template_file.read_text().strip().splitlines()
    assert len(lines) >= 1
    header = lines[0].split(",")
    required_cols = [
        "sample_id", "material_label", "batch_id", "condition_id",
        "free_oxalate_mmol", "bound_oxalate_mmol",
    ]
    for col in required_cols:
        assert col in header, f"Missing required column: {col}"
    # Template must ship blank: header + a single "NOT PERFORMED" sentinel row.
    assert len(lines) <= 2, "Lab template must ship blank; do not commit fabricated measurements"
    if len(lines) == 2:
        assert "NOT PERFORMED" in lines[1].upper(), "Sentinel row must be explicitly NOT PERFORMED"


def test_results_json_schema():
    results_file = REPO_ROOT / "results.json"
    assert results_file.exists()
    data = json.loads(results_file.read_text())
    assert EXPECTED_DESIGNS.issubset(data.keys()), f"Missing designs: {EXPECTED_DESIGNS - data.keys()}"
    assert data["checks"]["scenarios"] == 20000
    assert data["checks"]["seed"] == 20261110
    assert data["checks"]["maximum_mass_balance_error_M"] < 1e-12
    for name in EXPECTED_DESIGNS:
        entry = data[name]
        for key in (
            "capture_percent_p10_p50_p90",
            "urinary_reduction_percent_p10_p50_p90",
            "fraction_scenarios_at_least_20pct_urinary_reduction",
            "fraction_better_than_paired_baseline",
        ):
            assert key in entry, f"{name} missing {key}"
        p10, p50, p90 = entry["urinary_reduction_percent_p10_p50_p90"]
        assert 0 <= p10 <= p50 <= p90 <= 100
    # Known regression values (seed 20261110, N=20000).
    assert data["baseline"]["urinary_reduction_percent_p10_p50_p90"] == [2.07, 12.7, 40.74]
    assert data["combined"]["urinary_reduction_percent_p10_p50_p90"] == [7.01, 23.06, 53.34]


def test_no_lfs_pointer_files_among_tracked_csvs():
    """Regenerable CSVs must be real files, not LFS pointers (see .gitattributes)."""
    for rel in [
        "scenario_results.csv",
        "cycle3/selected_holdout.csv",
        "cycle4/capture_scenarios.csv",
        "cycle6/interior_inputs.csv",
        "cycle6/test_outputs.csv",
        "next_steps/holdout_results.csv",
    ]:
        p = REPO_ROOT / rel
        if not p.exists():
            continue  # generated on demand; absence is acceptable pre-run
        head = p.read_text(errors="ignore")[:200]
        assert "git-lfs" not in head, f"{rel} is an LFS pointer — regenerate it (see README)"


def test_simulation_figures_exist_and_regenerate(tmp_path):
    """Overview and Cycle 4 decision map PNGs exist and plot cleanly from JSON outputs."""
    import sys

    if str(REPO_ROOT) not in sys.path:
        sys.path.insert(0, str(REPO_ROOT))
    import plot_simulations

    overview = REPO_ROOT / "simulation_overview.png"
    cycle4_map = REPO_ROOT / "cycle4" / "competition_decision_map.png"
    for p in (overview, cycle4_map):
        assert p.exists(), f"Missing generated figure: {p}"
        data = p.read_bytes()
        assert data[:8] == b"\x89PNG\r\n\x1a\n" and len(data) > 10_000

    rendered = plot_simulations.generate_overview(tmp_path / "overview.png")
    assert rendered.exists() and rendered.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"
