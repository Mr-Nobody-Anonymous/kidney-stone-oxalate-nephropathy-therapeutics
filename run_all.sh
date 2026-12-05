#!/usr/bin/env bash
# Reproduce every simulation, screen and figure in this repository from scratch.
# Deterministic: all scripts use fixed RNG seeds, so outputs must match the
# committed JSON summaries (CSV dumps are git-ignored, see .gitignore).
#
# Usage:  ./run_all.sh            # run everything, then verify + test
#         ./run_all.sh --fast     # skip the slow cycle6 inverse-design sweep
set -euo pipefail
cd "$(dirname "$0")"

FAST=0
[[ "${1:-}" == "--fast" ]] && FAST=1

step () { printf '\n\033[1m== %s ==\033[0m\n' "$1"; }

step "1/11 simulate.py (20,000-scenario Monte Carlo)"
python3 simulate.py > /dev/null
echo "wrote results.json + scenario_results.csv"

step "2/11 molecule_design/build_candidate.py (RDKit conformers)"
python3 molecule_design/build_candidate.py > /dev/null

step "3/11 BGOX1_screen/screen.py (dielectric geometry triage)"
python3 BGOX1_screen/screen.py > /dev/null

step "4/11 BGOX1_guest_screen/pose_screen.py (96,000 poses per guest)"
python3 BGOX1_guest_screen/pose_screen.py > /dev/null

step "5/11 cycle3/simulate_cycle3.py"
python3 cycle3/simulate_cycle3.py > /dev/null
python3 cycle3/test_edit_requirements.py > /dev/null

step "6/11 cycle4/design_and_simulate.py"
python3 cycle4/design_and_simulate.py > /dev/null

step "7/11 cycle5/check_80_percent.py (feasibility frontier)"
python3 cycle5/check_80_percent.py > /dev/null

step "8/11 cycle6/optimize.py (inverse design sweep)"
if [[ $FAST -eq 1 ]]; then echo "skipped (--fast)"; else python3 cycle6/optimize.py > /dev/null; fi

step "9/11 next_steps/simulate_v2.py (sequential digestion holdout)"
python3 next_steps/simulate_v2.py > /dev/null

step "10/11 cycle7/alternative_mechanisms.py (binder vs enzyme vs dual)"
python3 cycle7/alternative_mechanisms.py > /dev/null

step "11/11 plot_simulations.py (overview simulation & benchmark figure)"
python3 plot_simulations.py > /dev/null

step "Rebuilding research packages"
python3 build_packages.py

step "Test suite"
python3 -m pytest tests/ -q

printf '\n\033[1;32mAll simulations reproduced and tests passed.\033[0m\n'
