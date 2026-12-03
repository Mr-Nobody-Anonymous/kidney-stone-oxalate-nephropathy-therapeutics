# SOLUTION_REPORT.md

**Scope:** what was broken in this repository, what was changed, how it was verified
locally, how it was checked against the published literature, and what the new
simulation (Cycle 7) concluded.

**Environment used for every number below:** Python 3.11.2 · NumPy 2.4.6 ·
SciPy 1.17.1 · pandas 3.1.1 · Matplotlib 3.11.2 · RDKit 2026.09.3 · pytest 9.2.0.
Date of verification: 2026-11-30.

---

## 1. Verdict up front

The repository builds and runs, but its headline framing was wrong. Three things
were true before this pass and are now fixed or disclosed:

1. **The repo could not be used by anyone who cloned it.** Six CSVs and eight
   `*_package.zip` bundles were Git LFS pointers with no retrievable payload, and
   `tests/` could not even import the code it was testing.
2. **Several README claims were not supported by the repo's own outputs** — a
   conformer distance range that no longer reproduced, a pose screen described as
   "binding affinity" when it computes distances only, and a structure map with
   two files that do not exist.
3. **The honest scientific conclusion was buried.** Cycles 3–6 all show the
   polymer approach cannot reach 80% capture without a 10⁸-fold selectivity
   advantage. The README presented the passing nominal corners as if the design
   worked.

After the fixes, all tests pass, every simulation reproduces, and there is a new
head-to-head mechanism test (Cycle 7) that answers the engineering question the
repo had been avoiding: **which mechanism should actually be pursued, and what is
its ceiling?**

---

## 2. What was broken, and the fix

| # | Problem (verified) | Fix |
|---|---|---|
| 1 | `unzip -l *.zip` failed on all 8 bundles: *"End-of-central-directory signature not found"*. They were 130-byte LFS pointers; `git lfs` was not installed. | Removed the pointers from tracking, deleted `.gitattributes`, added `build_packages.py` which rebuilds every bundle from versioned files, and documented the change in README §9. |
| 2 | Six tracked CSVs (`scenario_results.csv`, `cycle3/selected_holdout.csv`, `cycle4/capture_scenarios.csv`, `cycle6/interior_inputs.csv`, `cycle6/test_outputs.csv`, `next_steps/holdout_results.csv`) were also LFS pointers, so any analysis reading them got a 132-byte text stub. | Untracked them, git-ignored them, regenerated with the real scripts (~23 MB of deterministic data), and added a test that fails if an LFS pointer ever comes back. |
| 3 | `tests/test_simulation.py` contained its **own copy** of the model and never imported `simulate.py`; a regression in the shipped code would have passed. | Refactored `simulate.py` into importable `generate_scenarios` / `solve_free_oxalate` / `model` / `run` functions with a `--no-write` CLI, then rewrote the tests to import it and to require **exact** equality with the committed `results.json`. |
| 4 | `tests/test_validation_protocols.py` ended with `assert "designs" in data or "baseline" in data or ... or len(data) > 0` — a tautology that can never fail. | Replaced with a schema check over every design key, monotonicity of the p10 ≤ p50 ≤ p90 triplets, mass-balance threshold, and pinned regression values. |
| 5 | `molecule_design/BGOX-1.smiles` stored the SMILES and a trailing label on one line (`...c1 BGOX-1_hypothetical_module`). RDKit tolerates it by discarding the tail, so the file stopped being a valid SMILES file for any strict parser. | SMILES on line 1, comments on `#` lines; `build_candidate.py` now writes the same format. A test asserts the first non-comment line is a single token and round-trips. |
| 6 | `reference_data/reference_ions_metadata.json` declared `formal_charge: 2` for sevelamer, while the SDF contains a dication **plus two chlorides** (net 0). | Corrected to 0 with an explicit `charge_note`, mirrored in `download_and_generate_references.py`, and enforced by a test that compares metadata against SDF charges. |
| 7 | `download_and_generate_references.py` executed network calls at import time, overwrote good files with failures, and could not be imported or tested. | Rewritten with `main()`, `--skip-download`, `--force`, per-file skip, and failure paths that never clobber existing data. |
| 8 | README claimed the guanidinium arms span **8.16–9.55 Å "matching the geometrical requirements"**; the current build gives **7.97–9.56 Å**. | Quoted the current value, stated the version dependence, and removed the geometric overclaim (see §5). |
| 9 | README structure map listed `BGOX1_screen/report.md` (actual file: `screen_report.md`) and described `pose_results.json` as "relative binding affinity metrics". | Corrected the path and relabelled the file as geometry/pose counts, "NOT affinities". |
| 10 | No CI, no one-command reproduction, no pinned environment; `requirements.txt` had unpinned lower bounds only. | Added `.github/workflows/ci.yml` (Python 3.10/3.11/3.12, pytest + full reproduction), `run_all.sh`, version-upper-bounded requirements, and a reproducibility table. |

---

## 3. Local verification (everything re-run from scratch)

| Command | Result |
|---|---|
| `python3 -m pytest tests/ -v` | **25 passed** (was 11, of which 2 were tautologies) |
| `python3 simulate.py` | `results.json` reproduced **exactly** (diff = trailing-newline only) |
| `python3 molecule_design/build_candidate.py` | 30 MMFF conformers; C16H30N6O4+2; mass 370.454 g/mol |
| `python3 BGOX1_screen/screen.py` | structural checks pass at ε=1.0 and 78.4 |
| `python3 BGOX1_guest_screen/pose_screen.py` | 96,000 poses/guest; no oxalate preference |
| `python3 cycle3/simulate_cycle3.py` + `test_edit_requirements.py` | nominal capture 46.34%, severe combined ≈0% |
| `python3 cycle4/design_and_simulate.py` | 4 mmol pockets: capture p50 83.7%, but phosphate/citrate depletion p50 ≈21% each |
| `python3 cycle5/check_80_percent.py` | "No robust 80% capture-plus-selectivity result in this stated envelope" |
| `python3 cycle6/optimize.py` | ≥85% only with competitor Kd ×1e8 and oxalate Kd ÷100 |
| `python3 next_steps/simulate_v2.py` | aspirational capture p50 96.1%; stress p50 69.3% |
| `python3 cycle7/alternative_mechanisms.py` | new — see §5 |
| `./run_all.sh` | all 10 steps + package rebuild + 25 tests, exit 0 |

Numerical hygiene: mass-balance residual ≤ 1e-9 mmol everywhere (typically
1e-15), asserted inside the scripts *and* in tests. `simulate.py` reports
1.95×10⁻¹⁸ M.

---

## 4. What the internet said (and how it changed the conclusions)

Five published sources were checked; three of them contradict claims the repo
was making.

| Source | Finding | Consequence for this repo |
|---|---|---|
| [NEJM Evidence — URIROX-1](https://evidence.nejm.org/doi/full/10.1056/EVIDoa2100053) | Oral oxalate decarboxylase (reloxaliase 7,500 U TID): urinary oxalate −22.6% vs −9.7% placebo; ≥20% responders 48.3% vs 31.6%. | Used as the **calibration and validation target** for the Cycle 7 enzyme model. |
| [ClinicalTrials.gov NCT03847090 — URIROX-2](https://clinicaltrials.gov/study/NCT03847090) + Allena bankruptcy filing | Phase 3 **terminated March 2022** for futility at interim; effect smaller than assumed. | The enzyme ceiling is real, not a modelling artefact. Disclosed in README §12–14. |
| [PMC5790159 — sevelamer in enteric hyperoxaluria](https://pmc.ncbi.nlm.nih.gov/articles/PMC5790159/) | 3.2 g/day: urinary oxalate 0.84 → 0.70 mmol/day, **not significant**; CaOx supersaturation unchanged (citrate down, calcium up). | Direct evidence that the marketed embodiment of this polymer class does not deliver; quoted in README §14. |
| [US7459502B2 (Ilypsa, 2008)](https://patents.google.com/patent/US7459502B2/en) | Claims crosslinked polyamines including **guanidino groups and anion imprinting** for phosphate/oxalate binding in the gut. | **Direct prior art.** The repo's "novel polymer" framing is removed; no novelty claim is made. |
| [J. Phys. Chem. A — guanidinium oxoanion recognition](https://pubs.acs.org/doi/10.1021/acs.jpca.0c09568) | Guanidinium binds sulfate > dihydrogen phosphate > nitrate > nitrite, halides weak. | Guanidinium is **not** oxalate-selective; consistent with the pose screen finding (oxalate 1004 poses vs citrate 1192). |

Additional kinetic anchor: oxalate decarboxylase k_cat ≈ 50–60 s⁻¹, K_M ≈ 1–4 mM,
pH optimum 4–5 with negligible activity above pH 7.5
([PMC3077560](https://pmc.ncbi.nlm.nih.gov/articles/PMC3077560/)). Those numbers
set the per-compartment pH activity factors (0.55 stomach / 0.20 small intestine /
0.10 colon) in Cycle 7.

---

## 5. New science: Cycle 7 — is the mechanism wrong, or just the molecule?

All of cycles 3–6 assume one mechanism: *stoichiometric anion binding*. When a
mechanism keeps failing its own feasibility test, the useful question is whether
a **different mechanism** escapes the ceiling. `cycle7/alternative_mechanisms.py`
puts three mechanisms on the same 10,000 simulated patients in a 3-compartment
lumen model (stomach → small intestine → colon), with finite binding-access
kinetics, Michaelis–Menten catalysis, pH gating, and mass balance asserted on
every run.

### Results

| Mechanism | Nominal: intercept p50 | Nominal: urinary reduction p50 (p10–p90) | Stress: reduction p50 | Stress: % patients ≥70% |
|---|---:|---:|---:|---:|
| Stoichiometric binder, best-in-repo parameters | 91.0% | **91.7%** (75.9–97.3) | 68.5% | 47.1% |
| Catalytic oxalate decarboxylase (calibrated) | 27.4% | **22.6%** (8.9–51.6) | 11.9% | 0% |
| **Dual (binder + enzyme)** | 92.4% | **93.1%** (80.1–97.8) | **72.3%** | **54.8%** |
| Binder + cycle-6's 10⁸ selectivity (bound case) | 99.99% | 99.99% | 99.97% | 100% |

*Stress case: competitor K_d ÷ 10, site fouling × 2, access time × 2, enzyme activity × 0.5.*

### The three findings that matter

1. **Catalysis is immune to competitor chemistry.** Dividing every competitor
   K_d by 100 changes the enzyme result by **0.00** percentage points
   (22.6% → 22.6%). The same perturbation collapses the binder from 91.7% to
   **30.5%**. This is the fundamental advantage of degrading the substrate rather
   than competing for it, and it is verified numerically in
   `tests/test_cycle7.py::test_enzyme_is_invariant_to_competitor_affinity`.
2. **Catalysis is transit-limited, and the model reproduces the trial.** Even
   with large catalytic capacity, the enzyme only sees oxalate for the hours the
   meal spends in the gut. Calibrated to the URIROX-1 median (22.6%), it predicts
   exactly that median and **56.2%** of patients above the 20%-reduction
   threshold versus **48.3%** observed — a fair out-of-sample check that
   over-predicts responders by ~8 points (reported, not hidden).
3. **Combination is the only robust design.** Under stress the dual mechanism
   holds a 72.3% median reduction against 68.5% (binder) and 11.9% (enzyme), with
   54.8% of patients still above the 70% line. The two mechanisms fail in
   *different* ways — the binder fails when competitors out-compete it, the
   enzyme fails when activity is lost — so they hedge each other.

### Access-time frontier (why cycles 5–6 were right about the polymer)

Median urinary reduction, binder only, as a function of accessible pocket
capacity (rows) and access time τ (columns, hours):

| pockets (mmol/meal) | τ=0.1 h | τ=0.5 h | τ=1 h | τ=2 h | τ=4 h |
|---:|---:|---:|---:|---:|---:|
| 1 | 58.9% | 58.8% | 56.1% | 48.4% | 36.5% |
| 4 | 93.7% | 91.7% | 85.7% | 73.1% | 54.8% |
| 10 | 98.0% | 96.1% | 90.7% | 77.8% | 58.1% |
| 25 | 99.3% | 97.7% | 92.5% | 79.3% | 59.0% |

Beyond ~4 mmol/meal of pockets, **adding capacity buys almost nothing** — the
binding is limited by how fast oxalate can reach the sites and by competitor
displacement, not by the number of sites. This is the quantitative reason the
cycle-6 inverse design had to resort to a 10⁸ selectivity multiplier, and it says
where engineering effort should go: **access kinetics and fouling resistance,
not more binding sites.**

### 5.1 Engineered variants and the resulting specification

Seven designs were run through the identical engine, with a robustness target
declared before the results were inspected (stress-case median ≥50% **and**
≥50% of patients ≥50%):

| Design | Nominal p50 | Stress p50 | Stress, patients ≥50% | Passes |
|---|---:|---:|---:|:--:|
| Binder, best-in-repo | 91.7% | 68.5% | 78.0% | ✅ |
| Enzyme, wild type (calibrated) | 22.6% | 11.9% | 0.2% | ❌ |
| Dual | 93.1% | 72.3% | 84.8% | ✅ |
| Binder + 10⁸ selectivity (bound case) | 100.0% | 100.0% | 100% | ✅ |
| Fouling-resistant binder (site loss ×0.3) | 92.1% | 70.9% | 81.4% | ✅ |
| pH-engineered enzyme (activity at intestinal pH) | **35.5%** | 19.6% | 5.7% | ❌ alone |
| Dual, both engineered | 93.9% | **75.9%** | **90.4%** | ✅ best |

**The solution the models support** is not a molecule, it is a specification:

| Requirement | Value | Why |
|---|---|---|
| Accessible pockets | ≥4 mmol per meal | Beyond 4 mmol the access-time frontier is flat (93.7% → 99.3% at τ=0.1 h for 4→25 mmol) |
| Access time τ | ≤0.5 h | τ=4 h costs ~37 points at 4 mmol (91.7% → 54.8%) |
| Oxalate selectivity | ≥10× (saturates ~100×) | Median-patient target clears at 10×; 1× gives only 28.3% |
| Site fouling | ≤3% per compartment | Fouling ×2 costs ~2.4 points under stress |
| Enzyme pH activity | retained at pH 6.5–7 | Largest single lever: 22.6% → 35.5% (+57% relative) |
| Enzyme capacity | ≥0.68 mmol/h per meal | Value calibrated to the URIROX-1 median |

Reconciliation with Cycle 6: Cycle 6 reported that ≥85% capture in **all 6,144
parameter corners** requires a 10⁸ competitor $K_d$ multiplier. That remains true
and is the correct answer to "can this be guaranteed for every patient and every
parameter combination?". The median-based requirement is ~10× and saturates at
~100×. Both numbers are now stated side by side (README §12.2) so neither can be
quoted out of context.

---

## 6. Reproducing all of this

```bash
pip install -r requirements.txt
./run_all.sh          # 10 simulations + package rebuild + 25 tests
python -m pytest tests/ -v
python cycle7/alternative_mechanisms.py   # the new mechanism study
```

---

## 7. What is still not answered

- **No synthesis, no binding data, no animal or clinical data** exist for BGOX-1
  or PAA-G25. Nothing here is a therapeutic.
- The enzyme arm of Cycle 7 is **calibrated** to a trial that later failed; it
  should be read as "the model can reproduce a known modest effect", not as
  evidence the mechanism will work.
- **Calcium and oxalate speciation are absent** from every engine. Intestinal
  Ca²⁺ is the largest real competitor for oxalate and would change all absolute
  numbers.
- Even the best engineered design (75.9% stress median) assumes the binder works
  without intestinal calcium competition; adding Ca²⁺ would lower every binder
  number here.
- The dual-mechanism result is a **hypothesis with a plausible failure mode**:
  proteolytic degradation of an orally dosed enzyme in the same lumen where the
  polymer must stay un-fouled.
- The most valuable next experiment is not another simulation. It is the
  INFOGEST 2.0 binding isotherm plus a selectivity panel described in
  `next_steps/laboratory_validation_plan.md` — with the blank template
  `next_steps/laboratory_measurements_BLANK.csv` already shipping correct
  sentinel rows.
