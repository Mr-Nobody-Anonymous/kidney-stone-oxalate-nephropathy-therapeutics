# Kidney Stone & Oxalate Nephropathy Therapeutics: In Silico Design of Gut-Restricted Polymers for Kidney Stone Prevention & Renal Failure Mitigation

[![Domain: Nephrology & Renal Medicine](https://img.shields.io/badge/Domain-Nephrology%20%26%20Renal%20Medicine-blue.svg)](#)
[![Disease Target: Kidney Stones](https://img.shields.io/badge/Disease%20Target-Calcium%20Oxalate%20Nephrolithiasis-teal.svg)](#)
[![Disease Target: Renal Failure](https://img.shields.io/badge/Disease%20Target-Oxalate%20Nephropathy%20%26%20ESRD-red.svg)](#)
[![Mechanism: Gut-Restricted Oxalate Sequestration](https://img.shields.io/badge/Mechanism-Intestinal%20Oxalate%20Sequestering%20Polymer-green.svg)](#)
[![Methodology: Molecular Modeling & Monte Carlo Sweep](https://img.shields.io/badge/Methods-RDKit%20%7C%20MMFF%20%7C%20Monte%20Carlo%20Kinetics-darkviolet.svg)](#)
[![Status: In Silico Only](https://img.shields.io/badge/Status-In%20Silico%20Only%20%E2%80%94%20Not%20a%20Therapeutic-orange.svg)](#15-scientific--medical-disclaimer)
[![Tests: 26](https://img.shields.io/badge/Tests-26%20passing-brightgreen.svg)](#13-reproducibility--verification)

> **What this repository actually shows (read this first).**
> A stoichiometric gut-restricted oxalate **binder** is not a viable route to a
> large clinical effect: under the repository's own models it needs a *~10⁸-fold*
> competitor-selectivity advantage to reach 80% capture, which no known
> guanidinium or polyamine chemistry provides (`cycle5/`, `cycle6/`).
> A catalytic **oxalate-degrading enzyme** is immune to competitor chemistry but
> is transit- and stability-limited to roughly a 20–25% urinary-oxalate
> reduction — exactly what the real reloxaliase programme measured (22.6%,
> URIROX-1) and why its phase 3 (URIROX-2) was terminated for futility.
> The one mechanism that survives every stress case in `cycle7/` is the
> **combination**: a binder *plus* an enzyme. §12.1 turns that into a concrete
> design specification (≥4 mmol pockets/meal, τ ≤ 0.5 h, ≥10× selectivity,
> ≤3% fouling per compartment, enzyme engineered for intestinal pH).
> See [SOLUTION_REPORT.md](SOLUTION_REPORT.md).

---

## 1. Executive Summary & Clinical Nephrology Context

Oxalate is a metabolic dead-end in humans: our cells cannot break down the carbon–carbon bond of oxalate ($^-\text{OOC}-\text{COO}^-$). Consequently, every millimole of oxalate absorbed from the diet or synthesized endogenously must be excreted by the kidneys. 

When renal tubular oxalate concentrations exceed the solubility product of calcium oxalate, it triggers two devastating, interrelated kidney diseases:

```
                  ┌─────────────────────────────────────────────────────────────┐
                  │              GUT-KIDNEY PATHOPHYSIOLOGICAL AXIS             │
                  └─────────────────────────────────────────────────────────────┘
                                                 │
          Intestinal Fat Malabsorption / High Oxalate Diet / Bariatric Roux-en-Y
                                                 │
                                                 ▼
             Unabsorbed Fatty Acids chelate Luminal Ca²⁺ (Saponification)
                                                 │
                                                 ▼
                 Free, Unprecipitated Dietary Oxalate Accumulates in Gut
                                                 │
                                                 ▼
           Hyperpermeable Colonic Mucosa Passively Hyperabsorbs Oxalate
                                                 │
                                                 ▼
            Systemic Hyperoxalemia & Severe Urinary Oxalate Load (>0.5 mmol/day)
                                                 │
                                                 ▼
         Renal Tubular Fluid Exceeds Calcium Oxalate Supersaturation Product
                                                 │
                 ┌───────────────────────────────┴───────────────────────────────┐
                 ▼                                                               ▼
  ┌──────────────────────────────┐                                ┌──────────────────────────────┐
  │      PATHWAY 1: KIDNEY STONES│                                │     PATHWAY 2: RENAL FAILURE │
  │ (Calcium Oxalate Nephrolith) │                                │  (Oxalate Nephropathy / ESRD)│
  ├──────────────────────────────┤                                ├──────────────────────────────┤
  │• Epitaxial Randall's plaque  │                                │• Intratubular crystal casts  │
  │  nucleation at renal papillae│                                │• Direct tubular cytotoxicity │
  │• Crystal aggregation & stone │                                │• Mitochondrial collapse, ROS │
  │  formation (whewellite/wedd) │                                │• NLRP3 inflammasome firing   │
  │• Acute ureteral obstruction  │                                │• Severe interstitial fibrosis│
  │• Excruciating renal colic    │                                │• Acute Tubular Necrosis (ATN)│
  │• Sepsis, stenting, lithotripsy                                │• Irreversible decline to ESRD│
  │• High lifetime recurrence    │                                │• Hemodialysis / Renal Tx     │
  └──────────────────────────────┘                                └──────────────────────────────┘
                 │                                                               │
                 └───────────────────────────────┬───────────────────────────────┘
                                                 │
                                                 ▼
        THERAPEUTIC INTERVENTION: ORAL GUT-RESTRICTED POLYMER SEQUESTRATION
         • Oral, non-systemic hydrogel polymer captures oxalate in the intestinal lumen
         • Traps oxalate throughout GI transit to promote benign fecal elimination
         • Blocks systemic absorption at the source, shielding nephrons from crystal toxicity
```

---

## 2. Clinical Disease Entities Targeted

### 2.1 Calcium Oxalate Nephrolithiasis (Kidney Stone Disease)
* **Prevalence:** Calcium oxalate stones (calcium oxalate monohydrate / whewellite and calcium oxalate dihydrate / weddellite) account for **over 80%** of all diagnosed kidney stones globally.
* **Mechanism:** High urinary oxalate excretion (hyperoxaluria) increases urine supersaturation ($AP[\text{CaOx}]$). Oxalate complexes with ionized calcium at the tip of the renal papillae, nucleating upon subepithelial calcium phosphate deposits (**Randall’s plaques**).
* **Clinical Burden:** Causes acute ureteral obstruction, severe flank pain (renal colic), hematuria, secondary hydronephrosis, and recurrent urinary tract infections (UTIs). Without preventative therapy, the recurrence rate exceeds 50% within 5 to 10 years, often requiring repeated surgical lithotripsy or ureteroscopy.

### 2.2 Oxalate Nephropathy (Crystal-Induced Renal Failure)
* **Pathology:** Oxalate nephropathy is an aggressive, underdiagnosed cause of acute kidney injury (AKI) and rapid progression to chronic kidney disease (CKD) and end-stage renal disease (ESRD).
* **Cytotoxic Cascade:** Glomerular ultrafiltration concentrates oxalate within renal tubules. Calcium oxalate crystals precipitate intratubularly, adhering to tubular epithelial cells. Internalized crystals trigger:
  1. **Mitochondrial dysfunction** and excessive generation of Reactive Oxygen Species (ROS).
  2. Activation of the **NLRP3 inflammasome**, triggering caspase-1 activation and massive secretion of pro-inflammatory cytokines ($\text{IL}-1\beta$, $\text{IL}-18$).
  3. Cell necroptosis, tubular necrosis, and sloughing of epithelial casts that obstruct tubular lumens.
  4. Chronic interstitial leukocyte infiltration, myofibroblast differentiation, collagen deposition, and irreversible interstitial fibrosis culminating in **complete renal failure requiring maintenance hemodialysis or dual liver/kidney transplantation**.

---

## 3. Comparison of Treatment Strategies

| Parameter | Dietary Restriction & Fluids | Oral Calcium Supplements | Systemic RNAi (Lumasiran/Nedosiran) | **Gut-Restricted Oxalate Polymer (This Study)** |
|---|---|---|---|---|
| **Mechanism** | Dilution & low intake | Precipitates CaOx in gut | Silences hepatic enzymes (GO/LDH) | **Selectively binds soluble luminal oxalate** |
| **Target Disease** | Mild hypercalciuria/stones | Enteric hyperoxaluria | Primary Hyperoxaluria (PH1/PH2) | **Enteric hyperoxaluria, Stones & Nephropathy** |
| **Systemic Absorption** | N/A | High (calcium absorbed) | Full systemic intravenous/SC | **Intended zero (gut-restricted); not yet measured** |
| **Renal Risk** | Inadequate for malabsorption | Hypercalciuria & stone risk | Ineffective for enteric oxalate | **Hypothesised to lower tubular CaOx load** |
| **Tolerability** | Very low patient compliance | Constipation, vascular calcification | Expensive biologics, hepatic only | **Unknown — no material exists yet** |

---

## 4. Molecular Candidate Design: The BGOX-1 Receptor Module

To selectively capture the small oxalate dianion ($^-\text{OOC}-\text{COO}^-$) in intestinal fluid, an explicit molecular receptor module—designated **BGOX-1**—was computationally formulated and characterized:

<p align="center">
  <img src="molecule_design/BGOX-1_structure.png" alt="BGOX-1 Molecular Receptor Structure" width="480">
</p>

### 4.1 Chemical Identity & Structure
* **Chemical Architecture:** 1,3,5-substituted benzene scaffold functionalized with two flexible guanidiniomethyl recognition arms and a hydrated triethylene glycol (TEG) side chain terminating in a primary hydroxyl attachment handle.
* **Canonical SMILES:**  
  ```
  NC(=[NH2+])NCc1cc(CNC(N)=[NH2+])cc(OCCOCCOCCO)c1
  ```
* **Salt Representation (Dichloride):**  
  ```
  NC(=[NH2+])NCc1cc(CNC(N)=[NH2+])cc(OCCOCCOCCO)c1.[Cl-].[Cl-]
  ```
* **Molecular Formula:** $\text{C}_{16}\text{H}_{30}\text{N}_6\text{O}_4^{2+}$ (dication)
* **Molecular Weight:** 370.454 g/mol (free dication, excluding counterions)

### 4.2 Structural Rationale & Conformational Analysis
* **Paired Guanidinium Motifs:** Designed to establish dual, charge-assisted bidentate hydrogen bonds with the terminal oxygens of the oxalate dianion.
* **Conformer Distance Geometry:** 30 ETKDGv3/MMFF conformers put the two guanidinium carbons **7.97 Å to 9.56 Å** apart (RDKit 2026.09.3; an earlier RDKit build gave 8.16–9.55 Å for the identical script, so treat the range as version-dependent at ±0.2 Å). That span is *compatible with* a bridged two-arm contact but does **not** establish binding — the rigid pose screen (`BGOX1_guest_screen/`) found no oxalate preference over citrate, sulfate, phosphate or chloride, and guanidinium is a known sulfate/phosphate-preferring motif.
* **Hydrophilic Handle:** The pendant triethylene-glycol (TEG) tail provides conformational hydration and serves as a covalent anchoring point to graft the receptor onto macromolecular hydrogel carriers.

---

## 5. Polymeric Therapeutic Formulation: PAA-G25-PEG

Translating molecular recognition into an effective orally administered medicine requires packaging into a **gut-restricted hydrogel particle**:

* **Core Hydrogel Matrix:** Covalently crosslinked poly(allylamine) (PAA) microgel networks.
* **Active Binding Pockets:** Target conversion of 25 mol% of pendant amino groups into guanidinium-containing oxalate recognition pockets (`PAA-G25`).
* **Stealth Surface Coating:** Covalently anchored polyethylene glycol (`PEG`) brush layer designed to suppress non-specific biofouling (mucus binding, digestive enzyme adsorption, bile salt micelle fouling) while permitting unhindered diffusion of small ionic species.

---

## 6. Simulation & Competitive Mathematical Framework

<p align="center">
  <img src="simulation_overview.png" alt="Simulation and Clinical Benchmark Overview" width="760">
</p>

*Figure 6.1: Quantitative outputs generated directly from `results.json` (`simulate.py`, N=20,000), `cycle7/cycle7_results.json` (N=10,000 patients calibrated to URIROX-1), `BGOX1_guest_screen/pose_results.json` (96,000 poses/guest), and `reference_data/reference_ions_metadata.json`.*

### 6.1 Competitive Anion Mass-Balance Model
In the intestinal lumen, oxalate is vastly outnumbered by physiological competing anions ($\text{Cl}^-$, $\text{HPO}_4^{2-}$, $\text{SO}_4^{2-}$, and $\text{Citrate}^{3-}$). The steady-state equilibrium fraction of free oxalate ($x$) is solved from the mass-balance equation:

$$K_{\text{eff}} = K_d \left( 1 + \frac{[\text{Cl}^-]}{K_{d,\text{Cl}}} + \frac{[\text{Phosphate}]}{K_{d,\text{phos}}} + \frac{[\text{Citrate}]}{K_{d,\text{cit}}} \right)$$

$$x^2 + (K_{\text{eff}} + S - O)x - K_{\text{eff}} \cdot O = 0$$

where $O$ is accessible soluble oxalate, $S$ is accessible polymer binding pocket concentration, and $K_d$ is the intrinsic dissociation constant for oxalate.

### 6.2 GI Transit & Capture Kinetics
Capture during gastrointestinal passage incorporates contact time ($t_{\text{transit}}$) and characteristic diffusion time ($\tau_{\text{access}}$):

$$\text{Capture} = \left( \frac{O - x}{O} \right) \cdot \left[ 1 - \exp\left(-\frac{t_{\text{transit}}}{\tau_{\text{access}}}\right) \right]$$

### 6.3 Renal Outcome: Urinary Oxalate Reduction
$$\Delta \text{UOx}_{\text{reduction}} = \text{Capture} \times f_{\text{enteric}}$$

where $f_{\text{enteric}}$ reflects the patient-specific intestinal absorption fraction (evaluated across 20% to 80%).

---

## 7. Monte Carlo Simulation Endpoints (20,000 Scenarios)

Parameter sweeps across broad, uncorrelated physiological input spaces (`simulate.py`, $N = 20,000$, random seed `20261110`). These are **design-space percentiles of a hypothetical model**, not expected clinical effects; the model form (competitors treated as fixed reservoirs) is the most permissive of the three engines in this repo.

| Therapeutic Design | Engineering Description | Median Urinary Oxalate Reduction | 10th–90th Percentile Range | Scenarios $\ge$ 20% Reduction |
|---|---|:---:|:---:|:---:|
| **Baseline Binder** | Standard capacity, unoptimized selectivity | **12.70%** | 2.07% – 40.74% | 33.92% |
| **Double Capacity** | $2\times$ accessible active site density | **19.14%** | 3.89% – 48.95% | 48.05% |
| **Selectivity Design** | $10\times$ weaker competitor affinity (with 20% capacity & $2\times$ diffusion penalty) | **17.05%** | 4.21% – 46.60% | 43.19% |
| **Combined Lead** | $1.6\times$ capacity + enhanced selectivity | **23.06%** | **7.01% – 53.34%** | **57.13%** |
| **Fast Access** | Accelerated diffusion kinetics ($0.5\times$ access $\tau$) | **14.16%** | 2.34% – 43.41% | 37.38% |

Paired comparison against the baseline design (same scenarios): double capacity wins in 100% of scenarios, fast access in 97.1%, the selectivity design in 73.7%, and the combined lead in 87.4%. Mass-balance residual is $1.95\times10^{-18}$ M across all 20,000 scenarios.

**Ceiling warning.** `cycle5/check_80_percent.py` re-tests the same chemistry in three model forms and finds **no robust 80% capture-plus-selectivity result anywhere in the stated envelope**; `cycle6/optimize.py` reaches ≥85% in all 6,144 grid corners only when competitor $K_d$ is multiplied by $10^8$ and oxalate $K_d$ is divided by 100 — a mathematical solution, not a chemical one.

<p align="center">
  <img src="cycle4/competition_decision_map.png" alt="Cycle 4 Finite-Pool Competition Decision Map" width="540">
</p>

*Figure 7.1 (`cycle4/competition_decision_map.png`): Fixed-condition Cycle 4 finite-pool equilibrium surface (1 mM oxalate, 10 mM phosphate, 1 mM citrate, 100 mM Cl-, 4 mM sites). White/yellow contours mark 50%, 70%, and 85% capture; the hatched region marks where oxalate capture reaches >=70% while both phosphate and citrate depletion stay <=10%.*

---

## 8. Repository Structure & Directory Map

```
kidney-stone-oxalate-nephropathy-therapeutics/
├── README.md                              # Main scientific overview & project documentation
├── SOLUTION_REPORT.md                     # What was broken, what was fixed, and what the models now show
├── research_report.md                     # Comprehensive preliminary research report & literature audit
├── simulate.py                            # 20,000-scenario Monte Carlo engine (importable + CLI)
├── plot_simulations.py                    # Reproducible 4-panel simulation & clinical benchmark figure
├── simulation_overview.png                # Overview plot rendered from JSON outputs & clinical anchors
├── results.json                           # Quantitative simulation endpoints & percentile stats
├── run_all.sh                             # Reproduce every simulation, screen, figure and test
├── build_packages.py                      # Rebuild the research *_package.zip bundles
├── requirements.txt / environment.yml     # Pinned Python / conda environments
├── .github/workflows/ci.yml               # CI: pytest + full deterministic reproduction
├── tests/                                 # 26 pytest tests (model, chemistry, screening, figures, cycle7)
├── .gitignore                             # Excludes regenerable CSV dumps and rebuilt zips
│
├── molecule_design/                       # Concrete small-molecule receptor design (BGOX-1)
│   ├── BGOX-1.smiles                      # Authoritative canonical SMILES specification
│   ├── BGOX-1_2D.sdf                      # 2D chemical structure representation
│   ├── BGOX-1_conformers.sdf              # 3D ETKDGv3 MMFF-optimized conformer ensemble
│   ├── BGOX-1_design.json                 # Chemical descriptors, conformer coordinates & metrics
│   ├── BGOX-1_design_note.md              # Structural rationale, limitations & synthesis notes
│   ├── BGOX-1_structure.png               # High-resolution 2D structure rendering
│   └── build_candidate.py                 # RDKit generation and conformer optimization script
│
├── BGOX1_guest_screen/                    # Docking & competitive guest screening poses
│   ├── pose_screen.py                     # Computational guest screening pipeline
│   ├── pose_results.json                  # Geometry/pose counts only — NOT affinities
│   ├── oxalate_example_pose.sdf           # Target guest: oxalate dianion pose
│   ├── citrate_example_pose.sdf           # Competitor: citrate pose
│   ├── hydrogen_phosphate_example_pose.sdf# Competitor: hydrogen phosphate pose
│   ├── sulfate_example_pose.sdf           # Competitor: sulfate pose
│   └── chloride_example_pose.sdf          # Competitor: chloride pose
│
├── BGOX1_screen/                          # Conformational geometry & dielectric sweeps
│   ├── screen.py                          # Dielectric screening (vacuum vs water)
│   ├── geometry_results.csv               # Inter-arm distance distributions
│   └── screen_report.md                   # Geometric constraint findings
│
├── cycle3/                                # Iteration cycle 3: macrocyclic cages & fragment screening
├── cycle4/                                # Iteration cycle 4: decision boundary maps & capture surfaces
│   ├── competition_decision_map.png       # 2D competition vs capture contour visualization
│   └── cage_panel_fragments.svg           # Molecular fragment architecture diagram
├── cycle5/                                # Iteration cycle 5: 80% feasibility frontier analysis
├── cycle6/                                # Iteration cycle 6: interior & corner space optimization sweeps
├── cycle7/                                # Mechanism head-to-head: binder vs catalytic enzyme vs dual
│   ├── alternative_mechanisms.py          # 3-compartment lumen model, enzyme calibrated to URIROX-1
│   └── cycle7_results.json                # Nominal & stress-case results for each mechanism
│
└── next_steps/                            # Experimental protocols & pre-registered validation plans
    ├── laboratory_validation_plan.md      # Methodological protocol for in vitro digestion testing
    ├── laboratory_measurements_BLANK.csv  # Standardized data capture template
    ├── next_steps_report.md               # Summary of transition from in silico to wet lab
    ├── simulate_v2.py                     # Second-generation simulation script
    └── results_v2.json                    # Holdout set benchmark results
```

---

## 9. Reproducing the Simulations

### System Requirements
* Python 3.10+ (verified on 3.11.2)
* `pip install -r requirements.txt` (NumPy, SciPy, pandas, Matplotlib, RDKit, pytest)
* No Git LFS required — see note below.

> **Note on data files.** The per-scenario CSV dumps (`scenario_results.csv`, `cycle3/selected_holdout.csv`, `cycle4/capture_scenarios.csv`, `cycle6/*.csv`, `next_steps/holdout_results.csv`) and the eight `*_package.zip` bundles used to be Git LFS pointers, which made every checkout unusable without `git-lfs` installed. They are now git-ignored and rebuilt deterministically by `./run_all.sh` and `python build_packages.py`.

### 1. Execute the Primary Monte Carlo Simulation
```powershell
python simulate.py
```
*Evaluates 20,000 paired scenarios across 5 material designs; maximum mass-balance residual $1.95\times10^{-18}\text{ M}$.*

### 2. Generate and Minimize the BGOX-1 Molecular Ensemble
```powershell
cd molecule_design
python build_candidate.py
```
*Parses canonical SMILES, optimizes 30 independent conformers with MMFF forcefield, and outputs 3D coordinates in SDF format.*

---

## 10. Prospective In Vitro & Pre-Clinical Validation Protocols

The project defines standardized, pre-registered experimental protocols ([laboratory_validation_plan.md](next_steps/laboratory_validation_plan.md)) required prior to translational claims:

1. **Standardized Digestion Testing (INFOGEST 2.0):** Sequential transit testing through simulated gastric fluid (SGF, pH 2–3), simulated intestinal fluid (SIF, pH 6.8), and colonic matrices.
2. **Chromatographic Mass Balance:** High-precision separation of bound vs. free vs. calcium-precipitated oxalate using Ion Chromatography (IC) with matrix-interference spike recovery.
3. **Competitive Anion Selectivity:** Binding isotherm evaluation against 100 mM chloride, 20 mM phosphate, 5 mM citrate, and 10 mM sulfate.
4. **Intestinal Barrier Safety:** Caco-2 and HT29-MTX epithelial co-culture transepithelial electrical resistance (TEER) assays, LDH release assays, and confirmation of non-absorption.

---

## 11. What These Models Do Not Show

Explicitly out of scope, and not fixable by more simulation:

* **No synthesis, no binding measurement, no animal or human data exist for BGOX-1 or PAA-G25.** Every statement about them is a hypothesis.
* **No free-energy calculation.** Poses are geometric; `pose_screen.py` computes distances and clashes, not $\Delta G$, desolvation, entropy or explicit water.
* **No calcium, no speciation, no precipitation.** Intestinal $\text{Ca}^{2+}$ competes with any binder for oxalate and none of the engines model it; a binder can look good while calcium precipitation does the real work.
* **No pH-dependent protonation.** BGOX-1 is modelled as a fixed dication at every pH.
* **No absorption, metabolism, microbiome or safety model.** Oxalate is also produced endogenously (~50% of urinary oxalate in healthy people), which caps what any gut-lumen intervention can achieve.
* **The three engines disagree by design** (`simulate.py` reservoir competitors, `cycle4-6` finite-pool equilibrium, `next_steps` sequential digestion, `cycle7` 3-compartment kinetics). Numbers are not interchangeable across them; only within-engine comparisons are valid.

### 3. Reproduce Everything
```bash
./run_all.sh          # all 10 simulations + overview figure + package rebuild + 26 tests
./run_all.sh --fast   # skips the slow cycle6 inverse-design sweep
```

### 4. Verify the Scientific Claims
```bash
python -m pytest tests/ -v
```
The suite is not just smoke tests: it re-runs `simulate.py` and requires **exact** agreement with the committed `results.json`, checks that the reaction-path invariant `BGOX-1.smiles` parses to C16H30N6O4+2, verifies SDF formal charges against their metadata, asserts that the pose screen does *not* show oxalate selectivity, and re-derives every claim in `SOLUTION_REPORT.md` from `cycle7/` (mass balance, competitor invariance, dual-mechanism robustness).

---

## 12. Mechanism Head-to-Head: Binder vs Enzyme vs Dual (Cycle 7)

Cycles 3–6 only ever model one mechanism — stoichiometric anion binding — and they keep failing the same way. `cycle7/alternative_mechanisms.py` puts three mechanisms on the *same* 10,000 simulated patients in a 3-compartment gut lumen model (stomach → small intestine → colon) with pH-gated enzyme activity, finite binding-access kinetics and explicit, asserted mass balance.

| Mechanism | Nominal p50 | Stress p50 | Stress, patients ≥70% | Stress, patients ≥50% |
|---|---:|---:|---:|---:|
| Stoichiometric binder (best-in-repo parameters) | 91.7% | **68.5%** | 47.1% | 78.0% |
| Catalytic oxalate decarboxylase (calibrated to URIROX-1) | 22.6% | **11.9%** | 0% | 0.2% |
| **Dual (binder + enzyme)** | **93.1%** | **72.3%** | **54.8%** | 84.8% |
| Binder with the cycle-6 $10^8$ selectivity (bound case) | 100.0% | 100.0% | 100% | 100% |

Stress case = competitor $K_d$ divided by 10, site fouling ×2, access time ×2, enzyme activity ×0.5.

Three results matter:

1. **The enzyme is competitor-proof.** Dividing every competitor $K_d$ by 100 changes the catalytic result by **0.00** percentage points, while the binder collapses from 91.7% to 30.5%. Catalysis does not care how tightly chloride, phosphate or citrate bind.
2. **The enzyme is ceiling-limited.** Even with unlimited catalytic capacity it cannot outrun gut transit; calibrated to the URIROX-1 median it predicts exactly 22.6% and 56% of patients above the 20%-reduction threshold (trial: 48.3%) — a fair out-of-sample check, over-predicting responders by ~8 points.
3. **Combination is the only robust design.** Under stress the dual mechanism keeps 72.3% median reduction versus 68.5% for the binder and 11.9% for the enzyme alone; 84.8% of patients still clear 50% and 54.8% clear 70%. Engineering both arms (fouling-resistant binder + pH-stable enzyme) pushes that to 75.9% median and 90.4% of patients ≥50%.

### 12.1 The design specification this implies

A robustness target was fixed **before** looking at the numbers: under the stress
case, the median patient must reach ≥50% urinary oxalate reduction **and** at
least half of all patients must reach ≥50%.

| Design | Nominal p50 | Stress p50 | Stress, patients ≥50% | Meets target |
|---|---:|---:|---:|:--:|
| Binder (best-in-repo) | 91.7% | 68.5% | 78.0% | ✅ |
| Wild-type enzyme | 22.6% | 11.9% | 0.2% | ❌ |
| Dual | 93.1% | 72.3% | 84.8% | ✅ |
| **Fouling-resistant binder** (site loss cut to 30%) | 92.1% | 70.9% | 81.4% | ✅ |
| **pH-engineered enzyme** (activity retained at intestinal pH) | **35.5%** | 19.6% | 5.7% | ❌ alone |
| **Dual, both engineered** | 93.9% | **75.9%** | **90.4%** | ✅ best |

Two levers are worth naming on their own:

* **pH engineering is the enzyme's biggest win.** Keeping activity at intestinal
  pH instead of the stomach lifts the median from 22.6% to 35.5% (+12.9 points,
  +57% relative) — the largest single improvement in the model. It is still not
  enough alone, because transit exposure caps it.
* **Fouling resistance is the binder's cheapest win.** Cutting per-compartment
  site loss to 30% adds 2.4 points under stress at no capacity cost.

**Resulting design specification** (the concrete answer this repository can
defend): ≥4 mmol accessible pockets per meal (beyond that capacity is wasted),
access time τ ≤ 0.5 h, ≥10× oxalate-over-competitor selectivity (~100× saturates),
≤3% site loss per compartment, plus an oxalate decarboxylase engineered to stay
active at pH 6.5–7 and dosed at ≥0.7 mmol/h catalytic capacity per meal.

### 12.2 How much selectivity is actually required?

Stress-case binder performance versus oxalate-over-competitor selectivity
(4 mmol pockets/meal, τ = 0.5 h):

| Competitor K_d multiplier | 1× | 3× | 10× | 30× | 100× | 10³× | 10⁶× | 10⁸× |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Stress median reduction | 28.3% | 49.2% | 68.5% | 78.9% | 84.8% | 88.4% | 89.1% | 89.1% |
| Patients ≥50% | 21.6% | 48.8% | 78.0% | 93.4% | 98.8% | 99.8% | 99.8% | 99.8% |

Two things follow, and they reconcile this section with cycles 5–6:

1. For the **median patient**, about **10×** selectivity clears the 50% bar and
   gains are essentially exhausted by ~100×. That is the number an experimental
   programme should chase — not 10⁸.
2. Cycle 6's 10⁸ figure was a *worst-case-in-every-corner* requirement (≥85% in
   all 6,144 parameter combinations simultaneously). It answers "can this be
   guaranteed for every patient and every parameter combination?" — no. It does
   not contradict the median-based statement; the two answer different questions
   and both are reported.
3. A guanidinium binder will not deliver even 10× on its own (it prefers sulfate
   and phosphate), so the binder arm stays the weakest link — which is exactly
   why the selectivity-free enzyme arm is what makes the combination robust.

---

## 13. Reproducibility & Verification

| Check | Result |
|---|---|
| `pytest tests/` | 26 passed |
| `simulate.py` vs committed `results.json` | byte-identical values |
| Mass balance, all engines (`simulate.py`, `simulate_v2.py`, `cycle7/`) | ≤ 1e-9 mmol, typically ~1e-15 |
| `cycle3`–`cycle6` re-runs | reproduce committed JSON summaries |
| Environment | Python 3.11.2, NumPy 2.4.6, RDKit 2026.09.3, SciPy 1.17.1, pytest 9.2.0 |

RDKit-dependent geometry (conformer distances, pose counts) shifts by ~1–3% between RDKit builds; every such number in this README is quoted from the current pinned environment and is re-derived by `./run_all.sh`.

---

## 14. Prior Art & Regulatory Reality Check

* **US7459502B2 (Ilypsa/Genzyme, 2008)** already claims crosslinked polyamine polymers — explicitly including guanidino groups and anion-imprinted resins — for binding phosphate *and* oxalate in the gut. The BGOX-1/PAA-G25 concept is therefore **not novel**; the repository makes no novelty claim and should not be filed on as-is.
* **Sevelamer hydrochloride** (the marketed embodiment of this polymer class) lowered urinary oxalate only 0.84 → 0.70 mmol/day in enteric hyperoxaluria — not statistically significant — and left CaOx supersaturation unchanged while reducing citrate and raising calcium.
* **Reloxaliase** (oral oxalate decarboxylase) met its phase 3 primary endpoint in URIROX-1 (22.6% vs 9.7% placebo) and was then terminated in URIROX-2 at interim for a smaller-than-assumed effect. Mechanism class alone does not guarantee clinical benefit.
* **Guanidinium is not oxalate-selective.** Aqueous recognition studies rank guanidinium receptors sulfate > dihydrogen phosphate > nitrate, with weak halide binding — the opposite of what an oxalate binder needs.

---

## 15. Scientific & Medical Disclaimer

> **DISCLAIMER:**  
> This repository represents exploratory in silico research, chemical modeling, and computational parameter simulations. **None of the molecules or materials described herein have been synthesized, manufactured, or evaluated in animals or clinical trials.**  
> 
> * This repository does not provide medical advice, diagnostic evaluations, or clinical prescribing recommendations.
> * Computational simulations explore mathematical design spaces and do not guarantee in vitro efficacy, in vivo non-toxicity, or clinical prevention of kidney stones or kidney failure.

---

## 16. References & Key Literature

1. **Pathophysiology and management of enteric hyperoxaluria.** *Curr Opin Nephrol Hypertens / Kidney Int.* (2024). [ScienceDirect](https://www.sciencedirect.com/science/article/pii/S2210740124000433)
2. **Kidney Stone Pathophysiology, Evaluation and Management: Core Curriculum 2023.** *Am J Kidney Dis.* (2023). [AJKD Core Curriculum](https://www.ajkd.org/article/S0272-6386(23)00670-4/fulltext)
3. **Oxalate nephropathy: a review.** *Clin Kidney J.* (2018). [PubMed Central](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6007435/)
4. **Effective Therapy of Enteric Hyperoxaluria: In Vitro Binding of Oxalate by Anion-Exchange Resins and Aluminum Hydroxide.** *J Pharm Sci.* (1980). [ScienceDirect](https://www.sciencedirect.com/science/article/abs/pii/S0022354915438717)
5. **Oxalate-binding polymers and methods of treatment.** *US Patent US7459502B2.* [USPTO / Google Patents](https://patentimages.storage.googleapis.com/a8/25/d1/2baf3018c33f01/US7459502.pdf)
6. **Aqueous Molecular Recognition of Oxoanions based on Guanidinium and Tetra-urea Receptors.** *Chem Sci.* (2024). [RSC Chemical Science](https://pubs.rsc.org/en/content/articlehtml/2024/sc/d4sc05236f)
7. **Randomized Placebo-Controlled Trial of Reloxaliase in Enteric Hyperoxaluria (URIROX-1).** *NEJM Evidence* (2022). [NEJM Evidence](https://evidence.nejm.org/doi/full/10.1056/EVIDoa2100053)
8. **URIROX-2: Phase 3 study of reloxaliase in enteric hyperoxaluria (NCT03847090).** Terminated 2022. [ClinicalTrials.gov](https://clinicaltrials.gov/study/NCT03847090)
9. **Sevelamer hydrochloride in enteric hyperoxaluria: urinary oxalate and supersaturation.** [PMC5790159](https://pmc.ncbi.nlm.nih.gov/articles/PMC5790159/)
10. **Kinetic challenges facing oxalate, malonate, acetoacetate and oxaloacetate decarboxylases.** *PMC3077560* (OxDC kcat ≈ 50–60 s⁻¹, Km ≈ 1–4 mM, pH optimum 4–5). [PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC3077560/)
