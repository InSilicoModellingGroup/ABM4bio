# EGI1 cancer_CAP: reconciled SA, calibration and UQ

This directory supports untreated, 15 s, 60 s and 240 s EGI1 conditions. Its
historical name is retained to avoid breaking paths. This revision follows
Marion's 20 November clarification and the first-run residual review.


## Cycle correction — 23 November 2026

The four cycle issues are corrected for timer-enabled mechanism 12: progression
is G1 → S → G2/M → division → two G1 cells; growth cannot relabel phases; a
blocked division waits in G2/M; one sampled clock supplies the timing. Other
mechanisms without the optional timer retain their previous behaviour.

The input structure, numerical values and flags are preserved. The three existing
cumulative timing entries now specify **relative phase weights**. If their values
are A, B, C, phase fractions are A/C, (B-A)/C and (C-B)/C. For T=21 h and entries
20,50,70 with zero halfwidth, phases last 6,9,6 h. With halfwidth, all three scale
with each cell's sampled T. They are not additional absolute-hour gates.
`postdivision_interval_steps` is a legacy search key: it now means the
**predivision G2/M weight**, not a wait after division. The common scale of these
weights is redundant; parameter removal is deferred to the next agreed review.
Input cell ages are nominal weight coordinates mapped into each sampled cycle.
Fate-age clocks and the four-phenotype observation denominator are unchanged.

New runs default to `timed_cycle`, with old-fit warm-starts disabled. The existing
`archive_legacy_phase` results and PDF describe the previous model and are retained as history.
No SA/calibration/UQ was launched as part of this correction. Before launching,
review phase-weight search bounds and the reduced parameter list.

Build and run the temporary-output integration regressions:

```bash
cmake --build build -j 2
python3 calibration/cancer_cap_egi1_15s/tests/test_cycle.py
```

## Preparation and submission

Clone-to-run sequence (shared setup + **both** cell-line pipelines) is in
[../README.md](../README.md). This package is **EGI1 only**; HuCCT1 is
`../cancer_cap_hucct1/`. Short form from the repository root:

```bash
source /path/to/biodynamo/bin/thisbdm.sh
make fresh
bash calibration/setup_env.sh && source .venv/bin/activate
bash calibration/check_prerequisites.sh
bash calibration/cancer_cap_egi1_15s/scripts/submit_egi1_full.sh
tmux attach -t egi1_timed_cycle
```

The submit script prepares reconciled targets and all four case inputs, then
launches Morris SA → Optuna → UQ (`submit_reconciled_tmux.sh` is the same launcher). `build/ABM4bio` (+ `libABM4bio.so`) is the
default engine; override with `ABM_BIN`. Python is resolved via
`calibration/lib/python_env.sh` (PYTHON → active venv → repo `.venv` → `python3`).
Optuna, NumPy, Matplotlib, openpyxl and SALib are pinned in
`calibration/requirements.txt`. Morris sampling is local; SALib is used for Sobol
where enabled.

Four independent conditions (control, 15 s, 60 s, 240 s) use total retained-cell
count as the crystal-violet OD proxy and share one PDF report.

## Repository and output structure

- `template.csv`, `case/`, `conditions/`: commented input structure and prepared
  initialization files; original `###` separators retained.
- `config.json`: N0, compute limits, optimization and UQ budgets.
- `parameter_space.json`: bounds, starting values and CSV mappings.
- `conditions.json`: dose identities and the fate objective weight for each case.
- `data/source/`: unchanged source workbook and chemistry summary.
- `data/reconciled/`: corrected Excel, CSV, per-dose JSON and replicate audit.
- `scripts/prepare.py`: reproducible extraction from raw measurements.
- `scripts/run.py`: simulation, SA, fitting, residual checks and UQ.
- `scripts/run_conditions.py`: common condition/scenario entry point.
- `scripts/report_pdf.py`: one consolidated PDF, refreshed by the batch job.
- `scripts/submit_reconciled_tmux.sh`, `reconciled_batch.sh`: all-condition launch.

Outputs are outside the checkout:

```text
<repository-path>_runs/timed_cycle/
  batch.log
  total/
    egi1_control/  egi1_15s/  egi1_60s/  egi1_240s/
```

The single report is `<repository-path>_runs/reports/EGI1_CAP_calibration_report.pdf`.
From the repository root, regenerate it from saved runs with

```bash
python -B calibration/cancer_cap_egi1_15s/scripts/report_pdf.py
```

The reporter automatically selects the latest staged treated refit when available.
Pass `--root <refit-directory>/post_cal_sa_uq/total` to select a particular one,
or `--figures <directory>` to also export the comparative charts as PNGs.
For completed refits it compares the original fit-check trajectories, Morris
and Sobol results, fitted parameters and UQ for all available conditions.
The JSON beside the PDF records its source directories and page titles.
The primary OD comparison uses total retained cells as a proxy for crystal-violet biomass.

Each condition contains `status.json`, `logs/pipeline.log`, `logs/exit_status.txt`,
source/engine snapshots, `experiment.json`, `sensitivity.json`, `fix_free.json`,
SQLite studies, `calibration_best.json`, `best_case/`, `validation.json`, `uq.json`
and `runs/*/{input.csv,cells.dat,spec.json,observables.json,results/stats.csv}`.
An exit code of zero means execution succeeded, not that the model fits well.
Old first-run results remain separate and are not reused as corrected results.

## Observations and exclusions

Raw replicate statistics are recalculated, using sample SD (`ddof=1`). A starred
measurement excludes its entire corresponding flow replicate. EGI1 fate has
three included replicates and one excluded; cycle has three; OD has four.
Each included flow vector is normalized to closure before calculating mean/SD.
No joint fate-by-cycle distribution is fabricated from separate assays.

Cycle at 24 h now uses **all four retained phenotypes**. The previous alive-only
composition is saved as a diagnostic. Marion considers an all-cell gate likely
but cannot confirm it. Timed mechanism 12 now uses predivision G2/M and
preserves/freezes phase at CAP fate changes. This remains a phase-label proxy,
not a model of DNA fragmentation or flow gating. Unrepresented phases cause an
explicit extraction failure rather than silently dropping cells.

Fate at 48 h uses all four phenotypes. Untreated fate is fitted with the existing
chemistry-independent basal transitions; these are unchanged by timed cycle.

OD targets are ratios of raw replicate means to the common untreated t0 mean.
Their SD is sample OD SD divided by that fixed mean. Bootstrap refits additionally
resample the shared baseline. Different time groups are independent measurements,
not repeated measurements of the same well. Assay identity and blank are unknown:

- `--od-proxy live`: N_alive(t)/N0, a viability-count scenario.
- `--od-proxy total`: N_retained(t)/N0, an equal-contribution count scenario.

Neither scenario is asserted to be the true OD observation model. In particular,
total cell count is not necessarily total biomass. Compare scenario-dependent
fits and UQ; do not select the biological interpretation solely by lowest loss.

## Initial state and mechanism

N0=250, dt=0.1 h, 720 steps=72 h, statistics interval=1, visualization=0.
t0 is immediately after jet removal. Dose-specific H2O2/NO2 means are in µM,
spatially uniform (`min=max`), with zero chemical dissipation. Measured chemistry
SD is propagated in UQ; it is not converted to SEM.

The untreated 24 h cycle distribution supplies an initial-phase prior, not a
measurement at t0. Cells are initially alive with mixed G1/S/G2, randomized phase
assignment and within-phase clock age. Initial diameter is 15 µm.

Movement amplitudes remain alive > early > late >0: A, A*rE, A*rE*rL.
For each RONS, uptake magnitudes remain U, U*qE, U*qE*qL, written negative in
`secretion/net_balance`. Ratios stay strictly between zero and one. Starting
amplitudes are 3,1,0.1; starting uptake magnitudes 0.001,0.0005,0.00005.
Ordering describes per-cell capacity/typical active movement, not every random
step or total removal by a population. Local availability can limit uptake.

The optional timer inputs are `alive_CC/can_divide/doubling_time_h` (T) and
`alive_CC/can_divide/doubling_time_relative_halfwidth` (w). Cells draw uniformly
from T(1-w) to T(1+w). This sampled duration drives all three phases, but is not guaranteed
population doubling time: death and division gates can change realised growth. No previous G0 calibration or timestep is transferred.

## SA, fitting and UQ budgets

Defaults in `config.json`:

1. Morris: 20 four-level trajectories, delta=2/3, three matched seeds; 39 treated
   factors (800 vectors), 11 untreated factors (240 vectors). Log factors are
   sampled in log coordinates. PDF includes endpoint sensitivity, bootstrap
   ranges and overall rankings; full μ*, σ and effect counts are in JSON.
2. Select a factor when μ* reaches both 5% of the endpoint maximum and 0.05 SD
   on any endpoint, or when screening coverage is insufficient. All six fate
   transition probabilities are additionally retained: first-run late apoptosis
   was poor, so low global sensitivity must not silently fix a masked pathway.
3. Fit 800 Optuna TPE trials with three seeds each. One coordinator per SQLite
   study; simulation seeds run concurrently. Initial candidates include good SA
   vectors. Existing cancer_CAP first-run parameters, when available, are only
   starting locations and are evaluated again against corrected targets.
4. Five new simulation seeds check repeatability against the fitted targets;
   these are not withheld experimental validation. Report endpoint residuals.
   Descriptive criterion: every fitted |z|<=2 and every group RMS z<=1.5.
5. UQ: 40 independent seeds, 64 chemistry/phase/combined draws with three common
   seeds, and 20 replicate-bootstrap refits of 120 trials each. Each bootstrap
   has a distinct optimizer seed and warm starts from the main fit/near-best sets.

The objective equally weights group mean squared standardized residuals for
cycle, fate and OD (untreated excludes fate). OD previously had weight 0.25.
Fraction SD has a resolution floor 1/N0=.004; OD floor=.05. Compositional categories
are correlated, so this objective is descriptive, not an independence likelihood.

Bootstrap resamples whole included flow vectors to preserve category covariance,
and raw OD groups independently with one common baseline draw per refit. It does
not put excluded measurements back. Near-best ranges use distinct parameter sets
(loss <=best+0.5, at most 32); a single set does not quantify parameter uncertainty.
Bootstrap output records unique solutions and failed refits; collapsed ranges do
not establish certainty. Chemistry uses truncated Normal(mean, measured SD), and
phase uncertainty a Dirichlet prior. These are exploratory empirical ranges, not
validated 95% coverage. Separate OD scenarios expose observation-model uncertainty.

Each dose is fitted independently. Agreement does not establish one shared
parameter set predicting all treatments. Timer and phase parameters may remain
non-identifiable. Runs exceeding 240 seconds or 20,000 cells are explicitly
resource-censored; invalid edges are omitted/counted in SA and penalized in fitting.

## Individual stages and resuming

```bash
python -B calibration/cancer_cap_egi1_15s/scripts/run_conditions.py sa --case 15s --od-proxy live --out /scratch/egi1
python -B calibration/cancer_cap_egi1_15s/scripts/run_conditions.py calibrate --case 15s --od-proxy live --out /scratch/egi1
python -B calibration/cancer_cap_egi1_15s/scripts/run_conditions.py uq --case 15s --od-proxy live --out /scratch/egi1
python -B calibration/cancer_cap_egi1_15s/scripts/report_pdf.py --root /scratch/scenario
```

Use `all` for the complete sequence, and control/60s/240s for other conditions.
Matching reruns reuse cached simulations and studies; each output is locked.
Choose a new output after code, data, engine, bounds or config changes. To extend
only the unchanged calibration budget, pass `--trials 1200`. Do not reuse an SA
output with a different trajectory budget. No script commits or pushes.

The older single-case launchers remain available but are not the recommended
all-condition entry point. The reconciled launcher isolates the new results.

Movement is fixed outside SA/calibration in `config.json` (`fixed_parameters`):
alive amplitude 3, early/alive ratio 1/3, late/early ratio 0.1. The resulting
input amplitudes remain 3, 1, 0.1. No migration flags or input values changed.

### Resource scheduling for timed_cycle

The server launch uses 12 single-thread simulation workers per case (48 total),
with up to four candidate evaluations per case during calibration/bootstrap.
One Optuna ask/tell coordinator serializes study writes; SQLite queued trials
are not claimed by concurrent workers. Parallel completion order can change
optimizer suggestions despite fixed simulation seeds. Scientific run budgets
are unchanged. A single batch reporter updates the canonical PDF every 120 s.
