# HuCCT1 cancer_CAP: SA, Optuna calibration and UQ

Untreated, 15 s, 60 s and 240 s HuCCT1 conditions under mechanism 12 (timed
cell cycle). This package is **HuCCT1 only**; EGI1 is
`../cancer_cap_egi1_15s/`. Shared setup and the parallel EGI1 submit live in
[../README.md](../README.md). Protocol notes (phase weights, OD proxies,
exclusions) match the EGI1 package —
[../cancer_cap_egi1_15s/README.md](../cancer_cap_egi1_15s/README.md).

## Launch

From the repository root (venv activated, `check_prerequisites.sh` green):

```bash
bash calibration/cancer_cap_hucct1/scripts/submit_hucct1_full.sh
tmux attach -t hucct1_full
```

This prepares reconciled HuCCT1 targets, then runs Morris → Sobol → Optuna → UQ
for all four doses (`--od-proxy total`). Independent of the EGI1 job.
`submit_reconciled_tmux.sh` is an alias for the same launcher.

Outputs:

```text
<repository-path>_runs/hucct1_initial/
  logs/batch.log
  total/hucct1_{control,15s,60s,240s}/
<repository-path>_runs/reports/HuCCT1_CAP_calibration_report.pdf
```

Regenerate the PDF:

```bash
python -B calibration/cancer_cap_hucct1/scripts/report_pdf.py \
  --root "${PWD}_runs/hucct1_initial/total" \
  --pdf "${PWD}_runs/reports/HuCCT1_CAP_calibration_report.pdf"
```

## Single-condition stages

```bash
python -B calibration/cancer_cap_hucct1/scripts/run_conditions.py all \
  --case 15s --od-proxy total \
  --out "${PWD}_runs/hucct1_initial/total/hucct1_15s" --workers 16
```

Stages: `prepare`, `sa`, `calibrate`, `uq`, `all`.

## Package contents

- `template.csv`, `conditions/`: commented inputs per dose
- `config.json`, `parameter_space.json`: N0, budgets, bounds
- `data/source/`: workbook + chemistry summary
- `data/reconciled/`: derived Excel/CSV/JSON targets
- `scripts/prepare.py`, `run_conditions.py`, `report_pdf.py`
- `scripts/submit_hucct1_full.sh`, `hucct1_case_batch.sh`

N0=250, dt=0.1 h, 720 steps, statistics every step. Movement amplitudes are
fixed outside SA/calibration in `config.json`. No script commits or pushes.
