# CAP calibration: Morris SA → Optuna → UQ

This folder ships **two independent cell-line pipelines** under mechanism 12
(timed cell cycle):

| Cell line | Package | Canonical submit | Default outputs | Report PDF |
|---|---|---|---|---|
| **EGI1** | `cancer_cap_egi1_15s/` | `scripts/submit_egi1_full.sh` | `<repo>_runs/timed_cycle/` | `EGI1_CAP_calibration_report.pdf` |
| **HuCCT1** | `cancer_cap_hucct1/` | `scripts/submit_hucct1_full.sh` | `<repo>_runs/hucct1_initial/` | `HuCCT1_CAP_calibration_report.pdf` |

Shared once: BioDynaMo build, Python venv, prerequisites.  
**Separate always:** Optuna / SA / UQ jobs — one tmux session per cell line.
Do **not** submit both lines in a single Optuna study or batch wrapper.

Each pipeline fits four doses independently (control, 15 s, 60 s, 240 s) with
the total retained-cell OD proxy (`N_retained / N0`). Logs and PDFs go under
`<repo>_runs/reports/`. No script commits or pushes.

---

## 1. Shared setup (once per clone)

```bash
# From repository root, with BioDynaMo installed on the machine:
source /path/to/biodynamo/bin/thisbdm.sh
make fresh          # or: cmake -S . -B build && cmake --build build -j"$(nproc)"

bash calibration/setup_env.sh
source .venv/bin/activate
bash calibration/check_prerequisites.sh   # checks build, deps, AND both cell-line chemistry files
```

---

## 2. EGI1 pipeline (separate job)

```bash
bash calibration/cancer_cap_egi1_15s/scripts/submit_egi1_full.sh
tmux attach -t egi1_timed_cycle
```

Stages: prepare → Morris SA → Optuna calibrate → UQ for
`egi1_{control,15s,60s,240s}`. Alias: `submit_reconciled_tmux.sh`.

```text
<repo>_runs/timed_cycle/total/egi1_{control,15s,60s,240s}/
<repo>_runs/reports/EGI1_CAP_calibration_report.pdf
```

Details: [cancer_cap_egi1_15s/README.md](cancer_cap_egi1_15s/README.md).

---

## 3. HuCCT1 pipeline (separate job)

```bash
bash calibration/cancer_cap_hucct1/scripts/submit_hucct1_full.sh
tmux attach -t hucct1_full
```

Stages: prepare → Morris → Sobol → Optuna calibrate → UQ for
`hucct1_{control,15s,60s,240s}`. Alias: `submit_reconciled_tmux.sh`.

```text
<repo>_runs/hucct1_initial/total/hucct1_{control,15s,60s,240s}/
<repo>_runs/reports/HuCCT1_CAP_calibration_report.pdf
```

Details: [cancer_cap_hucct1/README.md](cancer_cap_hucct1/README.md).

You may run EGI1 and HuCCT1 **at the same time on the machine** (two tmux
sessions), but each keeps its own Optuna studies, workers, output tree and PDF.

---

## Layout

```text
calibration/
  README.md                 # this file — both cell lines
  requirements.txt
  setup_env.sh
  check_prerequisites.sh    # validates EGI1 + HuCCT1 data
  lib/python_env.sh
  cancer_cap_egi1_15s/      # EGI1-only package (folder name is historical)
  cancer_cap_hucct1/        # HuCCT1-only package
```

Each package owns its `config.json`, `parameter_space.json`, `conditions/`,
`data/`, `scripts/run_conditions.py`, `scripts/report_pdf.py` and submitters.

---

## Optional knobs (export before the cell-line submit you choose)

| Variable | EGI1 default | HuCCT1 default | Meaning |
|---|---|---|---|
| `CASE_WORKERS` | 12 | 16 | simulation workers per dose |
| `RUN_ROOT` / `OUT_ROOT` | `<repo>_runs/timed_cycle` | `<repo>_runs/hucct1_initial` | output root |
| `SESSION` | `egi1_timed_cycle` | `hucct1_full` | tmux session name |
| `CALIBRATION_TRIALS` | from `config.json` | 800 | Optuna trials |
| `MORRIS_TRAJECTORIES` | 20 | 20 | Morris trajectories |
| `PYTHON` | repo `.venv` if present | same | interpreter override |

---

## Single-condition / stage commands

### EGI1

```bash
source .venv/bin/activate
PKG=calibration/cancer_cap_egi1_15s
OUT="${PWD}_runs/timed_cycle/total/egi1_15s"

python -B "$PKG/scripts/run_conditions.py" prepare --case 15s
python -B "$PKG/scripts/run_conditions.py" all \
  --case 15s --od-proxy total --out "$OUT" --workers 12
# stages: sa | calibrate | uq

python -B "$PKG/scripts/report_pdf.py" \
  --root "${PWD}_runs/timed_cycle/total" \
  --pdf "${PWD}_runs/reports/EGI1_CAP_calibration_report.pdf"
```

### HuCCT1

```bash
source .venv/bin/activate
PKG=calibration/cancer_cap_hucct1
OUT="${PWD}_runs/hucct1_initial/total/hucct1_15s"

python -B "$PKG/scripts/run_conditions.py" prepare --case 15s
python -B "$PKG/scripts/run_conditions.py" all \
  --case 15s --od-proxy total --out "$OUT" --workers 16
# stages: sa | calibrate | uq

python -B "$PKG/scripts/report_pdf.py" \
  --root "${PWD}_runs/hucct1_initial/total" \
  --pdf "${PWD}_runs/reports/HuCCT1_CAP_calibration_report.pdf"
```

Matching reruns reuse cached simulations and Optuna studies. After code, data,
engine, bounds or config changes, choose a **new** output directory. To extend
only an unchanged calibration budget, pass `--trials <N>`.

---

## Post-calibration SA / UQ (treated refits)

Separate per cell line — set `REFIT_ROOT` / `OUT_ROOT` to that line’s refit tree:

```bash
# EGI1
bash calibration/cancer_cap_egi1_15s/scripts/submit_post_cal_sa_uq.sh
tmux attach -t egi1_post_cal_sa_uq

# HuCCT1
bash calibration/cancer_cap_hucct1/scripts/submit_post_cal_sa_uq.sh
tmux attach -t hucct1_post_cal_sa_uq
```

---

## Requirements

- Linux, Python **3.11+** (tested with 3.13)
- BioDynaMo sourced (`thisbdm.sh`) and `build/ABM4bio` + `build/libABM4bio.so`
- `tmux` for the four-condition launchers
- Packages in `calibration/requirements.txt` (Morris is local; SALib where Sobol runs)

Scientific budgets live in each package’s `config.json`. Workers are
single-threaded (`OMP_NUM_THREADS=1`) with one Optuna coordinator per study.
