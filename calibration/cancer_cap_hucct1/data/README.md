# HuCCT1 experimental inputs and reconciliation

`source/CCA_PDAC_100_Agent_Integrated_Flow_OD.xlsx` and `chemistry_summary.csv`
are unchanged source data. `scripts/prepare.py` rebuilds all HuCCT1 derived inputs:

```bash
python -B calibration/cancer_cap_hucct1/scripts/prepare.py
```

`reconciled/HuCCT1_reconciled_targets.xlsx`, `targets.csv`, `replicate_audit.csv`
and per-dose JSON (`hucct1_0s.json`, …) record corrected statistics, included
cell addresses, exclusions, sample sizes, source SHA256 and observation
assumptions. The workbook’s derived tables are historical and are not
calibration inputs.

Source sheet: active workbook sheet (`All Data + 100 Agents`).

- HuCCT1 cycle: rows 484–487; G1 B, S J, G2/M F (3 replicates).
- HuCCT1 fate: rows 522–525; category blocks B, F, J, N (3 replicates).
  Starred replicates are excluded.
- OD anchors (0H row, first column): control (67, B), 15 s (73, B),
  60 s (85, B), 240 s (79, J); 24/48/72 h on the three rows below.
- Chemistry: CSV rows for 0, 15, 60, 240 s (means and measured SD in µM).

Flow vectors are closed per included replicate, then mean and sample SD
(`ddof=1`). An all-cell cycle gate is assumed (unconfirmed). OD uses ratios of
recomputed means to the shared HuCCT1 untreated t0 baseline. Live-count and
total-retained-count OD scenarios are supported; the default pipeline uses
`--od-proxy total`.
