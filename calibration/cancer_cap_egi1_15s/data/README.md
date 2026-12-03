# Experimental inputs and reconciliation

`source/CCA_PDAC_100_Agent_Integrated_Flow_OD.xlsx` and `chemistry_summary.csv`
are unchanged source data. `scripts/prepare.py` rebuilds all EGI1 derived inputs:

```bash
python -B calibration/cancer_cap_egi1_15s/scripts/run.py prepare
```

`reconciled/EGI1_reconciled_targets.xlsx`, `targets.csv`, `replicate_audit.csv`
and per-dose JSON record corrected statistics, included cell addresses,
exclusions, sample sizes, source SHA256 and observation assumptions. The original
workbook's derived tables are historical and are no longer calibration inputs.

Source sheet: `All Data + 100 Agents`.

- EGI1 cycle: rows 465–468; G1 B:D, S J:L, G2/M F:H. Three replicates.
- EGI1 fate: rows 503–506; category blocks B:E, F:I, J:M, N:Q.
  First replicate is starred and excluded as confirmed by Marion; three remain.
- OD control: B:E rows 35–38; 15 s rows 41–44; 60 s rows 53–56;
  240 s J:M rows 47–50. Four included replicates, no stars in these OD rows.
- Baseline: B35:E35, shared mean. Time groups are independent wells.
- Chemistry: CSV rows for 0,15,60,240 s, means and measured SD in µM.

Flow vectors are closed per included replicate, then mean and sample SD computed
(ddof=1). Raw values remain in the audit. Cycle percentages are not multiplied
by the alive fraction or combined with fate into an invented joint distribution.
An all-cell cycle gate is assumed following Marion's clarification, but remains
unconfirmed. Original mechanism12 phase-reset/DNA-content limitations remain.

OD uses recomputed numerator means and SD divided by the common baseline mean.
Bootstrap resamples independent numerator groups and the shared baseline; it
preserves category covariance by resampling entire flow vectors. No starred
replicate enters fitting or bootstrap. Unknown assay identity is represented
by separate live-count and total-retained-count observation scenarios.

Untreated 24 h phase fractions supply a prior, not measured t0 phases. Chemistry
is measured medium activation used as post-jet initial conditions. Neither a
zero OD blank nor a particular fate/cycle gating policy is experimentally proven.
