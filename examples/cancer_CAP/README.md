# EGI1 15-second CAP initialization

This example is prepared for **EGI1, 15 s CAP activation**, starting immediately
after jet removal. Initial uniform H2O2=30.002684918 µM and NO2=25.82904 µM.
The original **dt=0.1 h** is retained: **720 steps = 72 h**. Visualization is off.

There are 250 initially alive cells (144 G1 / 22 S / 84 G2), with varied cycle
ages compatible with the candidate phase clocks. Domain boundaries, geometry,
timestep and mechanism 12 are retained.

Active Brownian movement and RONS consumption magnitudes obey
alive > early apoptotic > late apoptotic > 0. Starting movement amplitudes are
3 / 1 / 0.1; starting H2O2 and NO2 uptake magnitudes are
0.001 / 0.0005 / 0.00005 µM per cell per step. Calibration uses ordered ratios
so this behavior holds for every candidate. Actual movement is stochastic;
actual chemical removal is limited by local availability.

At the user's request, two optional division-timer keys have been added within
the original mechanism: `can_divide/doubling_time_h` and
`can_divide/doubling_time_relative_halfwidth`. Their initial 24 h / 0.2 values
are search starting guesses. They and the existing growth, phase and chemical
parameters are screened by sensitivity analysis before calibration.

The workflow is in
[`../../calibration/cancer_cap_egi1_15s/README.md`](../../calibration/cancer_cap_egi1_15s/README.md).
It performs Morris SA → fix/free selection → calibration → validation → UQ.
No previous G0 fitted parameters or replacement biological header are used.
These example inputs are starting values; fitted inputs are exported separately
under `<repository-path>_runs/archive_reconciled/live/egi1_15s/best_case/`, outside the checkout.

The old MATLAB script initializes every agent in G1 and should not overwrite
this mixed initialization. Use the new workflow's `run.py prepare` command.

Statistics are written every timestep (721 records). The reconciled calibration
uses all-cell cycle fractions and separate live/total OD observation scenarios.
See the workflow guide for experimental exclusions and phase-label limitations.
