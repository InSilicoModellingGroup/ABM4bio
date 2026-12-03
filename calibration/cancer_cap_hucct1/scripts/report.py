#!/usr/bin/env python3
"""Produce standalone reports for the original-mechanism 15 s workflow."""
import csv
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from run import LABELS, experiment


def report(out):
    out = Path(out)
    figures = out / "figures"
    figures.mkdir(parents=True, exist_ok=True)
    n0 = int(experiment()["protocol"]["n0"])
    notes = ["# EGI1 15 s — original cancer_CAP mechanism 12", "",
             "dt=0.1 h; 720 steps; initial H2O2=30.002684918 µM and NO2=25.82904 µM.",
             f"N0={n0}. Movement and RONS consumption magnitudes are constrained alive > early apoptotic > late apoptotic. Original geometry and mechanism 12 retained, with the two requested optional division-timer parameters.", ""]
    if (out / "status.json").exists():
        notes.extend(["Status: " + json.dumps(json.loads((out / "status.json").read_text())), ""])
    sa_path = out / "sensitivity.json"
    decisions = []
    if sa_path.exists():
        sa = json.loads(sa_path.read_text())
        notes.extend([f"Morris: {sa['trajectories']} trajectories; {sa['invalid_points']} of {sa['total_points']} parameter vectors had censored/failed runs.",
                      "Failed edges are omitted from elementary effects and counted; insufficiently screened factors remain free.", ""])
        params = sorted(sa["parameters"], key=lambda p: p["score"])
        fig, ax = plt.subplots(figsize=(9, max(5, .25 * len(params))))
        ax.barh([p["name"] for p in params], [p["score"] for p in params],
                color=["C0" if p["free"] else "0.65" for p in params])
        ax.set_xlabel("Maximum Morris μ* / assay SD across measured endpoints")
        fig.tight_layout()
        for ext in ["png"]:
            fig.savefig(figures / f"morris.{ext}", dpi=160)
        plt.close(fig)
        for p in sa["parameters"]:
            decisions.append(dict(parameter=p["name"], decision=p["decision"], free=p["free"],
                                  fixed_value=p["fixed_value"], lower=p["low"], upper=p["high"],
                                  score=p["score"], valid_effects=p["valid_effects"], csv=" | ".join(p["csv"])))
    best_path = out / "calibration_best.json"
    if best_path.exists():
        best = json.loads(best_path.read_text())
        notes.extend([f"Best training loss: {best['loss']:.5g}; trial {best['trial']}.", ""])
        for row in decisions:
            row["selected_value"] = best["params"][row["parameter"]]
    if decisions:
        with (out / "parameter_decisions.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=decisions[0])
            writer.writeheader()
            writer.writerows(decisions)
    validation_path = out / "validation.json"
    if validation_path.exists():
        validation = json.loads(validation_path.read_text())
        observed = np.array(validation["target"])
        observed_sd = np.array(validation["assay_sd"])
        predicted = np.array(validation["summary"]["mean"])
        seed_sd = np.array(validation["summary"]["sd"])
        rows = [dict(observable=label, assay_mean=observed[i], assay_sd=observed_sd[i],
                     model_mean=predicted[i], simulation_seed_sd=seed_sd[i],
                     standardized_residual=validation["standardized_residual"][i])
                for i, label in enumerate(LABELS)]
        with (out / "validation.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0])
            writer.writeheader()
            writer.writerows(rows)
        fig, axes = plt.subplots(1, 3, figsize=(13, 4))
        for ax, start, stop, title in [(axes[0], 0, 3, "All-cell phase proxy, 24 h"),
                                        (axes[1], 3, 7, "All-cell fate, 48 h"),
                                        (axes[2], 7, 10, "OD proxy, 24/48/72 h")]:
            x = np.arange(stop-start)
            ax.errorbar(x-.06, observed[start:stop], observed_sd[start:stop], fmt="o", capsize=3, label="assay mean ± SD")
            ax.errorbar(x+.06, predicted[start:stop], seed_sd[start:stop], fmt="s", capsize=3, label="model mean ± seed SD")
            ax.set_xticks(x, [s.split("_", 1)[-1] for s in LABELS[start:stop]], rotation=25)
            ax.set_title(title)
            ax.legend(fontsize=7)
        fig.tight_layout()
        for ext in ["png"]:
            fig.savefig(figures / f"validation.{ext}", dpi=160)
        plt.close(fig)
        curves = []
        times = None
        for key in validation["runs"]:
            with (out / "runs" / key / "results/stats.csv").open() as stream:
                records = list(csv.DictReader(stream, skipinitialspace=True))
            times = [float(r["current_time"]) for r in records]
            curves.append([int(r["N_cells_pheno_1"]) / n0 for r in records])
        curves = np.array(curves)
        fig, ax = plt.subplots(figsize=(8, 5))
        mean, sd = curves.mean(axis=0), curves.std(axis=0, ddof=1)
        ax.plot(times, mean, label="model mean")
        ax.fill_between(times, mean-sd, mean+sd, alpha=.2, label="model seed SD")
        ax.errorbar([24,48,72], observed[7:], observed_sd[7:], fmt="o", capsize=4, label="OD ratio mean ± assay SD")
        ax.set(xlabel="Hours after jet removal", ylabel="Alive N/N0 (OD proxy)", title="EGI1, 15 s CAP")
        ax.legend()
        fig.tight_layout()
        for ext in ["png"]:
            fig.savefig(figures / f"od_curve.{ext}", dpi=160)
        plt.close(fig)
        notes.extend([f"New-seed residual criterion met: {validation['acceptable']}.",
                      "Each fitted endpoint requires |z|<=2 and each group RMS z<=1.5; this is descriptive, not withheld-data validation.", ""])
    uq_path = out / "uq.json"
    if uq_path.exists():
        uq = json.loads(uq_path.read_text())
        layers = [(name, layer) for name, layer in uq["layers"].items() if layer["n"]]
        fig, axes = plt.subplots(1, 3, figsize=(14, 4))
        for ax, lo, hi, title in [(axes[0], 0, 3, "Cycle at 24 h"), (axes[1], 3, 7, "Fate at 48 h"), (axes[2], 7, 10, "OD proxy")]:
            for j, (name, layer) in enumerate(layers):
                x = np.arange(hi-lo) + (j-(len(layers)-1)/2)*.09
                ax.vlines(x, np.array(layer["q025"])[lo:hi], np.array(layer["q975"])[lo:hi], color=f"C{j}", label=name)
                ax.scatter(x, np.array(layer["mean"])[lo:hi], color=f"C{j}", s=10)
            ax.set_xticks(np.arange(hi-lo), [s.split("_", 1)[-1] for s in LABELS[lo:hi]], rotation=25)
            ax.set_title(title)
        axes[-1].legend(fontsize=6)
        fig.suptitle("Exploratory empirical 2.5–97.5% ranges, layers reported separately")
        fig.tight_layout()
        for ext in ["png"]:
            fig.savefig(figures / f"uq_layers.{ext}", dpi=160)
        plt.close(fig)
        notes.extend(["## UQ assumptions", "", *["- " + s for s in uq["assumptions"]], "", uq["interval_note"], ""])
    # Counts distinguish resource censoring from successful but extinct simulations.
    failures = {}
    completed = 0
    for path in (out / "runs").glob("*/observables.json"):
        r = json.loads(path.read_text())
        completed += 1
        if not r["valid"]:
            failures[r["reason"]] = failures.get(r["reason"], 0) + 1
    notes.extend([f"Recorded runs: {completed}; failures/censoring: {json.dumps(failures)}.", "",
                  "Original mechanism 12 reports G2 after division and Di during its refractory interval; G2+Di is used as its G2/M proxy without changing the model.",
                  "The cycle gate is uncertain; all-cell phases are fitted and alive-only composition is diagnostic.",
                  "Reported OD SDs include source-workbook QC disagreements. OD is a metabolic proxy; derived OD-scaled counts are not extra targets."])
    (out / "REPORT.md").write_text("\n".join(notes) + "\n")
    print("Report written:", out / "REPORT.md", flush=True)


if __name__ == "__main__":
    report(Path(sys.argv[1]))
