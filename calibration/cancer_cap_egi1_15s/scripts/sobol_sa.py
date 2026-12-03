"""Variance-based Sobol analysis on Morris-retained free factors.

Uses SALib Saltelli sampling with first-order and total-effect indices.
Model evaluations reuse the same three training seeds as Morris/calibration.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from SALib.analyze import sobol
from SALib.sample import saltelli

import run_conditions as rc

core = rc.core


def load(path: Path):
    return json.loads(path.read_text())


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--case", choices=["control", "15s", "60s", "240s"], required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--n-saltelli", type=int, default=64,
                    help="Saltelli base sample size N; evaluations = N*(D+2) with first/total only")
    ap.add_argument("--od-proxy", choices=["live", "total"], default="total")
    args = ap.parse_args()

    out = args.out.resolve()
    data = load(out / "experiment.json") if (out / "experiment.json").exists() else rc.build_data(args.case, args.od_proxy)
    factors_all = rc.factors_for(data)
    defaults = core.base_parameters(core.parameter_space(core.experiment()))
    base = {**defaults, **core.base_parameters(factors_all)}
    decisions = load(out / "fix_free.json")["parameters"]
    free = [f for f in factors_all if next(p for p in decisions if p["name"] == f["name"])["free"]]
    if not free:
        raise SystemExit("No free factors in fix_free.json; run Morris SA first")

    # Match the condition-process objective hook used by Morris/calibration/UQ.
    core.loss_from_results = rc.condition_loss

    problem = {
        "num_vars": len(free),
        "names": [f["name"] for f in free],
        # Unit hypercube; decode_row maps to physical bounds (incl. log).
        "bounds": [[0.0, 1.0] for _ in free],
    }
    sample = saltelli.sample(problem, args.n_saltelli, calc_second_order=False)
    runner = rc.ConditionRunner(out, args.workers, data)
    try:
        # Sobol is a follow-on analysis; refuse if the staged signature changed.
        if (out / "manifest.json").exists():
            assert load(out / "manifest.json")["signature"] == runner.signature, \
                "Use a fresh output directory after code/data changes"
        core.status(out, "sobol", factors=len(free), n_saltelli=args.n_saltelli,
                    evaluations=len(sample), seeds=core.TRAIN_SEEDS)
        Y = np.full((len(sample), 10), np.nan)
        losses = np.full(len(sample), np.nan)
        valid = np.zeros(len(sample), dtype=bool)
        # Keep enough in-flight Saltelli points to saturate the worker pool
        # (each point uses len(TRAIN_SEEDS) simulations).
        batch = max(8, args.workers // max(1, len(core.TRAIN_SEEDS)))
        for start in range(0, len(sample), batch):
            chunk = sample[start:start + batch]
            pending = []
            for row in chunk:
                params = {**base, **core.decode(row, free)}
                pending.append([runner.submit(params, seed) for seed in core.TRAIN_SEEDS])
            for i, futures in enumerate(pending):
                idx = start + i
                rs = [f.result() for f in futures]
                if all(r["valid"] for r in rs):
                    Y[idx] = np.mean([r["y"] for r in rs], axis=0)
                    losses[idx] = core.loss_from_results(rs, data)
                    valid[idx] = True
            core.status(out, "sobol", completed=min(start + batch, len(sample)),
                        evaluations=len(sample), valid=int(valid.sum()))
            print(f"Sobol {args.case}: {min(start+batch, len(sample))}/{len(sample)} "
                  f"(valid={int(valid.sum())})", flush=True)

        # Impute invalid rows with column medians of valid rows so SALib can run;
        # record the fraction so indices remain interpretable.
        if valid.sum() < max(32, int(0.5 * len(sample))):
            raise RuntimeError(f"Too few valid Sobol evaluations: {valid.sum()}/{len(sample)}")
        Y_fill = Y.copy()
        for j in range(10):
            col = Y[:, j]
            med = np.nanmedian(col)
            Y_fill[~np.isfinite(col), j] = med
        loss_fill = losses.copy()
        loss_fill[~np.isfinite(loss_fill)] = np.nanmedian(losses)

        endpoint_indices = []
        for j, label in enumerate(core.LABELS):
            Si = sobol.analyze(problem, Y_fill[:, j], calc_second_order=False, print_to_console=False)
            endpoint_indices.append(dict(
                endpoint=label,
                S1=Si["S1"].tolist(),
                S1_conf=Si["S1_conf"].tolist(),
                ST=Si["ST"].tolist(),
                ST_conf=Si["ST_conf"].tolist(),
            ))
        Si_loss = sobol.analyze(problem, loss_fill, calc_second_order=False, print_to_console=False)
        # Ranking by max total-effect across endpoints.
        ST_mat = np.array([e["ST"] for e in endpoint_indices])
        score = np.nanmax(ST_mat, axis=0)
        ranking = [dict(name=free[i]["name"], score=float(score[i]),
                        ST_per_endpoint=ST_mat[:, i].tolist(),
                        S1_loss=float(Si_loss["S1"][i]), ST_loss=float(Si_loss["ST"][i]))
                   for i in np.argsort(-score)]
        result = dict(
            method="Saltelli / Sobol via SALib; first-order S1 and total ST; no second-order",
            n_saltelli=args.n_saltelli,
            calc_second_order=False,
            evaluations=len(sample),
            seeds=core.TRAIN_SEEDS,
            factors=[f["name"] for f in free],
            valid_evaluations=int(valid.sum()),
            invalid_evaluations=int((~valid).sum()),
            labels=core.LABELS,
            endpoint_indices=endpoint_indices,
            loss_indices=dict(S1=Si_loss["S1"].tolist(), S1_conf=Si_loss["S1_conf"].tolist(),
                              ST=Si_loss["ST"].tolist(), ST_conf=Si_loss["ST_conf"].tolist()),
            ranking=ranking,
            note="Invalid/censored evaluations imputed with endpoint medians before analysis; "
                 "indices are exploratory and conditioned on Morris-retained factors.",
        )
        core.dump(out / "sobol.json", result)
        core.status(out, "sobol_complete", factors=len(free), valid=int(valid.sum()),
                    evaluations=len(sample))
        print("Wrote", out / "sobol.json")
    except Exception as exc:
        core.status(out, "sobol_failed", error=str(exc))
        raise
    finally:
        runner.pool.shutdown(wait=True)


if __name__ == "__main__":
    main()
