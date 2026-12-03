"""Recalibrate treated EGI1 cases using archived timed_cycle SA decisions."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
import optuna

import run_conditions as rc

core = rc.core
LOCAL_KEYS = {
    "doubling_time_h", "relative_halfwidth", "g1_steps", "s_interval_steps",
    "divide_probability", "alive_spontaneous_probability",
    "early_spontaneous_probability", "late_spontaneous_probability",
    "alive_h_probability", "alive_n_probability", "early_n_probability",
    "late_n_probability",
}


def load(path):
    return json.loads(path.read_text())


def local_bounds(factor, center):
    lo, hi = factor["low"], factor["high"]
    if factor["kind"] == "log":
        left, right = center / 4, center * 4
    else:
        radius = 0.16 * (hi - lo)
        left, right = center - radius, center + radius
    if factor["kind"] == "int":
        left, right = math.floor(left), math.ceil(right)
    return dict(factor, low=max(lo, left), high=min(hi, right))


def fit_stage(runner, name, factors, base, starts, budget, train):
    # Queue known viable basins before TPE suggestions. All scores are recomputed.
    storage = f"sqlite:///{runner.out / (name + '.sqlite3')}"
    study = optuna.create_study(study_name=name, storage=storage, load_if_exists=True)
    pending = [t for t in study.trials if t.state == optuna.trial.TrialState.RUNNING]
    for t in pending:  # runner's exclusive directory lock excludes a live coordinator
        study.tell(t.number, state=optuna.trial.TrialState.FAIL)
    for params in starts:
        study.enqueue_trial({f["name"]: params[f["name"]] for f in factors}, skip_if_exists=True)
    core.fit(runner, name, factors, base, budget, jobs=4, seeds=train)
    valid = sorted((t for t in study.get_trials(deepcopy=False)
                    if t.state == optuna.trial.TrialState.COMPLETE and t.value < 1.e6),
                   key=lambda t: t.value)
    distinct = {}
    for t in valid:
        params = dict(base, **t.params)
        distinct.setdefault(json.dumps(params, sort_keys=True), (f"{name}_{t.number}", params))
        if len(distinct) == 8:
            break
    return list(distinct.values())


def compare(runner, contenders, seeds):
    groups = [slice(0, 3), slice(3, 7), slice(7, 10)]
    target, _, scale = core.target_vectors(runner.data)
    ranked = []
    seen = set()
    for label, params in contenders:
        key = json.dumps(params, sort_keys=True)
        if key in seen:
            continue
        seen.add(key)
        runs = runner.evaluate(params, seeds)
        loss = core.loss_from_results(runs, runner.data)
        row = dict(label=label, params=params, loss=loss, acceptable=False,
                   run_keys=[r["run"] for r in runs])
        if all(r["valid"] and r["cycle_defined"] and r["fate_defined"] for r in runs):
            mean = np.mean([r["y"] for r in runs], axis=0)
            z = (mean - target) / scale
            row.update(mean=mean.tolist(), z=z.tolist(), acceptable=bool(
                max(abs(z)) <= 2 and all(np.mean(z[g]**2) <= 1.5**2 for g in groups)))
        ranked.append(row)
    return sorted(ranked, key=lambda r: (not r["acceptable"], r["loss"]))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--case", choices=["15s", "60s", "240s"], required=True)
    ap.add_argument("--inputs", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--local-trials", type=int, default=1000)
    ap.add_argument("--global-trials", type=int, default=1400)
    ap.add_argument("--rank-seeds", type=int, default=16)
    ap.add_argument("--check-seeds", type=int, default=40)
    args = ap.parse_args()
    old = args.inputs / args.case
    prior = load(old / "calibration_best.json")
    reviewed = load(args.inputs / "candidate_parameters.json").get(args.case)
    incumbent = prior["params"]
    anchor = reviewed["parameters"] if reviewed else incumbent
    data = load(old / "experiment.json")
    factors = [f for f in load(old / "fix_free.json")["parameters"] if f["free"]]
    for f in factors:
        assert f["low"] <= anchor[f["name"]] <= f["high"]
    local = [local_bounds(f, anchor[f["name"]]) for f in factors if f["name"] in LOCAL_KEYS]
    starts = [("incumbent", incumbent), ("reviewed", anchor)]
    starts.extend((f"v4_trial_{r['trial']}", r["params"]) for r in prior["near_best"])
    train = list(range(1101, 1105))
    rank = list(range(8101, 8101 + args.rank_seeds))
    check = list(range(9101, 9101 + args.check_seeds))
    runner = rc.ConditionRunner(args.out, 16, data)
    try:
        assert runner.signature == load(old / "manifest.json")["signature"], "timed_cycle inputs/engine differ"
        manifest = dict(condition=args.case, signature=runner.signature, driver=core.sha(__file__),
                        local_bounds=local, global_factors=factors, anchor=anchor, starts=starts,
                        train_seeds=train, rank_seeds=rank, check_seeds=check,
                        local_trials=args.local_trials, global_trials=args.global_trials,
                        workers=16, concurrent_trials=4, labels=core.LABELS)
        path = runner.out / "manifest.json"
        if path.exists() and load(path) != json.loads(json.dumps(manifest)):
            raise RuntimeError("Refit settings changed for this output directory")
        core.dump(path, manifest)
        if (runner.out / "exit_complete.json").exists():
            return
        core.status(runner.out, "focused", requested_trials=args.local_trials)
        focused = fit_stage(runner, "focused", local, anchor, [anchor], args.local_trials, train)
        core.status(runner.out, "broad", requested_trials=args.global_trials)
        broad = fit_stage(runner, "broad", factors, incumbent,
                          [p for _, p in starts + focused], args.global_trials, train)
        core.status(runner.out, "ranking", seeds=len(rank))
        ranked = compare(runner, starts + focused + broad, rank)
        core.dump(runner.out / "ranking.json", ranked)
        winner = ranked[0]
        if "mean" not in winner:
            raise RuntimeError("No valid finalist")
        selected = dict(params=winner["params"], source=winner["label"], ranking_loss=winner["loss"])
        core.dump(runner.out / "selected_fit.json", selected)
        core.write_case(runner.out / "best_case", selected["params"], train[0], data)
        core.status(runner.out, "fresh_seed_check", seeds=len(check))
        core.VALIDATION_SEEDS = check
        validated = rc.validate(runner, selected)
        comparison = compare(runner, [(winner["label"], selected["params"])] + starts[:2], check)
        core.dump(runner.out / "final_comparison.json", comparison)
        final = dict(selected=winner["label"], validation_loss=validated["loss"],
                     calibration_acceptable=validated["acceptable"])
        core.dump(runner.out / "exit_complete.json", final)
        core.status(runner.out, "calibration_complete", **final)
    except Exception as exc:
        core.status(runner.out, "failed", error=str(exc))
        raise
    finally:
        runner.pool.shutdown(wait=True)


if __name__ == "__main__":
    main()
