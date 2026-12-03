"""Stage treated-case outputs for post-calibration Morris, Sobol and UQ.

Uses the new treated_refit selected fits as calibration_best.json while leaving
control untouched. SA is re-run from scratch in a fresh output tree.
"""
from __future__ import annotations

import argparse
import json
import shutil
from pathlib import Path

import run_conditions as rc

core = rc.core


def load(path: Path):
    return json.loads(path.read_text())


def build_calibration_best(refit: Path) -> dict:
    selected = load(refit / "selected_fit.json")
    focused = load(refit / "focused_best.json")
    broad = load(refit / "broad_best.json")
    exitc = load(refit / "exit_complete.json")
    validation = load(refit / "validation.json")
    near = []
    seen = set()
    for block in (focused.get("near_best") or [], broad.get("near_best") or []):
        for item in block:
            key = json.dumps(item["params"], sort_keys=True)
            if key in seen:
                continue
            seen.add(key)
            near.append(item)
            if len(near) >= 32:
                break
        if len(near) >= 32:
            break
    # Ensure the ranked winner is represented for UQ near-best draws.
    winner_key = json.dumps(selected["params"], sort_keys=True)
    if winner_key not in seen:
        near.insert(0, dict(trial=selected.get("source", "selected"), loss=selected.get("ranking_loss"),
                            params=selected["params"]))
    return dict(
        params=selected["params"],
        loss=float(validation["loss"]),
        trial=selected.get("source"),
        completed_trials=focused.get("completed_trials"),
        near_best=near,
        near_best_note="distinct near-best sets from focused/broad refit studies; not a posterior",
        ranking_loss=selected.get("ranking_loss"),
        validation_loss=exitc.get("validation_loss"),
        calibration_acceptable=bool(exitc.get("calibration_acceptable")),
        source=selected.get("source"),
        refit_root=str(refit),
    )


def stage_case(case: str, refit: Path, out: Path, workers: int) -> None:
    data = rc.build_data(case, "total")
    out.mkdir(parents=True, exist_ok=True)
    if (out / "manifest.json").exists():
        raise SystemExit(f"{out} already prepared; refuse to overwrite")
    runner = rc.ConditionRunner(out, workers, data)
    try:
        best = build_calibration_best(refit)
        core.dump(out / "calibration_best.json", best)
        core.write_case(out / "best_case", best["params"], core.TRAIN_SEEDS[0], data)
        meta = out / "best_case/initialization.json"
        value = json.loads(meta.read_text())
        value["dose_s"] = data["activation_duration_s"]
        core.dump(meta, value)
        shutil.copy2(refit / "validation.json", out / "validation.json")
        shutil.copy2(refit / "validation.csv", out / "validation.csv")
        shutil.copy2(refit / "selected_fit.json", out / "selected_fit.json")
        shutil.copy2(refit / "exit_complete.json", out / "exit_complete.json")
        # OD time-series plots need the validation run folders (stats.csv), not
        # only the summary JSON. Link them from the refit tree.
        runs_out = out / "runs"
        runs_out.mkdir(parents=True, exist_ok=True)
        validation = load(out / "validation.json")
        for key in validation.get("runs", []):
            src = refit / "runs" / key
            dst = runs_out / key
            if src.exists() and not dst.exists() and not dst.is_symlink():
                dst.symlink_to(src)
        core.status(out, "prepared_for_sa_uq",
                    source=best["source"],
                    validation_loss=best["validation_loss"],
                    near_best=len(best["near_best"]))
        print(case, "staged →", out, "near_best=", len(best["near_best"]))
    finally:
        runner.pool.shutdown(wait=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--refit-root", type=Path, required=True,
                    help="Directory containing runs/{15s,60s,240s}")
    ap.add_argument("--out-root", type=Path, required=True,
                    help="Fresh analysis root; creates total/hucct1_<case>")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--cases", nargs="+", default=["15s", "60s", "240s"])
    args = ap.parse_args()
    total = args.out_root / "total"
    total.mkdir(parents=True, exist_ok=True)
    for case in args.cases:
        stage_case(case, args.refit_root / "runs" / case, total / f"hucct1_{case}", args.workers)


if __name__ == "__main__":
    main()
