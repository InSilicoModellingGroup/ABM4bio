#!/usr/bin/env python3
"""Condition adapter sharing the tested mechanism-12 workflow and constraints.

Each condition and OD observation scenario runs in a separate process, study,
cache and output directory. Old results remain separate from this revision.
"""
import argparse
import copy
import csv
import fcntl
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import time

import numpy as np
import openpyxl

import run as core

ROOT = core.ROOT
CONTROL_FACTORS = {"alive_migration_amplitude", "doubling_time_h", "relative_halfwidth",
    "g1_steps", "s_interval_steps", "postdivision_interval_steps", "grow_probability",
    "diameter_rate", "divide_probability",
    "alive_spontaneous_probability", "early_spontaneous_probability",
    "late_spontaneous_probability"}
ORIGINAL_LOSS = core.loss_from_results


def profile(name):
    return json.loads((ROOT / "conditions.json").read_text())[name]


def build_data(name, od_proxy="total"):
    selected=profile(name)
    data=core.build_experiment(selected["dose_s"], od_proxy)
    data["objective"]["fate_weight"]=selected["fate_weight"]
    return data


def factors_for(data):
    factors = copy.deepcopy(core.parameter_space(data))
    if data["activation_duration_s"] == 0:
        return [f for f in factors if f["name"] in CONTROL_FACTORS]
    for f in factors:
        if f["name"].endswith("_threshold_uM"):
            species = "H2O2" if "_h_" in f["name"] else "NO2"
            f["high"] = 1.2 * data["chemistry"][species]["mean_uM"]
    return factors


def condition_loss(results, data):
    return ORIGINAL_LOSS(results, data)


class ConditionRunner(core.Runner):
    def __init__(self, out, workers, data):
        super().__init__(out, workers)
        self.data = data
        self.defaults = core.base_parameters(core.parameter_space(core.experiment()))
        self.signature.update(condition=data["condition"], conditions_driver=core.sha(__file__),
            conditions_config=core.sha(ROOT/"conditions.json"),
            condition_data=hashlib.sha256(json.dumps(data,sort_keys=True).encode()).hexdigest())
        core.dump(self.out/"experiment.json", data)
        self.shared_cache=(self.out.parent.parent/"_simulation_cache"
                           if self.out.parent.name in {"live","total"} else None)

    def submit(self, params, seed, chemistry=None, phase_prior=None):
        return super().submit({**self.defaults, **params}, seed, chemistry, phase_prior)

    def one(self, key, spec):
        if self.shared_cache is not None:
            # OD mapping changes observation extraction, never simulation dynamics.
            # Share only identical dynamics/seed/build/config across the two scenarios.
            dynamics={k:spec[k] for k in ["params","seed","chemistry","phase_prior"]}
            dynamics.update(engine=self.signature["engine"],code=self.signature["code"],
                adapter=core.sha(__file__),preparation=self.signature["preparation"],
                template=self.signature["template"],config=self.signature["config"],
                chemistry=self.data["chemistry"] if spec["chemistry"] is None else spec["chemistry"],
                phase_prior=self.data["initial_phase_prior"]["mean"] if spec["phase_prior"] is None else spec["phase_prior"],
                protocol={k:self.data["protocol"][k] for k in ["n0","dt_h","steps"]})
            cache_key=hashlib.sha256(json.dumps(dynamics,sort_keys=True).encode()).hexdigest()
            shared=self.shared_cache/cache_key;shared.mkdir(parents=True,exist_ok=True)
            with (shared/".lock").open("a") as lock:
                fcntl.flock(lock,fcntl.LOCK_EX)
                stats=shared/"stats.csv"
                if stats.exists():
                    path=self.out/"runs"/key
                    core.write_case(path,spec["params"],spec["seed"],self.data,spec["chemistry"],spec["phase_prior"])
                    core.dump(path/"spec.json",spec)
                    (path/"results").mkdir(exist_ok=True)
                    target=path/"results/stats.csv"
                    link=path/"results/stats.cachelink"
                    link.unlink(missing_ok=True);link.symlink_to(stats);link.replace(target)
                    result=dict(valid=True,reason=None,exit_code=0,wall_s=0.,run=key,seed=spec["seed"],
                                reused_simulation=cache_key,**core.extract(path,self.data))
                    core.dump(path/"observables.json",result)
                    return result
                result=super().one(key,spec)
                if result["valid"]:
                    shutil.copy2(self.out/"runs"/key/"results/stats.csv",shared/"stats.tmp.csv")
                    (shared/"stats.tmp.csv").replace(stats)
                    core.dump(shared/"dynamics.json",dynamics)
                return result
        result = super().one(key, spec)
        meta = self.out/"runs"/key/"initialization.json"
        if meta.exists():
            value = json.loads(meta.read_text())
            value["dose_s"] = self.data["activation_duration_s"]
            core.dump(meta,value)
        return result


def validate(runner, best):
    result = core.validate(runner,best)
    result.update(fate_in_objective=bool(runner.data["objective"]["fate_weight"]),
                  control_fate_note=runner.data["provenance"].get("control_fate"))
    core.dump(runner.out/"validation.json",result)
    return result


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage",choices=["prepare","sa","calibrate","uq","all"])
    ap.add_argument("--case",choices=["control","15s","60s","240s"],required=True)
    ap.add_argument("--out",type=Path)
    ap.add_argument("--od-proxy",choices=["live","total"],default="total")
    ap.add_argument("--workers",type=int,default=4)
    ap.add_argument("--trajectories",type=int,default=core.configuration()["morris_trajectories"])
    ap.add_argument("--trials",type=int,default=core.configuration()["calibration_trials"])
    ap.add_argument("--uq-draws",type=int,default=core.configuration()["uq_draws"])
    ap.add_argument("--bootstrap-refits",type=int,default=core.configuration()["bootstrap_refits"])
    ap.add_argument("--bootstrap-trials",type=int,default=core.configuration()["bootstrap_trials"])
    ap.add_argument("--optuna-jobs",type=int,choices=[1,2,4],default=core.configuration().get("optuna_jobs",1))
    args = ap.parse_args()
    data = build_data(args.case,args.od_proxy)
    factors = factors_for(data)
    defaults = core.base_parameters(core.parameter_space(core.experiment()))
    base = {**defaults, **core.base_parameters(factors)}
    case_dir = ROOT/"conditions"/args.case
    if args.stage == "prepare":
        core.write_case(case_dir,base,1101,data)
        meta=json.loads((case_dir/"initialization.json").read_text())
        meta["dose_s"]=data["activation_duration_s"]
        core.dump(case_dir/"initialization.json",meta)
        core.dump(case_dir/"experiment.json",data)
        core.dump(case_dir/"parameter_space.json",dict(factors=factors))
        print("Prepared",data["label"],"with",len(factors),"SA factors")
        return
    out = (args.out or core.REPO.parent/(core.REPO.name+"_runs")/
           "hucct1_initial"/args.od_proxy/("hucct1_"+args.case)).resolve()
    core.loss_from_results = condition_loss  # Objective hook local to this condition process.
    runner = ConditionRunner(out,args.workers,data)
    try:
        manifest=dict(protocol=data["protocol"],signature=runner.signature,factors=factors,base=base,
            activation_duration_s=data["activation_duration_s"],objective=data["objective"],
            training_seeds=core.TRAIN_SEEDS,validation_seeds=core.VALIDATION_SEEDS,
            budgets={k:str(v) if isinstance(v,Path) else v for k,v in vars(args).items()},
            independent_condition_fit=True,no_G0_transfer=True)
        if (out/"manifest.json").exists():
            assert json.loads((out/"manifest.json").read_text())["signature"]==runner.signature,"Use a fresh output directory after changes"
        core.dump(out/"manifest.json",manifest)
        snapshot=out/"source_snapshot";snapshot.mkdir(exist_ok=True)
        for path in [Path(__file__),ROOT/"scripts/run.py",ROOT/"scripts/prepare.py",
                     ROOT/"scripts/report_pdf.py",ROOT/"parameter_space.json",ROOT/"config.json",
                     ROOT/"conditions.json",ROOT/"template.csv",
                     core.REPO/"src/ABM4bio.h",core.REPO/"src/biological_cell.h",
                     core.REPO/"src/biological_cell-inline.h",core.REPO/"src/biology4biologicalcell-inline.h"]:
            shutil.copy2(path,snapshot/path.name)
        if (out/"fix_free.json").exists():
            decisions=json.loads((out/"fix_free.json").read_text())["parameters"]
            free=[f for f in factors if next(p for p in decisions if p["name"]==f["name"])["free"]]
        else:
            core.status(out,"sensitivity",factors=len(factors),trajectories=args.trajectories)
            free=core.sensitivity(runner,factors,args.trajectories)
        if args.stage == "sa":
            core.status(out,"sa_complete")
            return
        core.status(out,"calibration",free_factors=[f["name"] for f in free])
        best=(json.loads((out/"calibration_best.json").read_text()) if args.stage=="uq"
              else core.fit(runner,"calibration",free,base,args.trials,jobs=args.optuna_jobs))
        meta=out/"best_case/initialization.json"
        value=json.loads(meta.read_text());value["dose_s"]=data["activation_duration_s"];core.dump(meta,value)
        core.status(out,"independent_validation")
        validation=validate(runner,best)
        if args.stage == "calibrate":
            core.status(out,"calibration_complete",calibration_acceptable=validation["acceptable"])
            return
        core.status(out,"uncertainty_quantification",calibration_acceptable=validation["acceptable"])
        core.uncertainty(runner,best,free,base,args.uq_draws,args.bootstrap_refits,args.bootstrap_trials,jobs=args.optuna_jobs)
        core.status(out,"complete",calibration_acceptable=validation["acceptable"],
            fate_in_objective=bool(data["objective"]["fate_weight"]))
    except Exception as exc:
        core.status(out,"failed",error=type(exc).__name__+": "+str(exc))
        raise
    finally:
        runner.pool.shutdown(wait=True)


if __name__ == "__main__":
    main()
