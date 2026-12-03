#!/usr/bin/env python3
"""EGI1 15 s workflow for cancer_CAP mechanism 12, coherent timed cycle.

Existing CSV parameters and the two requested interdivision timer parameters
are varied. No G0 kinetics, replacement biological header, normalized chemistry,
or changed timestep is used.
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import threading
import time
import sys
import fcntl
import sqlite3
from prepare import build_experiment, export_reconciled

import numpy as np
import optuna

ROOT = Path(__file__).resolve().parents[1]
REPO = ROOT.parents[1]
LABELS = ["cycle24_G1", "cycle24_S", "cycle24_G2M", "fate48_alive",
          "fate48_early", "fate48_late", "fate48_nec", "od24", "od48", "od72"]
TRAIN_SEEDS = [1101, 1102, 1103]
VALIDATION_SEEDS = [2101, 2102, 2103, 2104, 2105]
ACTIVE_OUT = None
PHENOTYPES = {"alive": "alive_CC", "early": "early_apopt_CC", "late": "late_apopt_CC"}
SPECIES = {"h": "H2O2", "n": "NO2_"}


def dump(path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")
    tmp.replace(path)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def table(path):
    with Path(path).open() as stream:
        return {row[0].strip(): (row[1].strip(), row[2].strip())
                for row in csv.reader(stream) if len(row) >= 3 and
                row[1].strip() in {"int", "float", "bool", "string"}}


def prepare_data():
    export_reconciled()
    data = build_experiment()
    dump(ROOT / "data/experiment.json", data)
    return data


def experiment():
    data = json.loads((ROOT / "data/experiment.json").read_text())
    data["protocol"]["cycle_model"] = "timed_cycle"
    data["provenance"]["phase_limitation"] = "Predivision G2/M; fate preserves phase; not a DNA-fragmentation model"
    return data


def configuration():
    return json.loads((ROOT / "config.json").read_text())


def default_output():
    return REPO.parent / (REPO.name + "_runs") / "timed_cycle" / "total" / "egi1_15s"


def parameter_space(data):
    """Read the versioned search space; no candidate may reverse phenotype ordering."""
    factors = json.loads((ROOT / "parameter_space.json").read_text())["factors"]
    assert len({f["name"] for f in factors}) == len(factors)
    for f in factors:
        assert f["low"] <= f["base"] <= f["high"] and f["low"] < f["high"]
        assert f["kind"] in {"int", "float", "log"}
        if f["kind"] == "log":
            assert f["low"] > 0
        if f["name"] in {"early_migration_ratio", "late_migration_ratio", "early_uptake_ratio", "late_uptake_ratio"}:
            assert 0 < f["low"] < f["high"] < 1
    return factors


def base_parameters(factors):
    return {**{f["name"]: f["base"] for f in factors},
            **configuration().get("fixed_parameters", {})}


def decode(x, factors):
    params = configuration().get("fixed_parameters", {}).copy()
    for value, f in zip(x, factors):
        if f["kind"] == "log":
            v = math.exp(math.log(f["low"]) + value * math.log(f["high"] / f["low"]))
        else:
            v = f["low"] + value * (f["high"] - f["low"])
        v = float(np.clip(v, f["low"], f["high"]))
        params[f["name"]] = int(round(v)) if f["kind"] == "int" else v
    return params


def write_case(path, params, seed, data, chemistry=None, phase_prior=None):
    path = Path(path)
    path.mkdir(parents=True, exist_ok=True)
    params = {**params, **configuration().get("fixed_parameters", {})}
    values = table(ROOT / "template.csv")
    changes = {"number_of_time_steps": "720", "visualization_interval": "0", "statistics_interval": "1"}
    assert math.isclose(float(values["time_step"][1]), .1)
    # Preserve dt, geometry and diameters. Enforce the requested phenotype order.
    g1 = int(params["g1_steps"])
    sy = g1 + int(params["s_interval_steps"])
    di = sy + int(params["postdivision_interval_steps"])
    changes.update({"alive_CC/G1/duration": str(g1),
                    "alive_CC/G1_to_Sy/duration": str(sy),
                    "alive_CC/G1_to_Di/duration": str(di),
                    "alive_CC/can_grow/probability": str(params["grow_probability"]),
                    "alive_CC/can_grow/diameter_rate": str(params["diameter_rate"]),
                    "alive_CC/can_divide/probability": str(params["divide_probability"])})
    changes["alive_CC/can_divide/doubling_time_h"] = str(params["doubling_time_h"])
    changes["alive_CC/can_divide/doubling_time_relative_halfwidth"] = str(params["relative_halfwidth"])
    measured = chemistry or {s: data["chemistry"][s]["mean_uM"] for s in ["H2O2", "NO2"]}
    for short, model in SPECIES.items():
        species = "H2O2" if short == "h" else "NO2"
        for end in ["min", "max"]:
            changes[f"{model}/initial_value/{end}"] = str(measured[species])
        uptake = params[f"{short}_uptake_per_step"]
        early = uptake * params["early_uptake_ratio"]
        late = early * params["late_uptake_ratio"]
        assert 0 < late < early < uptake
        for ph, amount in [("alive_CC", uptake), ("early_apopt_CC", early), ("late_apopt_CC", late)]:
            changes[f"{ph}/{model}/secretion/net_balance"] = str(-amount)
    movement = params["alive_migration_amplitude"]
    early = movement * params["early_migration_ratio"]
    late = early * params["late_migration_ratio"]
    assert 0 < late < early < movement
    for ph, amplitude in [("alive_CC", movement), ("early_apopt_CC", early), ("late_apopt_CC", late)]:
        changes[f"{ph}/can_migrate"] = "true"
        changes[f"{ph}/can_migrate/brownian"] = str(amplitude)
        changes[f"{ph}/can_migrate/brownian/probability"] = "1.0"
    for ph, model in PHENOTYPES.items():
        for short, chemical in SPECIES.items():
            prefix = f"{ph}_{short}"
            stem = f"{model}/can_transform/{chemical}"
            opening = int(params[prefix + "_open_steps"])
            changes.update({stem + "/threshold": str(params[prefix + "_threshold_uM"]),
                            stem + "/probability": str(params[prefix + "_probability"]),
                            stem + "/time_window_open": str(opening),
                            stem + "/time_window_close": str(opening + int(params[prefix + "_window_steps"]))})
    # Basal fate rates (chemistry-independent); required for untreated control.
    for ph, model in PHENOTYPES.items():
        changes[f"{model}/can_transform/spontaneous/probability"] = str(params[f"{ph}_spontaneous_probability"])
    assert set(changes).issubset(values), "Only the agreed template CSV keys may be used"
    lines = []
    for line in (ROOT / "template.csv").read_text().splitlines():
        key = line.split(",", 1)[0].strip()
        if key in changes:
            line = re.sub(r"^(.*?,\s*[^,]+,\s*).*$", r"\g<1>" + changes[key], line)
        lines.append(line)
    (path / "input.csv").write_text("\n".join(lines) + "\n")

    rng = np.random.default_rng(seed)
    prior = np.array(phase_prior if phase_prior is not None else data["initial_phase_prior"]["mean"])
    assert np.all(prior > 0) and np.isclose(prior.sum(), 1)
    n0 = int(data["protocol"]["n0"])
    counts = np.floor(n0 * prior).astype(int)
    for idx in np.argsort(-(n0 * prior - counts))[:n0 - counts.sum()]:
        counts[idx] += 1
    phases = np.repeat([1, 2, 3], counts)
    rng.shuffle(phases)
    points = [(22 * (i + .5 * (j % 2)), 22 * math.sqrt(3) / 2 * j)
              for j in range(-16, 17) for i in range(-16, 17)]
    assert 3 <= n0 <= len(points), "Initial population exceeds the prepared packing layout"
    points = sorted(points, key=lambda xy: xy[0]**2 + xy[1]**2)[:n0]
    rng.shuffle(points)
    bounds = {1: (0, g1), 2: (g1, sy), 3: (sy, di)}
    diameter = float(values["alive_CC/diameter/min"][1])
    cells = [str(n0)]
    for (x, y), phase in zip(points, phases):
        age = int(rng.integers(*bounds[int(phase)]))
        cells.append(f"{x:.8f} {y:.8f} 0 {diameter} 1 0 0 0 1 0 0 0 1 {phase} {age}")
    (path / "cells.dat").write_text("\n".join(cells) + "\n")
    dump(path / "initialization.json", dict(seed=int(seed), dose_s=data["activation_duration_s"], initial_agents=n0, chemical_units="uM",
         chemistry=measured, phase_counts=counts.tolist(), phase_prior=prior.tolist(),
         phase_age_intervals_steps={str(k): list(v) for k, v in bounds.items()},
         note="Timed cycle: nominal age/total timing weight maps into sampled cycle; G2 is predivision"))


def extract(path, data=None):
    data = data or experiment()
    with (path / "results/stats.csv").open() as stream:
        records = list(csv.DictReader(stream, skipinitialspace=True))
    times = np.array([float(r["current_time"]) for r in records])
    rows = {round(float(r["current_time"]), 5): r for r in records}
    assert len(records) == 721 and np.allclose(times, np.arange(721) * .1)
    n0 = int(data["protocol"]["n0"])
    assert int(rows[0.]["N_cells"]) == n0
    assert all(int(rows[0.]["N_cells_pheno_1_" + ph]) > 0 for ph in ["G1", "Sy", "G2"])
    assert not list(path.rglob("*.vtu")) and not list(path.rglob("*.pvd"))
    assert not (path / "results/diffusion_grid.dat").exists()
    def count(t, key):
        return int(rows[t][key])
    live = count(24., "N_cells_pheno_1")
    live_cycle_counts = [count(24., "N_cells_pheno_1_G1"), count(24., "N_cells_pheno_1_Sy"),
                    count(24., "N_cells_pheno_1_G2") + count(24., "N_cells_pheno_1_Di")]
    all_count = count(24., "N_cells")
    cycle_counts = [sum(count(24., f"N_cells_pheno_{i}_{phase}") for i in [0,1,2,3])
                    for phase in ["G1","Sy","G2"]]
    cycle_counts[2] += sum(count(24., f"N_cells_pheno_{i}_Di") for i in [0,1,2,3])
    # Reject unrepresented phases instead of silently renormalizing away dead cells.
    assert sum(cycle_counts) == all_count, "All-cell cycle has unrepresented phases"
    cycle = np.array(cycle_counts, float) / all_count if all_count else np.zeros(3)
    fate_counts = np.array([count(48., f"N_cells_pheno_{i}") for i in [1, 2, 3, 0]])
    fate = fate_counts / fate_counts.sum() if fate_counts.sum() else np.zeros(4)
    od_key = "N_cells" if data["protocol"].get("od_proxy") == "total" else "N_cells_pheno_1"
    y = np.r_[cycle, fate, [count(float(h), od_key) / n0 for h in [24, 48, 72]]]
    assert np.all(np.isfinite(y))
    if all_count:
        assert np.isclose(cycle.sum(), 1)
    if fate_counts.sum():
        assert np.isclose(fate.sum(), 1)
    totals = np.array([int(r["N_cells"]) for r in records])
    fate_series=np.array([[int(row[f"N_cells_pheno_{i}"]) for i in [2,3,0]] for row in records])
    nonalive=fate_series.sum(axis=1)
    reached_late=fate_series[:,1:].sum(axis=1)
    necrotic=fate_series[:,2]
    balances=dict(assumption="sequential retained-cell chain; no loss; not measured transition times",
        monotone_balances=bool(np.all(np.diff(nonalive)>=0) and np.all(np.diff(reached_late)>=0) and np.all(np.diff(necrotic)>=0)),
        timepoints={str(h):dict(entered_early=int(nonalive[h*10]),reached_late=int(reached_late[h*10]),
            exited_late=int(necrotic[h*10]),currently_late=int(fate_series[h*10,1])) for h in [24,48,72]})
    return dict(y=y.tolist(), cycle_defined=bool(all_count), fate_defined=bool(fate_counts.sum()),
                fate_balance=balances,
                cycle24_alive_only=(np.array(live_cycle_counts)/live).tolist() if live else None,
                cycle24_all_cells=cycle.tolist(), od_proxy=data["protocol"].get("od_proxy","live"),
                od_live=[count(float(h),"N_cells_pheno_1")/n0 for h in [24,48,72]],
                od_total=[count(float(h),"N_cells")/n0 for h in [24,48,72]],
                counts24=cycle_counts, counts48=fate_counts.tolist(),
                peak_cells=int(totals.max()), final_cells=int(totals[-1]),
                initial_phase_counts=[int(rows[0.]["N_cells_pheno_1_" + p]) for p in ["G1", "Sy", "G2"]])


def target_vectors(data):
    t = data["target"]
    mean = np.r_[t["cycle24"]["mean"], t["fate48"]["mean"],
                 [t[f"od{h}"]["mean"] for h in [24, 48, 72]]]
    sd = np.r_[t["cycle24"]["sd"], t["fate48"]["sd"],
               [t[f"od{h}"]["sd"] for h in [24, 48, 72]]]
    # One-agent fraction resolution floor; assay and simulator SDs stay distinct.
    scale = np.maximum(sd, [1.0/data["protocol"]["n0"]] * 7 + [.05] * 3)
    return mean, sd, scale


def loss_from_results(results, data):
    if any(not r["valid"] for r in results):
        return 1.e6 + 1.e4 * sum(not r["valid"] for r in results)
    y = np.mean([r["y"] for r in results], axis=0)
    mean, _, scale = target_vectors(data)
    z = (y - mean) / scale
    weights = data.get("objective", dict(cycle_weight=1., fate_weight=1., od_weight=1.))
    value = float(weights["cycle_weight"]*np.mean(z[:3]**2) + weights["fate_weight"]*np.mean(z[3:7]**2)
                  + weights["od_weight"]*np.mean(z[7:]**2))
    # Empty alive or fate gates are not valid zero-valued compositions.
    value += 100. * sum(not r["cycle_defined"] or not r["fate_defined"] for r in results)
    return value


class Runner:
    def __init__(self, out, workers=8):
        self.out = Path(out).resolve()
        self.out.mkdir(parents=True, exist_ok=True)
        self.run_lock = (self.out / ".workflow.lock").open("a")
        try:
            fcntl.flock(self.run_lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise RuntimeError("Another workflow already owns this output directory")
        config = configuration()
        self.pool = cf.ThreadPoolExecutor(max_workers=workers)
        self.timeout = config["simulation_timeout_s"]
        self.max_cells = config["population_limit"]
        self.lock = threading.Lock()
        self.pending = {}
        self.engine = self.out / "engine"
        self.engine.mkdir(exist_ok=True)
        for name in ["ABM4bio", "libABM4bio.so"]:
            target = self.engine / name
            executable = Path(os.environ.get("ABM_BIN", str(REPO / "build/ABM4bio"))).resolve()
            source = executable if name == "ABM4bio" else executable.parent / name
            if not source.is_file():
                raise FileNotFoundError(f"Missing {source}; build this checkout or set ABM_BIN to its executable")
            if target.exists():
                assert sha(source) == sha(target), "Engine changed: choose a new output directory"
            else:
                shutil.copy2(source, target)
        self.data = experiment()
        self.signature = dict(engine={p: sha(self.engine / p) for p in ["ABM4bio", "libABM4bio.so"]},
                              data=sha(ROOT / "data/experiment.json"), template=sha(ROOT / "template.csv"),
                              code=sha(__file__), preparation=sha(ROOT / "scripts/prepare.py"),
                              space=sha(ROOT / "parameter_space.json"), config=sha(ROOT / "config.json"),
                              timeout_s=self.timeout, max_cells=self.max_cells)
        self.env = os.environ.copy()
        for key in ["OMP_NUM_THREADS", "OMP_THREAD_LIMIT", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                    "NUMEXPR_NUM_THREADS", "TBB_NUM_THREADS", "BLIS_NUM_THREADS"]:
            self.env[key] = "1"
        self.env["OMP_WAIT_POLICY"] = "PASSIVE"
        libraries = [str(self.engine)]
        bdm_path = self.env.get("BDMSYS")
        if not bdm_path:
            cache = executable.parent / "CMakeCache.txt"
            if cache.is_file():
                for line in cache.read_text().splitlines():
                    if line.startswith("BioDynaMo_DIR:PATH="):
                        bdm_path = str(Path(line.split("=",1)[1]).parents[1])
                        break
        if bdm_path:
            bdm = Path(bdm_path)
            self.env["BDMSYS"] = str(bdm)
            self.env.setdefault("ROOTSYS", str(bdm / "third_party/root"))
            libraries += [str(bdm / "lib"), str(bdm / "third_party/root/lib")]
        self.env["LD_LIBRARY_PATH"] = ":".join(libraries) + ":" + self.env.get("LD_LIBRARY_PATH", "")
        dependencies = subprocess.run(["ldd", str(self.engine / "ABM4bio")],
            env=self.env, text=True, capture_output=True, check=True)
        if "not found" in dependencies.stdout:
            raise RuntimeError("Missing runtime libraries. Source the BioDynaMo environment or set BDMSYS before submission")

    def submit(self, params, seed, chemistry=None, phase_prior=None):
        spec = dict(params=params, seed=int(seed), chemistry=chemistry, phase_prior=phase_prior,
                    signature=self.signature)
        key = hashlib.sha256(json.dumps(spec, sort_keys=True).encode()).hexdigest()[:24]
        with self.lock:
            if key not in self.pending:
                self.pending[key] = self.pool.submit(self.one, key, spec)
            return self.pending[key]

    def evaluate(self, params, seeds=TRAIN_SEEDS, chemistry=None, phase_prior=None):
        futures = [self.submit(params, s, chemistry, phase_prior) for s in seeds]
        return [f.result() for f in futures]

    def one(self, key, spec):
        path = self.out / "runs" / key
        result_file = path / "observables.json"
        if result_file.exists():
            return json.loads(result_file.read_text())
        path.mkdir(parents=True, exist_ok=True)
        write_case(path, spec["params"], spec["seed"], self.data, spec["chemistry"], spec["phase_prior"])
        dump(path / "spec.json", spec)
        started = time.monotonic()
        reason = None
        with (path / "engine.log").open("w") as log:
            proc = subprocess.Popen([str(self.engine / "ABM4bio"), "input.csv", str(spec["seed"])],
                                    cwd=path, env=self.env, stdout=log, stderr=subprocess.STDOUT,
                                    start_new_session=True)
            while proc.poll() is None:
                time.sleep(.25)
                if time.monotonic() - started > self.timeout:
                    reason = "execution_time_limit"
                stats = path / "results/stats.csv"
                if stats.exists():
                    try:
                        with stats.open("rb") as stream:
                            stream.seek(max(0, stats.stat().st_size - 4096))
                            lines = stream.read().decode().splitlines()
                        if len(lines) >= 2 and int(lines[-2].split(",")[2]) > self.max_cells:
                            reason = "population_resource_limit"
                    except (ValueError, IndexError, OSError):
                        pass
                if reason:
                    os.killpg(proc.pid, signal.SIGTERM)
                    try:
                        proc.wait(timeout=5)
                    except subprocess.TimeoutExpired:
                        os.killpg(proc.pid, signal.SIGKILL)
                    break
            rc = proc.wait()
        result = dict(valid=False, reason=reason, exit_code=rc, wall_s=time.monotonic()-started,
                      run=key, seed=spec["seed"])
        if rc == 0 and reason is None:
            try:
                result.update(extract(path, self.data))
                result["valid"] = True
            except (AssertionError, KeyError, ValueError) as exc:
                result["reason"] = "invalid_output: " + str(exc)
        else:
            result["reason"] = reason or "engine_failure"
        dump(result_file, result)
        return result


def status(out, stage, **extra):
    dump(Path(out) / "status.json", dict(stage=stage, updated_local=time.strftime("%Y-%m-%d %H:%M:%S"), **extra))


def sensitivity(runner, factors, trajectories):
    rng = np.random.default_rng(15301)
    k, delta = len(factors), 2/3
    trajectories_data = []
    all_futures = []
    for t in range(trajectories):
        sign = rng.choice([-1, 1], k)
        x = rng.integers(0, 2, k) / 3
        x = np.where(sign > 0, x, x + delta)
        order = rng.permutation(k)
        points = [dict(x=x.tolist(), params=decode(x, factors))]
        for i in order:
            x = x.copy()
            x[i] += sign[i] * delta
            points.append(dict(x=x.tolist(), params=decode(x, factors)))
        trajectories_data.append(dict(order=order.tolist(), signs=sign.tolist(), points=points))
        for point in points:
            fs = [runner.submit(point["params"], seed) for seed in TRAIN_SEEDS]
            all_futures.extend(fs)
            point["futures"] = fs
    for done, future in enumerate(cf.as_completed(set(all_futures)), 1):
        future.result()
        if done % 12 == 0:
            status(runner.out, "sensitivity", completed_unique_runs=done, unique_runs=len(set(all_futures)))
            print(f"Morris simulations {done}/{len(set(all_futures))}", flush=True)
    effects = [[] for _ in factors]
    attempted = np.zeros(k, int)
    invalid_points = 0
    _, _, scales = target_vectors(runner.data)
    design = []
    for t, trajectory in enumerate(trajectories_data):
        points = trajectory["points"]
        for point in points:
            rs = [f.result() for f in point.pop("futures")]
            point["run_keys"] = [r["run"] for r in rs]
            point["valid"] = all(r["valid"] for r in rs)
            point["cycle_defined"] = point["valid"] and all(r["cycle_defined"] for r in rs)
            point["fate_defined"] = point["valid"] and all(r["fate_defined"] for r in rs)
            point["mean_y"] = np.mean([r["y"] for r in rs], axis=0).tolist() if point["valid"] else None
            point["loss"] = loss_from_results(rs, runner.data)
            invalid_points += not point["valid"]
        for j, i in enumerate(trajectory["order"]):
            a, b = points[j:j+2]
            attempted[i] += 1
            if a["valid"] and b["valid"]:
                ee = (np.array(b["mean_y"]) - a["mean_y"]) / (trajectory["signs"][i] * delta) / scales
                if not (a["cycle_defined"] and b["cycle_defined"]):
                    ee[:3] = np.nan
                if not (a["fate_defined"] and b["fate_defined"]):
                    ee[3:7] = np.nan
                effects[i].append(ee)
        design.append(dict(trajectory=t, **trajectory))
    dump(runner.out / "morris_design_results.json", design)
    def mean_abs(ee):
        return np.array([float(np.mean(np.abs(ee[:,j][np.isfinite(ee[:,j])])))
                         if np.any(np.isfinite(ee[:,j])) else 0. for j in range(10)])
    mu = np.array([mean_abs(np.array(e)) if e else np.zeros(10) for e in effects])
    peak = mu.max(axis=0)
    parameters = []
    for i, f in enumerate(factors):
        ee = np.array(effects[i])
        counts = np.isfinite(ee).sum(axis=0) if len(ee) else np.zeros(10, int)
        incomplete = bool(np.any(counts < max(4, math.ceil(.7 * trajectories))))
        safeguard = bool(f.get("retain_for_calibration", False))
        free = bool(safeguard or incomplete or np.any((mu[i] >= .05 * peak) & (mu[i] >= .05)))
        low, high = np.zeros(10), np.zeros(10)
        if len(ee):
            boot = np.array([mean_abs(ee[rng.integers(0, len(ee), len(ee))]) for _ in range(300)])
            low, high = np.quantile(boot, [.025, .975], axis=0)
        parameters.append(dict(**f, free=free, fixed_value=f["base"],
                               score=float(mu[i].max()), mu_star=mu[i].tolist(),
                               sigma=[float(np.std(ee[:,j][np.isfinite(ee[:,j])], ddof=1))
                                      if counts[j] > 1 else None for j in range(10)] if len(ee) else None,
                               mu_star_low=low.tolist(), mu_star_high=high.tolist(),
                               valid_effects=len(ee), attempted_effects=int(attempted[i]),
                               valid_effects_per_endpoint=counts.tolist(),
                               decision="retain: fate-pathway safeguard after initial fit residuals" if safeguard else
                               "retain: insufficient uncensored effects" if incomplete else
                               ("retain: sensitive on at least one endpoint" if free else "fix: low sensitivity on all endpoints")))
    result = dict(method="Morris randomized OAT, four levels, delta=2/3; log-space for log factors",
                  trajectories=trajectories, seeds=TRAIN_SEEDS, labels=LABELS,
                  parameters=sorted(parameters, key=lambda p: -p["score"]),
                  invalid_points=int(invalid_points), total_points=trajectories*(k+1),
                  rule="retain sensitive or poorly screened factors; always retain six transition probabilities after first-run fate mismatch",
                  note="Censored edges excluded; undefined empty-gate compositions excluded per endpoint and counted")
    dump(runner.out / "sensitivity.json", result)
    dump(runner.out / "fix_free.json", dict(parameters=parameters))
    return [f for f in factors if next(p for p in parameters if p["name"] == f["name"])["free"]]


def fit(runner, name, free, base, trials, jobs=1, data=None, seeds=TRAIN_SEEDS, warm_start=None):
    if jobs not in {1, 2, 4}:
        raise ValueError("Use 1, 2 or 4 concurrent trials per condition")
    data = data or runner.data
    db = runner.out / f"{name}.sqlite3"
    sampler_seed = 15302 + int(hashlib.sha256(name.encode()).hexdigest()[:6],16)
    # One study process per case; bounded trial threads share the simulation pool.
    with sqlite3.connect(db, timeout=60) as connection:
        connection.execute("PRAGMA journal_mode=WAL")
    storage = optuna.storages.RDBStorage(
        url=f"sqlite:///{db}", engine_kwargs={"connect_args": {"timeout": 60}})
    study = optuna.create_study(study_name=name, storage=storage, load_if_exists=True,
                               sampler=optuna.samplers.TPESampler(seed=sampler_seed, multivariate=True, constant_liar=jobs > 1,
                                   n_startup_trials=60 if name=="calibration" else 20), direction="minimize")
    if not study.trials:
        study.enqueue_trial({f["name"]: (warm_start or base)[f["name"]] for f in free})
        # Previous cancer_CAP fits provide starting locations, never old objective values.
        previous = configuration().get("previous_run_root")
        previous = (REPO.parent/previous/('egi1_'+runner.data.get('condition','15s'))/'calibration_best.json') if previous else None
        if previous and previous.with_name("restart_candidate.json").exists():
            previous=previous.with_name("restart_candidate.json")
        if name == "calibration" and previous and previous.exists():
            old=json.loads(previous.read_text())
            starts=[old["params"]]+[v["params"] for v in old.get("near_best",[])[:8]]
            for start in starts:
                # Older fits may omit newly added factors (e.g. basal spontaneous rates).
                study.enqueue_trial({f["name"]: start.get(f["name"], base[f["name"]]) for f in free},
                                    skip_if_exists=True)
            # Small diagnostic alternatives around the previous CAP fit. Only
            # SA-retained factors change; all candidates are re-evaluated.
            seed_params={**base, **old["params"]}
            for label, stages, multiplier in [("more_entry",["alive"],5.),
                    ("more_early_to_late",["early"],5.),
                    ("more_entry_and_progression",["alive","early"],5.),
                    ("slower_late_exit",["late"],.2),
                    ("less_entry",["alive"],.2)]:
                candidate={f["name"]:seed_params[f["name"]] for f in free}
                for f in free:
                    key=f["name"]
                    if any(key.startswith(stage+"_") for stage in stages):
                        if key.endswith("_probability"):
                            candidate[key]=float(np.clip(candidate[key]*multiplier,f["low"],f["high"]))
                        elif multiplier>1 and key.endswith("_open_steps"):
                            candidate[key]=int(np.clip(candidate[key]//2,f["low"],f["high"]))
                study.enqueue_trial(candidate,user_attrs={"starting_candidate":label},skip_if_exists=True)
        if name.startswith("bootstrap") and (runner.out/"calibration_best.json").exists():
            for near in json.loads((runner.out/"calibration_best.json").read_text())["near_best"]:
                study.enqueue_trial({f["name"]: near["params"].get(f["name"], base[f["name"]]) for f in free},
                                    skip_if_exists=True)
    def parameters_for(trial):
        params = base.copy()
        for f in free:
            if f["kind"] == "int":
                value = trial.suggest_int(f["name"], f["low"], f["high"])
            else:
                value = trial.suggest_float(f["name"], f["low"], f["high"], log=f["kind"] == "log")
            params[f["name"]] = value
        return params

    def record_result(trial, rs):
        trial.set_user_attr("runs", [r["run"] for r in rs])
        trial.set_user_attr("valid_runs", sum(r["valid"] for r in rs))
        if all(r["valid"] for r in rs):
            trial.set_user_attr("mean_y", np.mean([r["y"] for r in rs], axis=0).tolist())
        return loss_from_results(rs, data)
    if name == "calibration" and not study.trials[0].state.is_finished():
        design_path = runner.out / "morris_design_results.json"
        if design_path.exists():
            points = [p for t in json.loads(design_path.read_text()) for p in t["points"] if p["valid"]]
            for point in sorted(points, key=lambda p: p["loss"])[:12]:
                # Only retain free-factor values; screened factors stay fixed.
                study.enqueue_trial({f["name"]: point["params"][f["name"]] for f in free})
    complete_count = sum(t.state == optuna.trial.TrialState.COMPLETE for t in study.trials)
    callback_lock = threading.Lock()
    def progress(study, trial):
        with callback_lock:
            status(runner.out, name, completed_trials=sum(t.state == optuna.trial.TrialState.COMPLETE for t in study.trials),
                   requested_trials=trials, best_loss=study.best_value)
    # Only this coordinator asks/tells or writes trial attributes. Parallel
    # Optuna workers can race when claiming queued trials on SQLite; parallelize
    # the engine evaluations instead, keeping every study mutation serialized.
    remaining = max(0, trials-complete_count)
    with cf.ThreadPoolExecutor(max_workers=jobs) as evaluations:
        pending_trials = {}
        submitted = 0
        while submitted < remaining or pending_trials:
            while submitted < remaining and len(pending_trials) < jobs:
                trial = study.ask()
                params = parameters_for(trial)
                pending_trials[evaluations.submit(runner.evaluate, params, seeds)] = trial
                submitted += 1
            done, _ = cf.wait(pending_trials, return_when=cf.FIRST_COMPLETED)
            for future in done:
                trial = pending_trials.pop(future)
                try:
                    value = record_result(trial, future.result())
                except Exception:
                    study.tell(trial, state=optuna.trial.TrialState.FAIL)
                    raise
                study.tell(trial, value)
                progress(study, trial)
    valid = sorted([t for t in study.trials if t.state == optuna.trial.TrialState.COMPLETE and t.value < 1.e6],
                   key=lambda t: t.value)
    if not valid:
        raise RuntimeError("No valid calibration trial; inspect simulation resource/failure records")
    best = {**base, **valid[0].params}
    near, seen = [], set()
    for t in valid:
        key=json.dumps(t.params,sort_keys=True)
        if t.value <= valid[0].value + .5 and key not in seen and len(near)<32:
            near.append(dict(trial=t.number,loss=t.value,params={**base,**t.params}));seen.add(key)
    result = dict(params=best, loss=valid[0].value, trial=valid[0].number,
                  completed_trials=len([t for t in study.trials if t.state.is_finished()]),
                  near_best=near, near_best_note="distinct sets with loss <=best+0.5, max32; not posterior samples")
    dump(runner.out / f"{name}_best.json", result)
    if name == "calibration":
        write_case(runner.out / "best_case", best, TRAIN_SEEDS[0], runner.data)
        decisions=json.loads((runner.out/"fix_free.json").read_text())["parameters"] if (runner.out/"fix_free.json").exists() else []
        if decisions:
            with (runner.out/"parameter_decisions.csv").open("w",newline="") as stream:
                writer=csv.DictWriter(stream,fieldnames=["parameter","free","value","lower","upper","decision"])
                writer.writeheader()
                for p in decisions:
                    writer.writerow(dict(parameter=p["name"],free=p["free"],value=best[p["name"]],
                                         lower=p["low"],upper=p["high"],decision=p["decision"]))
    return result


def summarize(values):
    if not values:
        return dict(n=0)
    a = np.array(values, float)
    return dict(n=len(a), mean=a.mean(axis=0).tolist(),
                sd=a.std(axis=0, ddof=1).tolist() if len(a) > 1 else [0.] * 10,
                q025=np.quantile(a, .025, axis=0).tolist(), q975=np.quantile(a, .975, axis=0).tolist())


def validate(runner, best):
    rs = runner.evaluate(best["params"], VALIDATION_SEEDS)
    if not all(r["valid"] for r in rs):
        raise RuntimeError("Independent validation has failed simulations")
    mean, sd, scale = target_vectors(runner.data)
    summary = summarize([r["y"] for r in rs])
    z = (np.array(summary["mean"]) - mean) / scale
    selected = list(range(10)) if runner.data.get("objective",{}).get("fate_weight",1.) else [0,1,2,7,8,9]
    groups = {"cycle":float(np.sqrt(np.mean(z[:3]**2))), "OD":float(np.sqrt(np.mean(z[7:]**2)))}
    if 3 in selected: groups["fate"] = float(np.sqrt(np.mean(z[3:7]**2)))
    result = dict(summary=summary, seeds=VALIDATION_SEEDS, runs=[r["run"] for r in rs],
                  target=mean.tolist(), assay_sd=sd.tolist(), standardized_residual=z.tolist(),
                  loss=loss_from_results(rs, runner.data), labels=LABELS,
                  acceptable=bool(max(groups.values()) <= 1.5 and np.max(np.abs(z[selected])) <= 2 and all(r["cycle_defined"] for r in rs)),
                  group_rms_z=groups, fitted_observable_indices=selected,
                  criterion="each fitted endpoint |z|<=2 and each group RMS z<=1.5; descriptive, not scientific validation",
                  note="new simulation seeds against fitted targets, not withheld experimental validation",
                  cycle_alive_only_mean=np.mean([r["cycle24_alive_only"] for r in rs if r["cycle24_alive_only"] is not None],axis=0).tolist()
                      if any(r["cycle24_alive_only"] is not None for r in rs) else None)
    dump(runner.out / "validation.json", result)
    with (runner.out/"validation.csv").open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=["endpoint","fitted","model_mean","assay_mean","assay_sd","seed_sd","residual_z"])
        writer.writeheader()
        for i,label in enumerate(LABELS):
            writer.writerow(dict(endpoint=label,fitted=i in selected,model_mean=summary["mean"][i],
                assay_mean=mean[i],assay_sd=sd[i],seed_sd=summary["sd"][i],residual_z=z[i]))
    return result


def uncertainty(runner, best, free, base, draws, bootstrap, bootstrap_trials, jobs):
    rng = np.random.default_rng(15303)
    params = best["params"]
    layers = {}
    manifests = []
    aleatoric = runner.evaluate(params, list(range(3101, 3101+configuration()["aleatoric_seeds"])))
    layers["aleatoric"] = summarize([r["y"] for r in aleatoric if r["valid"]])
    layers["aleatoric"]["failed_runs"] = sum(not r["valid"] for r in aleatoric)
    for label in ["cap_near_best", "chemistry_input", "phase_input", "combined_seed_means"]:
        layers[label] = []
    prior = np.array(runner.data["initial_phase_prior"]["mean"])
    sd = np.array(runner.data["initial_phase_prior"]["sd"])
    concentration = float(np.median(prior*(1-prior)/(sd*sd)-1))
    pending = []
    for i in range(draws):
        near = best["near_best"][i % len(best["near_best"])]
        chem = {}
        for s in ["H2O2", "NO2"]:
            mean, sdev = (runner.data["chemistry"][s][k] for k in ["mean_uM", "sd_uM"])
            draw = rng.normal(mean, sdev)
            while draw < 0:
                draw = rng.normal(mean, sdev)
            chem[s] = float(draw)
        phase = rng.dirichlet(prior * concentration).tolist()
        manifest = dict(draw=i, chemistry_uM=chem, initial_phase=phase, near_best_trial=near["trial"])
        manifests.append(manifest)
        for label, p, c, ph in [("cap_near_best", near["params"], None, None),
                                ("chemistry_input", params, chem, None),
                                ("phase_input", params, None, phase),
                                ("combined_seed_means", near["params"], chem, phase)]:
            if label == "cap_near_best" and i >= len(best["near_best"]):
                continue
            pending.append((label, i, [runner.submit(p, s, c, ph) for s in [4101,4102,4103]]))
    failures = {key: 0 for key in layers if key != "aleatoric"}
    for label, i, futures in pending:
        rs = [f.result() for f in futures]
        if all(r["valid"] for r in rs):
            layers[label].append(np.mean([r["y"] for r in rs], axis=0).tolist())
        else:
            failures[label] += 1
        manifests[i].setdefault("run_keys", {})[label] = [r["run"] for r in rs]
    for label in list(failures):
        values = layers[label]
        layers[label] = summarize(values) if values else dict(n=0)
        layers[label]["failed_draws"] = failures[label]
    dump(runner.out / "uq_draw_manifest.json", manifests)
    dump(runner.out / "uq_partial.json", layers)
    boot_values, boot_params, boot_losses = [], [], []
    for i in range(bootstrap):
        synthetic = json.loads(json.dumps(runner.data))
        for key in ["cycle24", "fate48"]:
            target = synthetic["target"][key]
            reps=np.array(target["replicates"])
            target["mean"] = reps[rng.integers(0,len(reps),len(reps))].mean(axis=0).tolist()
        baseline_reps = np.array(synthetic["baseline_od"]["raw_replicates"])
        baseline = float(rng.choice(baseline_reps,len(baseline_reps),replace=True).mean())
        for h in [24,48,72]:
            t = synthetic["target"][f"od{h}"]
            t["mean"] = float(rng.choice(t["raw_replicates"],t["n"],replace=True).mean()/baseline)
        dump(runner.out / f"bootstrap_targets_{i}.json", synthetic["target"])
        status(runner.out, "uq_bootstrap", refit=i+1, refits=bootstrap)
        refit = fit(runner, f"bootstrap_{i}", free, base, bootstrap_trials, jobs, synthetic, warm_start=params)
        boot_params.append(json.dumps(refit["params"],sort_keys=True));boot_losses.append(refit["loss"])
        rs = runner.evaluate(refit["params"], [5101,5102,5103])
        if all(r["valid"] for r in rs):
            boot_values.append(np.mean([r["y"] for r in rs], axis=0).tolist())
    if boot_values:
        layers["replicate_bootstrap_seed_means"] = summarize(boot_values)
        layers["replicate_bootstrap_seed_means"].update(unique_parameter_sets=len(set(boot_params)),
            attempted_refits=bootstrap, failed_refits=bootstrap-len(boot_values),refit_losses=boot_losses)
    layers["cap_near_best"]["unique_parameter_sets"] = len(best["near_best"])
    layers["cap_near_best"]["parameter_uncertainty_supported"] = len(best["near_best"])>1
    result = dict(layers=layers, labels=LABELS, phase_dirichlet_concentration=concentration,
                  assay_sd=target_vectors(runner.data)[1].tolist(),
                  assumptions=["Chemistry draws independently truncated Normal(mean, measured SD); not SEM",
                               "Phase Dirichlet from untreated 24h prior, not measured t0",
                               "Near-best uses distinct sets only; one set cannot quantify parameter uncertainty",
                               "Bootstrap resamples included replicate vectors; shared baseline OD resampled once per refit; time groups independent",
                               "Three flow/four OD replicates limit nonparametric bootstrap information; ranges remain exploratory",
                               "Cycle gate assumed all cells; alive-only diagnostics and separate OD observation scenarios represent unresolved mapping",
                               "Input and parameter layers summarize common-seed means; seed variability separate",
                               "No previous G0 fit or G0 uncertainty used; all fitted parameters belong to cancer_CAP"],
                  interval_note="empirical exploratory ranges; no calibrated 95% coverage claim")
    dump(runner.out / "uq.json", result)


def main():
    global ACTIVE_OUT
    config = configuration()
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=["prepare", "sa", "calibrate", "uq", "all"])
    parser.add_argument("--out", type=Path, default=default_output())
    parser.add_argument("--workers", type=int, default=config["workers"])
    parser.add_argument("--trajectories", type=int, default=config["morris_trajectories"])
    parser.add_argument("--trials", type=int, default=config["calibration_trials"])
    parser.add_argument("--optuna-jobs", type=int, choices=[1, 2, 4], default=config.get("optuna_jobs", 1))
    parser.add_argument("--uq-draws", type=int, default=config["uq_draws"])
    parser.add_argument("--bootstrap-refits", type=int, default=config["bootstrap_refits"])
    parser.add_argument("--bootstrap-trials", type=int, default=config["bootstrap_trials"])
    args = parser.parse_args()
    if args.stage == "prepare":
        data = prepare_data()
        factors = parameter_space(data)
        write_case(ROOT / "case", base_parameters(factors), 1101, data)
        print(f"Prepared 15 s EGI1: N0={data['protocol']['n0']}, 0.1 h x 720, uM, ordered phenotype behavior")
        return
    runner = Runner(args.out, args.workers)
    ACTIVE_OUT = runner.out
    dump(runner.out / "experiment.json", runner.data)
    factors = parameter_space(runner.data)
    base = base_parameters(factors)
    manifest = dict(protocol=runner.data["protocol"], signature=runner.signature,
                    factors=factors, base=base, training_seeds=TRAIN_SEEDS,
                    validation_seeds=VALIDATION_SEEDS,
                    budgets={k: str(v) if isinstance(v, Path) else v for k,v in vars(args).items()},
                    limitations=["Timed cycle: predivision G2/M; apoptotic phase labels remain an observation proxy",
                                 "Positive chemical thresholds are binary gates, not continuous dose-response",
                                 "Initial phase prior from untreated assay; all-cell cycle gate assumed, not confirmed",
                                 "Crystal violet OD represented by total retained-cell count; biomass not explicitly modelled",
                                 "Censored high-population/long simulations explicitly recorded, not simulated zeros"],
                    no_G0_transfer=True)
    existing = runner.out / "manifest.json"
    if existing.exists():
        old = json.loads(existing.read_text())
        assert old["signature"] == manifest["signature"], "Workflow changed: choose a new output directory"
    dump(existing, manifest)
    snapshot = runner.out / "source_snapshot"
    snapshot.mkdir(exist_ok=True)
    for p in [Path(__file__), ROOT / "scripts/report.py", ROOT / "scripts/prepare.py", ROOT / "scripts/batch.sh",
              ROOT / "config.json", ROOT / "parameter_space.json", ROOT / "template.csv",
              REPO / "src/biological_cell.h", REPO / "src/biological_cell-inline.h",
              REPO / "src/biology4biologicalcell-inline.h", REPO / "src/ABM4bio.h"]:
        shutil.copy2(p, snapshot / p.name)
    status(runner.out, args.stage, trajectories=args.trajectories, factors=len(factors))
    if (runner.out / "fix_free.json").exists():
        decisions = json.loads((runner.out / "fix_free.json").read_text())["parameters"]
        free = [f for f in factors if next(p for p in decisions if p["name"] == f["name"])["free"]]
    elif args.stage in {"all", "sa"}:
        status(runner.out, "sensitivity", trajectories=args.trajectories, factors=len(factors))
        free = sensitivity(runner, factors, args.trajectories)
    else:
        raise RuntimeError("Run the sa stage first with this same output directory")
    subprocess.run([sys.executable, str(ROOT / "scripts/report.py"), str(runner.out)], check=True)
    if args.stage == "sa":
        status(runner.out, "sa_complete", free_factors=[f["name"] for f in free])
        runner.pool.shutdown(wait=True)
        return
    status(runner.out, "calibration", free_factors=[f["name"] for f in free], trials=args.trials)
    if args.stage == "uq":
        best = json.loads((runner.out / "calibration_best.json").read_text())
    else:
        best = fit(runner, "calibration", free, base, args.trials, args.optuna_jobs)
    status(runner.out, "independent_validation")
    validation = validate(runner, best)
    if args.stage == "calibrate":
        status(runner.out, "calibration_complete", calibration_acceptable=validation["acceptable"])
        subprocess.run([sys.executable, str(ROOT / "scripts/report.py"), str(runner.out)], check=True)
        runner.pool.shutdown(wait=True)
        return
    status(runner.out, "uncertainty_quantification", calibration_acceptable=validation["acceptable"])
    uncertainty(runner, best, free, base, args.uq_draws, args.bootstrap_refits, args.bootstrap_trials, args.optuna_jobs)
    status(runner.out, "complete", calibration_acceptable=validation["acceptable"],
           note="Inspect residuals, Morris coverage and UQ assumptions before accepting fit")
    subprocess.run([sys.executable, str(ROOT / "scripts/report.py"), str(runner.out)], check=True)
    runner.pool.shutdown(wait=True)


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        if ACTIVE_OUT is not None:
            status(ACTIVE_OUT, "failed", error=type(exc).__name__ + ": " + str(exc))
        raise
