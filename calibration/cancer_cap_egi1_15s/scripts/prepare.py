#!/usr/bin/env python3
"""Reconcile EGI1 targets from raw replicates; never overwrite the source workbook."""
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
import openpyxl

ROOT = Path(__file__).resolve().parents[1]
DOSES = [0, 15, 60, 240]
LABELS = {0: "Untreated control", 15: "15 s CAP", 60: "1 min CAP", 240: "4 min CAP"}


def build_experiment(dose=15, od_proxy="total"):
    assert dose in DOSES and od_proxy in {"live", "total"}
    source = ROOT / "data/source"
    workbook = source / "CCA_PDAC_100_Agent_Integrated_Flow_OD.xlsx"
    chemical_file = source / "chemistry_summary.csv"
    config = json.loads((ROOT / "config.json").read_text())
    ws = openpyxl.load_workbook(workbook, data_only=True).active

    def composition(row, starts, labels, width):
        raw = [[ws.cell(row, c+i).value for c in starts] for i in range(width)]
        included, excluded, coordinates = [], [], []
        for i, values in enumerate(raw):
            cells = [ws.cell(row,c+i).coordinate for c in starts]
            if any(isinstance(v,str) and "*" in v for v in values):
                excluded.append(dict(replicate=i+1, cells=cells, values=values,
                                     reason="starred: excluded by experimentalist"))
                continue
            assert all(isinstance(v,(float,int)) for v in values), (row,values)
            included.append(values); coordinates.append(cells)
        a = np.array(included,float)
        fractions = a/a.sum(axis=1,keepdims=True)
        return dict(mean=fractions.mean(axis=0).tolist(), sd=fractions.std(axis=0,ddof=1).tolist(),
                    n=len(a), labels=labels, replicates=fractions.tolist(), raw_replicates_percent=included,
                    raw_percent=a.mean(axis=0).tolist(), raw_sd_pp=a.std(axis=0,ddof=1).tolist(),
                    included_cells=coordinates, excluded=excluded, row=row,
                    normalization="each included replicate closed to one before mean and sample SD")

    index = DOSES.index(dose)
    target = dict(cycle24=composition(465+index,[2,10,6],["G0/G1","S","G2/M"],3),
                  fate48=composition(503+index,[2,6,10,14],["alive","early","late","necrotic"],4))
    baseline_values = [float(ws.cell(35,c).value) for c in range(2,6)]
    baseline = float(np.mean(baseline_values))
    first_row, first_column = {0:(35,2),15:(41,2),60:(53,2),240:(47,10)}[dose]
    for offset,hour in enumerate([24,48,72],1):
        row = first_row+offset
        cells = [ws.cell(row,c) for c in range(first_column,first_column+4)]
        included = [float(c.value) for c in cells if not (isinstance(c.value,str) and "*" in c.value)]
        a = np.array(included)
        target[f"od{hour}"] = dict(mean=float(a.mean()/baseline), sd=float(a.std(ddof=1)/baseline),
            n=len(a), raw_replicates=included, raw_mean=float(a.mean()), raw_sd=float(a.std(ddof=1)),
            replicates=(a/baseline).tolist(), included_cells=[c.coordinate for c in cells if isinstance(c.value,(int,float))],
            excluded=[dict(cell=c.coordinate,value=c.value) for c in cells if isinstance(c.value,str) and "*" in c.value],
            row=row, normalization="ratio of means; sample SD conditional on common baseline mean")
    chemistry = {}
    with chemical_file.open() as stream:
        for row in csv.DictReader(stream):
            if int(row["activation_duration_s"]) == dose:
                chemistry[row["species"]] = {key:float(row[key]) for key in ["mean_uM","sd_uM","n"]}
    assert set(chemistry) == {"H2O2","NO2"}
    return dict(cell_line="EGI1", activation_duration_s=dose,
        condition={0:"control",15:"15s",60:"60s",240:"240s"}[dose], label=LABELS[dose],
        revision="marion_replicates_timed_cycle", target=target, chemistry=chemistry,
        baseline_od=dict(mean=baseline,sd=float(np.std(baseline_values,ddof=1)),n=4,
                         raw_replicates=baseline_values,cells=["B35","C35","D35","E35"]),
        initial_phase_prior=composition(465,[2,10,6],["G0/G1","S","G2/M"],3),
        objective=dict(cycle_weight=1.,fate_weight=1.,od_weight=1.),
        provenance=dict(workbook="source/"+workbook.name,sheet=ws.title,
            sha256=hashlib.sha256(workbook.read_bytes()).hexdigest(),
            chemistry_file="source/"+chemical_file.name,
            chemistry_sha256=hashlib.sha256(chemical_file.read_bytes()).hexdigest(),
            experimentalist_clarification="2026-11-20: recalculate raw replicates; exclude stars; cycle likely includes dead cells, gate uncertain",
            cycle_gate="all retained phenotypes assumed; alive-only diagnostic also exported",
            phase_limitation="CAP fate transitions preserve and freeze the last cycling phase; not a DNA-fragmentation model; G2/M is predivision; timed cycle",
            control_fate="basal spontaneous alive→early→late→necrotic rates fitted; chemical gates inactive at untreated residuals" if dose==0 else None,
            od="crystal violet confirmed by experimentalist; total retained count used as a simple equal-contribution proxy; no biomass model",
            chemistry_assumption="medium activation measurements used as post-CAP residuals"),
        protocol=dict(t0="immediately after CAP jet removal",dt_h=.1,steps=720,statistics_interval=1,
            n0=int(config["initial_agents"]),chemical_units="uM",cycle_denominator="all four phenotypes",
            fate_denominator="all four phenotypes",od_proxy=od_proxy,phase_policy="preserve_at_apoptosis_entry",cycle_model="timed_cycle"))


def export_reconciled():
    """Write auditable derived data, with raw source unchanged and assumptions visible."""
    destination = ROOT/"data/reconciled"
    destination.mkdir(exist_ok=True)
    records,replicates = [],[]
    for dose in DOSES:
        data=build_experiment(dose)
        (destination/f"egi1_{dose}s.json").write_text(json.dumps(data,indent=2)+"\n")
        for key,t in data["target"].items():
            labels=t.get("labels",["OD_ratio"])
            for j,label in enumerate(labels):
                records.append(dict(dose_s=dose,endpoint=key,category=label,n=t["n"],
                    mean=t["mean"][j] if isinstance(t["mean"],list) else t["mean"],
                    sample_sd=t["sd"][j] if isinstance(t["sd"],list) else t["sd"],
                    source_row=t["row"],denominator="all-cell cycle assumption" if key=="cycle24" else "all cells" if key=="fate48" else "baseline OD mean"))
            for i,raw in enumerate(t.get("raw_replicates_percent",t.get("raw_replicates",[]))):
                replicates.append(dict(dose_s=dose,endpoint=key,included=True,values=json.dumps(raw),
                                       source=json.dumps(t["included_cells"][i])))
            for excluded in t["excluded"]:
                replicates.append(dict(dose_s=dose,endpoint=key,included=False,values=json.dumps(excluded),source="starred"))
    for name,rows in [("targets",records),("replicate_audit",replicates)]:
        with (destination/(name+".csv")).open("w",newline="") as stream:
            writer=csv.DictWriter(stream,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
    book=openpyxl.Workbook();notes=book.active;notes.title="Read me"
    for line in ["EGI1 reconciled targets, 20 November 2026; original workbook unchanged.",
                 "Stars excluded as confirmed by Marion. Sample SD (ddof=1), not SEM.",
                 "Cycle: likely all-cell gate, still unconfirmed. No multiplication by alive fraction.",
                 "Flow vectors normalized per replicate; no invented joint fate-by-cycle distribution.",
                 "OD: crystal violet; ratio of recomputed means; SD conditional on fixed baseline.",
                 "OD uses total retained-cell count as a simple proxy, not measured biomass.",
                 "Bootstrap resamples entire flow vectors and independent OD time groups, with shared baseline."]:
        notes.append([line])
    for name,rows in [("Targets",records),("Replicate audit",replicates)]:
        sheet=book.create_sheet(name);sheet.append(list(rows[0]))
        for row in rows:sheet.append(list(row.values()))
        sheet.freeze_panes="A2";sheet.auto_filter.ref=sheet.dimensions
        for column in sheet.columns:sheet.column_dimensions[column[0].column_letter].width=22
    notes.column_dimensions["A"].width=120
    book.save(destination/"EGI1_reconciled_targets.xlsx")
