#!/usr/bin/env python3
"""Captioned, automatically refreshed PDF of experimental and simulation plots."""
import argparse
import csv
import fcntl
import json
from pathlib import Path
import sqlite3
import textwrap
from zoneinfo import ZoneInfo
from datetime import datetime

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

import run as core
from run_conditions import build_data

LABELS={0:"Untreated control",15:"15 s CAP",60:"1 min CAP",240:"4 min CAP"}
DIRS={0:"hucct1_control",15:"hucct1_15s",60:"hucct1_60s",240:"hucct1_240s"}
COLORS={0:"#546575",15:"#2d78a2",60:"#d18b28",240:"#a44965"}


def read_json(path,default=None):
    return json.loads(path.read_text()) if path.exists() else default


def data_for(dose,out):
    return read_json(out/"experiment.json") or (core.experiment() if dose==15 else build_data({0:"control",60:"60s",240:"240s"}[dose]))


def saved_fit(out):
    validation=read_json(out/"validation.json")
    if validation:
        gate="criterion met" if validation.get("acceptable") else "needs improvement"
        if "criterion" not in validation:
            gate="legacy pilot rule only; see residuals"
        n=len(validation.get("seeds",validation.get("runs",[])))
        return validation,f"{n} simulation seeds on the fitted targets  |  {gate}"
    database=out/"calibration.sqlite3"
    if not database.exists():
        return None,"Not available"
    try:
        conn=sqlite3.connect("file:"+str(database)+"?mode=ro",uri=True,timeout=2)
        row=conn.execute("select t.trial_id,t.number,v.value from trials t join trial_values v on t.trial_id=v.trial_id where t.state='COMPLETE' and v.value<1000000 order by v.value limit 1").fetchone()
        if not row:
            conn.close();return None,"Not available"
        attrs=dict(conn.execute("select key,value_json from trial_user_attributes where trial_id=?",(row[0],)).fetchall())
        conn.close()
        runs=json.loads(attrs.get("runs","[]"))
        results=[read_json(out/"runs"/key/"observables.json") for key in runs]
        results=[r for r in results if r and r["valid"]]
        if not results:
            return None,"Not available"
        values=np.array([r["y"] for r in results])
        return dict(summary=dict(mean=values.mean(axis=0).tolist(),sd=values.std(axis=0,ddof=1).tolist()),
                    runs=runs,loss=row[2],trial=row[1]),f"PROVISIONAL: best training trial {row[1]}, three fitted seeds"
    except (sqlite3.Error,ValueError):
        return None,"Not available"


def figure(title,subtitle=""):
    fig=plt.figure(figsize=(8.27,11.69),facecolor="white")
    fig.text(.09,.95,title,fontsize=17,weight="bold",color="#223546")
    if subtitle:
        fig.text(.09,.914,subtitle,fontsize=9,color="#52616c")
    return fig


def save(pdf,fig,caption,page,generated):
    wrapped=textwrap.fill(caption,width=104)
    fig.text(.09,.18,wrapped,fontsize=10,va="top",linespacing=1.45,color="#283946")
    fig.text(.09,.045,"HuCCT1 | mechanism 12 | N0=250 | dt=0.1 h | 72 h",fontsize=8,color="#6c7880")
    fig.text(.91,.045,f"{generated}  •  {page}",ha="right",fontsize=7,color="#6c7880")
    pdf.savefig(fig)
    plt.close(fig)


def plot_curves(out,keys):
    values=[];times=None
    for key in keys:
        path=out/"runs"/key/"results/stats.csv"
        if not path.exists():continue
        with path.open() as stream:rows=list(csv.DictReader(stream,skipinitialspace=True))
        times=np.array([float(r["current_time"]) for r in rows])
        values.append(rows)
    return times,values


def timing_hours(params):
    """Convert cycle weights to true phase hours that sum to the division timer T."""
    T=float(params["doubling_time_h"])
    g1=float(params["g1_steps"]);s=float(params["s_interval_steps"]);g2=float(params["postdivision_interval_steps"])
    tot=g1+s+g2
    return dict(T=T,G1=T*g1/tot,S=T*s/tot,G2M=T*g2/tot)


def add_comparison_pages(pdf,output_root,page,generated):
    """Cross-case overview pages: Morris SA, Sobol SA, calibrated parameters, UQ."""
    doses=list(LABELS)
    # --- Morris SA comparison ---
    sa_maps=[]
    for dose in doses:
        sa=read_json(output_root/DIRS[dose]/"sensitivity.json")
        sa_maps.append({p["name"]:p["score"] for p in sa["parameters"]} if sa else None)
    if any(sa_maps):
        names=sorted({n for m in sa_maps if m for n in m},
                     key=lambda n: -np.nanmax([m.get(n,np.nan) if m else np.nan for m in sa_maps]))[:18]
        fig=figure("Comparison — Morris sensitivity","Maximum endpoint-standardized μ* across conditions (top factors)")
        ax=fig.add_axes([.34,.28,.58,.58]);width=.72/max(1,sum(m is not None for m in sa_maps))
        xpos=np.arange(len(names))
        k=0
        for dose,m in zip(doses,sa_maps):
            if not m:continue
            vals=[m.get(n,0.) for n in names]
            ax.barh(xpos+(k-(sum(x is not None for x in sa_maps)-1)/2)*width,vals,height=width*.85,
                    color=COLORS[dose],label=LABELS[dose])
            k+=1
        ax.set_yticks(xpos,names,fontsize=7);ax.invert_yaxis()
        ax.set_xlabel("Morris μ* score (max over endpoints)");ax.legend(frameon=False,fontsize=8)
        ax.grid(axis="x",alpha=.15)
        save(pdf,fig,"Larger bars mean stronger influence within each dose's screened bounds. Scores are not parameter values. Cases are fitted independently, so differences show condition-specific sensitivity, not a shared-parameter ranking.",page,generated);page+=1

    # --- Sobol comparison ---
    sobols=[read_json(output_root/DIRS[dose]/"sobol.json") for dose in doses]
    if any(sobols):
        fig=figure("Comparison — Sobol total-effect indices","ST on the calibration loss; Morris-retained free factors only")
        ax=fig.add_axes([.34,.28,.58,.58])
        # Union of top-12 by max ST_loss across available cases.
        scores={}
        for sob in sobols:
            if not sob:continue
            for row in sob["ranking"]:
                scores.setdefault(row["name"],[]).append(row["ST_loss"])
        names=sorted(scores,key=lambda n: -np.nanmax(scores[n]))[:12]
        width=.72/max(1,sum(s is not None for s in sobols));xpos=np.arange(len(names));k=0
        for dose,sob in zip(doses,sobols):
            if not sob:continue
            lookup={r["name"]:r["ST_loss"] for r in sob["ranking"]}
            ax.barh(xpos+(k-(sum(s is not None for s in sobols)-1)/2)*width,
                    [lookup.get(n,0.) for n in names],height=width*.85,color=COLORS[dose],label=LABELS[dose])
            k+=1
        ax.set_yticks(xpos,names,fontsize=8);ax.invert_yaxis()
        ax.set_xlabel("Sobol ST (loss)");ax.legend(frameon=False,fontsize=8);ax.grid(axis="x",alpha=.15)
        save(pdf,fig,"Total-effect indices include interactions. Factors absent from a case were fixed by that case's Morris screen. Invalid Saltelli draws were median-imputed; treat rankings as exploratory.",page,generated);page+=1

    # --- Calibrated parameters grouped by units ---
    fits=[]
    for dose in doses:
        best=read_json(output_root/DIRS[dose]/"calibration_best.json")
        fits.append(best["params"] if best else None)
    if any(fits):
        fig=figure("Comparison — calibrated parameters","Selected fits; timing shown as true phase hours (fractions of T)")
        axes=[fig.add_axes([.08,.58,.55,.28]),fig.add_axes([.70,.58,.22,.28]),
              fig.add_axes([.08,.28,.28,.22]),fig.add_axes([.40,.28,.28,.22]),fig.add_axes([.72,.28,.20,.22])]
        present=[(d,p) for d,p in zip(doses,fits) if p]
        # Timing
        ax=axes[0];series=[("T","Division timer T","#247FB0"),("G1","G1","#ED8C30"),("G2M","G2/M","#E2B83B")]
        width=.72/len(series)
        for k,(key,label,color) in enumerate(series):
            for j,(dose,params) in enumerate(present):
                th=timing_hours(params);x=j+(k-(len(series)-1)/2)*width
                ax.bar(x,th[key],width=width*.85,color=color,edgecolor="#344958",lw=.4,label=label if j==0 else None)
        ax.set_xticks(range(len(present)),[LABELS[d] for d,_ in present],fontsize=8)
        ax.set_ylabel("Hours");ax.set_title("Timing",fontsize=10);ax.legend(frameon=False,fontsize=7,ncol=3,loc="upper left")
        ax.grid(axis="y",alpha=.15)
        # Halfwidth
        ax=axes[1]
        ax.bar(range(len(present)),[p["relative_halfwidth"] for _,p in present],color="#6D63A3",edgecolor="#344958",lw=.4)
        ax.set_xticks(range(len(present)),[LABELS[d] for d,_ in present],fontsize=7,rotation=15)
        ax.set_ylabel("Dimensionless");ax.set_title("Relative halfwidth",fontsize=10);ax.grid(axis="y",alpha=.15)
        # Growth probability
        ax=axes[2]
        ax.bar(range(len(present)),[p["grow_probability"] for _,p in present],color="#459B79",edgecolor="#344958",lw=.4)
        ax.set_xticks(range(len(present)),[LABELS[d] for d,_ in present],fontsize=7,rotation=15)
        ax.set_ylabel("Per eligible step");ax.set_title("Growth probability",fontsize=10);ax.grid(axis="y",alpha=.15)
        # Basal apoptosis
        ax=axes[3]
        ax.bar(range(len(present)),[p["alive_spontaneous_probability"] for _,p in present],color="#697A88",edgecolor="#344958",lw=.4)
        ax.set_xticks(range(len(present)),[LABELS[d] for d,_ in present],fontsize=7,rotation=15)
        ax.set_ylabel("Per step");ax.set_title("Basal alive→early",fontsize=10);ax.grid(axis="y",alpha=.15)
        # Diameter rate
        ax=axes[4]
        ax.bar(range(len(present)),[p["diameter_rate"] for _,p in present],color="#C76A8C",edgecolor="#344958",lw=.4)
        ax.set_xticks(range(len(present)),[LABELS[d] for d,_ in present],fontsize=7,rotation=15)
        ax.set_ylabel("Model length / h");ax.set_title("Diameter growth rate",fontsize=10);ax.grid(axis="y",alpha=.15)
        save(pdf,fig,"G1 and G2/M hours equal (phase weight / total weight) × division timer T, so G1+S+G2/M=T. These are calibrated model knobs, not direct wet-lab measurements. Each dose was fitted independently.",page,generated);page+=1

    # --- UQ comparison at OD72 and multi-endpoint snapshot ---
    uqs=[read_json(output_root/DIRS[dose]/"uq.json") for dose in doses]
    if any(uqs):
        layer_names=["aleatoric","combined_seed_means","replicate_bootstrap_seed_means"]
        layer_labels={"aleatoric":"Seed variability","combined_seed_means":"Combined inputs",
                      "replicate_bootstrap_seed_means":"Bootstrap refits"}
        fig=figure("Comparison — UQ at 72 h OD proxy","Exploratory ranges vs assay mean ± SD")
        ax=fig.add_axes([.14,.30,.78,.52])
        y=0
        yticks=[];yticklabels=[]
        for dose,uq in zip(doses,uqs):
            data=data_for(dose,output_root/DIRS[dose]);tmean,tsd,_=core.target_vectors(data)
            ax.errorbar(tmean[9],y+1.1,xerr=tsd[9],fmt="kx",capsize=3,zorder=5)
            for j,name in enumerate(layer_names):
                layer=(uq or {}).get("layers",{}).get(name) if uq else None
                if not layer or not layer.get("n"):continue
                yy=y+j*.28
                ax.hlines(yy,layer["q025"][9],layer["q975"][9],color=f"C{j}",lw=2)
                ax.plot(layer["mean"][9],yy,"o",color=f"C{j}",markersize=5,
                        label=layer_labels[name] if dose==doses[0] else None)
            yticks.append(y+.55);yticklabels.append(LABELS[dose]);y+=1.6
        ax.set_yticks(yticks,yticklabels);ax.set_xlabel("72 h total-cell N/N0 (OD proxy)")
        ax.legend(frameon=False,fontsize=8,loc="upper right");ax.grid(axis="x",alpha=.15)
        ax.invert_yaxis()
        save(pdf,fig,"Black markers are experimental mean ± sample SD. Coloured ranges are model exploratory intervals for the same endpoint. Width differences across doses show which uncertainty source dominates each condition.",page,generated);page+=1

        # Compact multi-endpoint UQ means for aleatoric vs assay
        fig=figure("Comparison — model vs assay endpoint means","Aleatoric layer mean ± seed SD against assay mean ± SD")
        axes=[fig.add_axes([.10,.62,.80,.24]),fig.add_axes([.10,.36,.80,.22]),fig.add_axes([.10,.18,.80,.14])]
        for ax,(lo,hi,title) in zip(axes,[(0,3,"Cycle 24 h"),(3,7,"Fate 48 h"),(7,10,"OD 24/48/72 h")]):
            width=.14
            for j,dose in enumerate(doses):
                uq=uqs[j];data=data_for(dose,output_root/DIRS[dose]);tmean,tsd,_=core.target_vectors(data)
                xs=np.arange(hi-lo)
                ax.errorbar(xs+j*width,tmean[lo:hi],yerr=tsd[lo:hi],fmt="none",ecolor="#888",alpha=.7)
                ax.scatter(xs+j*width,tmean[lo:hi],marker="x",color="#222",s=18,zorder=4,
                           label="assay" if j==0 else None)
                layer=(uq or {}).get("layers",{}).get("aleatoric") if uq else None
                if layer and layer.get("n"):
                    ax.errorbar(xs+j*width,layer["mean"][lo:hi],yerr=layer["sd"][lo:hi],
                                fmt="o",color=COLORS[dose],capsize=2,markersize=4,label=LABELS[dose])
            ax.set_xticks(np.arange(hi-lo)+width*1.5,[s.split("_",1)[-1] for s in core.LABELS[lo:hi]],fontsize=8)
            ax.set_title(title,fontsize=10);ax.grid(axis="y",alpha=.15)
            if ax is axes[0]:ax.legend(frameon=False,fontsize=7,ncol=5,loc="upper right")
        save(pdf,fig,"Assay markers are shared experimental targets. Coloured points are the new-fit aleatoric means when UQ has finished for that case; missing colours mean that case's UQ is still pending.",page,generated);page+=1
    return page


def make_report(output_root,destination,figures=None):
    destination.parent.mkdir(parents=True,exist_ok=True)
    with destination.with_suffix(".lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        generated=datetime.now(ZoneInfo("Asia/Nicosia")).strftime("%d %b %Y, %H:%M")
        states={dose:read_json(output_root/DIRS[dose]/"status.json",{"stage":"not started"}) for dose in LABELS}
        final=all(s["stage"]=="complete" for s in states.values())
        tmp=destination.with_suffix(".tmp.pdf")
        if final and output_root.parent.name=="post_cal_sa_uq":
            from report_refit import build_report
            result=build_report(output_root,tmp,generated,figures)
            tmp.replace(destination)
            core.dump(destination.with_suffix(".json"),dict(pdf=str(destination),generated=generated,
                      final=True,states=states,**result))
            print(destination,"pages=",result["pages"],"final=",True,flush=True)
            return
        representative=data_for(15,output_root/DIRS[15])
        revised=representative.get("revision") is not None
        scenario=representative["protocol"].get("od_proxy","live")
        page=1
        with PdfPages(tmp) as pdf:
            subtitle=("FINAL RUN OUTPUTS" if final else "INTERIM REPORT — unfinished stages are labeled; regenerated automatically")
            if not revised:subtitle="FIRST-RUN REVIEW — historical targets; see reconciled reruns separately"
            fig=figure("HuCCT1 CAP calibration report",subtitle)
            ax=fig.add_axes([.09,.61,.82,.22]);ax.axis("off")
            rows=[]
            for dose in LABELS:
                s=states[dose];progress=s["stage"]
                if s["stage"]=="complete" and "calibration_acceptable" in s:
                    progress+="; "+("residual criterion met" if s["calibration_acceptable"] else "needs improvement")
                if "completed_trials" in s:progress+=f" ({s['completed_trials']}/{s.get('requested_trials','?')} trials)"
                if "completed_unique_runs" in s:progress+=f" ({s['completed_unique_runs']}/{s['unique_runs']} runs)"
                rows.append([LABELS[dose],progress])
            table=ax.table(cellText=rows,colLabels=["Condition","Current stage"],loc="center",cellLoc="left",colWidths=[.3,.7])
            table.auto_set_font_size(False);table.set_fontsize(10);table.scale(1,2.1)
            fig.text(.09,.53,"What is compared",fontsize=13,weight="bold")
            fig.text(.09,.49,(("All-cell" if revised else "Alive-only")+" cycle fractions at 24 h; all-cell fate at 48 h.\nCrystal violet: retained biomass.\nCurrent proxy: "+scenario+"-cell N/N0, equal biomass per cell.\n\nEach dose is fitted independently; this is not a shared\nparameter model predicting all doses. New seeds check\nsimulation repeatability, not withheld experimental data.\n\nUntreated fate uses basal spontaneous transitions.\nTreated doses add chemical CAP gates on top.\nCycle gate uncertain; phase labels remain a DNA-content proxy."),fontsize=11,linespacing=1.6,va="top")
            save(pdf,fig,"Plots distinguish experimental SD, stochastic variability and exploratory uncertainty. Reconciled targets exclude starred measurements. A completed run or a satisfied residual criterion does not establish biological validity.",page,generated);page+=1

            fig=figure("Experimental OD response","Measured means ± sample SD; source and replicate counts recorded in the target files.")
            ax=fig.add_axes([.12,.31,.8,.52])
            for dose in LABELS:
                data=data_for(dose,output_root/DIRS[dose]);t=data["target"]
                ax.errorbar([0,24,48,72],[1]+[t[f"od{h}"]["mean"] for h in [24,48,72]],
                    [0]+[t[f"od{h}"]["sd"] for h in [24,48,72]],marker="o",capsize=3,label=LABELS[dose],color=COLORS[dose])
            ax.set(xlabel="Hours after t0",ylabel="OD(t)/OD(0)",xticks=[0,24,48,72]);ax.legend(frameon=False);ax.grid(alpha=.15)
            save(pdf,fig,"Crystal violet measures retained stainable biomass. OD is normalized to the baseline mean. Total retained-cell count is the present proxy, assuming equal biomass per cell; size, biomass and retention differences are not yet represented. Bootstrap refits include baseline uncertainty.",page,generated);page+=1

            for dose,label in LABELS.items():
                out=output_root/DIRS[dose];data=data_for(dose,out);target=data["target"]
                fit,fit_label=saved_fit(out)
                sa=read_json(out/"sensitivity.json")
                if sa:
                    parameters=sorted(sa["parameters"],key=lambda p:p["score"],reverse=True)[:15][::-1]
                    fig=figure(label+" — sensitivity",f"Morris screening: {sa['trajectories']} trajectories; top {len(parameters)} of {len(sa['parameters'])} factors")
                    ax=fig.add_axes([.35,.29,.57,.55]);ax.barh([p["name"] for p in parameters],[p["score"] for p in parameters],color=COLORS[dose])
                    for j,p in enumerate(parameters):
                        endpoint=int(np.argmax(p["mu_star"]))
                        ax.hlines(j,p["mu_star_low"][endpoint],p["mu_star_high"][endpoint],color="#223546",linewidth=1)
                    ax.tick_params(axis="y",labelsize=8);ax.set_xlabel("Maximum standardized Morris μ* (bootstrap range)")
                    save(pdf,fig,"One parameter was perturbed at a time along randomized trajectories. Larger bars mean greater changes in model outputs within the tested bounds; they do not prove biological causation or unique identifiability.",page,generated);page+=1
                if sa:
                    ordered=sorted(sa["parameters"],key=lambda p:p["score"],reverse=True)
                    fig=figure(label+" — sensitivity by endpoint","All screened factors; μ* scaled by assay SD (resolution floor applies)")
                    ax=fig.add_axes([.34,.27,.56,.58])
                    values=np.array([p["mu_star"] for p in ordered])
                    im=ax.imshow(np.log1p(values),aspect="auto",cmap="viridis")
                    ax.set_yticks(range(len(ordered)),[p["name"] for p in ordered],fontsize=6)
                    ax.set_xticks(range(10),["G1","S","G2/M","alive","early","late","nec","OD24","OD48","OD72"],rotation=55,fontsize=7)
                    cb=fig.colorbar(im,ax=ax,fraction=.035,pad=.02);cb.set_label("log(1 + standardized μ*)",fontsize=8)
                    save(pdf,fig,"Sensitivity depends on the endpoint and search bounds. Dark entries indicate small effects in this design, not proof of irrelevance. Transition probabilities remain free in the revised workflow because the first fits missed late apoptosis.",page,generated);page+=1
                sobol=read_json(out/"sobol.json")
                if sobol:
                    ranking=sobol["ranking"][:15][::-1]
                    fig=figure(label+" — Sobol sensitivity",
                               f"Saltelli N={sobol['n_saltelli']}; {sobol['valid_evaluations']}/{sobol['evaluations']} valid; top {len(ranking)} of {len(sobol['factors'])} free factors")
                    ax=fig.add_axes([.34,.29,.57,.55])
                    ax.barh([r["name"] for r in ranking],[r["ST_loss"] for r in ranking],color=COLORS[dose],label="ST (loss)")
                    ax.plot([r["S1_loss"] for r in ranking],range(len(ranking)),"o",color="#223546",markersize=4,label="S1 (loss)")
                    ax.tick_params(axis="y",labelsize=8);ax.set_xlabel("Sobol index on calibration loss")
                    ax.legend(frameon=False,fontsize=8);ax.grid(axis="x",alpha=.15)
                    save(pdf,fig,"Sobol total-effect (bars) includes interactions; first-order dots are direct effects only. Analysis is restricted to Morris-retained free factors. Indices are exploratory and use median imputation for censored Saltelli draws.",page,generated);page+=1
                if not fit:
                    fig=figure(label+" — fit pending",states[dose]["stage"])
                    ax=fig.add_axes([.12,.32,.8,.49]);x=np.arange(3)
                    ax.bar(x,target["cycle24"]["mean"],yerr=target["cycle24"]["sd"],color=COLORS[dose],capsize=4)
                    ax.set(xticks=x,xticklabels=["G0/G1","S","G2/M"],ylabel="Measured cycle fraction",ylim=(0,1),title="24 h experimental targets")
                    save(pdf,fig,"These are the experimental cycle targets. Calibration is still pending for this condition, so no model bars or uncertainty claims are shown.",page,generated);page+=1
                    continue
                model=np.array(fit["summary"]["mean"]);seed_sd=np.array(fit["summary"]["sd"])
                fig=figure(label+" — growth / OD comparison",fit_label)
                ax=fig.add_axes([.12,.31,.8,.52]);times,records=plot_curves(out,fit["runs"])
                n0=data["protocol"]["n0"]
                if records:
                    od_key="N_cells" if data["protocol"].get("od_proxy")=="total" else "N_cells_pheno_1"
                    a=np.array([[int(r[od_key])/n0 for r in rows] for rows in records])
                    m=a.mean(axis=0);s=a.std(axis=0,ddof=1)
                    ax.plot(times,m,color=COLORS[dose],label="model mean");ax.fill_between(times,m-s,m+s,color=COLORS[dose],alpha=.2,label="simulation seed SD")
                ax.errorbar([24,48,72],[target[f"od{h}"]["mean"] for h in [24,48,72]],
                    [target[f"od{h}"]["sd"] for h in [24,48,72]],fmt="ko",capsize=4,label="OD mean ± assay SD")
                ax.set(xlabel="Hours after t0",ylabel=("Total" if data["protocol"].get("od_proxy")=="total" else "Live")+" N/N0 (assumed OD proxy)",xticks=[0,24,48,72]);ax.legend(frameon=False,fontsize=9);ax.grid(alpha=.15)
                caption="Alive agents grow and divide after satisfying their phase, timer and probability conditions. "
                caption+="Untreated chemical CAP gates stay inactive; basal spontaneous rates plus growth/cycle/OD are fitted." if dose==0 else "Chemical gates can transfer cells into early, late and necrotic states, changing the live-cell count."
                save(pdf,fig,caption,page,generated);page+=1

                for start,stop,key,title,names in [(0,3,"cycle24","Cycle composition at 24 h",["G0/G1","S","G2/M"]),
                                                   (3,7,"fate48","Cell fate at 48 h",["Alive","Early","Late","Necrotic"])]:
                    fig=figure(label+" — "+title,fit_label)
                    ax=fig.add_axes([.12,.32,.8,.5]);x=np.arange(stop-start)
                    ax.bar(x-.18,target[key]["mean"],.34,yerr=target[key]["sd"],capsize=3,label="assay mean ± SD",color="#b8c3ca")
                    ax.bar(x+.18,model[start:stop],.34,yerr=seed_sd[start:stop],capsize=3,label="model mean ± seed SD",color=COLORS[dose])
                    ax.set(xticks=x,xticklabels=names,ylabel="Fraction",ylim=(0,1));ax.legend(frameon=False,fontsize=9)
                    if key=="cycle24":
                        if data["protocol"].get("cycle_denominator")=="all four phenotypes":
                            caption="Cycle bars are all retained cells (alive + apoptotic + necrotic). "
                        else:
                            caption="Cycle bars use living cells only. "
                        caption+=("The last cycling phase is preserved through CAP fate changes and frozen in apoptotic cells. " if data["protocol"].get("phase_policy")=="preserve_at_apoptosis_entry" else "Transformed cells reset to G1 in this historical run. ")
                        caption+=("G2/M precedes division; both daughter cells restart in G1. " if data["protocol"].get("cycle_model")=="timed_cycle" else "G2 remains a postdivision label in this historical run; this is a phase-label proxy.")
                    elif dose==0:
                        caption="Untreated fate is fitted with chemistry-independent basal transition rates (alive→early→late→necrotic). Chemical CAP gates remain inactive at the near-zero untreated residuals; growth/cycle/OD are fitted together with these basal rates."
                    else:
                        caption="Local H2O2 or NO2 exceeding a gate permits a probabilistic phenotype transition within its age window; basal spontaneous rates remain available. Fractions include all four retained phenotypes; uptake and movement affect local chemical exposure."
                    save(pdf,fig,caption,page,generated);page+=1
                if records:
                    fig=figure(label+" — fate over time",fit_label)
                    ax=fig.add_axes([.12,.31,.8,.52]);a=[]
                    for rows in records:
                        counts=np.array([[int(r[f"N_cells_pheno_{i}"]) for i in [1,2,3,0]] for r in rows],float)
                        a.append(counts/np.maximum(1,counts.sum(axis=1))[:,None])
                    a=np.mean(a,axis=0)
                    for j,name in enumerate(["Alive","Early apoptotic","Late apoptotic","Necrotic"]):
                        ax.plot(times,a[:,j],label=name,linewidth=1.8,linestyle=["-","--",":","-."][j])
                    if fit.get("target"):
                        for j in range(4):ax.scatter([48],[fit["target"][3+j]],marker="x",color=f"C{j}",zorder=5)
                    ax.set(xlabel="Hours after t0",ylabel="Fraction of all cells",ylim=(-.04,1.04),xticks=[0,24,48,72]);ax.legend(frameon=False,fontsize=9);ax.grid(alpha=.15)
                    fate_caption=("Each curve is the fraction of all retained cells in that phenotype. "
                                  "Alive declines as basal apoptosis accumulates; only alive cells divide, so absolute counts can still grow. "
                                  "Crosses (if shown) mark experimental 48 h fractions.")
                    if dose==0:
                        fate_caption+=" Untreated uses basal spontaneous rates only (no chemical CAP gates)."
                    else:
                        fate_caption+=" Treated doses add chemical CAP gates on top of basal rates."
                    save(pdf,fig,fate_caption,page,generated);page+=1
                database=out/"calibration.sqlite3"
                if database.exists():
                    conn=sqlite3.connect("file:"+str(database)+"?mode=ro",uri=True)
                    trials=conn.execute("select t.number,v.value from trials t join trial_values v on t.trial_id=v.trial_id where t.state='COMPLETE' order by t.number").fetchall();conn.close()
                    if trials:
                        fig=figure(label+" — optimization", "Completed Optuna trials only")
                        ax=fig.add_axes([.12,.31,.8,.52]);x,y=np.array(trials).T
                        ax.scatter(x,y,s=10,alpha=.35,color=COLORS[dose],label="trial loss");ax.plot(x,np.minimum.accumulate(y),color="#223546",label="best so far")
                        ax.set(xlabel="Trial number",ylabel="Group-balanced weighted loss",yscale="log");ax.legend(frameon=False)
                        save(pdf,fig,"Optuna searched the parameters retained after sensitivity screening. Lower loss means closer agreement under the chosen cycle/fate/OD weighting; a low loss alone does not establish unique biological parameter values.",page,generated);page+=1
                if fit.get("standardized_residual"):
                    fig=figure(label+" — endpoint discrepancies","Signed error / assay SD; new seeds, same fitted experimental targets")
                    ax=fig.add_axes([.25,.30,.65,.53])
                    residual=np.array(fit["standardized_residual"])
                    ax.barh(core.LABELS,residual,color=["#b54a44" if abs(z)>2 else COLORS[dose] for z in residual])
                    ax.axvline(0,color="#333",linewidth=.8)
                    for limit in [-2,2]:ax.axvline(limit,color="#777",linestyle="--",linewidth=.8)
                    ax.set_xlabel("Standardized residual (fraction-resolution floor applies)")
                    fate_note=("Fate contributes to the objective for this condition." if data.get("objective",{}).get("fate_weight",1)
                               else "Fate is shown as a diagnostic for this condition.")
                    save(pdf,fig,"Positive bars mean overprediction and negative bars mean underprediction. Dashed lines mark two residual units in either direction. "+fate_note,page,generated);page+=1
                uq=read_json(out/"uq.json")
                if uq:
                    layers=[(name,v) for name,v in uq["layers"].items() if v["n"]]
                    fig=figure(label+" — uncertainty", "Exploratory ranges; black markers = experimental mean ± sample SD")
                    axes=[fig.add_axes([.13,.66,.78,.17]),fig.add_axes([.13,.42,.78,.17]),fig.add_axes([.13,.26,.78,.10])]
                    for ax,lo,hi,title in [(axes[0],0,3,"Cycle fractions, 24 h"),(axes[1],3,7,"Fate fractions, 48 h"),(axes[2],7,10,"Assumed OD proxy, 24/48/72 h")]:
                        for j,(name,v) in enumerate(layers):
                            xx=np.arange(hi-lo)+(j-(len(layers)-1)/2)*.07
                            ax.vlines(xx,np.array(v["q025"])[lo:hi],np.array(v["q975"])[lo:hi],color=f"C{j}",label=name.replace("cap_near_best","near_best")+f" (n={v['n']}, unique={v.get('unique_parameter_sets',v['n'])})")
                            ax.scatter(xx,np.array(v["mean"])[lo:hi],s=9,color=f"C{j}")
                        tmean,tsd,_=core.target_vectors(data)
                        ax.errorbar(np.arange(hi-lo),tmean[lo:hi],yerr=tsd[lo:hi],fmt="kx",capsize=3,label="assay",zorder=6)
                        ax.set_xticks(np.arange(hi-lo),[s.split("_",1)[-1] for s in core.LABELS[lo:hi]],fontsize=8);ax.set_title(title,fontsize=10)
                    axes[0].legend(fontsize=5.5,loc="lower left",bbox_to_anchor=(0,1.20),ncol=2)
                    save(pdf,fig,"Seeds quantify stochastic variation; other ranges describe common-seed means. Repeated bootstrap solutions and single near-best sets cannot establish low parameter uncertainty. Neither these ranges nor the separate OD scenarios establish calibrated 95% coverage.",page,generated);page+=1
            # Cross-case overview pages (SA / calibrated parameters / UQ).
            page=add_comparison_pages(pdf,output_root,page,generated)
            alternative=output_root.parent/"live"
            if output_root.name=="total" and alternative.is_dir():
                fig=figure("Alternative count-mapping diagnostic","Separate fits; live-count results are not the primary crystal-violet comparison")
                ax=fig.add_axes([.09,.45,.82,.35]);ax.axis("off")
                rows=[]
                for dose,label in LABELS.items():
                    primary,_=saved_fit(output_root/DIRS[dose])
                    secondary,_=saved_fit(alternative/DIRS[dose])
                    data=data_for(dose,output_root/DIRS[dose])
                    rows.append([label,
                        f"{secondary['summary']['mean'][-1]:.2f}" if secondary else "pending",
                        f"{primary['summary']['mean'][-1]:.2f}" if primary else "pending",
                        f"{data['target']['od72']['mean']:.2f}"])
                table=ax.table(cellText=rows,colLabels=["Condition","Live fit, 72 h","Total fit, 72 h","Assay ratio"],loc="center",cellLoc="center",colWidths=[.34,.22,.22,.22])
                table.auto_set_font_size(False);table.set_fontsize(9);table.scale(1,2.2)
                save(pdf,fig,"The two columns come from independently optimized count mappings, not two measurements of biomass. Main report plots use the total-count scenario. Crystal-violet confirmation favors a retained-biomass observation model; counts alone do not resolve differences in cell size or material lost during processing.",page,generated);page+=1
            info=pdf.infodict();info["Title"]="HuCCT1 CAP calibration and uncertainty report";info["Subject"]="Untreated, 15 s, 1 min and 4 min; plots with short process captions"
        tmp.replace(destination)
        core.dump(destination.with_suffix(".json"),dict(pdf=str(destination),generated=generated,final=final,states=states,pages=page-1))
        print(destination,"pages=",page-1,"final=",final,flush=True)


if __name__ == "__main__":
    ap=argparse.ArgumentParser()
    runs=core.REPO.parent/(core.REPO.name+"_runs")
    ap.add_argument("--root",type=Path)
    ap.add_argument("--pdf",type=Path)
    ap.add_argument("--figures",type=Path,help="Also export comparison figures from a completed treated refit as PNG files")
    args=ap.parse_args()
    # Both invocations from an already-running legacy batch converge on one report.
    if args.root is None:
        recent=sorted(runs.glob("treated_refit_*/post_cal_sa_uq/total"),reverse=True)
        root=next((p for p in recent if all((p/d/"manifest.json").exists() for d in DIRS.values())),runs/"archive_legacy_phase"/"total")
    else:
        root=args.root
    if root.name in {"live","total"} and root.parent.name in {"archive_reconciled","archive_legacy_phase"}:
        root=root.parent/"total"
        destination=root.parent.parent/"reports/HuCCT1_CAP_calibration_report.pdf"
    elif root.name=="total" and ("hucct1_initial" in root.parts or "post_cal_sa_uq" in root.parts):
        destination=core.REPO.parent/(core.REPO.name+"_runs")/"reports/HuCCT1_CAP_calibration_report.pdf"
    else:
        destination=root/"reports/HuCCT1_CAP_calibration_report.pdf"
    make_report(root,args.pdf or destination,args.figures)
