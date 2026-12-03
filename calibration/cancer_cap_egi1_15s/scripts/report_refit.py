"""Comparative figures for a completed EGI1 treated refit and its post-fit analyses."""
import json
from pathlib import Path
import textwrap

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
import numpy as np

import run as core


DOSES = (0, 15, 60, 240)
NAMES = ("Untreated", "15 s", "1 min", "4 min")
INK, MUTED, GRID = "#193349", "#496072", "#dbe3e8"
TEAL, BLUE, AMBER, PLUM = "#007969", "#25669c", "#ad6419", "#9a4166"
DOSE_COLORS = ("#506377", BLUE, AMBER, PLUM)
PHASES = ("G0/G1", "S", "G2/M")
FATES = ("Alive", "Early apoptotic", "Late apoptotic", "Necrotic")
SHORT = ("G0/G1", "S", "G2/M", "Alive", "Early", "Late", "Necrotic", "24 h", "48 h", "72 h")
OMIT = {"late_n_probability", "alive_n_probability", "alive_h_open_steps"}
BASE = {
    "doubling_time_h": ("Division timer T", "Mean intrinsic cycle length, in hours."),
    "relative_halfwidth": ("Timer halfwidth w", "Relative half-range of an individual cycle draw."),
    "g1_steps": ("G1 timing weight", "Share of the cycle assigned to G1 before normalization."),
    "s_interval_steps": ("S timing weight", "Share assigned to S before normalization."),
    "postdivision_interval_steps": ("G2/M timing weight", "Share assigned to predivision G2/M before normalization."),
    "grow_probability": ("Growth probability", "Chance of a growth event per eligible step."),
    "diameter_rate": ("Diameter growth coefficient", "Scales volume growth with the square of cell diameter."),
    "divide_probability": ("Division probability", "Chance of division per eligible step after the cycle timer."),
    "alive_spontaneous_probability": ("Basal alive → early", "Chance of entering early apoptosis per eligible step."),
    "early_spontaneous_probability": ("Basal early → late", "Chance of progression to late apoptosis per eligible step."),
    "late_spontaneous_probability": ("Basal late → necrotic", "Chance of entering necrosis per eligible step."),
    "h_uptake_per_step": ("Alive H₂O₂ uptake", "Magnitude of the alive-cell uptake setting per step."),
    "n_uptake_per_step": ("Alive NO₂⁻ uptake", "Magnitude of the alive-cell uptake setting per step."),
    "early_uptake_ratio": ("Early uptake ratio", "Early uptake as a fraction of alive uptake."),
    "late_uptake_ratio": ("Late uptake ratio", "Late uptake as a fraction of early uptake."),
}
GROUPS = {"cycle": slice(0, 3), "fate": slice(3, 7), "OD": slice(7, 10)}
LAYERS = {
    "aleatoric": ("Seeds only", BLUE, "o"),
    "cap_near_best": ("Near-best fits", "#965477", "v"),
    "chemistry_input": ("Chemistry only", "#ac651e", "^"),
    "phase_input": ("Initial phases only", "#67794c", "P"),
    "combined_seed_means": ("Fits + inputs", TEAL, "s"),
    "replicate_bootstrap_seed_means": ("Bootstrap refits", "#765494", "D"),
}


def read(path):
    return json.loads(path.read_text())


def describe(key):
    if key in BASE:
        return BASE[key]
    state, species, field = key.split("_", 2)
    transition = {"alive": "alive → early", "early": "early → late", "late": "late → necrotic"}[state]
    chemical = {"h": "H₂O₂", "n": "NO₂⁻"}[species]
    kind, meaning = {
        "threshold_uM": ("threshold", "Minimum local concentration to enable the gate (µM)."),
        "probability": ("probability", "Transition chance per eligible step above threshold."),
        "open_steps": ("opening age", "First eligible cell age in simulation steps."),
        "window_steps": ("window length", "Steps added to opening age to obtain closing age."),
    }[field]
    return f"{chemical} {transition} {kind}", meaning


def parameter(params, key):
    phases = {"G1_h": "g1_steps", "S_h": "s_interval_steps", "G2M_h": "postdivision_interval_steps"}
    if key in phases:
        return params["doubling_time_h"] * params[phases[key]] / sum(params[name] for name in phases.values())
    return params[key]


def trajectories(directory, validation, experiment, params):
    """Reconstruct the ten endpoints directly from each run's per-step counts."""
    cols = ["current_time", "N_cells"] + [f"N_cells_pheno_{p}" for p in (1, 2, 3, 0)]
    phase_cols = [f"N_cells_pheno_{p}_{s}" for s in ("G1", "Sy", "G2", "Di") for p in (0, 1, 2, 3)]
    protocol = experiment["protocol"]
    time = np.arange(protocol["steps"] + 1) * protocol["dt_h"]
    indices = [np.flatnonzero(np.isclose(time, h)).item() for h in (24, 48, 72)]
    curves, endpoints = [], []
    assert len(validation["runs"]) == len(set(validation["seeds"])) == validation["summary"]["n"]
    for key, seed in zip(validation["runs"], validation["seeds"]):
        run_dir = directory / "runs" / key
        spec = read(run_dir / "spec.json")
        assert spec["seed"] == seed and spec["params"] == params, f"Fit/seed mismatch in {run_dir}"
        path = run_dir / "results/stats.csv"
        with path.open() as stream:
            header = [field.strip() for field in stream.readline().split(",")]
            a = np.loadtxt(stream, delimiter=",", usecols=[header.index(col) for col in cols + phase_cols])
        np.testing.assert_allclose(a[:, 0], time, atol=1e-7)
        np.testing.assert_equal(a[0, 1], protocol["n0"])
        np.testing.assert_equal(a[:, 2:6].sum(axis=1), a[:, 1])
        od = a[:, 1] / protocol["n0"]
        fate = a[:, 2:6] / a[:, 1, None]
        phase = a[indices[0], 6:].reshape(4, 4).sum(axis=1) / a[indices[0], 1]
        np.testing.assert_allclose(phase.sum(), 1.)
        endpoints.append([phase[0], phase[1], phase[2:].sum(), *fate[indices[1]], *od[indices]])
        curves.append(np.column_stack((od, fate)))
    endpoints = np.asarray(endpoints)
    for key, computed in (("mean", endpoints.mean(axis=0)), ("sd", endpoints.std(axis=0, ddof=1))):
        np.testing.assert_allclose(computed, validation["summary"][key], atol=1e-10)
    curves = np.asarray(curves)
    return time, curves.mean(axis=0), curves.std(axis=0, ddof=1)


def read_cases(root):
    result = []
    for dose, name, color in zip(DOSES, NAMES, DOSE_COLORS):
        code = f"{dose}s" if dose else "control"
        stage = root / f"egi1_{code}"
        best = read(stage / "calibration_best.json")
        fit_dir = stage
        if dose:
            local = root.parent.parent / "runs" / code
            fit_dir = local if (local / "final_comparison.json").is_file() else Path(best["refit_root"])
        experiment = read(stage / "experiment.json")
        v = read(fit_dir / "validation.json")
        quick = read(stage / "validation.json")
        m = read(stage / "sensitivity.json")
        u = read(stage / "uq.json")
        assert list(core.LABELS) == v["labels"] == m["labels"] == u["labels"] == quick["labels"]
        target, sd, scale = core.target_vectors(experiment)
        for group in experiment["target"].values():
            np.testing.assert_allclose(np.mean(group["replicates"], axis=0), group["mean"])
            np.testing.assert_allclose(np.std(group["replicates"], axis=0, ddof=1), group["sd"])
        np.testing.assert_allclose(target, v["target"])
        np.testing.assert_allclose(sd, v["assay_sd"])
        z = (np.asarray(v["summary"]["mean"]) - target) / scale
        np.testing.assert_allclose(z, v["standardized_residual"])
        np.testing.assert_allclose(sum(np.mean(z[g]**2) for g in GROUPS.values()), v["loss"])
        bootstrap = [read(f) for f in sorted(stage.glob("bootstrap_*_best.json"))]
        assert len(bootstrap) == u["layers"]["replicate_bootstrap_seed_means"]["attempted_refits"]
        sa = {p["name"]: p for p in m["parameters"]}
        free = {k for k in sa if sa[k]["free"]}
        if dose:
            selected = read(fit_dir / "selected_fit.json")
            assert selected["params"] == best["params"] == read(stage / "selected_fit.json")["params"]
            assert read(fit_dir / "experiment.json")["target"] == experiment["target"]
            comp = read(fit_dir / "final_comparison.json")
            winner = next(r for r in comp if r["params"] == selected["params"])
            assert winner["run_keys"] == v["runs"]
            previous = next(r for r in comp if r["label"] == "incumbent")
            manifest = read(fit_dir / "manifest.json")
            assert set(manifest["check_seeds"]) == set(v["seeds"])
            assert not (set(manifest["rank_seeds"] + manifest["train_seeds"]) & set(v["seeds"]))
            free = {f["name"] for f in manifest["global_factors"]}
            budgets = [read(fit_dir / (prefix + "_best.json"))["completed_trials"] for prefix in ("focused", "broad")]
            sb = read(stage / "sobol.json")
            assert set(sb["factors"]) == {k for k in sa if sa[k]["free"]}
            assert [e["endpoint"] for e in sb["endpoint_indices"]] == list(core.LABELS)
            assert sb["evaluations"] == (len(sb["factors"]) + 2) * sb["n_saltelli"]
        else:
            previous, comp, sb, budgets = None, [], None, [best["completed_trials"]]
        result.append(dict(dose=dose, name=name, color=color, exp=experiment, v=v, quick=quick,
                           target=target, sd=sd, z=z, scale=scale, params=best["params"], free=free,
                           bootstrap=bootstrap, m=m, sa=sa, sb=sb, uq=u["layers"], old=previous,
                           compare=comp, budgets=budgets, stage=stage, fit_dir=fit_dir,
                           curves=trajectories(fit_dir, v, experiment, best["params"])))
    return result


def new_page(title, subtitle):
    fig = plt.figure(figsize=(12.4, 7.8), facecolor="white")
    fig.text(.062, .946, title, fontsize=23, fontweight="bold", color=INK, va="top")
    fig.text(.063, .873, subtitle, fontsize=11.2, color=MUTED, va="top")
    return fig


def finish(pdf, fig, caption, generated, export=None):
    fig.add_artist(Line2D([.063, .96], [.152, .152], transform=fig.transFigure, color=GRID, lw=.9))
    fig.text(.063, .133, textwrap.fill(caption, 142), fontsize=10.1, color=INK, va="top", linespacing=1.38)
    fig.text(.063, .032, "EGI1  /  post-CAP calibration     •     250 initial cells     •     0.1 h steps", color=MUTED, fontsize=8.5)
    fig.text(.96, .032, f"{generated}     /     {pdf.get_pagecount()+1}", ha="right", color=MUTED, fontsize=8.5)
    pdf.savefig(fig)
    if export:
        fig.savefig(export, dpi=175, facecolor="white")
    plt.close(fig)


def grid(fig, rows, cols, *, left=.08, right=.96, bottom=.25, top=.745, ws=.33, hs=.52):
    axes = fig.subplots(rows, cols, squeeze=False)
    fig.subplots_adjust(left=left, right=right, bottom=bottom, top=top, wspace=ws, hspace=hs)
    return axes


def axis(ax, direction="y"):
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis=direction, color=GRID, linewidth=.7)
    ax.set_axisbelow(True)


def legend(fig, handles, *, y=.81, cols=None):
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.51, y), ncol=cols or len(handles),
               frameon=False, fontsize=9.3, handlelength=1.8, columnspacing=1.8)


def table(fig, rows, headers, widths, *, bottom=.26, top=.77, size=10.4, left=.065):
    ax = fig.add_axes([left, bottom, .955-left, top-bottom])
    ax.axis("off")
    tab = ax.table(cellText=rows, colLabels=headers, colWidths=widths, loc="center", bbox=[0, 0, 1, 1], cellLoc="center")
    tab.auto_set_font_size(False)
    tab.set_fontsize(size)
    for (i, j), cell in tab.get_celld().items():
        cell.set_linewidth(.6)
        cell.set_edgecolor("white")
        cell.set_facecolor(INK if i == 0 else ("#eaf0f4" if i % 2 else "#f7f9fa"))
        cell.get_text().set_color("white" if i == 0 else INK)
        if i == 0 or j == 0:
            cell.get_text().set_fontweight("bold")
        if j == 0:
            cell.get_text().set_ha("left")
            cell.PAD = .055
    return tab


def below(fig, x, y, heading, body, width=65):
    fig.text(x, y, heading, fontsize=12, weight="bold", color=INK, va="top")
    fig.text(x, y-.04, textwrap.fill(body, width), fontsize=10.7, color=MUTED, va="top", linespacing=1.38)


def biomarker(c, j):
    if j < 3:
        return np.asarray(c["exp"]["target"]["cycle24"]["replicates"])[:, j]
    if j < 7:
        return np.asarray(c["exp"]["target"]["fate48"]["replicates"])[:, j-3]
    return np.array(c["exp"]["target"][f"od{(j-6)*24}"]["replicates"])


def overview(cs):
    passes=sum(c["v"]["acceptable"] for c in cs[1:])
    control=cs[0]
    index=int(np.argmax(np.abs(control["z"])))
    control_result=("also passes" if control["v"]["acceptable"]
                    else f"misses the criteria (largest discrepancy in {SHORT[index]})")
    fig = new_page("EGI1 calibration against the available assays",
                   f"The fits meet the criteria in {passes} of 3 treated cases. The recorded untreated check {control_result}.")
    rows = []
    for c in cs:
        v = c["v"]
        j = int(np.argmax(abs(c["z"])))
        rows.append([c["name"], str(len(v["seeds"])), f"{v['loss']:.3f}",
                     f"{c['z'][j]:+.2f}  ({SHORT[j]}{' OD' if j>=7 else ''})",
                     "Met" if v["acceptable"] else "Missed", f"{v['summary']['mean'][9]:.2f}  /  {c['target'][9]:.2f}"])
    tab = table(fig, rows, ["Condition", "Check seeds", "Fit loss ↓", "Largest signed residual", "Fit criterion", "72 h OD\nmodel / assay"],
                [.15,.12,.12,.23,.15,.23], bottom=.48, top=.776, size=12)
    for n,c in enumerate(cs,1):
        tab[n,4].get_text().set_color(TEAL if c["v"]["acceptable"] else "#954524")
        tab[n,4].get_text().set_fontweight("bold")
    below(fig,.066,.423,"What the data support",
          "Close calibration of the three treated conditions at the measured times. Each dose has its own fit. New simulation seeds repeat the check against the same experimental targets.",65)
    below(fig,.53,.423,"Where uncertainty remains",
          "Ten reported endpoints carry at most eight independent values because the phase and fate percentages each sum to 100%. Several parameter sets reproduce them. A new dose or new experiment would test prediction.",62)
    return fig


def gains(cs):
    fig = new_page("What changed in the treated refits",
                   "Previous and selected parameter sets evaluated on the same 40 simulation seeds in each condition.")
    axes = grid(fig, 1, 3, left=.075, right=.967, bottom=.32, top=.72, ws=.15)[0]
    for ax, c in zip(axes, cs[1:]):
        v, old = c["v"], c["old"]
        before = [np.sqrt(np.mean(np.array(old["z"])[g]**2)) for g in GROUPS.values()]
        after = [v["group_rms_z"][g] for g in GROUPS]
        xs=np.arange(3)
        ax.bar(xs-.18,before,.34,color="#aebcc6")
        ax.bar(xs+.18,after,.34,color=c["color"])
        ax.axhline(1.5,color=MUTED,lw=.9,ls="--")
        ax.set(xticks=xs, xticklabels=["Cycle","Fate","OD"], ylim=(0, max(2.85, max(before+after)*1.1)))
        ax.set_title(c["name"]+" CAP", fontweight="bold", color=c["color"])
        ax.text(.5,-.2,f"Loss   {old['loss']:.2f} → {v['loss']:.2f}     ({100*(1-v['loss']/old['loss']):.0f}% lower)",ha="center",transform=ax.transAxes,fontsize=11,fontweight="bold")
        axis(ax)
    axes[0].set_ylabel("Group RMS standardized residual")
    legend(fig,[Patch(color="#aebcc6",label="Previous fit"),Patch(facecolor=INK,label="Selected fit (dose colour)"),Line2D([],[],ls="--",color=MUTED,label="Group criterion 1.5")])
    return fig


def residuals(cs):
    fig=new_page("Where the model overshoots or undershoots",
                 "All ten fitted endpoints on the same residual scale. Positive values mean the model mean is above the assay mean.")
    ax=fig.add_axes([.145,.34,.79,.37])
    z=np.stack([c["z"] for c in cs])
    cmap=mpl.colormaps["RdBu_r"]; lim=max(2.5,np.ceil(np.abs(z).max()*2)/2)
    norm=TwoSlopeNorm(0.,vmin=-lim,vmax=lim)
    im=ax.imshow(z,cmap=cmap,norm=norm,aspect="auto")
    ax.set_xticks(range(10),SHORT);ax.set_yticks(range(4),NAMES)
    ax.tick_params(length=0,pad=7)
    for p in (2.5,6.5):ax.axvline(p,color="white",lw=3)
    for i in range(4):
        for j in range(10):
            ax.text(j,i,f"{z[i,j]:+.2f}",ha="center",va="center",weight="bold" if abs(z[i,j])>=2 else "normal",
                    color="white" if abs(z[i,j])>1.35 else INK,fontsize=10)
            if abs(z[i,j])>2:
                ax.add_patch(Rectangle((j-.49,i-.48),.98,.96,fill=False,ec=INK,lw=2.5))
    for x,s in ((.15,"Cycle at 24 h"),(.50,"Fate at 48 h"),(.85,"OD ratio")):
        ax.text(x,1.11,s,ha="center",transform=ax.transAxes,fontsize=12,weight="bold")
    cb=fig.colorbar(im,cax=fig.add_axes([.365,.233,.35,.018]),orientation="horizontal",ticks=[-2,-1,0,1,2])
    cb.outline.set_visible(False)
    cb.set_label("Standardized model − assay difference",fontsize=9)
    return fig


def optical_density(cs):
    fig=new_page("Growth over 72 hours","Crystal-violet optical density and simulated total retained-cell count, each relative to its own baseline.")
    axes=grid(fig,1,4,left=.075,right=.975,top=.714,bottom=.29,ws=.16)[0]
    limit=0
    for ax,c in zip(axes,cs):
        t,curves,sd=c["curves"]; color=c["color"]
        ax.fill_between(t,curves[:,0]-sd[:,0],curves[:,0]+sd[:,0],color=color,alpha=.21,linewidth=0)
        ax.plot(t,curves[:,0],color=color,lw=2.1)
        for j,h in enumerate((24,48,72),7):
            reps=biomarker(c,j)
            ax.scatter(h+np.linspace(-1.6,1.6,len(reps)),reps,marker="o",s=19,fc="white",ec="#8496a1",lw=.9,zorder=3)
            ax.errorbar(h,c["target"][j],yerr=c["sd"][j],fmt="s",ms=3.8,color=INK,capsize=3,zorder=4)
            limit=max(limit,reps.max(),c["target"][j]+c["sd"][j],(curves[:,0]+sd[:,0]).max())
        ax.set(xlim=(-2,75.5),xticks=[0,24,48,72],xlabel="Hours after t₀")
        ax.set_title(c["name"],color=color,fontweight="bold");axis(ax)
    for ax in axes:ax.set_ylim(0,np.ceil(limit))
    for ax in axes[1:]:ax.tick_params(labelleft=False)
    axes[0].set_ylabel("Normalized OD  /  total N/N₀")
    legend(fig,[Line2D([],[],color=TEAL,lw=2,label="Model mean (dose colour)"),Patch(fc="#b9cbd6",label="±1 simulation-seed SD"),
                Line2D([],[],marker="o",mfc="white",mec="#8496a1",ls="",label="Assay replicate"),
                Line2D([],[],marker="s",color=INK,ls="",label="Assay mean ±1 SD")])
    return fig


def flow(cs, indices, title, subtitle):
    fig=new_page(title,subtitle)
    axes=grid(fig,1,len(indices),left=.077,right=.976,top=.71,bottom=.30,ws=.27)[0]
    for ax,j in zip(axes,indices):
        for i,c in enumerate(cs):
            obs=biomarker(c,j)*100
            ax.scatter(i-.15+np.linspace(-.07,.07,len(obs)),obs,marker="o",s=19,fc="white",ec="#8698a3",lw=.8,zorder=2)
            ax.errorbar(i-.15,c["target"][j]*100,yerr=100*c["sd"][j],fmt="s",color=INK,capsize=3,ms=4,zorder=3)
            ax.errorbar(i+.17,100*c["v"]["summary"]["mean"][j],yerr=100*c["v"]["summary"]["sd"][j],
                        fmt="o",ms=5.2,color=c["color"],capsize=3,zorder=4)
        ax.set_title((PHASES+FATES)[j],weight="bold")
        ax.set_xticks(range(4),["U","15 s","1 m","4 m"]);ax.set_xlim(-.55,3.48)
        lo,hi=ax.get_ylim();ax.set_ylim(min(0,lo) if lo<0 else 0,min(105,hi*1.04))
        axis(ax)
    axes[0].set_ylabel("Share of all cells (%)")
    legend(fig,[Line2D([],[],marker="o",ls="",mfc="white",mec="#8698a3",label="Individual assay replicate"),
                Line2D([],[],marker="s",ls="",color=INK,label="Assay mean ±1 SD"),
                Line2D([],[],marker="o",ls="",color=TEAL,label="Model mean ±1 seed SD (dose colour)")])
    return fig


def fate_curves(cs):
    fig=new_page("When the model enters and leaves apoptosis",
                 "Simulated time courses across all four conditions. Only the values at 48 h have a matching fate assay.")
    axes=grid(fig,1,4,left=.075,right=.976,top=.72,bottom=.28,ws=.31)[0]
    for j,ax in enumerate(axes):
        for c in cs:
            t,m,_=c["curves"];i=j+3
            ax.plot(t,100*m[:,j+1],color=c["color"],lw=1.9)
            ax.scatter(48,100*c["target"][i],marker="o",s=23,facecolor="white",ec=c["color"],lw=1.4,zorder=5)
        ax.axvline(48,ls=":",lw=1,color=MUTED,zorder=0)
        ax.set(xticks=[0,24,48,72],xlim=(-1,73),xlabel="Hours after t₀")
        ax.set_title(FATES[j],weight="bold",fontsize=12)
        ax.set_ylim(0 if j else None, min(102,ax.get_ylim()[1] * (1.04 if j else 1.01)))
        axis(ax)
    axes[0].set_ylabel("Share of all cells (%)")
    legend(fig,[Line2D([],[],color=c["color"],lw=2,label=c["name"]) for c in cs]+[
        Line2D([],[],marker="o",ls="",mfc="white",mec=INK,label="Assay mean at 48 h")])
    return fig


def morris(cs):
    endpoints=(1,4,6,9)
    fig=new_page("Morris screening across the four conditions",
                 "How strongly does an output move when one input changes? Each panel shows a separate output and its leading displayed factors.")
    axes=grid(fig,2,2,left=.202,right=.935,top=.755,bottom=.235,ws=1.08,hs=.86).ravel()
    panels=[]
    for j in endpoints:
        # Union of each condition's top two eligible rows for this one endpoint.
        ranks=[sorted((k for k in c["sa"] if k not in OMIT),key=lambda k:-c["sa"][k]["mu_star"][j]) for c in cs]
        names=sorted({k for r in ranks for k in r[:2]},key=lambda k:-max(c["sa"][k]["mu_star"][j] for c in cs if k in c["sa"]))
        data=np.array([[c["sa"][k]["mu_star"][j] if k in c["sa"] else np.nan for c in cs] for k in names])
        panels.append((names,data))
    vmax=max(np.nanmax(values) for _,values in panels)
    norm=mpl.colors.PowerNorm(.55,vmin=0,vmax=vmax)
    cmap=mpl.colormaps["Blues"].with_extremes(bad="#e4e9ec")
    for ax,j,(keys,data) in zip(axes,endpoints,panels):
        ax.imshow(np.ma.masked_invalid(data),aspect="auto",cmap=cmap,norm=norm)
        ax.set_xticks(range(4),NAMES,fontsize=8.7)
        ax.set_yticks(range(len(keys)),[describe(k)[0] for k in keys],fontsize=8.7)
        ax.set_title({1:"S phase at 24 h",4:"Early apoptosis at 48 h",6:"Necrosis at 48 h",9:"OD ratio at 72 h"}[j],fontsize=12,weight="bold",pad=6)
        ax.tick_params(length=0,pad=4)
        for i,row in enumerate(data):
            for k,v in enumerate(row):
                ax.text(k,i,"—" if not np.isfinite(v) else f"{v:.1f}",ha="center",va="center",
                        color="white" if np.isfinite(v) and norm(v)>.58 else INK,fontsize=9.3)
        for sp in ax.spines.values():sp.set_visible(False)
    fig.text(.5,.18,"Numbers give μ* in endpoint-scale units per unit of the tested input range. Darker means larger. A dash means the input was absent from that screen.",
             ha="center",fontsize=9,color=MUTED)
    return fig


def sobol_page(cs, endpoint, title):
    treated=cs[1:]
    fig=new_page(title, "Direct and total effects on the same output. Shared axes across treated doses. The untreated workflow has no Sobol analysis.")
    all_scores=[]
    for c in treated:
        s=c["sb"];e=s["loss_indices"] if endpoint is None else s["endpoint_indices"][endpoint]
        all_scores.append({k:{field:e[field][i] for field in ("S1","S1_conf","ST","ST_conf")} for i,k in enumerate(s["factors"]) if k not in OMIT})
    top=set()
    for scores in all_scores:
        top.update(sorted(scores,key=lambda k:-scores[k]["ST"])[:2])
    keys=sorted(top,key=lambda k:-max(scores[k]["ST"] for scores in all_scores if k in scores))
    axes=grid(fig,1,3,left=.285,right=.964,bottom=.286,top=.708,ws=.14)[0]
    low,high=0.,1.
    for scores in all_scores:
        for k in keys:
            if k in scores:
                for field in ("S1","ST"):
                    val,err=scores[k][field],scores[k][field+"_conf"]
                    low=min(low,val-err);high=max(high,val+err)
    pad=.055*(high-low)
    for col,(ax,c,scores) in enumerate(zip(axes,treated,all_scores)):
        for i,k in enumerate(keys):
            if k not in scores:
                ax.text(.04,i,"not screened",transform=ax.get_yaxis_transform(),color=MUTED,va="center",fontsize=8)
                continue
            for field,dy,marker,color in (("S1",-.13,"o",BLUE),("ST",.13,"s",AMBER)):
                val,err=scores[k][field],scores[k][field+"_conf"]
                ax.errorbar(val,i+dy,xerr=err,fmt=marker,ms=5.4,capsize=3.1,elinewidth=1.55,
                            color=color,mfc=color if field=="S1" else "white",mew=1.25,zorder=3)
        ax.set(xlim=(low-pad,high+pad),ylim=(len(keys)-.45,-.55),xlabel="Sobol index")
        ax.xaxis.set_major_locator(mpl.ticker.MaxNLocator(5))
        ax.set_yticks(range(len(keys)),[describe(k)[0] for k in keys] if not col else [""]*len(keys),fontsize=9.4)
        ax.tick_params(axis="y",length=0,pad=6)
        ax.axvline(0,color="#8797a1",lw=.85);ax.axvline(1,color="#8797a1",lw=.85,ls=":")
        ax.set_title(c["name"]+" CAP",fontweight="bold",color=c["color"])
        axis(ax,"x")
    legend(fig,[Line2D([],[],color=BLUE,marker="o",label="S1   direct effect"),Line2D([],[],color=AMBER,marker="s",mfc="white",label="ST   total effect including interactions"),
                Line2D([],[],color=MUTED,marker="|",label="Whiskers   approximate 95% numerical interval")])
    fig.text(.62,.201,"Rows include the two largest displayed total effects per dose, combined across doses.",fontsize=9,color=MUTED,ha="center")
    return fig


def methods(cs):
    fig=new_page("Reading the two sensitivity methods","Both vary model inputs over their tested ranges. Each design point uses the same three simulation seeds.")
    below(fig,.066,.765,"Morris  /  Which inputs move an output?",
          "Start at several different input combinations. Change one input at a time and record how far the output moves. The mean absolute change per standardized input step (μ*) measures influence. A large value can reflect effects in either direction.",66)
    below(fig,.53,.765,"Sobol  /  How is output variation shared?",
          "Vary the retained inputs together. S1 estimates the fraction of output variance associated with one input alone. ST includes its interactions with other inputs. A well-resolved gap suggests interactions, without identifying a specific partner.",66)
    rows=[]
    for c in cs:
        m,s=c["m"],c["sb"]
        rows.append([c["name"],f"{len(m['parameters'])} / {sum(p['free'] for p in m['parameters'])}",f"{m['invalid_points']} / {m['total_points']}",
                     str(s["n_saltelli"]) if s else "No run",str(s["evaluations"]) if s else "—",
                     (f"{s['invalid_evaluations']}  ({100*s['invalid_evaluations']/s['evaluations']:.1f}%)" if s else "—")])
    table(fig,rows,["Condition","Morris tested / retained","Invalid Morris points","Sobol base N","Sobol evaluations","Imputed Sobol rows"],
          [.14,.207,.19,.145,.16,.158],bottom=.31,top=.54,size=9.9)
    fig.text(.066,.26,textwrap.fill("Morris used 20 four-level trajectories and skipped invalid edges. Sobol sampled independent inputs over their configured ranges, with other inputs at their base values. Threshold ranges vary by dose. Both describe the tested model space.",145),
             fontsize=10.2,color=MUTED,va="top")
    fig.text(.066,.18,"Morris (1991), Technometrics",fontsize=8.7,color=BLUE,url="https://doi.org/10.1080/00401706.1991.10484804")
    fig.text(.29,.18,"SALib Sobol estimators and bootstrap intervals",fontsize=8.7,color=BLUE,
             url="https://salib.readthedocs.io/en/latest/_modules/SALib/analyze/sobol.html")
    return fig


def morris_units(cs):
    fig=new_page("Why the 1 min Morris score looks larger",
                 "The same S-phase timing perturbation shown in assay-standardized units and in percentage points of cells in S at 24 h.")
    axes=grid(fig,1,2,left=.09,right=.95,top=.704,bottom=.29,ws=.27)[0]
    for col,ax in enumerate(axes):
        for i,c in enumerate(cs):
            r=c["sa"]["s_interval_steps"]
            # Morris uses a 2/3 step on the unit grid; undo both scalings
            # to recover the mean absolute change observed on these edges.
            factor=100*c["scale"][1]*(2/3) if col else 1.
            value,lo,hi=[r[k][1]*factor for k in ("mu_star","mu_star_low","mu_star_high")]
            ax.bar(i,value,.56,color=c["color"],zorder=2)
            ax.vlines(i,lo,hi,color=INK,lw=1.4,zorder=3)
            ax.hlines([lo,hi],i-.08,i+.08,color=INK,lw=1.4,zorder=3)
        ax.set_xticks(range(4),NAMES);ax.set_ylim(bottom=0);axis(ax)
        ax.set_title(("Relative to assay variability","Change observed at each tested step")[col],fontweight="bold")
        ax.set_ylabel(("Mean absolute effect per unit input range (μ*)","Mean absolute change in S (percentage points)")[col])
    return fig


def bar_group(ax,cs,series,title,ylabel):
    width=.73/len(series)
    for k,(key,label,color) in enumerate(series):
        for i,c in enumerate(cs):
            x=i+(k-(len(series)-1)/2)*width
            val=parameter(c["params"],key)
            vals=[parameter(b["params"],key) for b in c["bootstrap"]]
            lo,hi=np.quantile(vals,[.025,.975])
            ax.bar(x,val,width*.9,color=color,zorder=2)
            ax.vlines(x,lo,hi,color=INK,lw=1.15,zorder=3)
            cap=width*.19
            ax.hlines([lo,hi],x-cap,x+cap,color=INK,lw=1.15,zorder=3)
    ax.set_xticks(range(4),NAMES,fontsize=9)
    ax.set(title=title,ylabel=ylabel);ax.set_ylim(bottom=0);axis(ax)
    if len(series)>1:
        ax.legend(handles=[Patch(fc=color,label=label) for _,label,color in series],loc="upper left",ncol=min(4,len(series)),
                  bbox_to_anchor=(0,1.18),frameon=False,fontsize=9,handlelength=1)


def timing(cs):
    fig=new_page("Calibrated cycle timings in hours",
                 "Bar heights are the selected fits. Capped whiskers span the 2.5th–97.5th percentiles of the parameter values from 20 replicate-bootstrap refits.")
    ax,axw=fig.subplots(1,2,gridspec_kw={"width_ratios":[2.05,1]})
    fig.subplots_adjust(left=.08,right=.961,top=.673,bottom=.267,wspace=.29)
    bar_group(ax,cs,[("doubling_time_h","T",INK),("G1_h","G1",BLUE),("S_h","S",AMBER),("G2M_h","G2/M",TEAL)],"", "Hours")
    bar_group(axw,cs,[("relative_halfwidth","w","#8972a0")],"Relative timer halfwidth w","Fraction of T")
    return fig


def rates(cs):
    fig=new_page("Division and basal transition probabilities",
                 "Actual probability per eligible 0.1 h step. Each panel uses its own vertical scale so that rare transitions remain visible.")
    axes=grid(fig,1,4,left=.075,right=.977,bottom=.286,top=.705,ws=.43)[0]
    series=[("divide_probability","Division",BLUE),("alive_spontaneous_probability","Alive → early",TEAL),
            ("early_spontaneous_probability","Early → late",AMBER),("late_spontaneous_probability","Late → necrotic",PLUM)]
    for i,(ax,(key,label,col)) in enumerate(zip(axes,series)):
        bar_group(ax,cs,[(key,label,col)],label,"Probability per step" if not i else "")
        ax.set_xticks(range(4),["U","15 s","1 m","4 m"])
        ax.yaxis.set_major_locator(mpl.ticker.MaxNLocator(5))
        ax.ticklabel_format(style="sci",axis="y",scilimits=(-3,3),useMathText=True)
    return fig


def uq_od(cs):
    fig=new_page("How wide is the 72 h OD comparison?",
                 "The four conditions share one horizontal scale. The assay shows mean ±1 sample SD. Model whiskers span empirical 2.5th–97.5th percentiles.")
    axes=grid(fig,2,2,left=.183,right=.954,bottom=.236,top=.758,ws=.65,hs=.48).ravel()
    layers=list(LAYERS)
    xlim=max(max(c["uq"][k]["q975"][9] for c in cs for k in layers),max(c["target"][9]+c["sd"][9] for c in cs))*1.04
    for i,(ax,c) in enumerate(zip(axes,cs)):
        j=9
        ax.errorbar(c["target"][j],0,xerr=c["sd"][j],fmt="x",color=INK,capsize=3.1,ms=6,zorder=3)
        for y,(k,(label,col,marker)) in enumerate(LAYERS.items(),1):
            l=c["uq"][k]
            ax.hlines(y,l["q025"][j],l["q975"][j],color=col,lw=2.1)
            ax.plot(l["mean"][j],y,marker=marker,color=col,ms=4.1)
        ax.set_yticks(range(7),["Assay"]+[l[0] for l in LAYERS.values()],fontsize=8.7)
        ax.tick_params(axis="y",length=0)
        ax.set(xlim=(0,xlim),ylim=(6.7,-.65))
        if i>=2:ax.set_xlabel("Normalized 72 h OD  /  N/N₀",fontsize=9)
        ax.set_title(c["name"],color=c["color"],fontweight="bold",fontsize=12,pad=3)
        axis(ax,"x")
    return fig


def uq_endpoints(cs,indices,title,subtitle):
    fig=new_page(title,subtitle)
    cols=(len(indices)+1)//2
    axes=grid(fig,2,cols,left=.08,right=.966,top=.729,bottom=.245,ws=.30,hs=.72).ravel()
    keys=("aleatoric","combined_seed_means","replicate_bootstrap_seed_means")
    for ax,j in zip(axes,indices):
        mult=100 if j<7 else 1
        for i,c in enumerate(cs):
            ax.errorbar(i-.24,c["target"][j]*mult,yerr=c["sd"][j]*mult,fmt="x",color=INK,ms=4,capsize=2.5,lw=1.2)
            for k,offset in zip(keys,(-.075,.085,.245)):
                row=c["uq"][k];_,col,marker=LAYERS[k]; x=i+offset
                ax.vlines(x,mult*row["q025"][j],mult*row["q975"][j],color=col,lw=1.5)
                ax.plot(x,mult*row["mean"][j],marker=marker,ls="",ms=3.6,color=col)
        ax.set_xticks(range(4),NAMES,fontsize=8.2);ax.set_xlim(-.52,3.48)
        ax.set_title((PHASES+FATES)[j]+" (%)" if j<7 else f"{(j-6)*24} h OD ratio",fontsize=11,weight="bold",pad=2)
        ax.yaxis.set_major_locator(mpl.ticker.MaxNLocator(4))
        axis(ax)
    for ax in axes[len(indices):]:ax.remove()
    legend(fig,[Line2D([],[],marker="x",ls="",color=INK,label="Assay mean ± SD")]+[
        Line2D([],[],marker=LAYERS[k][2],lw=1.5,color=LAYERS[k][1],label=LAYERS[k][0]) for k in keys],y=.823)
    return fig


def ranked_repeatability(cs):
    fig=new_page("Does the fit repeat with different simulation seeds?",
                 "Largest absolute standardized residual of the selected fit in each saved check. All columns compare with the same experimental targets.")
    rows=[]
    for c in cs:
        v,quick,u=c["v"],c["quick"],c["uq"]["aleatoric"]
        z=(np.array(u["mean"])-c["target"])/c["scale"]
        rows.append([c["name"],f"{np.max(np.abs(c['z'])):.2f}   (n={len(v['seeds'])})",
                     f"{np.max(np.abs(quick['standardized_residual'])):.2f}" if c["dose"] else "Same as first check",
                     f"{max(abs(z)):.2f}",str(c["uq"]["cap_near_best"]["n"]),
                     f"{c['uq']['replicate_bootstrap_seed_means']['unique_parameter_sets']} / {len(c['bootstrap'])}"])
    table(fig,rows,["Condition","Recorded fit check","Later 5 seeds","UQ 40 seeds","Near-best sets","Distinct bootstrap\nfits / refits"],
          [.15,.183,.189,.134,.15,.194],bottom=.50,top=.78,size=10.8)
    ctrl=cs[0]
    measured=100*ctrl["target"][1]
    fit_s=100*ctrl["v"]["summary"]["mean"][1]
    seed_s=100*ctrl["uq"]["aleatoric"]["mean"][1]
    below(fig,.066,.433,"The untreated discrepancy is seed-sensitive",
          f"The recorded check gave {fit_s:.2f}% in S phase against {measured:.2f}% measured. The 40-seed UQ mean was {seed_s:.2f}%. Early apoptosis is also low in both checks.",64)
    c=cs[2]
    alt=next((v for v in c["compare"] if v["label"]=="reviewed"),None)
    if alt:
        below(fig,.53,.433,"Two plausible 1 min fits",
              f"The selected fit won on 16 ranking seeds. Its fresh-seed loss was {c['v']['loss']:.2f} versus {alt['loss']:.2f} for the reviewed alternative. Their 72 h OD values were {c['v']['summary']['mean'][9]:.2f} and {alt['mean'][9]:.2f} against {c['target'][9]:.2f} measured.",62)
    return fig


def parameter_table(cs,keys,title,subtitle):
    fig=new_page(title,subtitle)
    rows=[]
    for k in keys:
        label,meaning=describe(k)
        vals=[]
        for c in cs:
            if k not in c["sa"]:
                vals.append("—")
                continue
            v=c["params"][k]
            value=f"{v:.4g}"
            vals.append(value if k in c["free"] else value+" *")
        rows.append([label,meaning,*vals])
    tab=table(fig,rows,["Parameter","Role in mechanism 12",*NAMES],[.238,.362,.10,.10,.10,.10],
              bottom=.205,top=.795,size=9.15)
    for i in range(1,len(keys)+1):
        tab[i,1].get_text().set_ha("left")
        tab[i,1].PAD=.045
    return fig


def synthesis(cs):
    fig=new_page("One comparison from sensitivity to fit uncertainty",
                 "The division timer T and the 72 h OD proxy, read across the same four experimental conditions.")
    rows=[]
    for c in cs:
        k="doubling_time_h"; m=c["sa"][k]["mu_star"][9]
        if c["sb"]:
            idx=c["sb"]["factors"].index(k);e=c["sb"]["endpoint_indices"][9]
            sob=f"{e['ST'][idx]:.2f} ± {e['ST_conf'][idx]:.2f}"
        else: sob="No run"
        t=parameter(c["params"],k)
        bounds=np.quantile([parameter(p["params"],k) for p in c["bootstrap"]],[.025,.975])
        u=c["uq"]["combined_seed_means"]
        rows.append([c["name"],f"{m:.1f}",sob,f"{t:.1f}\n[{bounds[0]:.1f}, {bounds[1]:.1f}]",
                     f"{c['v']['summary']['mean'][9]:.2f} / {c['target'][9]:.2f}",f"{u['q025'][9]:.2f}–{u['q975'][9]:.2f}"])
    table(fig,rows,["Condition","Morris μ*\non OD","Sobol ST on OD\n± 95% halfwidth","Selected T (h)\n[bootstrap range]",
                    "72 h OD\nfit / assay","72 h OD range\nfits + inputs"],[.13,.13,.202,.188,.16,.19],bottom=.42,top=.777,size=10.6)
    below(fig,.067,.36,"What the three analyses contribute",
          "Morris flags the timer as influential for growth at every dose. Sobol estimates its share of output variation across the search space, with wide numerical intervals. Calibration gives a timer in hours. UQ shows how much the predicted OD changes across plausible settings.",136)
    return fig


def source_notes(cs):
    fig=new_page("Experimental targets and simulation checks",
                 "The three treated fits use the same experimental definitions and simulation protocol as the carried-forward untreated fit.")
    rows=[]
    for c in cs:
        exp, m, u=c["exp"],c["m"],c["uq"]
        trials=" + ".join(str(n) for n in c["budgets"])
        rows.append([c["name"],trials,str(len(c["free"])),str(sum(p["free"] for p in m["parameters"])),
                     f"{u['chemistry_input']['n']} / {u['phase_input']['n']} / {u['combined_seed_means']['n']}",
                     f"{len(c['bootstrap'])} × {c['bootstrap'][0]['completed_trials']}"])
    table(fig,rows,["Condition","Optuna trials\nfocused + broad¹","Fit search\nfactors","Latest Morris\nretained","UQ draws\nchem. / phase / joint","Bootstrap refits\n× trials"],
          [.14,.20,.14,.15,.20,.17],bottom=.53,top=.775,size=10.4)
    below(fig,.066,.475,"Replicates and observations",
          "Three cycle and three fate replicate vectors per condition were closed individually to 100%. Starred fate replicates were excluded. Four OD replicates per time were divided by the common baseline mean. Flow gating across all retained cells is an assay assumption.",65)
    below(fig,.53,.475,"Search and uncertainty",
          "¹ Untreated used one study. Treated fits used four training, 16 ranking and 40 check seeds. At 15 s the later screen added three factors for Sobol and bootstrap refits. The near-best pool takes focused fits first. Its spread depends on the search.",63)
    return fig


def build_report(root, temporary_pdf, generated, figures=None):
    cases=read_cases(root)
    strongest=cases[-1]
    time,curves,_=cases[1]["curves"]
    early_peak=int(np.argmax(curves[:,2]))
    s_sobol=strongest["sb"]
    s_index=s_sobol["factors"].index("s_interval_steps")
    s_effect=s_sobol["endpoint_indices"][1]
    if figures:
        figures.mkdir(parents=True,exist_ok=True)
    source_paths={c["dose"]:dict(fit_check=str(c["fit_dir"]/"validation.json"),sensitivity_uq=str(c["stage"]),
                                seed_count=len(c["v"]["seeds"]),loss=c["v"]["loss"],acceptable=c["v"]["acceptable"],
                                before_loss=c["old"]["loss"] if c["old"] else None,
                                check_max_abs_z=float(np.max(abs(c["z"]))),trials=c["budgets"]) for c in cases}
    pages=[]
    with mpl.rc_context({"font.family":"DejaVu Sans","font.size":10,"axes.labelcolor":INK,"axes.titlecolor":INK,
                         "axes.edgecolor":"#c5d0d7","xtick.color":MUTED,"ytick.color":MUTED,"text.color":INK,
                         "axes.titlepad":8,"axes.labelpad":6,"xtick.major.size":2.5,"ytick.major.size":2.5,
                         "pdf.fonttype":42}), PdfPages(temporary_pdf) as pdf:
        def add(fig, caption, export_name=None):
            pages.append(fig.texts[0].get_text())
            export=(figures/(export_name+".png")) if export_name and figures else None
            finish(pdf,fig,caption,generated,export)

        add(overview(cases),
            "The descriptive fit rule requires every |residual| ≤ 2 and every group RMS residual ≤ 1.5. Lower loss means closer agreement across cycle, fate and OD. Each condition was fitted separately.")
        add(gains(cases),
            f"Loss adds the three group mean squared residuals with equal weights. The 1 min gain comes chiefly from fate. At 4 min the 72 h OD moved from {strongest['old']['mean'][9]:.2f} to {strongest['v']['summary']['mean'][9]:.2f} against {strongest['target'][9]:.2f} measured.","matched_refit_improvement")
        add(residuals(cases),
            "Each difference is divided by the larger of the assay SD and a resolution floor (0.4 percentage points for flow, 0.05 for OD). The outlined cell exceeds the endpoint limit. A one-unit change has a different size in raw units across endpoints.","endpoint_residuals")
        add(optical_density(cases),
            "At t₀ the plasma jet has been removed. Crystal violet measures retained biomass. The simulation uses total retained cells N/N₀ as its proxy. Individual assay points are offset slightly in time for visibility.")
        add(flow(cases,[0,1,2],"Cell-cycle composition at 24 h","Three measured DNA-content categories compared with the phase label of every retained model cell."),
            "Cells enter the simulation in a mixture of phases drawn from the untreated 24 h prior. A cell entering apoptosis keeps its last phase. Assay gating remains uncertain. Each panel has its own percentage scale. U denotes untreated.")
        add(flow(cases,[3,4,5,6],"Cell fate at 48 h","Individual assay replicates and their mean show the experimental spread for each phenotype."),
            "Basal transitions operate in every case. Chemical gates also operate in treated cases. Each panel has its own percentage scale to make early apoptosis and rare necrotic cells visible. U denotes untreated.")
        add(fate_curves(cases),
            f"At 15 s the model predicts an early-apoptotic peak of {100*curves[early_peak,2]:.1f}% around {time[early_peak]:.0f} h, followed by {100*cases[1]['v']['summary']['mean'][4]:.1f}% at 48 h. A fate measurement near 24 h would test whether that transient rise occurs.","fate_time_courses")
        add(ranked_repeatability(cases),
            "The 40 UQ seeds (3101–3140) are separate from the treated fit checks (9101–9140). The later five-seed check uses 2101–2105. Distinct refits count unique parameter vectors among 20 resampled target sets.")
        add(methods(cases),
            "Sobol used a Saltelli design with no pairwise indices. Invalid responses were replaced by per-output medians. Colour and whiskers on subsequent pages describe the chosen model output and analysis settings.")
        add(morris(cases),
            "Each number averages the magnitude of a one-at-a-time effect across eligible trajectories, divided by the endpoint scale. The S timing weight leads for S phase, and the division timer leads for 72 h OD in all four screens.","morris_by_endpoint")
        add(morris_units(cases),
            "Moving the S weight by two-thirds of its tested range changes S by about 21 percentage points on average in each treated screen. The smaller assay SD at 1 min raises its standardized score. Whiskers span the middle 95% of 300 bootstrap resamples of valid effects.","morris_s_phase_units")
        add(sobol_page(cases,1,"Sobol sensitivity of S phase at 24 h"),
            f"At 4 min the S timing weight has S1 = {s_effect['S1'][s_index]:.2f} and ST = {s_effect['ST'][s_index]:.2f} ± {s_effect['ST_conf'][s_index]:.2f}. Each whisker gives the estimate ± SALib’s 95% bootstrap halfwidth (100 resamples). Nearly coincident estimates give little evidence for a separate interaction effect here.","sobol_s_phase")
        add(sobol_page(cases,4,"Sobol sensitivity of early apoptosis at 48 h"),
            "Different combinations of basal and chemical transitions can affect how many cells occupy early apoptosis. Overlapping whiskers limit the evidence for a precise ordering, especially at 4 min.")
        add(sobol_page(cases,9,"Sobol sensitivity of the 72 h OD proxy"),
            "The timer ranks high for OD. Several estimates extend beyond 1 because the finite design is noisy. Wide whiskers mean the design gives low precision for that numerical sensitivity estimate.","sobol_od72")
        add(sobol_page(cases,None,"Sobol sensitivity of the overall fit loss"),
            "The output here is the combined discrepancy from the assays. Some total-effect intervals span several index units. With N = 64 and median-imputed runs, the data support only exploratory rankings for the loss.")
        add(timing(cases),
            "Each phase duration equals T × phase weight / sum of the three weights. The nominal G1, S and G2/M times add to T. Each cell samples its timer uniformly within T × (1 ± w). Division eligibility can delay the realized division.","calibrated_timing")
        add(rates(cases),
            "Bar heights give the selected fit. Whiskers show empirical 2.5th–97.5th percentiles across 20 resampled-data refits. Each dose has its own parameters. A difference in fitted probabilities alone cannot establish a biological dose response.","calibrated_rates")
        add(uq_od(cases),
            "Seeds alone describe 40 individual runs. Other layers summarize three-seed means. Fits, chemistry and initial phases vary together in the joint layer. In the untreated chemistry-only draws, nitrite stays below the 0.8 µM gate and the OD range collapses to a point.","uq_od72")
        add(uq_endpoints(cases,[0,1,2,7,8,9],"Uncertainty across cell cycle and OD","Means and interval widths in measured units. Each panel has its own axis."),
            f"At 4 min the 72 h joint model interval is {strongest['uq']['combined_seed_means']['q025'][9]:.2f}–{strongest['uq']['combined_seed_means']['q975'][9]:.2f}, below the assay mean of {strongest['target'][9]:.2f}. The fit is within the observed assay spread. Model ranges are empirical 2.5th–97.5th percentiles. Assay whiskers are one sample SD.")
        add(uq_endpoints(cases,[3,4,5,6],"Uncertainty across the four cell fates","All four 48 h outcomes shown in percentage points. Each panel has its own axis."),
            "Bootstrap refits resample whole flow replicate vectors, OD replicates at each time, and the shared OD baseline. Each layer answers a separate question. Their empirical widths describe sensitivity to these choices and do not add to an overall interval.")
        add(source_notes(cases),
            "Sources are the EGI1 flow and crystal-violet workbook, chemistry summary CSV, per-run statistics, fit checks, sensitivity indices and UQ summaries. The report metadata lists the input result directories.")
        key_sets=set().union(*(set(c["sa"]) for c in cases))-OMIT
        keys=[k for k in BASE if k in key_sets]
        add(parameter_table(cases,keys,"Parameter values in the four selected fits","Timing weights, growth, division, basal transitions and uptake. Values are reported in native model units."),
            "An asterisk marks a value held fixed in the main search. A dash marks a parameter outside that condition’s analysis. The three timing weights set proportions of T. Operational phase lengths in hours are shown on the timing plot.")
        for species,symbol in (("h","H₂O₂"),("n","NO₂⁻")):
            order=[f"{phase}_{species}_{kind}" for phase in ("alive","early","late") for kind in ("threshold_uM","probability","open_steps","window_steps")]
            keys=[k for k in order if k in key_sets]
            add(parameter_table(cases,keys,f"{symbol} transition settings in the selected fits",
                                "The gate uses local concentration, cell age and a per-eligible-step probability."),
                "Thresholds are in µM. One age or window step equals 0.1 h. Closing age is opening age plus window length. Asterisks mark fixed main-search settings. The untreated case has no active chemical gate. Selected parameters are shown.")
        add(synthesis(cases),
            "A large Morris score or Sobol estimate says that an input can affect an output over the tested ranges. The fit and interval columns answer different questions in hours and OD units. Every value can be traced to its condition’s saved outputs.","sensitivity_fit_uq")
        info=pdf.infodict()
        info["Title"]="EGI1 post-CAP calibration, sensitivity and uncertainty"
        info["Subject"]="Four-condition comparison based on control and the three treated refits"
    return dict(pages=len(pages),page_titles=pages,sources=source_paths)
