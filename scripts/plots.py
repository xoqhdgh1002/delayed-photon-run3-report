#!/usr/bin/env python3
"""Plots for the Run 3 2024 delayed-photon search.
  plots/timing.png        photon seed-time distribution (prompt peak + delayed tail) from 2024 data
  plots/abcd.png          2D (time x MET) ABCD plane with region yields + closure
  plots/limit_modelindep.png   95% CL UL on sigma_vis vs MET bin
  plots/exclusion_gmsb.png     GMSB (Lambda,ctau) expected exclusion (interim signal model)
"""
import glob, json, os, re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CFG = json.load(open(f"{BASE}/config/analysis_config.json"))
TSPLIT = CFG["abcd"]["time_split_ns"]; METSPLIT = CFG["abcd"]["met_split_GeV"]
L = CFG["lumi_fb"]
os.makedirs(f"{BASE}/plots", exist_ok=True)


def load_data(globpat=f"{BASE}/skims/data/*.npz"):
    cols = {}
    for fn in sorted(glob.glob(globpat)):
        z = np.load(fn)
        for k in z.files:
            cols.setdefault(k, []).append(z[k])
    return {k: np.concatenate(v) for k, v in cols.items()} if cols else None


def plot_timing(d):
    if d is None: return
    sel = ((d["pho_pt"] > 225) & (np.abs(d["pho_eta"]) < 1.4442)
           & (d["pho_pixveto"] > 0.5) & (d["pho_eveto"] > 0.5) & (d["pho_sieie"] < 0.015))
    t = d["pho_time"][sel]
    fig, ax = plt.subplots(figsize=(8, 5.5))
    ax.hist(t, bins=np.linspace(-5, 8, 105), histtype="stepfilled",
            color="#2c7fb8", alpha=0.8, label=f"2024 EGamma data ({len(t)} γ)")
    ax.axvline(TSPLIT, color="#d62728", ls="--", lw=2, label=f"time split = {TSPLIT} ns (prompt | delayed)")
    ax.set_yscale("log")
    ax.set_xlabel("photon ECAL seed time [ns]"); ax.set_ylabel("photons / 0.13 ns")
    ax.set_title(f"Run 3 2024 — leading-photon seed time (pT>225, EB)  [{L:.0f} fb$^{{-1}}$ scope]",
                 fontsize=11)
    ax.legend(fontsize=10)
    fig.savefig(f"{BASE}/plots/timing.png", dpi=140, bbox_inches="tight")
    print("saved plots/timing.png")


def plot_abcd():
    if not os.path.exists(f"{BASE}/results/abcd_yields.json"): return
    a = json.load(open(f"{BASE}/results/abcd_yields.json"))
    A, D, R = a["A_lowt_lowmet"], a["D_hight_lowmet"], a["R_delayed_frac"]
    B = sum(b["B"] for b in a["bins"]); Cpred = sum(b["SR_pred"] for b in a["bins"])
    fig, ax = plt.subplots(figsize=(7.5, 6.5))
    cells = {"A": (0,0,"#dfe7ef",f"A (CR)\nprompt, low-MET\n{A:,}"),
             "B": (1,0,"#dfe7ef",f"B\nprompt, high-MET\n{B:,}"),
             "D": (0,1,"#dfe7ef",f"D\ndelayed, low-MET\n{D:,}"),
             "C": (1,1,"#f6c6c6",f"C (SR, blind)\ndelayed, high-MET\n"+r"$C_{pred}=B\cdot D/A$"+f"\n{Cpred:,.1f}")}
    for k,(cx,cy,col,lab) in cells.items():
        ax.add_patch(Rectangle((cx,cy),1,1,facecolor=col,edgecolor="k",lw=1.5))
        ax.text(cx+0.5,cy+0.5,lab,ha="center",va="center",fontsize=11,
                fontweight="bold" if k=="C" else "normal")
    ax.axvline(1,color="k",lw=1.2,ls=":"); ax.axhline(1,color="k",lw=1.2,ls=":")
    ax.set_xlim(0,2); ax.set_ylim(0,2)
    ax.set_xticks([1]); ax.set_xticklabels([f"MET={METSPLIT:.0f}"])
    ax.set_yticks([1]); ax.set_yticklabels([f"t={TSPLIT} ns"])
    ax.set_xlabel(r"PuppiMET  $\rightarrow$"); ax.set_ylabel(r"photon seed time  $\rightarrow$")
    ax.set_title(f"Data-driven ABCD on 2024 data — R=D/A={R:.4f}\n"
                 "time & MET uncorrelated for prompt SM bkg ⇒ C from sidebands", fontsize=10)
    fig.savefig(f"{BASE}/plots/abcd.png", dpi=140, bbox_inches="tight")
    print("saved plots/abcd.png")


def plot_modelindep():
    a = json.load(open(f"{BASE}/results/abcd_yields.json"))
    bins = a["bins"]; lims = f"{BASE}/results/limits"
    xs, ul, pred = [], [], []
    for i, b in enumerate(bins):
        fn = f"{lims}/modelindep_bin{i}.json"
        if not os.path.exists(fn): continue
        r = json.load(open(fn))["50.0"]            # UL on N events (signal=1/event)
        lo = b["met_lo"]; hi = b["met_hi"]
        xs.append(f"{lo}-{hi if hi>0 else '∞'}")
        ul.append(r / L)                            # sigma_vis UL [fb] = N_UL / L
        pred.append(b["SR_pred"])
    if not xs: return
    fig, ax = plt.subplots(figsize=(8, 5))
    x = np.arange(len(xs))
    ax.bar(x, ul, color="#756bb1", alpha=0.85)
    for xi, u in zip(x, ul):
        ax.text(xi, u, f"{u:.2g}", ha="center", va="bottom", fontsize=9)
    ax.set_xticks(x); ax.set_xticklabels(xs)
    ax.set_xlabel("SR PuppiMET bin [GeV]")
    ax.set_ylabel(r"95% CL UL on $\sigma_{vis}=\sigma\!\cdot\!A\!\cdot\!\epsilon$ [fb]")
    ax.set_title(f"Model-independent UL — delayed-photon SR, Run 3 2024 ({L:.0f} fb$^{{-1}}$)", fontsize=11)
    fig.savefig(f"{BASE}/plots/limit_modelindep.png", dpi=140, bbox_inches="tight")
    print("saved plots/limit_modelindep.png")


def plot_exclusion_gmsb():
    lims = f"{BASE}/results/limits"
    PT = re.compile(r"L(\d+)TeV_Ctau(\d+)cm_gmsb")
    d = {}
    for fn in glob.glob(f"{lims}/*_gmsb.json"):
        m = PT.search(os.path.basename(fn))
        if m: d[(int(m.group(1)), int(m.group(2)))] = json.load(open(fn)).get("50.0")
    if not d: return
    lams = sorted({k[0] for k in d}); cts = sorted({k[1] for k in d})
    R = np.full((len(cts), len(lams)), np.nan)
    for i, ct in enumerate(cts):
        for j, lam in enumerate(lams):
            if (lam, ct) in d and d[(lam, ct)]: R[i, j] = d[(lam, ct)]
    yi = np.arange(len(cts)); X, Y = np.meshgrid(lams, yi)
    fig, ax = plt.subplots(figsize=(9, 6))
    from matplotlib.colors import TwoSlopeNorm
    pc = ax.pcolormesh(X, Y, np.log10(R), cmap="RdBu_r",
                       norm=TwoSlopeNorm(0, -2, 2), shading="nearest")
    cb = fig.colorbar(pc, ax=ax, pad=0.02); cb.set_label(r"log$_{10}$ expected limit on $\sigma/\sigma_{GMSB}$")
    ax.contour(X, Y, np.log10(R), levels=[0], colors="k", linewidths=2.5)
    for i in range(len(cts)):
        for j in range(len(lams)):
            if not np.isnan(R[i, j]):
                ax.text(lams[j], yi[i], f"{R[i,j]:.2g}", ha="center", va="center",
                        fontsize=6, color="white" if R[i,j] < 1 else "k")
    ax.set_yticks(yi); ax.set_yticklabels([str(c) for c in cts])
    ax.set_xticks(lams); ax.set_xlabel(r"$\Lambda$ [TeV]"); ax.set_ylabel(r"$c\tau$ [cm]")
    ax.set_title("GMSB delayed-photon — Run 3 2024 expected exclusion (interim signal model)", fontsize=11)
    fig.text(0.5, 0.005, "Background from 2024 data ABCD; GMSB signal from interim first-principles model "
             "(signal_model.py) pending Run3 GMSB MC.", ha="center", fontsize=7.5, style="italic")
    fig.savefig(f"{BASE}/plots/exclusion_gmsb.png", dpi=140, bbox_inches="tight")
    print(f"saved plots/exclusion_gmsb.png  excluded(r50<1): {int(np.nansum(R<1))}/{int(np.sum(~np.isnan(R)))}")


if __name__ == "__main__":
    d = load_data()
    plot_timing(d)
    plot_abcd()
    plot_modelindep()
    plot_exclusion_gmsb()
