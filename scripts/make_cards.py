#!/usr/bin/env python3
"""Combine datacards for the delayed-photon ABCD (Run 3 2024).

The 2D ABCD on real 2024 data measures, per SR MET bin i:
    SR_pred_i = B_i * R ,   R = D/A   (delayed/prompt ratio, low-MET)
on a processed subset (~0.0335 fb-1). For the full-2024 (110 fb-1) sensitivity we
scale the background CENTRAL value by F = L_full/L_proc (B_i, and hence SR_pred,
are rate -> scale with lumi), while the dominant background uncertainty is the
SUBSET measurement of R (sigma_R/R, NOT the fake precision of scaled Poisson) plus
the ABCD closure. SR is blind: observation = Asimov(SR_pred).

  modelindep_bin<i>.txt  signal = 1 event in SR bin i  -> 95% CL UL on N_BSM -> sigma_vis
  <point>_gmsb.txt       signal = S_i(Lambda,ctau) over SR bins -> GMSB limit
"""
import json, os

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CFG = json.load(open(f"{BASE}/config/analysis_config.json"))
ABCD = json.load(open(f"{BASE}/results/abcd_yields.json"))
LUMI_UNC = 1.0 + CFG["lumi_unc"]
PHO_SYST = 1.03
CLOSURE = 1.05
SIG_MET_FRAC = [0.45, 0.35, 0.20]                 # interim signal MET-spectrum template (3 bins)

F = CFG["lumi_fb"] / CFG.get("lumi_processed_fb", CFG["lumi_fb"])
R = ABCD["R_delayed_frac"]; RERR = ABCD["R_err"]
R_LNN = 1.0 + (RERR / R if R > 0 else 0.5)         # subset measurement precision on R
BINS = ABCD["bins"]
NB = len(BINS)
# full-lumi background central value per SR bin = B_i * R * F
BKG = [max(b["B"] * R * F, 1e-3) for b in BINS]
OUT = f"{BASE}/cards"
os.makedirs(f"{OUT}/limits", exist_ok=True)


def write_card(path, sig):
    chans = [f"SR{i}" for i in range(NB)]
    lines = [f"imax {NB}", "jmax 1", "kmax *", "-" * 70]
    lines.append("bin          " + "  ".join(chans))
    lines.append("observation  " + "  ".join(f"{round(BKG[i])}" for i in range(NB)))
    lines.append("-" * 70)
    bcol, pcol, p2col, rcol = [], [], [], []
    for i in range(NB):
        bcol += [chans[i], chans[i]]; pcol += ["sig", "bkg"]; p2col += ["0", "1"]
        rcol += [f"{sig[i]:.4f}", f"{BKG[i]:.4f}"]
    lines += ["bin      " + "  ".join(bcol), "process  " + "  ".join(pcol),
              "process  " + "  ".join(p2col), "rate     " + "  ".join(rcol), "-" * 70]
    def row(name, val, on_sig, on_bkg):
        cols = []
        for i in range(NB):
            cols += [(f"{val}" if on_sig else "-"), (f"{val}" if on_bkg else "-")]
        return f"{name}  lnN  " + "  ".join(cols)
    lines.append(row("lumi_2024", LUMI_UNC, True, False))
    lines.append(row("CMS_pho_idtime", PHO_SYST, True, False))
    lines.append(row("ABCD_R", f"{R_LNN:.3f}", False, True))      # subset R-measurement precision
    lines.append(row("ABCD_closure", CLOSURE, False, True))
    open(path, "w").write("\n".join(lines) + "\n")


def main():
    print(f"lumi scale F={F:.0f} (measured {CFG.get('lumi_processed_fb')} -> {CFG['lumi_fb']} fb-1); "
          f"R={R:.4f}+-{RERR:.4f} -> ABCD_R lnN={R_LNN:.2f}")
    print(f"full-lumi SR bkg per bin: {[round(x,1) for x in BKG]}")
    for i in range(NB):
        sig = [0.0] * NB; sig[i] = 1.0
        write_card(f"{OUT}/modelindep_bin{i}.txt", sig)
    sy = json.load(open(f"{BASE}/results/signal_yields.json"))
    npt = 0
    for pt, d in sy.items():
        n = d["N_SR"]
        sig = [n * f for f in (SIG_MET_FRAC + [0] * NB)[:NB]]
        write_card(f"{OUT}/{pt}_gmsb.txt", sig)
        npt += 1
    print(f"wrote {NB} modelindep + {npt} GMSB cards")


if __name__ == "__main__":
    main()
