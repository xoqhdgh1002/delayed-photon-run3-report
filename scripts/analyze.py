#!/usr/bin/env python3
"""Data-driven 2D ABCD for the Run 3 2024 delayed-photon search.

Input: flat timing ntuples (Events tree) produced by the FWLite timing reader, with
per-event leading-photon seed time + kinematics + PuppiMET + jets. DATA ONLY — the
background is measured from data sidebands, no MC needed.

ABCD plane = (photon seed time) x (PuppiMET):
  low-t  = time < time_split (prompt) ,  high-t = time > time_split (delayed)
  low-MET sideband = met_lo < MET < met_split ,  high-MET (SR side) = MET > met_split
  A = N(low-t , low-MET)     D = N(high-t , low-MET)     R = D/A  (delayed fraction)
  per high-MET bin i:  B_i = N(low-t, MET bin i)   ->  SR_pred_i = B_i * R
  SR is BLIND: observed high-t high-MET (C_i) is reported for bookkeeping only; the
  datacard uses the ABCD prediction as the (Asimov) expectation.

Output: results/abcd_yields.json  (A, D, R, per-bin B_i, C_i, SR_pred_i)
Usage: PYTHONNOUSERSITE=1 python3 analyze.py --data 'skims/data/*.root'
"""
import argparse, glob, json, os
import numpy as np

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CFG = json.load(open(f"{BASE}/config/analysis_config.json"))
TSPLIT = CFG["abcd"]["time_split_ns"]
METSPLIT = CFG["abcd"]["met_split_GeV"]
METBINS = CFG["abcd"]["met_bins_SR_GeV"]
PHO_PT = CFG["selection"]["photon_pt_min"]
MET_LO = CFG["abcd"].get("met_lo_GeV", 80.0)   # low-MET sideband floor

BRANCHES = ["pho_pt", "pho_eta", "pho_time", "met", "njet", "mindphi", "npho",
            "pho_sieie", "pho_hoe", "pho_eveto", "pho_pixveto", "nloose_lep"]


def load(globpat):
    cols = {b: [] for b in BRANCHES}
    files = sorted(glob.glob(globpat))
    for fn in files:
        try:
            if fn.endswith(".npz"):
                z = np.load(fn)
                arrs = {k: z[k] for k in z.files}
            else:
                import uproot
                t = uproot.open(fn)["Events"]
                arrs = t.arrays([b for b in BRANCHES if b in t.keys()], library="np")
        except Exception:
            continue
        n = len(arrs.get("pho_pt", []))
        for b in BRANCHES:
            cols[b].append(arrs[b] if b in arrs else np.zeros(n))
    return {b: (np.concatenate(v) if v else np.zeros(0)) for b, v in cols.items()}, len(files)


def baseline(d):
    # EB photon ID via pixel-seed + conversion-safe electron veto + shower shape.
    # NOTE: no explicit lepton veto — the photon is itself reconstructed as a
    # slimmedElectron (shared ECAL cluster), so a naive e-veto self-vetoes the
    # signal photon; pixelSeed + electronVeto already reject e->gamma fakes.
    # minDphi(jet,MET) dropped for the limited subset statistics (fake MET is
    # prompt -> stays in the ABCD prompt rows, so it does not bias C=B*D/A).
    pid = (d["pho_pixveto"] > 0.5) & (d["pho_eveto"] > 0.5) & (d["pho_sieie"] < 0.015)
    return ((d["pho_pt"] > PHO_PT) & (np.abs(d["pho_eta"]) < 1.4442)
            & (d["met"] > MET_LO) & pid)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default=f"{BASE}/skims/data/*.root")
    args = ap.parse_args()
    d, nf = load(args.data)
    if len(d["pho_pt"]) == 0:
        raise SystemExit(f"no events in {args.data} ({nf} files)")
    sel = baseline(d)
    time, met = d["pho_time"][sel], d["met"][sel]
    lo_t, hi_t = time < TSPLIT, time >= TSPLIT
    lo_m = (met > MET_LO) & (met < METSPLIT)
    hi_m = met >= METSPLIT

    A = int(np.sum(lo_t & lo_m)); D = int(np.sum(hi_t & lo_m))
    R = (D / A) if A > 0 else 0.0
    Rerr = (R * np.sqrt(1.0 / max(D, 1) + 1.0 / max(A, 1))) if A > 0 else 0.0

    bins = []
    edges = METBINS
    for j in range(len(edges) - 1):
        m0, m1 = edges[j], edges[j + 1]
        inb = (met >= m0) & (met < m1)
        Bi = int(np.sum(lo_t & inb))
        Ci = int(np.sum(hi_t & inb))           # blind in real running; kept for closure
        pred = Bi * R
        prederr = pred * np.sqrt(1.0/max(Bi,1) + (Rerr/R)**2) if (Bi>0 and R>0) else 0.0
        bins.append({"met_lo": m0, "met_hi": (m1 if m1 < 1e4 else -1),
                     "B": Bi, "C_obs": Ci, "SR_pred": round(pred, 3),
                     "SR_pred_err": round(prederr, 3)})

    res = {"n_files": nf, "n_baseline": int(sel.sum()),
           "time_split_ns": TSPLIT, "met_split_GeV": METSPLIT, "met_lo": MET_LO,
           "A_lowt_lowmet": A, "D_hight_lowmet": D, "R_delayed_frac": round(R, 5),
           "R_err": round(Rerr, 5), "bins": bins}
    os.makedirs(f"{BASE}/results", exist_ok=True)
    json.dump(res, open(f"{BASE}/results/abcd_yields.json", "w"), indent=1)
    print(json.dumps(res, indent=1))
    print(f"\nABCD: A={A} D={D} R(delayed/prompt)={R:.4f}+-{Rerr:.4f}; "
          f"{len(bins)} SR MET bins, total SR_pred={sum(b['SR_pred'] for b in bins):.1f}")


if __name__ == "__main__":
    main()
