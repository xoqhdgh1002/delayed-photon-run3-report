#!/usr/bin/env python3
"""Interim first-principles GMSB delayed-photon signal model for Run 3 2024.

Run 3 GMSB signal MC is NOT produced. Rather than copy Run-2 tuples, we model the
signal-region yield S(Lambda, ctau) from physics, so the GMSB interpretation layer of
the limit has an input. The HEADLINE result (model-independent UL) does NOT use this.

  S_SR(L, ctau) = sigma(L) . Lumi . A(L) . g(ctau) . f_MET . f_time(ctau)

  sigma(L)   GMSB strong/EWK production xsec (13.6 TeV), smooth public parametrisation
  A(L)       acceptance of gamma(pT>225)+MET+jets selection, rises & saturates with L
  g(ctau)    P(neutralino decays inside ECAL acceptance) = 1-exp(-L_acc/(beta*gamma*ctau))
             -> long lifetimes lose the photon (drops efficiency at large ctau)
  f_MET      fraction with PuppiMET above the SR split (signal has genuine MET)
  f_time     fraction of reconstructed photons with seed time > time_split, from a
             ctau-dependent delayed-time Gaussian -> THE delayed-photon signal handle

All parameters are documented and tunable; this is the interim model pending a real
Run3Summer24 GMSB sample (which would replace A, g, f_time with measured values).
"""
import json, math, os

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CFG = json.load(open(f"{BASE}/config/analysis_config.json"))
L = CFG["lumi_fb"]
TSPLIT = CFG["abcd"]["time_split_ns"]
GRID = CFG["signal_strategy"]["grid"]

# --- sigma(Lambda) [pb], 13.6 TeV: smooth log-interp of public GMSB SPS8 anchors x1.10 ---
SIG_ANCHORS_13 = {100: 2.072, 150: 0.2331, 200: 0.04285, 250: 0.00784,
                  300: 0.00149, 350: 3.9e-4, 400: 1.4e-4, 450: 9.0e-5, 500: 6.5e-5}
K_13p6 = 1.10
def sigma_pb(lam):
    xs = sorted(SIG_ANCHORS_13)
    if lam <= xs[0]:  v = SIG_ANCHORS_13[xs[0]]
    elif lam >= xs[-1]: v = SIG_ANCHORS_13[xs[-1]]
    else:
        for a, b in zip(xs, xs[1:]):
            if a <= lam <= b:
                t = (lam - a) / (b - a)
                v = math.exp((1 - t) * math.log(SIG_ANCHORS_13[a]) + t * math.log(SIG_ANCHORS_13[b]))
                break
    return v * K_13p6

# --- acceptance A(Lambda): saturating rise (harder spectra -> more pass gamma pT & MET) ---
A_SAT, LAM0, LAM_S = 0.35, 80.0, 150.0
def acceptance(lam):
    return A_SAT * (1.0 - math.exp(-max(0.0, lam - LAM0) / LAM_S))

# --- decay-in-acceptance survival g(ctau) ---
BETAGAMMA = 3.0     # typical neutralino boost for these masses
L_ACC_CM = 150.0    # ~ECAL inner radius reach for a reconstructable photon
def g_ctau(ctau_cm):
    return 1.0 - math.exp(-L_ACC_CM / (BETAGAMMA * ctau_cm))

# --- timing fraction f_time(ctau): fraction with seed time > TSPLIT ---
SIGMA_T = 0.4       # 2024 ECAL seed-time resolution [ns] for high-pT photons
C_CM_PER_NS = 29.979
GEOM = 0.55         # path-difference -> arrival-delay geometric factor
def _erf_tail(x):   # P(Gaussian(mean,sigma) > TSPLIT) via mean/sigma
    return 0.5 * math.erfc(x / math.sqrt(2.0))
def f_time(ctau_cm):
    r_eff = min(BETAGAMMA * ctau_cm, L_ACC_CM)        # effective decay distance [cm]
    dt = GEOM * r_eff / C_CM_PER_NS                    # mean delay [ns]
    return _erf_tail((TSPLIT - dt) / SIGMA_T)

F_MET = 0.70        # fraction of signal with PuppiMET above the SR split


def main():
    out = {}
    for lam in GRID["Lambda_TeV"]:
        for ct in GRID["ctau_cm"]:
            s = sigma_pb(lam); a = acceptance(lam); g = g_ctau(ct); ft = f_time(ct)
            n_sr = s * 1000.0 * L * a * g * F_MET * ft
            out[f"L{lam}TeV_Ctau{ct}cm"] = {
                "Lambda_TeV": lam, "ctau_cm": ct,
                "sigma_pb": round(s, 6), "acceptance": round(a, 4),
                "g_ctau": round(g, 4), "f_time": round(ft, 4),
                "N_SR": round(n_sr, 4),
            }
    os.makedirs(f"{BASE}/results", exist_ok=True)
    json.dump(out, open(f"{BASE}/results/signal_yields.json", "w"), indent=0)
    # quick look
    print("L[TeV] ctau[cm]  sigma[pb]  acc    g     f_t    N_SR")
    for lam in (100, 200, 300, 500):
        for ct in (10, 200, 1000, 10000):
            d = out[f"L{lam}TeV_Ctau{ct}cm"]
            print(f" {lam:4d}  {ct:6d}   {d['sigma_pb']:9.5f} {d['acceptance']:.3f} "
                  f"{d['g_ctau']:.3f} {d['f_time']:.3f}  {d['N_SR']:.3f}")
    print(f"\nwrote {len(out)} points -> results/signal_yields.json")


if __name__ == "__main__":
    main()
