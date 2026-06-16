#!/usr/bin/env python3
"""Run 3 delayed-photon TIMING ntuplizer (FWLite over MiniAOD) — the new Run 3
timing-access route (replaces the legacy razor Tuplizer).

Reads MiniAOD (local or xrootd-streamed), extracts per-event LEADING photon ECAL
seed-crystal time + kinematics + shower shapes + PuppiMET + jets + lepton-veto flags,
and writes a slim flat .npz (schema consumed by analysis/analyze.py).

  slimmedPhotons            -> pat::Photon  (pt, eta, seed time, sieie, hoe, r9, vetoes)
  reducedEgamma:reducedEB/EERecHits -> EcalRecHit seed time()
  slimmedMETsPuppi          -> PuppiMET
  slimmedJets               -> AK4 jets (pt>30, |eta|<2.4, cleaned vs photon)
  slimmedMuons/Electrons    -> loose-lepton veto flag

Skim preselection is LOOSE (keep ABCD sidebands): >=1 photon pt>200 |eta_SC|<1.4442,
MET>80. Golden-JSON filtering for data.

Usage (inside a CMSSW FWLite env, PYTHONNOUSERSITE=1):
  python3 timing_ntuple.py --files f1[,f2..] --output out.npz --kind data|mc [--golden g.json]
"""
import argparse, json, math, sys
import numpy as np
from DataFormats.FWLite import Events, Handle

PHO_PT_SKIM, MET_SKIM = 200.0, 80.0


def dphi(a, b):
    d = abs(a - b)
    return 2 * math.pi - d if d > math.pi else d


def load_golden(path):
    g = {}
    if not path:
        return g
    for run, ranges in json.load(open(path)).items():
        g.setdefault(int(run), []).extend(ranges)
    return g


def in_golden(g, run, lumi):
    if not g:
        return True
    for lo, hi in g.get(run, []):
        if lo <= lumi <= hi:
            return True
    return False


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--files", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--kind", choices=["data", "mc", "signal"], default="data")
    ap.add_argument("--golden", default=None)
    ap.add_argument("--max", type=int, default=-1)
    args = ap.parse_args()

    golden = load_golden(args.golden) if args.kind == "data" else {}
    phoH = Handle("std::vector<pat::Photon>")
    ebH = Handle("edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit> >")
    eeH = Handle("edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit> >")
    metH = Handle("std::vector<pat::MET>")
    jetH = Handle("std::vector<pat::Jet>")
    muH = Handle("std::vector<pat::Muon>")
    elH = Handle("std::vector<pat::Electron>")

    cols = {k: [] for k in ["run", "lumi", "pho_pt", "pho_eta", "pho_phi", "pho_time",
                            "pho_sieie", "pho_hoe", "pho_r9", "pho_eveto", "pho_pixveto",
                            "met", "met_phi", "njet", "ht", "mindphi", "npho", "nloose_lep"]}
    nread = 0
    events = Events(args.files.split(","))
    for ev in events:
        if args.max > 0 and nread >= args.max:
            break
        nread += 1
        aux = ev.eventAuxiliary()
        run, lumi = aux.run(), aux.luminosityBlock()
        if args.kind == "data" and not in_golden(golden, run, lumi):
            continue
        ev.getByLabel(("slimmedPhotons"), phoH)
        if not phoH.isValid():
            continue
        photons = phoH.product()
        # leading photon passing loose skim, EB
        lead = None
        npho = 0
        for pho in photons:
            if pho.pt() < 100.0:
                continue
            sceta = abs(pho.superCluster().eta()) if pho.superCluster().isNonnull() else 9
            if sceta >= 1.4442:
                continue
            npho += 1
            if (pho.pt() >= PHO_PT_SKIM) and (lead is None or pho.pt() > lead.pt()):
                lead = pho
        if lead is None:
            continue

        ev.getByLabel(("reducedEgamma", "reducedEBRecHits"), ebH)
        ebmap = {}
        if ebH.isValid():
            for rh in ebH.product():
                ebmap[rh.detid().rawId()] = rh.time()
        sc = lead.superCluster()
        raw = sc.get().seed().get().seed().rawId()
        if raw not in ebmap:
            continue
        ptime = ebmap[raw]

        ev.getByLabel(("slimmedMETsPuppi"), metH)
        met = metH.product().front()
        metpt, metphi = met.pt(), met.phi()
        if metpt < MET_SKIM:
            continue

        ev.getByLabel(("slimmedJets"), jetH)
        njet, ht, mindphi = 0, 0.0, 9.9
        if jetH.isValid():
            for jet in jetH.product():
                if jet.pt() < 30 or abs(jet.eta()) > 2.4:
                    continue
                if math.hypot(jet.eta() - lead.eta(), dphi(jet.phi(), lead.phi())) < 0.4:
                    continue
                njet += 1; ht += jet.pt()
                mindphi = min(mindphi, dphi(jet.phi(), metphi))

        nloose = 0
        ev.getByLabel(("slimmedMuons"), muH)
        if muH.isValid():
            for m in muH.product():
                if m.pt() > 10 and abs(m.eta()) < 2.4 and m.isLooseMuon():
                    nloose += 1
        ev.getByLabel(("slimmedElectrons"), elH)
        if elH.isValid():
            for e in elH.product():
                if e.pt() > 10 and abs(e.eta()) < 2.5:
                    nloose += 1

        cols["run"].append(run); cols["lumi"].append(lumi)
        cols["pho_pt"].append(lead.pt()); cols["pho_eta"].append(lead.eta())
        cols["pho_phi"].append(lead.phi()); cols["pho_time"].append(ptime)
        cols["pho_sieie"].append(lead.full5x5_sigmaIetaIeta())
        cols["pho_hoe"].append(lead.hadTowOverEm()); cols["pho_r9"].append(lead.full5x5_r9())
        cols["pho_eveto"].append(int(lead.passElectronVeto()))
        cols["pho_pixveto"].append(int(not lead.hasPixelSeed()))
        cols["met"].append(metpt); cols["met_phi"].append(metphi)
        cols["njet"].append(njet); cols["ht"].append(ht); cols["mindphi"].append(mindphi)
        cols["npho"].append(npho); cols["nloose_lep"].append(nloose)

    dt = {"run": "u4", "lumi": "u4", "njet": "u1", "npho": "u1", "nloose_lep": "u1",
          "pho_eveto": "u1", "pho_pixveto": "u1"}
    arr = {k: np.array(v, dtype=dt.get(k, "f4")) for k, v in cols.items()}
    np.savez(args.output, **arr)
    meta = {"files": args.files.split(","), "kind": args.kind,
            "nevents_read": nread, "nevents_out": int(len(arr["run"]))}
    json.dump(meta, open(args.output + ".meta.json", "w"))
    print(json.dumps({"read": nread, "out": int(len(arr["run"]))}))


if __name__ == "__main__":
    main()
