# Delayed Photon (GMSB) — Run 3 2024 analysis strategy

**Topic (unchanged):** search for long-lived neutralinos decaying to a **delayed photon**
+ gravitino (GMSB), the same physics as CMS **EXO-24-023 / AN-21-168** (Run 2).
**What changes for Run 3:** the *strategy*, redesigned for what 2024 actually offers.
**Scope:** 2024 data only (golden lumi ≈ 110 fb⁻¹, 13.6 TeV, EGamma PD, NanoAODv15 era C–I local at KNU).

Run-2 facts below are grounded in **CADI EXO-24-023** (pulled via cern-sso: title
"Search for long-lived particles with delayed photons", note CMS AN-2021/168, proponent
S. Dogra, stage "Going to Preapproval", dataset = **Run2 only** → no Run 3 line exists yet)
and AN-21-168. We do **not** reuse the Run-2 analysis code.

---

## 1. How Run 2 did it (reference)

| piece | Run 2 (EXO-24-023) |
|---|---|
| timing | custom **razor Tuplizer** over MiniAOD (CMSSW_10_2_10) extracts `pho1ClusterTime` from ECAL rechits, smeared-to-data |
| photon ID | bespoke **DNN** photon ID (pho1DNN, pho2EBDNN, pho2EEDNN), trained per year |
| discriminant | **2D ABCD**: cluster-time × `t1MET`; SR = high-time, high-MET; `C_pred = B·D/A` |
| categories | 3J (2γ, nJet>2), 3J1P (1γ, nJet>2); HT>400; 8 MET filters |
| signal | GMSB grid Λ=100–500 TeV × cτ=10–10000 cm, **FullSim anchors + FastSim scan**, razor-tuplized; σ from SUSY XS WG; one L100 card carried σ×0.01 for fit stability |
| limit | per-point counting datacard with ABCD rateParams, `combine AsymptoticLimits` |

The Run-2 chain is heavy (full MiniAOD reprocessing + DNN training + per-year calib) and
its 2018 signal tuples even failed to produce. None of it transfers automatically to 2024.

---

## 2. The Run 3 problem & the strategy decisions

**Problem:** the delayed-photon discriminant is per-photon ECAL **seed time**, and Run 3
**NanoAODv15 does not store it** (verified by direct branch inspection — no `Photon_seedTime`).
So a Run 3 delayed-photon search must first solve *timing access*, then rebuild the chain.

### Decision A — timing access: slim FWLite timing ntuple over 2024 MiniAOD
Instead of the legacy full razor Tuplizer, the Run 3 strategy extracts photon seed time with
a **lightweight FWLite reader** (CMSSW python, no compiled plugin): open 2024 EGamma **MiniAOD**,
read `slimmedPhotons` + `reducedEgamma:reducedEBRecHits`, take the seed-crystal
`EcalRecHit::time()`. This produces a slim flat tree (photon kinematics + seed time + MET +
jets) — the minimal input the analysis needs — at a fraction of the legacy cost. (Feasibility
on a local 2024 MiniAOD file is being validated; if FWLite is blocked, fallback = a slim
NanoAOD-customiser `PhotonTimeProducer` adding `Photon_seedTime`, run via cmsRun.)

### Decision B — photon ID: standard Run 3 EGM ID, not a retrained DNN
Retraining the Run-2 bespoke DNN for 2024 is out of scope and unnecessary: the Run 3 **EGM
cut-based / MVA photon ID is already POG-calibrated** with scale factors. The strategy uses
`Photon_cutBased` (tight) + `Photon_mvaID_WP90`, `Photon_pixelSeed==0`, `Photon_electronVeto`,
barrel `isScEtaEB`. This is a deliberate modernisation (calibrated ID + SF over an un-portable
DNN).

### Decision C — discriminant: keep the data-driven 2D ABCD, re-tuned for 2024
The ABCD method is the robust, signal-model-independent core and is kept: 2D plane =
**(photon seed time) × (PuppiMET)**. SR = high-time ∧ high-MET; `C_pred = B·D/A`. We re-tune
the time/MET splits to 2024 ECAL timing resolution and Run 3 PuppiMET, and **collapse the
legacy 3J/3J1P split to a single SR** (optionally a 1γ vs ≥2γ split) — Run-3 simplification.
Background is **pure data**: no background MC needed, which sidesteps the missing Z(νν)γ MC.

### Decision D — trigger & objects (2024)
Single-photon `HLT_Photon200` (unprescaled 2024) → offline γ pT > 225 GeV, |η_SC|<1.4442 (EB).
PuppiMET + 2024 MET filters; jets pT>30 |η|<2.4 cleaned vs the photon; HT and minΔφ(jet,MET)
to reject jet-mismeasurement fake MET. Golden JSON `Cert_Collisions2024_..._Golden.json`.

---

## 3. Signal strategy: how Run 2 did it → what Run 3 must do

**Run 2:** central/­private **GMSB FullSim anchors + FastSim scan**, each pushed through the
razor Tuplizer so the signal carries the same `pho1ClusterTime` as data; efficiency × the
**timing shape** (longer cτ ⇒ photon arrives later ⇒ more signal in the high-time SR, until
cτ so long the photon leaves the acceptance and efficiency falls) set the SR yield.

**Run 3 (signal NOT produced):** three options, with the chosen interim path:

1. **Central Run 3 GMSB request** — the correct long-term path. Action item: submit a
   Run3Summer24 GMSB (SPS8) MC request (FastSim scan + FullSim anchors), then run it through
   the *same FWLite timing ntuple* as data so signal and data share the seed-time definition.
2. **Private Run 3 FastSim** — generate GMSB gridpacks + Run 3 FastSim at KNU for a few
   (Λ, cτ) anchors as an interim, tuplized identically. Feasible but heavy.
3. **Physics-modelled interim signal (used now)** — for an immediate 2024 limit we model the
   signal *from first principles*, not from Run-2 tuples:
   - **σ(Λ)** from the GMSB strong-production cross section (13.6 TeV), steeply falling with Λ.
   - **acceptance** from the 2024 object thresholds (γ pT>225, MET cut) — a smooth function of Λ
     (heavier spectra ⇒ harder γ/MET ⇒ higher acceptance).
   - **timing template** from the lifetime: the photon delay Δt ∝ (L_decay/c)(1−cosθ) grows with
     cτ; we model the seed-time distribution as a cτ-dependent shifted/broadened Gaussian and
     read off the fraction landing in the high-time SR. This *is* the delayed-photon signal
     handle, modelled rather than copied.
   This yields a signal SR yield S(Λ, cτ) for the limit, clearly flagged as the interim model
   pending option 1/2. **Crucially, the headline result does not require it:** with a data-driven
   ABCD background and a blind SR we set a **model-independent 95% CL upper limit on the
   number of BSM events / visible cross section in the SR**, which needs *no* signal MC at all.
   The GMSB (Λ, cτ) interpretation is then a thin layer S(Λ,cτ) on top.

---

## 4. Deliverables (2024)

1. **Timing ntuple route** validated on real 2024 MiniAOD (Decision A).
2. **Event selection + 2D ABCD** background prediction on 2024 data (data-driven, blind SR).
3. **Model-independent 95% CL UL** on σ_vis in the SR + a **GMSB (Λ, cτ) interpretation** via
   the interim signal model.
4. Report (HTML), cms-search-pipeline skill update (data-driven ABCD + timing + no-signal),
   git upload.

> Headline is a **real 2024-data measurement** (selection + data-driven background + model-
> independent limit). The GMSB exclusion is an interpretation layer; the signal-MC gap is an
> explicit, documented action item, not a hidden assumption.
