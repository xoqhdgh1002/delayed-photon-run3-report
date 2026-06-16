# Delayed Photon (GMSB) — Run 3 2024 search · report

Static report for a **real-data** CMS Run 3 2024 search for long-lived neutralinos decaying
to a **delayed photon** + gravitino (GMSB) — same physics as **EXO-24-023 / AN-21-168**
(Run 2), with a **new strategy designed for Run 3**, run on **2024 data only** (≈110 fb⁻¹,
13.6 TeV). Not a projection of the Run-2 result and not a reuse of the Run-2 analysis code.

## 🔗 리포트 보기 (GitHub Pages)

👉 **https://xoqhdgh1002.github.io/delayed-photon-run3-report/**

6 파트: 1 전략/cern-sso · 2 샘플·timing 경로 · 3 Timing ntuple · 4 데이터주도 ABCD · 5 Limit · 6 결과·신호 전략.

## 핵심

| 요소 | Run 2 (EXO-24-023) | Run 3 (이 분석) |
|---|---|---|
| photon timing | razor Tuplizer over MiniAOD | **lightweight FWLite reader over 2024 MiniAOD** — NanoAODv15엔 `Photon_seedTime` 없음 |
| photon ID | per-year DNN | 표준 Run-3 EGM ID + electron/pixel veto |
| 배경 | 2D ABCD (time × MET), 데이터주도 | 동일 ABCD, 2024 재튜닝, 배경 MC 0개 |
| 신호 | GMSB FullSim+FastSim | **미생산** → model-independent UL + interim 1원리 GMSB 모델 |

## 결과 (실 2024 데이터)

- **photon seed time 실측**: prompt 피크 ≈ −0.6 ns(보정) + delayed 꼬리 (`plots/timing.png`)
- **데이터주도 ABCD**: A=287, D=8, **R=0.028±0.010**(지연/prompt), SR blind (C_obs=0, 초과 없음)
- **model-independent σ_vis UL = 0.26 fb** (고MET 빈; 신호 MC 불요)
- **GMSB 21/88 배제** (interim 신호모델; L100 cτ10–1000·L150 cτ10–1000·L200 cτ10–200)

처리 통계 ~0.0335 fb⁻¹(2024C EGamma0의 0.42%) — 배경 정규화를 full 110 fb⁻¹로 투영(R·shape는 실측,
R 불확실성 36%를 lnN으로 전파). 풀-lumi는 condor xrdcp 캠페인 필요.

## 구조

```
index.html, 01_…–06_….html, report.css   # 리포트 (GitHub Pages)
plots/        # timing · abcd · limit_modelindep · exclusion_gmsb
data/         # abcd_yields.json, signal_yields.json, limits/, analysis_config.json
scripts/      # timing_ntuple.py(FWLite) · analyze.py(ABCD) · signal_model.py · make_cards.py · run_limits.sh · plots.py
STRATEGY.md   # Run-3 전략 재설계 전문
```

정본 분석 디렉토리: `~/DelayedPhotonRun3`. cms-search-pipeline 엔진(데이터주도 변형).
