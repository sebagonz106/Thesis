# Experiment Results — NPP Metropolis / Simulated Annealing Study

Consolidated results file intended as the basis for writing the thesis Design and
Results chapters. All experiments run under Julia 1.12.6; code under `code/`
unmodified except the temporary C2b harness `code/Base/c2b_run.jl`, which was
deleted after execution (step 2c).

## Seed convention

- Selection stages (C1, C2b, C3, C5): seed = 106
- Final/campaign stages (C4, C6, C7) and CKK reference campaign (C2a): seed = 16
- Julia version: 1.12.6 (used throughout; per-run `hash` depends on it)

---

## C0 — Verifications and preparation (Guide §3)

### C0.2 — Smoke test (seed=16)
- Command: `julia -t auto code/Base/c0_smoke.jl` →
  `run_phase_diagram_sweep([24,28], nothing, "linear"; b_values=[[21,22],[25,26]], A=1.0,
  samples=20, seed=16, cooling_strategy="constant", theta_hot=1.0, n_MCS_limit=1_000,
  min_T=1e-12, checkpoint_exponents=[1,2,3])`
- Timestamp: `20261214_002538`
- 80 individual runs; seed consistency vs CKK campaign `20261015_110357` (seed 16):
  **80/80 PASS**.
- Output: `npp_20261214_002538_{data,aggregated}.csv` + `_params.json` (CSVs deleted
  after verification; JSON not retained in `code/Base/Experiments/`).

### C0.3 — Speed benchmark
- Command: `julia benchmark_speed.jl 26,28,30,32,33 3 200000000`
- Timestamp: `20261214_002954`
- Output: `code/Base/Experiments/speed_20261214_002954.json` (conserved; used by
  `plot_tts_scaling.py`).
- `S_eq` / N table (b = N − 3):

| N | b | S_eq (sweeps) | S_eq / N |
|---:|---:|---:|---:|
| 26 | 23 | 28,564 | 1,098.6 |
| 28 | 25 | 57,716 | 2,061.3 |
| 30 | 27 | 258,709 | 8,623.6 |
| 32 | 29 | 835,260 | 26,101.9 |
| 33 | 30 | 1,981,448 | 60,043.9 |

### C0.4 — Folder hygiene
- `code/Base/Experiments/` clean apart from the benchmark JSON; new campaign outputs
  are timestamped so they coexist without mixing.
- `experiments_log.md` created at repo root.

---

## C1 — Equilibrium acceptance calibration (H1) — seed=106

### Command used

```
julia -t auto code/T0_calibration/T0_calibration_SA4NPP.jl acceptance \
      --N=20,25,30,35 --b-offsets=3,2,1 \
      --ninst=40 --sweeps=20000 --seed=106 \
      --theta-grid=1/64,1/32,1/16,1/8,1/4,1/2,1,2,4,8,16
```

- Timestamp: `20261214_010817`
- Exit code: 0 | Elapsed wall-clock: ~37.7 s | Threads: 12 | Julia: 1.12.6
- Output files:
  `code/T0_calibration/Experiments/T0cal_acceptance_20261214_010817_{data,aggregated}.csv`
  + `_params.json`
- Code: not modified; only the `acceptance` stage used (per Guide §0.4).

### Full acceptance table (mean over b and instances; N × θ)

| N | θ | acceptance | <E>/<a> |
|---:|---:|---:|---:|
| 20 | 1/64 (0.0156) | 0.0088 | 0.123 |
| 20 | 1/32 (0.0312) | 0.0163 | 0.093 |
| 20 | 1/16 (0.0625) | 0.0324 | 0.073 |
| 20 | 1/8  (0.1250) | 0.0618 | 0.124 |
| 20 | 1/4  (0.2500) | 0.1237 | 0.249 |
| 20 | 1/2  (0.5000) | 0.2456 | 0.491 |
| 20 | 1    (1.0000) | 0.4372 | 0.939 |
| 20 | 2    (2.0000) | 0.6420 | 1.646 |
| 20 | 4    (4.0000) | 0.7978 | 2.469 |
| 20 | 8    (8.0000) | 0.8931 | 3.160 |
| 20 | 16   (16.000) | 0.9452 | 3.608 |
| 25 | 1/64 | 0.0093 | 0.078 |
| 25 | 1/32 | 0.0169 | 0.064 |
| 25 | 1/16 | 0.0327 | 0.064 |
| 25 | 1/8  | 0.0645 | 0.125 |
| 25 | 1/4  | 0.1268 | 0.249 |
| 25 | 1/2  | 0.2480 | 0.493 |
| 25 | 1    | 0.4380 | 0.951 |
| 25 | 2    | 0.6409 | 1.696 |
| 25 | 4    | 0.7963 | 2.615 |
| 25 | 8    | 0.8920 | 3.418 |
| 25 | 16   | 0.9446 | 3.974 |
| 30 | 1/64 | 0.0082 | 0.067 |
| 30 | 1/32 | 0.0166 | 0.063 |
| 30 | 1/16 | 0.0326 | 0.070 |
| 30 | 1/8  | 0.0646 | 0.125 |
| 30 | 1/4  | 0.1280 | 0.249 |
| 30 | 1/2  | 0.2496 | 0.494 |
| 30 | 1    | 0.4383 | 0.957 |
| 30 | 2    | 0.6400 | 1.732 |
| 30 | 4    | 0.7951 | 2.728 |
| 30 | 8    | 0.8912 | 3.645 |
| 30 | 16   | 0.9441 | 4.294 |
| 35 | 1/64 | 0.0077 | 0.067 |
| 35 | 1/32 | 0.0141 | 0.050 |
| 35 | 1/16 | 0.0281 | 0.065 |
| 35 | 1/8  | 0.0581 | 0.125 |
| 35 | 1/4  | 0.1210 | 0.249 |
| 35 | 1/2  | 0.2443 | 0.495 |
| 35 | 1    | 0.4351 | 0.962 |
| 35 | 2    | 0.6382 | 1.760 |
| 35 | 4    | 0.7940 | 2.814 |
| 35 | 8    | 0.8906 | 3.821 |
| 35 | 16   | 0.9437 | 4.551 |

Full console output captured in `c1_console.txt` (repo root, working copy).

### Interpolated values (median over N)

| Quantity | Value |
|---|---|
| theta_hot (acceptance = 0.50) | 1.2365 |
| theta_cold (acceptance = 0.02) | 0.0364 |
| theta_cold (acceptance = 0.01) | 0.0178 |
| Lambda = ln(theta_hot / theta_cold) | 3.52 e-folds |

Per-N interpolated values:

| N | theta_acc_0.5 | theta_acc_0.02 | theta_acc_0.01 |
|---:|---:|---:|---:|
| 20 | 1.2367 | 0.0367 | 0.0174 |
| 25 | 1.2360 | 0.0358 | 0.0167 |
| 30 | 1.2363 | 0.0362 | 0.0181 |
| 35 | 1.2479 | 0.0418 | 0.0201 |

Suggested schemes: `--schemes=ref,const:0.5,anneal:1.237:0.036:1,anneal:1.237:0.036:10`

### H1 verdict — PASS

- **Transferability:** acceptance at a given θ coincides across N = 20..35 within ±0.007 (maximum range ~0.007 at θ = 1/64 and θ = 1/16), well inside the ±0.02 threshold.
- **<E>/<a> ≈ θ diagnostic:** PASS for 1/8 ≤ θ ≤ 1 (0.125→0.125, 0.25→0.249, 0.5→0.494, 1→0.96).
- Expected regimes hold: low θ (<E>/<a> > θ, unrelaxed/glassy chain) and high θ (<E>/<a> < θ, flat-density tail, growing with N).
- Grid note: theta_acc_0.01 = 0.0178 is finite (between 1/64 with acc < 0.01 and 1/32 with acc > 0.01); no NaN or boundary value at 1/64, so 1/128 was not added.

---

## C2 — CKK reference (Guide §3)

### C2a — Campaign final (seed=16)
- Status: completed.
- Command: `julia -t auto Exhaustive_NPP.jl` (main block: N=10:35, b=N−6…N−1, samples=200, seed=16, algorithm=:ckk, max_nodes=1e11)
- Timestamp: `20261214_040009`
- Exit code: 0 | Elapsed wall-clock: ~2.1 h (7565.963 s) | Threads: 12 | Julia: 1.12.6
- 26,000 individual runs (200 replicas × 130 points), 0 limit_hit on all points.
- Output files: `code/Base/Experiments/npp_20261214_040009_{data,aggregated}.csv` + `_params.json`
- Code `Exhaustive_NPP.jl` modified (+5 lines in main block, verified parse clean).
- Existing CKK campaign `20261015_110357` (seed 16) remains the reference campaign used for point selection in C2b.

#### P_sat per (N, b) point (CKK seed=16, aggregated CSV, 130 points)

| N | b | kappa | P_sat |
|---:|---:|---:|---:|
| 10 | 5 | 0.5 | 0.985 |
| 10 | 6 | 0.6 | 0.955 |
| 10 | 7 | 0.7 | 0.82 |
| 10 | 8 | 0.8 | 0.69 |
| 10 | 9 | 0.9 | 0.435 |
| 11 | 6 | 0.545455 | 0.995 |
| 11 | 7 | 0.636364 | 0.95 |
| 11 | 8 | 0.727273 | 0.88 |
| 11 | 9 | 0.818182 | 0.705 |
| 11 | 10 | 0.909091 | 0.41 |
| 12 | 7 | 0.583333 | 0.995 |
| 12 | 8 | 0.666667 | 0.96 |
| 12 | 9 | 0.75 | 0.84 |
| 12 | 10 | 0.833333 | 0.645 |
| 12 | 11 | 0.916667 | 0.425 |
| 13 | 8 | 0.615385 | 0.995 |
| 13 | 9 | 0.692308 | 0.965 |
| 13 | 10 | 0.769231 | 0.825 |
| 13 | 11 | 0.846154 | 0.6 |
| 13 | 12 | 0.923077 | 0.445 |
| 14 | 9 | 0.642857 | 0.985 |
| 14 | 10 | 0.714286 | 0.95 |
| 14 | 11 | 0.785714 | 0.875 |
| 14 | 12 | 0.857143 | 0.7 |
| 14 | 13 | 0.928571 | 0.395 |
| 15 | 10 | 0.666667 | 0.995 |
| 15 | 11 | 0.733333 | 0.95 |
| 15 | 12 | 0.8 | 0.895 |
| 15 | 13 | 0.866667 | 0.64 |
| 15 | 14 | 0.933333 | 0.365 |
| 16 | 11 | 0.6875 | 1.0 |
| 16 | 12 | 0.75 | 0.985 |
| 16 | 13 | 0.8125 | 0.88 |
| 16 | 14 | 0.875 | 0.635 |
| 16 | 15 | 0.9375 | 0.405 |
| 17 | 12 | 0.705882 | 0.985 |
| 17 | 13 | 0.764706 | 0.965 |
| 17 | 14 | 0.823529 | 0.885 |
| 17 | 15 | 0.882353 | 0.66 |
| 17 | 16 | 0.941176 | 0.36 |
| 18 | 13 | 0.722222 | 0.985 |
| 18 | 14 | 0.777778 | 0.96 |
| 18 | 15 | 0.833333 | 0.86 |
| 18 | 16 | 0.888889 | 0.64 |
| 18 | 17 | 0.944444 | 0.33 |
| 19 | 14 | 0.736842 | 0.99 |
| 19 | 15 | 0.789474 | 0.945 |
| 19 | 16 | 0.842105 | 0.8 |
| 19 | 17 | 0.894737 | 0.525 |
| 19 | 18 | 0.947368 | 0.395 |
| 20 | 15 | 0.75 | 1.0 |
| 20 | 16 | 0.8 | 0.935 |
| 20 | 17 | 0.85 | 0.73 |
| 20 | 18 | 0.9 | 0.565 |
| 20 | 19 | 0.95 | 0.325 |
| 21 | 16 | 0.761905 | 1.0 |
| 21 | 17 | 0.809524 | 0.94 |
| 21 | 18 | 0.857143 | 0.825 |
| 21 | 19 | 0.904762 | 0.565 |
| 21 | 20 | 0.952381 | 0.385 |
| 22 | 17 | 0.772727 | 0.995 |
| 22 | 18 | 0.818182 | 0.955 |
| 22 | 19 | 0.863636 | 0.81 |
| 22 | 20 | 0.909091 | 0.605 |
| 22 | 21 | 0.954545 | 0.285 |
| 23 | 18 | 0.782609 | 0.995 |
| 23 | 19 | 0.826087 | 0.94 |
| 23 | 20 | 0.869565 | 0.805 |
| 23 | 21 | 0.913043 | 0.565 |
| 23 | 22 | 0.956522 | 0.37 |
| 24 | 19 | 0.791667 | 0.99 |
| 24 | 20 | 0.833333 | 0.935 |
| 24 | 21 | 0.875 | 0.785 |
| 24 | 22 | 0.916667 | 0.59 |
| 24 | 23 | 0.958333 | 0.355 |
| 25 | 20 | 0.8 | 1.0 |
| 25 | 21 | 0.84 | 0.935 |
| 25 | 22 | 0.88 | 0.755 |
| 25 | 23 | 0.92 | 0.525 |
| 25 | 24 | 0.96 | 0.335 |
| 26 | 21 | 0.807692 | 1.0 |
| 26 | 22 | 0.846154 | 0.935 |
| 26 | 23 | 0.884615 | 0.785 |
| 26 | 24 | 0.923077 | 0.55 |
| 26 | 25 | 0.961538 | 0.335 |
| 27 | 22 | 0.814815 | 0.995 |
| 27 | 23 | 0.851852 | 0.925 |
| 27 | 24 | 0.888889 | 0.74 |
| 27 | 25 | 0.925926 | 0.56 |
| 27 | 26 | 0.962963 | 0.32 |
| 28 | 23 | 0.821429 | 1.0 |
| 28 | 24 | 0.857143 | 0.92 |
| 28 | 25 | 0.892857 | 0.75 |
| 28 | 26 | 0.928571 | 0.54 |
| 28 | 27 | 0.964286 | 0.315 |
| 29 | 24 | 0.827586 | 0.995 |
| 29 | 25 | 0.862069 | 0.94 |
| 29 | 26 | 0.896552 | 0.76 |
| 29 | 27 | 0.931034 | 0.485 |
| 29 | 28 | 0.965517 | 0.295 |
| 30 | 25 | 0.833333 | 0.995 |
| 30 | 26 | 0.866667 | 0.915 |
| 30 | 27 | 0.9 | 0.755 |
| 30 | 28 | 0.933333 | 0.49 |
| 30 | 29 | 0.966667 | 0.365 |
| 31 | 26 | 0.83871 | 0.98 |
| 31 | 27 | 0.870968 | 0.96 |
| 31 | 28 | 0.903226 | 0.705 |
| 31 | 29 | 0.935484 | 0.495 |
| 31 | 30 | 0.967742 | 0.32 |
| 32 | 27 | 0.84375 | 0.99 |
| 32 | 28 | 0.875 | 0.92 |
| 32 | 29 | 0.90625 | 0.72 |
| 32 | 30 | 0.9375 | 0.445 |
| 32 | 31 | 0.96875 | 0.275 |
| 33 | 28 | 0.848485 | 0.985 |
| 33 | 29 | 0.878788 | 0.885 |
| 33 | 30 | 0.909091 | 0.69 |
| 33 | 31 | 0.939394 | 0.52 |
| 33 | 32 | 0.969697 | 0.34 |
| 34 | 29 | 0.852941 | 0.99 |
| 34 | 30 | 0.882353 | 0.895 |
| 34 | 31 | 0.911765 | 0.71 |
| 34 | 32 | 0.941176 | 0.445 |
| 34 | 33 | 0.970588 | 0.26 |
| 35 | 30 | 0.857143 | 0.985 |
| 35 | 31 | 0.885714 | 0.925 |
| 35 | 32 | 0.914286 | 0.725 |
| 35 | 33 | 0.942857 | 0.455 |
| 35 | 34 | 0.971429 | 0.325 |

### C2b — Selection points (seed=106)

#### 2a — Informative b values from existing CKK (seed=16)

Command:
```
python plotters/select_points_from_ckk.py 20261015_110357 --sizes 26 30 35 --targets 0.9 0.7 0.5
```

Full output:
```
 N  target  b  kappa  P_ckk
26     0.9 22  0.846   0.96
26     0.7 23  0.885   0.78
26     0.5 24  0.923   0.49
30     0.9 26  0.867   0.93
30     0.7 27  0.900   0.75
30     0.5 28  0.933   0.51
35     0.9 31  0.886   0.89
35     0.7 32  0.914   0.73
35     0.5 33  0.943   0.45

# Julia (paste in main):
N_values =  [26, 30, 35]
b_values =  [[22, 23, 24], [26, 27, 28], [31, 32, 33]]
```

CKK P_sat reference (seed=16, campaign `20261015_110357`):
- (26,22)=0.96, (26,23)=0.78, (26,24)=0.49
- (30,26)=0.93, (30,27)=0.75, (30,28)=0.51
- (35,31)=0.89, (35,32)=0.73, (35,33)=0.45

#### 2b — CKK run with seed=106 on the selected points

Command (temporary harness `code/Base/c2b_run.jl`, deleted after execution):
```julia
include("Exhaustive_NPP.jl")
run_phase_diagram_sweep([26, 30, 35], nothing;
    b_values=[[22, 23, 24], [26, 27, 28], [31, 32, 33]],
    samples=100, seed=106, max_nodes=100_000_000_000, algorithm=:ckk)
```
- Keyword verified: `algorithm=:ckk` (default) in `Exhaustive_NPP.jl::run_phase_diagram_sweep`.
- Timestamp: `20261214_013735`
- Exit code: 0 | Elapsed wall-clock: ~27.3 min (1639.3 s; computation 1631.9 s) | Threads: 12 | Julia: 1.12.6
- 900 individual runs (100 replicas × 9 points), exact CKK, max_nodes=1e11, no limit_hit.
- Output files:
  `code/Base/Experiments/npp_20261214_013735_{data,aggregated}.csv` + `_params.json`
- Harness `code/Base/c2b_run.jl` deleted after execution (step 2c).

#### P_sat per (N, b) point (CKK seed=106, aggregated CSV)

| N | b | kappa_actual | P_sat | limit_hit |
|---:|---:|---:|---:|---:|
| 26 | 22 | 0.8462 | 0.93 | 0/100 |
| 26 | 23 | 0.8846 | 0.69 | 0/100 |
| 26 | 24 | 0.9231 | 0.56 | 0/100 |
| 30 | 26 | 0.8667 | 0.93 | 0/100 |
| 30 | 27 | 0.9000 | 0.78 | 0/100 |
| 30 | 28 | 0.9333 | 0.53 | 0/100 |
| 35 | 31 | 0.8857 | 0.91 | 0/100 |
| 35 | 32 | 0.9143 | 0.77 | 0/100 |
| 35 | 33 | 0.9429 | 0.53 | 0/100 |

The selected points are informative (neither saturated nor empty): P_sat ≈ 0.9, 0.7, 0.5 for each N, matching the CKK reference campaign (seed=16) within sampling noise.

---

## C3 — C8 — Placeholders

| Stage | Title | Seed | Status |
|-------|-------|------|--------|
| C3 | Metropolis θ selection | 106 | Pending |
| C4 | Metropolis final | 16 | Pending |
| C4b | Extended horizon | 16 | Pending |
| C5 | SA window selection | 106 | Pending |
| C6a / C6b | SA final + convergence | 16 | Pending |
| C7 | Infinite precision | 16 | Pending |
| C8 | Final analysis | — | Pending |

Descriptions to be filled in as each stage is executed; do not run C3–C8 beyond C1(seed=106) and C2b.

---
*End of EXPERIMENT_RESULTS.md*
