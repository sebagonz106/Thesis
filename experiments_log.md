# experiments_log.md

Registro de experimentos de la etapa C0 (verificaciones y preparación, Guide §3).
Convención: una fila por experimento; `Marca` es la marca temporal (`yyyymmdd_HHMMSS`) de los archivos de salida en `code/Base/Experiments/`.
Los plotters y scripts de análisis trabajan por marca temporal, por lo que varias campañas pueden coexistir en `Experiments/` sin mezclarse.

| Marca | Experimento | Comando | Fecha | Julia versión |
|-------|-------------|---------|-------|---------------|
| 20261214_002538 | C0.2 barrida mínima de humo (seed=16) | `julia -t auto code/Base/c0_smoke.jl` → `run_phase_diagram_sweep([24,28], nothing, "linear"; b_values=[[21,22],[25,26]], A=1.0, samples=20, seed=16, cooling_strategy="constant", theta_hot=1.0, n_MCS_limit=1_000, min_T=1e-12, checkpoint_exponents=[1,2,3])` | 2026-12-14 | 1.12.6 |
| 20261214_002954 | C0.3 benchmark de velocidad | `julia benchmark_speed.jl 26,28,30,32,33 3 200000000` | 2026-12-14 | 1.12.6 |
| 20261214_004301 | C1 calibracion de aceptacion de equilibrio (H1, seed=7) | `julia -t auto code/T0_calibration/T0_calibration_SA4NPP.jl acceptance --N=20,25,30,35 --b-offsets=3,2,1 --ninst=40 --sweeps=20000 --seed=7 --theta-grid=1/64,1/32,1/16,1/8,1/4,1/2,1,2,4,8,16` | 2026-12-14 | 1.12.6 |
| 20261214_010817 | C1 repetida aceptacion de equilibrio (H1, seed=106) | `julia -t auto code/T0_calibration/T0_calibration_SA4NPP.jl acceptance --N=20,25,30,35 --b-offsets=3,2,1 --ninst=40 --sweeps=20000 --seed=106 --theta-grid=1/64,1/32,1/16,1/8,1/4,1/2,1,2,4,8,16` | 2026-12-14 | 1.12.6 |
| 20261214_013735 | C2b CKK referencia puntos de seleccion (seed=106) | `julia -t auto code/Base/c2b_run.jl` (harness temporal, eliminado tras ejecucion; `run_phase_diagram_sweep([26,30,35], nothing; b_values=[[22,23,24],[26,27,28],[31,32,33]], samples=100, seed=106, max_nodes=100000000000, algorithm=:ckk)` | 2026-12-14 | 1.12.6 |
| 20261214_130950 a 20261215_235122 | C3 Metropolis seleccion de theta (H2, seed=106) | `julia -t auto SA4NPP_phase_diagram.jl` (main block: N=[26,30,35], b_values=[[22,23,24],[26,27,28],[31,32,33]], samples=100, seed=106, cooling_strategy="constant", theta_hot in {1/32,...,16}, n_MCS_limit=1_000_000, checkpoint_exponents=[1,2,3,4,5,6]) | 2026-12-14 a 2026-12-15 | 1.12.6 |
| 20261220_174822 | C4 Metropolis campaña final (fusión, seed=16) | `python experiments/merge_experiments.py code/Base/Experiments --timestamps 20261218_235457 20261219_212901` | 2026-12-20 | 1.12.6 |
| 20261220_222727 | C5 recocido selección de ventana (seed=106) | `python plotters/plot_sa_windows.py --ckk 20261015_110357 --tag C5` (42 configs: 7 ventanas × 3 estab × 2 formas, N=[30,35], b=[[27,28],[32,33]], samples=100, seed=106, n_MCS_limit=1_000_000) | 2026-12-20 | 1.12.6 |
| 20261214_040009 | C2a CKK campaña final referencia (seed=16) | `julia -t auto Exhaustive_NPP.jl` (main block: N=10:35, b=N−6…N−1, samples=200, seed=16, algorithm=:ckk, max_nodes=1e11) | 2026-12-14 | 1.12.6 |

Notas:
- C0.2: 80 ejecuciones individuales, salida `npp_20261214_002538_{data,aggregated}.csv` + `_params.json`. Consistencia de semillas vs campaña CKK `20261015_110357` (seed 16): `80 de 80` (PASS).
- C0.3: `speed_20261214_002954.json` con `S_eq(N)` para N = 26, 28, 30, 32, 33 (b = N − 3). Conservar: lo usa `plot_tts_scaling.py`.
- Los CSV del smoke test de C0.2 se eliminaron tras la verificación (C1 generará archivos nuevos); el JSON del benchmark se conserva.
- C1: salida `T0cal_acceptance_20261214_004301_{data,aggregated}.csv` + `_params.json` en `code/T0_calibration/Experiments/` (timestamp `20261214_004301`). Codigo no modificado; solo etapa `acceptance`, seed=7, 12 hilos, Julia 1.12.6, salida de consola completa capturada, codigo de salida 0, ~38 s (elapsed 30.2 s).
  * theta_hot (acc 0.50) = 1.2441 (mediana sobre N; por N=20,25,30,35: 1.2386, 1.2385, 1.2508, 1.2496)
  * theta_cold (acc 0.02) = 0.0382 (mediana; por N: 0.0399, 0.0364, 0.0437, 0.0349)
  * theta_cold (acc 0.01) = 0.0182 (mediana; por N: 0.0184, 0.0180, 0.0230, 0.0170)
  * Lambda = ln(theta_hot/theta_cold) = ln(1.2441/0.0382) = 3.48 e-folds
  * H1 transferabilidad: PASS. alpha_eq en un theta dado coincide entre N=20..35 dentro de +-0.006 (maximo rango 0.0054 en theta=1/16), muy dentro del umbral 0.02.
  * Diagnostico <E>/<a> ~= theta: PASS para 1/8 <= theta <= 1 (0.125->0.125, 0.25->0.249, 0.5->0.494, 1->0.95). Partidas esperadas: theta bajo (<E>/<a> > theta, cadena no relajada/vidriosa) y theta alto (<E>/<a> < theta, fin de densidad plana, crece con N).
  * Sin extension de la grilla theta: theta_acc_0.01 = 0.0182, finito, entre 1/64 (acc<0.01) y 1/32 (acc>0.01); no hay NaN ni valor en el borde 1/64, por lo que no se anadio 1/128.
  * Suggested: --schemes=ref,const:0.5,anneal:1.244:0.038:1,anneal:1.244:0.038:10

- C1 repetida (seed=106): salida `T0cal_acceptance_20261214_010817_{data,aggregated}.csv` + `_params.json` en `code/T0_calibration/Experiments/` (timestamp `20261214_010817`). Salida de consola completa capturada, codigo de salida 0, ~37.7 s (elapsed 25.8 s de computacion segun params.json), 12 hilos, Julia 1.12.6, codigo no modificado.
  * theta_hot (acc 0.50) = 1.2365 (mediana sobre N; por N=20,25,30,35: 1.2367, 1.2360, 1.2363, 1.2479)
  * theta_cold (acc 0.02) = 0.0364 (mediana; por N: 0.0367, 0.0358, 0.0362, 0.0418)
  * theta_cold (acc 0.01) = 0.0178 (mediana; por N: 0.0174, 0.0167, 0.0181, 0.0201)
  * Lambda = ln(theta_hot/theta_cold) = ln(1.2365/0.0364) = 3.52 e-folds
  * H1 transferabilidad: PASS. alpha_eq en un theta dado coincide entre N=20..35 dentro de +-0.007 (maximo rango ~0.007 en theta=0.0156 y theta=0.0625), muy dentro del umbral 0.02.
  * Diagnostico <E>/<a> ~= theta: PASS para 1/8 <= theta <= 1 (0.125->0.125, 0.25->0.249, 0.5->0.494, 1->0.96).
  * Sin extension de la grilla theta: theta_acc_0.01 = 0.0178, finito, entre 1/64 (acc<0.01) y 1/32 (acc>0.01); no hay NaN ni valor en el borde 1/64.
  * Suggested: --schemes=ref,const:0.5,anneal:1.237:0.036:1,anneal:1.237:0.036:10

- C2b: salida `npp_20261214_013735_{data,aggregated}.csv` + `_params.json` en `code/Base/Experiments/` (timestamp `20261214_013735`). Salida de consola completa capturada, codigo de salida 0, ~27.3 min (elapsed 1631.9 s computacion / 1639.3 s pared), 12 hilos, Julia 1.12.6, 900 ejecuciones individuales (100 replicas x 9 puntos), algoritmo exacto CKK, max_nodes=1e11, sin limit_hit.
  * Puntos seleccionados (N,b) desde CKK campana 20261015_110357 (seed=16, targets 0.9/0.7/0.5): N=26: b=22,23,24; N=30: b=26,27,28; N=35: b=31,32,33.
  * P_sat por punto (CKK seed=106): (26,22)=0.93, (26,23)=0.69, (26,24)=0.56, (30,26)=0.93, (30,27)=0.78, (30,28)=0.53, (35,31)=0.91, (35,32)=0.77, (35,33)=0.53.
  * Harness temporal `code/Base/c2b_run.jl` eliminado tras la ejecucion (step 2c).

- C3: salida `npp_<ts>_{data,aggregated}.csv` + `_params.json` para cada theta (9 timestamps) en `code/Base/Experiments/`; salida de consola completa capturada, codigo de salida 0, Julia 1.12.6, codigo no modificado.
  * 9 barridos, uno por theta: 1/32, 1/16, 1/8, 1/4, 1/2, 1, 2, 4, 8.
  * 900 runs por barrido (9 puntos x 100 replicas), total 8,100 runs.
  * theta* = argmax eta = 2.0 (eta=0.744), meseta {0.5–8.0}, theta_M=2.0, theta_lo=0.5, theta_hi=8.0 (pre-extension), theta_cl=0.25.
  * H2 PASS: meseta en theta alto, colapso a theta bajo (theta <= 0.0625 -> P_sat=0 en todos los puntos).
  * Output files pattern: npp_<ts>_{data,aggregated}.csv + _params.json.

- C4: salida `npp_20261218_235457_{data,aggregated}.csv` + `_params.json` (N=31..35, 21 puntos, 4,200 runs, ~70.7 h) y `npp_20261219_212901_{data,aggregated}.csv` + `_params.json` (N=10..30, 66 puntos, 13,200 runs, ~84.7 h) en `code/Base/Experiments/`; salida de consola completa capturada, codigo de salida 0, Julia 1.12.6, codigo no modificado.
  * Total: 17,400 ejecuciones individuales (200 replicas x 87 puntos), ~155.3 h pared combinado, seed=16, theta_M=2.0, regime=linear, presupuesto S_f=10^7·N.
  * Dos partes: N=31..35 (timestamp 20261218_235457) y N=10..30 (timestamp 20261219_212901).
  * P_sat por punto: para N=31..35 va de 0.98 (N=31,b=26) a 0.355 (N=35,b=33); para N=10..30 va de 0.94 (N=29,b=25) a 0.285 (N=22,b=21). Tabla completa en EXPERIMENT_RESULTS.md.
  * Theta_M=2.0 confirmado desde C3.
  * Codigo SA4NPP_phase_diagram.jl no modificado (solo bloque main).

- C4 (fusión):
  * C4 unificado: dos bloques (N=31-35, timestamp 20261218_235457, 21 puntos, 4.200 runs, ~70.7 h; N=10-30, timestamp 20261219_212901, 66 puntos, 13.200 runs, ~84.7 h) fusionados en un único experimento con timestamp 20261220_174822.
  * Total: 17.400 runs individuales, 87 puntos (N, b), semilla 16, θ_M=2.0, regime=linear, presupuesto S_f=10⁷·N, 0 limit_hit en todos los puntos.
  * Salida: `npp_20261220_174822_{data,aggregated}.csv` + `_params.json` en `code/Base/Experiments/` con 27 columnas de data y 21 de aggregated (incluyendo `theta_hot`, `theta_cold`, `cooling_factor_used`, `elapsed_s`, `scheme`, `best_E_at_1e{k}N`).
  * Script `experiments/merge_experiments.py` modificado para soportar columnas dinámicas (nuevas columnas del parche de SA4NPP_phase_diagram.jl se conservan al fusionar).
  * Código `SA4NPP_phase_diagram.jl` no modificado en esta sesión (solo su main block ya contenía la llamada C4).

- C5: 42 configuraciones (7 ventanas × 3 estabilizaciones × 2 formas), seed=106, 100 muestras cada una, presupuesto S_s=10⁶·N.
  * Puntos: N=[30,35], b=[[27,28],[32,33]] (puntos informativos de C2b).
  * Metadatos: theta_hot, theta_cold por ventana, regime, samples, seed, checkpoint_exponents.
  * Selected: geometric W4_to_cliff_edge|LN (theta_hot=4.0, theta_cold=0.25), η̄=0.6637; logarithmic W2_plateau_upper|L1 (theta_hot=4.0, theta_cold=2.0), η̄=0.6209 (cheapest among statistically tied).
  * Output: `code/Base/Experiments/sa_windows_C5.json` y `sa_windows_C5.png`.

- C3b: 5 barridos (theta=1.0, sqrt(2)~=1.414, 2.0, 2*sqrt(2)~=2.828, 4.0), N=[30,35], b_values=[[28],[33]], samples=200, 2,000 runs total, theta_M=2.0 confirmado (sin desplazamiento con refinamiento), output files npp_20261215_{150151,162100,175251,214904,230931}_{data,aggregated}.csv + _params.json.

- Grid extension theta > 8: 4 barridos (theta=10.0, 12.0, 14.0, 16.0), mismos 9 puntos x 100 replicas, 3,600 runs total, meseta NO cerrada — eta se mantiene en [0.683, 0.719] para theta in {8,10,12,14,16}, sin colapso detectado, theta_hi >= 16.0, output files npp_20261215_{154631,175222,222325,235122}_{data,aggregated}.csv + _params.json.

- C2a: 26,000 ejecuciones individuales (200 réplicas × 130 puntos), 0 limit_hit, elapsed ~2.1 h (7565.963 s), 12 hilos, Julia 1.12.6, salida `npp_20261214_040009_{data,aggregated}.csv` + `_params.json` en `code/Base/Experiments/`, semilla 16 (campaña final), código `Exhaustive_NPP.jl` modificado (+5 líneas en main block, verificado parse limpio).
