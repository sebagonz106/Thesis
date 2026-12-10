# T0_calibration — initial temperature and cooling of Simulated Annealing for the NPP

Independent study (outside the thesis experimental design until its results justify including it) of the **initial temperature `T0`** of Simulated Annealing (SA) for the Number Partitioning Problem (NPP) and of its influence on the success probability under slow cooling schedules.

| File | Purpose |
|---|---|
| `T0_calibration_SA4NPP.jl` | Self-contained experiment code (standard library only). |
| `check_equivalence.jl` | Verifies that the reference scheme `ref` reproduces, bit by bit, the SA of the main campaign. |
| `README.md` | This document. |

Outputs are written to `Experiments/` next to the script (kept separate from the main campaign's folder; add it to `.gitignore` if raw data are not versioned).

---

## 1. Why this study exists

The main campaign (`SA4NPP_phase_diagram.jl`) uses `T0 = sum(numbers) / (4N)` (the mean element divided by four), a value fixed empirically, together with a cooling so slow that, within the budget, the temperature is practically constant (geometric factor `alpha = 1 - 2^-53`: the relative change of `T` over `3.5 * 10^8` stages is below `10^-7`). The reported SA thresholds are therefore conditional on that choice. This study answers three questions:

1. Which temperatures are "hot" and "frozen" for the NPP ensemble when measured through the **acceptance rate** (Johnson et al.'s criterion, adapted to equilibrium)?
2. Is `theta = 1/4` a good *constant* temperature, i.e. is it on a maximum, on a plateau, or at the edge of a cliff of `P_sat(theta)`?
3. With the **same budget** as the main campaign, does a calibrated annealing (from a hot to a frozen temperature) increase the success probability?

If the answers are negative, the main campaign is kept unchanged and only the plateau found in question 2 is documented as a justification of `theta = 1/4`. If positive, the three stages below are written up as an additional calibration experiment of the design chapter.

## 2. Requirements and quick start

* Julia (tested with 1.13.4; no packages beyond the standard library). Launch with threads: `julia -t auto ...`.
* Place this folder inside the directory that contains `SA4NPP_phase_diagram.jl` (the default path of `check_equivalence.jl` is `../SA4NPP_phase_diagram.jl`; otherwise pass the path as first argument).

Recommended order:

```bash
julia check_equivalence.jl                                  # 0. sanity: ref == main campaign (needs the JSON package, as the main campaign does)
julia -t auto T0_calibration_SA4NPP.jl selftest              # 0. end-to-end smoke test (seconds)
julia -t auto T0_calibration_SA4NPP.jl pilot                 # 1. speed of your machine + worst-case run times
julia -t auto T0_calibration_SA4NPP.jl acceptance            # 2. calibration (minutes); prints a --schemes suggestion
julia -t auto T0_calibration_SA4NPP.jl scan                  # 3. constant-theta scan (hours)
julia -t auto T0_calibration_SA4NPP.jl compare --schemes=ref,const:0.5,anneal:1.25:0.03:1,anneal:1.25:0.03:10   # 4. influence (tens of hours)
```

Run `julia T0_calibration_SA4NPP.jl` without arguments for the usage line. All options are `--key=value`; lists are comma separated and fractions (`1/16`) are accepted:

| Option | Default | Stage | Meaning |
|---|---|---|---|
| `--N` | `30,35` (`acceptance`: `20,25,30`) | all | sizes |
| `--b-offsets` | `6,4,2` (`acceptance`: `3,2,1`) | all | `b = N - offset` |
| `--samples` | `100` | `scan`, `compare` | replicas per point and scheme |
| `--seed` | `16` | all | master seed (same as the main campaign) |
| `--theta-grid` | `1/16,1/8,1/4,1/2,1,2` (`acceptance`: `1/64 ... 4`) | `scan`, `acceptance` | dimensionless temperatures |
| `--budget-per-N` | `10^6` (`scan`), `10^7` (`compare`) | `scan`, `compare` | sweep cap per element; total cap `= budget * N` |
| `--ninst`, `--sweeps` | `20`, `20000` | `acceptance` | instances and sweeps per instance |
| `--schemes` | `ref,const:0.5,anneal:1.3:0.04:1,anneal:1.3:0.04:10` | `compare` | temperature schemes (section 4.3) |
| `--pilot-sweeps` | `200000` | `pilot` | sweeps per speed measurement |

The default points of `scan`/`compare` (`N = 30, 35`; `kappa = 0.80`–`0.94`) lie where the main campaign's SA starts to fall short of the exact algorithm. Choose them from your own data: where SA and the exact algorithm coincide, every scheme saturates at the probability that a perfect partition exists and there is nothing to improve (see 3.2).

## 3. Scientific background

### 3.1 Physics

**Energy and moves.** For `numbers = (a_1,...,a_N)` and signs `s_i = ±1`, `X = sum_i s_i a_i` and `E = |X|`. A move flips one sign chosen uniformly and is accepted with the Metropolis probability `min(1, exp(-ΔE/T))` (Metropolis et al., 1953; Kirkpatrick et al., 1983). Flipping `s_i` changes `X` by `-2 s_i a_i`, so `|ΔE| <= 2 a_i` and, because the parity of `X` is conserved, every `ΔE` is an even integer: below `T ~ 1` the dynamics is completely frozen.

**Dimensionless temperature.** The elements are uniform in `{0,...,2^b - 1}`, so all energy increments scale with `2^b`. The natural variable is `theta = T / <a>`, with `<a> = (1/N) sum_i a_i ≈ 2^(b-1)`; then `T0 = theta <a> ≈ theta 2^(b-1)`. The main campaign corresponds to `theta = 1/4` (`T0 ≈ 2^(b-3)`). Using `theta` makes calibrations transferable across `b` and `N`; the `acceptance` stage tests this transferability.

**Flat density of states at low energy.** The number of sign assignments with `X` in a window around 0 is, to good approximation, `2^N` times a Gaussian density of standard deviation `sigma ≈ 2^b sqrt(N/3)`; for `E = |X| << sigma` the density of states in `E` is flat. A Boltzmann weight `exp(-E/T)` over a flat density gives an exponential distribution, hence at equilibrium

```
<E> ≈ T      i.e.      <E> / <a> ≈ theta.
```

This is used as an **equilibration diagnostic**: where the measured `<E>/<a>` follows `theta`, the chain samples the equilibrium distribution; at large `theta` it falls below `theta` (the Gaussian envelope is reached) and at small `theta` it departs from `theta` because the dynamics is no longer equilibrated within the run (glassy regime).

**Acceptance as the thermometer.** Johnson et al. (1991, Part II) set the initial temperature so that an initial acceptance ratio `INITPROB = 0.5` is obtained (estimated from uphill moves of initial random solutions) and declare the system frozen when the acceptance falls below about 1 % without improvement. For the NPP the random-start estimate is misleading: from a random state `|X| >> a_i` and half of the moves are downhill by construction, so the acceptance is overstated (a literal application gives `theta ≈ 2.6`, whose equilibrium acceptance is about 70 %, not 50 %). The `acceptance` stage therefore measures the acceptance **at equilibrium** (first 20 % of the sweeps discarded) and defines `theta_hot` (acceptance 0.5) and `theta_cold` (acceptance 0.02, and 0.01 as a stricter check).

**Why a plateau and a cliff are expected (heuristic, tested by the `scan` stage).** Following Mertens (1998, 2001), the NPP energy levels behave statistically as those of a random energy model: neighboring configurations are uncorrelated at low energy ("golf-course" landscape) and the search is closer to sampling than to descent. Under that picture the probability that an *independent* equilibrium configuration has `E <= 1` grows as `T` decreases (it is proportional to `1/T` for a flat density of states), while the time needed to decorrelate grows when `T` decreases (activation over barriers of order `a_i`). The product of both effects yields a broad optimum at intermediate `theta` and a sharp collapse when the chain freezes. The measured shape, not this argument, is what the study uses.

**Cooling coefficient.** For a geometric schedule with one sweep per temperature, `T_k = T0 rho^k` and `rho = (theta_cold / theta_hot)^(1/(L-1))` over `L` stages. The cooling is fully characterized by the number of e-folds `Lambda = ln(theta_hot / theta_cold)` (≈ 3.6–3.7 with the calibrated values) and `1 - rho ≈ Lambda / L`. The main campaign has `Lambda ≈ 0`. Hajek (1988) proves convergence to the global minima for logarithmic schedules under an asymptotic condition (`sum_k exp(-d*/T_k) = ∞`, with `d*` the largest depth of non-global local minima); it says nothing about finite budgets, which is why the schedule is calibrated empirically here.

**Cycles.** `anneal:<hot>:<cold>:<m>` splits the budget `S` into `m` cycles of `S/m` sweeps, reheating to `theta_hot` at the start of each. Because the chain at `theta_hot` decorrelates within a few sweeps, each cycle is an approximately independent attempt, so `m` cycles trade the length of each cooling for the number of attempts: with success probability `p(S)` per attempt, `P ≈ 1 - (1 - p(S/m))^m`, which improves on a single long cooling when `p` grows sublinearly with `S`.

### 3.2 Statistics

* **Success probability.** `P_sat` is the fraction of replicas with `best_energy <= 1.1`; its standard error is `sqrt(P(1-P)/R)` (≤ 0.05 for `R = 100`). For `P` near 0 or 1 prefer a Wilson interval to the normal approximation.
* **Paired design.** For a given `(N, b, sample)` the instance **and** the initial random state are identical across schemes (same seed `seed + hash((N,b,s)) % 10^9`, instance generated first, then the initial state). The success indicators are therefore paired and the relevant information is in the *discordant pairs*: `n_scheme_only` (solved by the scheme and not by `ref`) and `n_ref_only`. Under the null hypothesis each discordant pair is equally likely to fall either way, so the exact two-sided **sign test** (equivalently, the exact McNemar test) is a binomial test with `p = 1/2` on `n = n_scheme_only + n_ref_only` trials. Pairing removes the instance-to-instance variability and is far more powerful than comparing two independent `P_sat`.
* **Multiplicity.** Many tests are performed (points × schemes). Use Holm or Bonferroni corrections when quoting individual p-values; the decision criterion below additionally requires consistency across points.
* **Ceiling effect.** `P_sat` cannot exceed the probability that a perfect partition exists. The exact algorithm of the main campaign uses the same seed formula, so, if its per-run data are available with their `(N, b, sample)` or seed identifiers and the Julia version is the same, its per-instance result can be joined to compute the ceiling and the conditional success rate `P(SA succeeds | a perfect partition exists)`. When `ref` already equals the ceiling at a point, that point cannot discriminate between schemes.
* **Censoring of the cost.** `n_MCS_used` equals the cap for failed runs, so its mean is a lower bound of the true mean cost. Compare costs conditional on success, or use restricted means / Kaplan–Meier estimates, not raw means including failures.
* **Calibration estimates.** Acceptance rates are averaged over instances (each instance after burn-in); report `std/sqrt(ninst)` as uncertainty. `theta_hot` and `theta_cold` are interpolated linearly in `log(theta)`; `NaN` means the grid does not bracket the target (extend `--theta-grid`).

## 4. Stages: usage and interpretation (in the order they should be read)

### 4.0 `selftest` and `check_equivalence.jl`

`selftest` runs every stage with minimal budgets (N = 10, 12). `check_equivalence.jl` compares `ref` with `simulated_annealing_geometric` of the main campaign over 360 replicas around the transition (successes and failures), requiring identical instance, best energy, success flag, sweeps and `T0`. The scheme `ref` is only a valid control if this passes; the validation run of this code reported 0 differences in 360 replicas (53 successes).

### 4.1 `pilot`

Measures single-thread flip attempts per second with a temperature at which no run succeeds (worst case) and projects the worst-case wall-clock time of `scan` and `compare` for the requested `N`, `b-offsets`, `samples` and the number of threads. In the validation environment the speed was ≈ `6 * 10^7` attempts/s per thread (N = 20–35); the cost of a failing run is `n_MCS_limit * N` attempts. Projections are upper bounds because successful runs stop early. To reduce cost: fewer `--samples`, a single `--N`, fewer schemes.

### 4.2 `acceptance`

Output: a table of equilibrium acceptance and `<E>/<a>` versus `theta` per `N`, the interpolated `theta_hot`, `theta_cold` (0.02 and 0.01), the number of e-folds and a ready-to-use `--schemes` line. How to read it, in order:

1. **Transferability.** At each `theta`, the acceptance should coincide across `N` (differences of one or two hundredths are sampling noise). If not, `theta` is not a good universal variable and `T0` must be calibrated per `(N, b)`.
2. **Equilibration diagnostic.** `<E>/<a>` should follow `theta` for roughly `1/8 <= theta <= 1`. Systematic departures at low `theta` mark the onset of non-equilibrium (glassy) dynamics; acceptance values there are time averages after a 20 % burn-in, not equilibrium values.
3. **Calibrated temperatures.** `theta_hot` is the temperature of 50 % equilibrium acceptance and `theta_cold` that of 2 % (the 1 % value must be close or the grid must be refined). Compare them with the main campaign (`theta = 0.25`, acceptance of about 12 %): the main campaign sits well below `theta_hot` and above `theta_cold`.
4. **Cooling window.** `Lambda = ln(theta_hot/theta_cold)`: the interesting temperature range spans only a few e-folds, so `1 - rho ≈ Lambda / S` is of order `10^-8` for `S = 3 * 10^8`.

Reference values from the validation runs (N = 20 and 30, 8–12 instances, 5 000–8 000 sweeps; yours should agree within sampling error): acceptance ≈ 0.12 at `theta = 1/4`, `theta_hot ≈ 1.25`, `theta_cold(0.02) ≈ 0.03`, `Lambda ≈ 3.6–3.7`, and `<E>/<a> ≈ 0.25, 0.49, 0.94` at `theta = 1/4, 1/2, 1`.

### 4.3 `scan` (constant temperature)

Output: for each point `(N, b)` and `theta`, `P_sat`, standard error and mean sweeps. How to read it:

1. **Shape of `P_sat(theta)`.** Expect (to be confirmed) a collapse below some `theta*` (frozen chain) and a plateau above it. Differences within about two standard errors are not meaningful.
2. **Position of `theta = 1/4`.** Edge of the cliff, plateau, or maximum? This is the justification (or criticism) of the main campaign's choice.
3. **Cost.** Among the plateau values, the lower mean sweeps (restricted to successful runs, see 3.2) indicates the more efficient temperature. Choose `theta_const` as the centre of the plateau (not the noisy arg-max) and use it as the `const:<theta>` scheme in `compare`.
4. **Ceiling.** If all plateau values give the same `P_sat`, check whether that equals the existence probability (section 3.2); if so choose larger `N` or `b` before drawing conclusions.

The budget of this stage (`10^6 * N` sweeps by default) is deliberately lower than the main campaign's; it ranks temperatures, it does not measure thresholds.

### 4.4 `compare` (influence of `T0` with slow cooling and the main campaign's budget)

Schemes (`--schemes`, comma separated):

| Specification | Meaning |
|---|---|
| `ref` | Main campaign: `theta = 1/4`, `alpha = 1 - 2^-53`, one sweep per temperature. |
| `const:<theta>` | Constant temperature `theta <a>`. |
| `anneal:<theta_hot>:<theta_cold>:<cycles>` | Geometric cooling from `theta_hot` to `theta_cold` in `cycles` consecutive cycles of `S/cycles` sweeps; reheat at each cycle start; state kept. |

The budget is `10^7 * N` sweeps by default (the main campaign's), so the worst-case cost equals that of the main campaign per scheme and successful runs stop early. Reading the printed summary and `*_aggregated.csv`, in order:

1. **Ceiling check.** If `ref` already attains the existence probability at a point, ignore the point.
2. **Effect size.** `P_sat(scheme) - P_sat(ref)` with its standard error.
3. **Paired evidence.** `n_scheme_only`, `n_ref_only` and the sign-test p-value. A scheme is better only if `n_scheme_only >> n_ref_only` with a small p-value (after multiplicity control).
4. **Cost.** Mean sweeps (conditional on success) and the fraction of runs that hit the cap.
5. **Decision criterion (fixed before seeing results).** The calibration is *promising* if some calibrated scheme exceeds `ref` by at least 0.10 in `P_sat` in half or more of the informative points with `p < 0.05`, or if it shifts the `P_sat = 1/2` crossing by at least `1/N`. Otherwise keep the main campaign unchanged.

Typical outcomes and consequences:

| Outcome | Interpretation | Action |
|---|---|---|
| No scheme differs from `ref` | `theta = 1/4` is on the plateau and cooling does not help | Keep the campaign; cite the plateau from `scan` as justification of `T0`. |
| `const:<theta>` > `ref`, `anneal` ≈ `const` | Only the temperature level matters | Re-run the SA part of the campaign with the better `theta` (cost: tens to hundreds of hours). |
| `anneal` (1 cycle) > `ref` and `const` | Cooling through the freezing window helps | Adopt the calibrated schedule; document `theta_hot`, `theta_cold`, `rho`. |
| `anneal` with many cycles > single cycle | Restarts matter: SA acts as repeated sampling | Report the number of cycles as an additional parameter. |
| `ref` ≥ every other scheme | The main campaign's choice is already (near) optimal | Keep it. |

## 5. Output files

Every stage writes three files, `T0cal_<stage>_<timestamp>_*`, to `Experiments/`.

| File | Content |
|---|---|
| `*_data.csv` | One row per run (`scan`, `compare`: `N,b,kappa,scheme,sample,seed,success,best_energy,n_MCS_used,T0,T_final,n_MCS_limit`; `acceptance`: `N,b,theta,instance,acceptance,E_over_mean_a`). Written block by block, so partial results survive an interruption. |
| `*_aggregated.csv` | `scan`, `compare`: `N,b,kappa,scheme,count,P_sat,stderr_P_sat,mean_MCS_used,mean_best_energy,n_scheme_only,n_ref_only,p_sign_test` (the last three only when `ref` is among the schemes and the row is not `ref`). `acceptance`: `N,b,theta,mean_acceptance,std_acceptance,mean_E_over_mean_a`. |
| `*_params.json` | Full configuration, elapsed time, threads, Julia version and, for `acceptance`, the interpolated temperatures. |

`T_final` is the temperature at the end of the run (cosmetic: it includes one additional cooling step after the last sweep).

## 6. Reproducibility and limitations

* Per-run seeds use `hash`, which is guaranteed stable only within a Julia version: instances coincide with those of the main campaign only if the same Julia version is used. Comparisons *between schemes* are valid regardless, because they share the seeds within a run.
* Results do not depend on the number of threads (one `MersenneTwister` per replica).
* The `acceptance` stage measures acceptance after a fixed relaxation of 20 % of the sweeps; at low `theta` this is an operational definition, not a strict equilibrium value.
* The scheme space is deliberately small (geometric, one sweep per temperature, optional cycles, a single `theta_hot`/`theta_cold` pair). A negative result applies to that space.
* Default points use `N = 30, 35`; they are expensive in the failing regime. Use `pilot` first and reduce `--samples` or `--N` if needed.
* The BigInt path (`b > 100`) is not exercised by these stages.

## 7. If the results are promising: integration into the thesis

Add to the design chapter (SA subsection) a short calibration paragraph: the dimensionless temperature `theta = T / <a>`, the acceptance-based definition of `theta_hot` and `theta_cold`, the transferability check across `N`, and the schedule coefficient `rho`; add the `scan` and `compare` results to the results chapter, and update the experimental campaign only if the decision criterion of section 4.4 is met. If not promising, add one sentence to the design chapter reporting that `theta = 1/4` lies on the plateau of the constant-temperature scan.

## References

* Johnson, D. S., Aragon, C. R., McGeoch, L. A., Schevon, C. (1991). Optimization by simulated annealing: An experimental evaluation; Part II, graph coloring and number partitioning. *Operations Research* 39(3), 378–406.
* Kirkpatrick, S., Gelatt, C. D., Vecchi, M. P. (1983). Optimization by simulated annealing. *Science* 220, 671–680.
* Metropolis, N., Rosenbluth, A. W., Rosenbluth, M. N., Teller, A. H., Teller, E. (1953). Equation of state calculations by fast computing machines. *J. Chem. Phys.* 21, 1087–1092.
* Mertens, S. (1998). Phase transition in the number partitioning problem. *Phys. Rev. Lett.* 81, 4281–4284.
* Mertens, S. (2001). A physicist's approach to number partitioning. *Theor. Comput. Sci.* 265, 79–108.
* Hajek, B. (1988). Cooling schedules for optimal annealing. *Math. Oper. Res.* 13(2), 311–329.
