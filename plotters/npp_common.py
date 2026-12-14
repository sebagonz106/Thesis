"""
npp_common.py

Shared statistical helpers for the Metropolis / windowed-SA analysis scripts
(plot_theta_screening.py, plot_sa_windows.py, plot_convergence_time.py, plot_tts_scaling.py,
paired_compare.py, select_points_from_ckk.py). Standard library + numpy + pandas only.

Conventions (identical to the existing plotters):
    * experiment files live in ./Experiments next to the script;
    * `npp_<timestamp>_{data,aggregated}.csv` / `_params.json`;
    * one run is identified by its `seed` (seed + hash((N, b, sample)) % 10^9), which is the
      same for every algorithm and scheme -> it is the pairing key between experiments.
"""

import math
import re
from pathlib import Path

import numpy as np
import pandas as pd

FOLDER_PATH = Path(__file__).parent / "Experiments"
TIMESTAMP_RE = re.compile(r"npp_(\d{8}_\d{6})_data\.csv$")


# ==============================================================================
# 1. LOADING
# ==============================================================================

def resolve_data_csv(identifier, folder=None):
    """Path of npp_<identifier>_data.csv; identifier may be a timestamp, a basename or a path."""
    folder = Path(folder) if folder else FOLDER_PATH
    p = Path(str(identifier))
    if p.is_file():
        return p
    name = str(identifier).strip()
    if name.endswith("_data.csv"):
        cand = folder / name
    elif name.startswith("npp_"):
        cand = folder / f"{name}_data.csv"
    else:
        cand = folder / f"npp_{name}_data.csv"
    if not cand.exists():
        raise FileNotFoundError(f"No data CSV matching '{identifier}' in {folder}")
    return cand


def load_runs(identifiers, folder=None):
    """Concatenate several data CSVs; adds a `source` column (timestamp of each file)."""
    frames = []
    for ident in identifiers:
        path = resolve_data_csv(ident, folder)
        df = pd.read_csv(path)
        m = TIMESTAMP_RE.search(path.name)
        df["source"] = m.group(1) if m else path.stem
        frames.append(df)
    return pd.concat(frames, ignore_index=True)


def success_time(df):
    """Sweeps (SA) or nodes (CKK) used by each run: n_MCS_used or nodes_visited."""
    col = "n_MCS_used" if "n_MCS_used" in df.columns else "nodes_visited"
    return df[col].to_numpy(dtype=float)


# ==============================================================================
# 2. BINOMIAL / PAIRED STATISTICS
# ==============================================================================

def wilson_interval(k, n, z=1.96):
    """Wilson score interval for a binomial proportion (preferred to Wald near 0 or 1)."""
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    den = 1.0 + z * z / n
    centre = (p + z * z / (2 * n)) / den
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (max(0.0, centre - half), min(1.0, centre + half))


def sign_test_p(n_a_only, n_b_only):
    """Exact two-sided sign test (binomial, p = 1/2) on the discordant pairs."""
    n = n_a_only + n_b_only
    if n == 0:
        return 1.0
    k = min(n_a_only, n_b_only)
    tail = sum(math.comb(n, j) for j in range(k + 1)) / 2 ** n
    return min(1.0, 2.0 * tail)


def paired_table(runs_a, runs_b, key="seed"):
    """
    Inner join of two sets of runs on `seed`, keeping success flags.
    Rows: N, b, seed, success_a, success_b. Both inputs must come from the same (N, b) points.
    """
    a = runs_a[["N", "b", key, "success"]].rename(columns={"success": "success_a"})
    b = runs_b[[key, "success"]].rename(columns={"success": "success_b"})
    m = a.merge(b, on=key, how="inner")
    m["success_a"] = m["success_a"].astype(bool)
    m["success_b"] = m["success_b"].astype(bool)
    return m


def paired_summary(m):
    """
    Paired comparison A - B from the output of `paired_table` (one point or pooled).
    Returns a dict: n, n_a_only, n_b_only, delta (= P_A - P_B), se, ci95 (Wald, paired), p_sign.
    """
    n = len(m)
    a_only = int((m["success_a"] & ~m["success_b"]).sum())
    b_only = int((~m["success_a"] & m["success_b"]).sum())
    delta = (a_only - b_only) / n if n else float("nan")
    var = (a_only + b_only - (a_only - b_only) ** 2 / n) / n ** 2 if n else float("nan")
    se = math.sqrt(max(var, 0.0)) if n else float("nan")
    return dict(n=n, n_a_only=a_only, n_b_only=b_only, delta=delta, se=se,
                ci95=(delta - 1.96 * se, delta + 1.96 * se), p_sign=sign_test_p(a_only, b_only))


def holm_adjust(pvals):
    """Holm step-down adjusted p-values (same order as the input)."""
    p = np.asarray(pvals, dtype=float)
    order = np.argsort(p)
    adj = np.empty_like(p)
    running = 0.0
    m = len(p)
    for rank, idx in enumerate(order):
        running = max(running, (m - rank) * p[idx])
        adj[idx] = min(1.0, running)
    return adj


# ==============================================================================
# 3. TIME-RESOLVED SUCCESS (constant temperature only: runs are prefixes of each other)
# ==============================================================================

def psat_vs_budget(runs, exponents=(2, 3, 4, 5, 6, 7)):
    """
    P_sat(t) for t = 10^k * N sweeps, rebuilt from n_MCS_used of ONE run per replica.
    Valid only when the temperature does not depend on the cap (cooling_strategy == "constant"
    or the legacy isothermal geometric runs): a run with a smaller cap is then an exact prefix
    of the run with the larger cap. Do NOT use it for windowed SA (the schedule depends on S).
    Returns a DataFrame indexed by exponent with P_sat, Wilson bounds and the number of runs.
    """
    N = runs["N"].iloc[0]
    t = success_time(runs)
    ok = runs["success"].to_numpy(dtype=bool)
    rows = []
    for k in exponents:
        limit = 10 ** k * N
        hits = int(np.sum(ok & (t <= limit)))
        lo, hi = wilson_interval(hits, len(runs))
        rows.append(dict(exponent=k, sweeps=limit, P_sat=hits / len(runs), lo=lo, hi=hi, n=len(runs)))
    return pd.DataFrame(rows)


def expected_cost_per_success(runs):
    """
    Total sweeps spent (successes and failures) divided by the number of successes:
    the cost of one solution if runs were repeated until success. Unbiased by the cap, unlike the
    mean sweeps of successful runs. Returns inf if there are no successes.
    """
    t = success_time(runs)
    k = int(runs["success"].astype(bool).sum())
    return float("inf") if k == 0 else float(t.sum() / k)


def kaplan_meier(times, events):
    """Kaplan-Meier survival curve S(t) for right-censored data (event False = censored)."""
    times = np.asarray(times, dtype=float)
    events = np.asarray(events, dtype=bool)
    order = np.argsort(times)
    times, events = times[order], events[order]
    n_at_risk = len(times)
    surv = 1.0
    out_t, out_s = [0.0], [1.0]
    i = 0
    while i < len(times):
        t = times[i]
        j = i
        d = 0
        while j < len(times) and times[j] == t:
            d += int(events[j])
            j += 1
        if d > 0:
            surv *= 1.0 - d / n_at_risk
            out_t.append(t)
            out_s.append(surv)
        n_at_risk -= (j - i)
        i = j
    return np.array(out_t), np.array(out_s)


# ==============================================================================
# 4. CRITICAL kappa, CEILING AND POINT SELECTION
# ==============================================================================

def crossing(kappas, p_sat, p_crit=0.5):
    """Linear-interpolation crossing of p_sat(kappa) = p_crit (same rule as plot_k_vs_N.py)."""
    k = np.asarray(kappas, dtype=float)
    p = np.asarray(p_sat, dtype=float)
    order = np.argsort(k)
    k, p = k[order], p[order]
    for i in range(len(k) - 1):
        y0, y1 = p[i] - p_crit, p[i + 1] - p_crit
        if y0 * y1 <= 0 and y0 != y1:
            return float(k[i] + (-y0 / (y1 - y0)) * (k[i + 1] - k[i]))
    return None


def kc_by_size(runs, p_crit=0.5):
    """kappa_c(N) from per-run data (groups by N, b)."""
    out = {}
    for N, g in runs.groupby("N"):
        pts = g.groupby("b").agg(kappa=("kappa_actual", "first"), P=("success", "mean"))
        out[int(N)] = crossing(pts["kappa"], pts["P"], p_crit)
    return out


def bootstrap_kc(runs, n_boot=1000, p_crit=0.5, seed=0):
    """Percentile bootstrap (replicas resampled within each b) of kappa_c(N)."""
    rng = np.random.default_rng(seed)
    result = {}
    for N, g in runs.groupby("N"):
        groups = [(b, gg["kappa_actual"].iloc[0], gg["success"].to_numpy(dtype=float))
                  for b, gg in g.groupby("b")]
        vals = []
        for _ in range(n_boot):
            ks, ps = [], []
            for _, kappa, s in groups:
                ks.append(kappa)
                ps.append(rng.choice(s, size=len(s), replace=True).mean())
            kc = crossing(ks, ps, p_crit)
            if kc is not None:
                vals.append(kc)
        result[int(N)] = (np.percentile(vals, [2.5, 50, 97.5]) if vals else None, len(vals) / n_boot)
    return result


def ckk_ceiling(ckk_runs):
    """Per-run existence of a perfect partition from CKK (exact unless limit_hit): seed -> bool."""
    return ckk_runs.set_index("seed")["success"].astype(bool)


def conditional_success(runs, ckk_runs):
    """
    P(success | a perfect partition exists) per (N, b), joining on seed.
    Returns a DataFrame: N, b, n_solvable, P_cond, lo, hi (Wilson).
    Runs whose CKK search was truncated (limit_hit) are dropped: their existence is unknown.
    """
    ck = ckk_runs[~ckk_runs["limit_hit"].astype(bool)][["seed", "success"]].rename(columns={"success": "exists"})
    m = runs[["N", "b", "seed", "success"]].merge(ck, on="seed", how="inner")
    m = m[m["exists"].astype(bool)]
    rows = []
    for (N, b), g in m.groupby(["N", "b"]):
        k, n = int(g["success"].sum()), len(g)
        lo, hi = wilson_interval(k, n)
        rows.append(dict(N=int(N), b=int(b), n_solvable=n, P_cond=k / n, lo=lo, hi=hi))
    return pd.DataFrame(rows)


def select_points_from_ckk(ckk_aggregated, targets=(0.9, 0.7, 0.5), sizes=None):
    """
    For each N pick the b whose CKK P_sat is closest to each target (the "informative points"
    rule: neither saturated nor empty), without any reference to SA/Metropolis results.
    Returns a DataFrame N, target, b, kappa, P_ckk.
    """
    rows = []
    for N, g in ckk_aggregated.groupby("N"):
        if sizes is not None and int(N) not in sizes:
            continue
        g = g.sort_values("b")
        used = set()
        for tgt in targets:
            idx = (g["P_sat"] - tgt).abs().idxmin()
            if int(g.loc[idx, "b"]) in used:        # avoid duplicates: take next closest unused
                cand = g[~g["b"].isin(used)]
                if cand.empty:
                    continue
                idx = (cand["P_sat"] - tgt).abs().idxmin()
                row = cand.loc[idx]
            else:
                row = g.loc[idx]
            used.add(int(row["b"]))
            rows.append(dict(N=int(N), target=tgt, b=int(row["b"]), kappa=float(row["kappa_actual"]),
                             P_ckk=float(row["P_sat"])))
    return pd.DataFrame(rows)
