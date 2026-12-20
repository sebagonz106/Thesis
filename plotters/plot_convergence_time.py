"""
plot_convergence_time.py

Convergence with the iterations (Metropolis; H3): how P_sat and the critical
kappa evolve with the budget t = 10^k * N sweeps, plus the mean best energy
per decade.

Inputs  : --ids  Metropolis campaign data CSVs (one per timestamp / run set)
          --ckk  CKK data CSV (seed 16) used as the existence ceiling
          --speed  optional benchmark_speed.jl JSON with S_eq(N) (time-matched budget)
          --exponents  checkpoint exponents k (budget 10^k * N sweeps), default 1..7
          --pcrit  P_sat crossing level, default 0.5
Outputs : plotters/Experiments/convergence_<tag>_<panel>.png  (one PNG per panel)
          plotters/Experiments/convergence_table_<tag>.csv     (N, b, exponent, sweeps,
          P_sat, lo, hi, P_cond, mean_best_energy)

Checkpoint discard policy: a checkpoint exponent k is kept when at least one (N, b)
point has reached P_sat >= pcrit by budget 10^k * N sweeps; exponents with no
crossing point are dropped. Points below pcrit are reported per exponent. The
surviving exponents are used by every panel.

Panels (independent, one flag each; --all or no flag runs every panel):
    --kappa              kappa_c(N, t) vs 1/N for each decade, with the Mertens
                         kappa_c(N) reference curve  (GUIDE panel b)
    --mean_best_energy   mean of best energy at budget 10^k * N per decade  (GUIDE panel e)

Usage:
    python plotters/plot_convergence_time.py --ids <c4 marcas> --ckk <CKK seed 16 marca> \
        --speed Experiments/speed_<marca>.json --exponents 1 2 3 4 5 6 7 --pcrit 0.5 --tag C4 \
        --kappa --mean_best_energy
    python plotters/plot_convergence_time.py --ids ... --ckk ... --all --no-save
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt

import npp_common as C

DEFAULT_EXPONENTS = (1, 2, 3, 4, 5, 6, 7)
PANELS = ("kappa", "mean_best_energy")


# ==============================================================================
# 1. LOADING
# ==============================================================================

def load_speed_eq(path):
    """{N: S_eq sweeps} from a benchmark_speed.jl JSON, tolerant to shape; {} if missing/unusable."""
    if path is None:
        return {}
    try:
        with open(path) as f:
            data = json.load(f)
    except Exception as exc:  # pragma: no cover - defensive I/O
        print(f"! could not read speed JSON '{path}': {exc}")
        return {}
    eq = {}
    results = data.get("results", data if isinstance(data, list) else [])
    if not isinstance(results, list):
        results = [results]
    for r in results:
        if not isinstance(r, dict):
            continue
        n = r.get("N")
        s = r.get("S_eq_sweeps", r.get("S_eq"))
        if n is None or s is None:
            continue
        try:
            eq[int(n)] = float(s)
        except (TypeError, ValueError):
            pass
    return eq


def success_within_budget(runs, exponent):
    """Success flag at budget 10^exponent * N sweeps, rebuilt from n_MCS_used (prefix property)."""
    out = runs.copy()
    limit = (10.0 ** exponent) * out["N"].to_numpy(dtype=float)
    out["success"] = out["success"].astype(bool) & (out["n_MCS_used"].to_numpy(dtype=float) <= limit)
    return out


# ==============================================================================
# 2. PER-EXPONENT TABLES
# ==============================================================================

def point_psat_table(runs, exponents):
    """P_sat (+Wilson) per (N, b) point and exponent, from n_MCS_used (prefix rebuild)."""
    rows = []
    for (N, b), g in runs.groupby(["N", "b"]):
        psat = C.psat_vs_budget(g, exponents=tuple(exponents))
        for _, r in psat.iterrows():
            rows.append(dict(N=int(N), b=int(b), exponent=int(r["exponent"]),
                             sweeps=float(r["sweeps"]), P_sat=float(r["P_sat"]),
                             lo=float(r["lo"]), hi=float(r["hi"]), n=int(r["n"])))
    return pd.DataFrame(rows)


def valid_exponents(pt, pcrit):
    """Checkpoint discard policy: keep k if at least one (N, b) point has P_sat(k) >= pcrit.

    Per kept exponent, reports which (N, b) points were excluded because they
    are below pcrit; exponents with zero crossing points are dropped entirely.
    """
    kept, dropped = [], []
    pcrit_f = float(pcrit)
    for k in sorted(pt["exponent"].unique()):
        sub = pt[pt["exponent"] == k]
        psat = sub["P_sat"].astype(float)
        crossed = sub[psat >= pcrit_f]
        below = sub[psat < pcrit_f]
        if len(crossed):
            kept.append(int(k))
            if len(below):
                pts = ", ".join(
                    f"N={int(r['N'])}, b={int(r['b'])} (P_sat={float(r['P_sat']):.3f})"
                    for _, r in below.iterrows()
                )
                print(f"[checkpoint] k={k}: excluded {len(below)} point(s) below pcrit={pcrit_f}: {pts}")
        else:
            dropped.append(int(k))
    if dropped:
        print(f"[checkpoint discard] dropped exponents {dropped} (no (N, b) crosses pcrit={pcrit_f}); "
              f"keeping {kept}")
    return kept, dropped


def cond_table(runs, ckk, exponents):
    """P_cond(t) = P(Metropolis success by budget t | perfect partition exists) per (N, b) and exponent."""
    ck = ckk[~ckk["limit_hit"].astype(bool)][["seed", "success"]].rename(columns={"success": "exists"})
    m = runs[["N", "b", "seed", "success", "n_MCS_used"]].merge(ck, on="seed", how="inner")
    m = m[m["exists"].astype(bool)].copy()
    rows = []
    for (N, b), g in m.groupby(["N", "b"]):
        n_sol = len(g)
        used = g["n_MCS_used"].to_numpy(dtype=float)
        ok = g["success"].to_numpy(dtype=bool)
        for k in exponents:
            limit = (10.0 ** k) * int(N)
            solved = int(np.sum(ok & (used <= limit)))
            lo, hi = C.wilson_interval(solved, n_sol)
            rows.append(dict(N=int(N), b=int(b), exponent=int(k), sweeps=float(limit),
                             n_solvable=n_sol, P_cond=solved / n_sol, lo=lo, hi=hi))
    return pd.DataFrame(rows)


def kc_per_decade(runs, exponents, pcrit):
    """kappa_c(N) at each checkpoint decade (success rebuilt at budget 10^k * N)."""
    out = {}
    for k in exponents:
        out[int(k)] = C.kc_by_size(success_within_budget(runs, k), p_crit=pcrit)
    return out


def ckk_kc(ckk, pcrit):
    """kappa_c^CKK(N) from the CKK ceiling (exact, non-limit_hit runs)."""
    ck = ckk[~ckk["limit_hit"].astype(bool)].copy()
    return C.kc_by_size(ck, p_crit=pcrit)


def mean_best_energy(runs, exponents):
    """Mean of best energy at budget 10^k * N per decade.

    Reads the per-run best-energy-at-budget columns best_E_at_1e{k}N from the
    per-run data CSV and averages over all (N, b) points and replicates.
    """
    out = {}
    for k in exponents:
        col = f"best_E_at_1e{k}N"
        if col in runs.columns:
            vals = pd.to_numeric(runs[col], errors="coerce").dropna()
            out[int(k)] = float(vals.mean()) if len(vals) else float("nan")
        else:
            out[int(k)] = float("nan")
    return out


# ==============================================================================
# 2b. THEORY (Mertens 2000)
# ==============================================================================

def mertens_kappa_c(N):
    """Mertens (2000) critical bit-length, Eq. (32):
    kappa_c(N) = 1 - ln(pi N / 6) / (2 N ln 2).
    """
    N = float(N)
    return 1.0 - math.log(math.pi * N / 6.0) / (2.0 * N * math.log(2.0))


# ==============================================================================
# 3. COMPUTE EVERYTHING ONCE
# ==============================================================================

def compute(runs, ckk, exponents, pcrit, speed_eq):
    """Build all per-exponent quantities; apply the checkpoint discard policy."""
    pt = point_psat_table(runs, exponents)
    kept, dropped = valid_exponents(pt, pcrit)
    exponents = kept
    pt = pt[pt["exponent"].isin(exponents)] if exponents else pt.iloc[0:0]

    kc_met = kc_per_decade(runs, exponents, pcrit)
    kc_ckk = ckk_kc(ckk, pcrit)
    ct = cond_table(runs, ckk, exponents)
    ct = ct[ct["exponent"].isin(exponents)] if exponents else ct.iloc[0:0]
    mbe = mean_best_energy(runs, exponents)

    # CKK ceiling P_CKK per (N, b) (exact existence).
    ceil = ckk[~ckk["limit_hit"].astype(bool)].groupby(["N", "b"])["success"].mean().rename("P_CKK")

    # KM inputs for solvable instances (joined on seed; excludes limit_hit).
    ck = ckk[~ckk["limit_hit"].astype(bool)][["seed", "success"]].rename(columns={"success": "exists"})
    km = runs[["N", "b", "seed", "success", "n_MCS_used"]].merge(ck, on="seed", how="inner")
    km = km[km["exists"].astype(bool)].copy()
    km_times = km["n_MCS_used"].to_numpy(dtype=float)
    km_events = km["success"].to_numpy(dtype=bool)

    return dict(pt=pt, kc_met=kc_met, kc_ckk=kc_ckk, ct=ct, mean_best_energy=mbe,
                ceil=ceil, km_times=km_times, km_events=km_events,
                exponents=exponents, pcrit=pcrit, speed_eq=speed_eq)


# ==============================================================================
# 4. PANELS (each draws into given axes; creates its own figure when axes is None)
# ==============================================================================

def _style_ax(ax, xlabel, ylabel, xlog=False, ylog=False):
    ax.grid(True, alpha=0.3, which="both")
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    if xlog:
        ax.set_xscale("log")
    if ylog:
        ax.set_yscale("log")


def panel_kappa(ax, D):
    """kappa_c(N, t) vs 1/N per decade, with the Mertens kappa_c(N) reference curve."""
    exps = D["exponents"]
    for k in sorted(exps):
        kc = D["kc_met"].get(int(k), {})
        pts = [(1.0 / N, float(val)) for N, val in kc.items()
               if val is not None and np.isfinite(val)]
        if pts:
            pts.sort()
            xs, ys = zip(*pts)
            ax.plot(xs, ys, "o-", lw=1.4, label=f"k = {k} (t = 10^{k}·N)")
    # Mertens reference: kappa_c(N) = 1 - ln(pi N / 6) / (2 N ln 2), black dashed,
    # computed at every N present in the data.
    Ns = sorted({int(N) for k in D["kc_met"] for N, v in D["kc_met"][k].items() if v is not None})
    if Ns:
        pairs = sorted((1.0 / N, mertens_kappa_c(N)) for N in Ns)
        mxs, mys = zip(*pairs)
        ax.plot(mxs, mys, "k--", lw=1.6, label="Mertens κ_c(N)")
    # CKK reference: kappa_c^CKK(N) interpolated where P_sat crosses pcrit across b
    # values (from C.kc_by_size on non-limit_hit CKK runs), black squares dashed.
    kc_ckk = D.get("kc_ckk") or {}
    ck_pts = [(1.0 / N, float(val)) for N, val in kc_ckk.items()
              if val is not None and np.isfinite(val)]
    if ck_pts:
        ck_pts.sort()
        cxs, cys = zip(*ck_pts)
        ax.plot(cxs, cys, "s--", color="black", lw=1.6, ms=5, label="CKK κ_c(N)")
    ax.set_xlabel("1 / N")
    ax.set_ylabel("κ_c")
    ax.set_title("κ_c(N, t) vs 1/N per decade", fontsize=10)
    ax.grid(True, alpha=0.3, which="both")
    ax.legend(fontsize=7)


def panel_mean_best_energy(ax, D):
    """Mean of best energy at budget 10^k * N per decade."""
    exps = D["exponents"]
    mbe = D["mean_best_energy"]
    xs, ys = [], []
    for k in sorted(exps):
        v = mbe.get(int(k), float("nan"))
        if np.isfinite(v):
            xs.append(float(k)); ys.append(v)
    if xs:
        ax.plot(xs, ys, "o-", lw=1.6, color="tab:brown")
        for x, y in zip(xs, ys):
            ax.annotate(f"{y:.1f}", (x, y), xytext=(0, 6), textcoords="offset points",
                        fontsize=7, ha="center")
    ax.set_xticks(sorted(exps))
    ax.set_xlabel("checkpoint exponent k  (budget 10^k · N sweeps)")
    ax.set_ylabel("mean best energy")
    ax.set_yscale("log")
    ax.set_title("Mean best energy per decade", fontsize=10)
    ax.grid(True, alpha=0.3, which="both")


# ==============================================================================
# 5. FIGURES
# ==============================================================================

def figure_kappa(D, out_png, show):
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    panel_kappa(ax, D)
    fig.tight_layout()
    _save(fig, out_png, show)


def figure_mean_best_energy(D, out_png, show):
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    panel_mean_best_energy(ax, D)
    fig.tight_layout()
    _save(fig, out_png, show)


def _save(fig, out_png, show):
    if out_png is not None:
        out_png.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(out_png, dpi=300, bbox_inches="tight")
        print(f"+ Plot saved: {out_png}")
    if show:
        plt.show()
    plt.close(fig)


# ==============================================================================
# 6. CLI
# ==============================================================================

def main():
    ap = argparse.ArgumentParser(description="Convergence with the iterations (Metropolis; H3).")
    ap.add_argument("--ids", nargs="+", required=True, help="Metropolis campaign data CSV timestamps")
    ap.add_argument("--ckk", required=True, help="CKK data CSV timestamp (seed 16, existence ceiling)")
    ap.add_argument("--speed", default=None, help="benchmark_speed.jl JSON with S_eq(N) (optional)")
    ap.add_argument("--exponents", nargs="+", type=int, default=list(DEFAULT_EXPONENTS),
                    help="checkpoint exponents k (budget 10^k * N sweeps)")
    ap.add_argument("--pcrit", type=float, default=0.5, help="P_sat crossing level")
    ap.add_argument("--folder", default=None, help="folder holding the run data CSVs (default: plotters/Experiments/)")
    ap.add_argument("--tag", default="convergence", help="output file tag")
    ap.add_argument("--show", "-s", action="store_true")
    ap.add_argument("--no-save", action="store_true", help="do not write PNGs / CSV")
    ap.add_argument("--kappa", action="store_true", help="panel: kappa_c(N, t) vs 1/N per decade")
    ap.add_argument("--mean_best_energy", action="store_true",
                    help="panel: mean best energy per decade")
    ap.add_argument("--all", action="store_true", help="run every panel")
    args = ap.parse_args()

    selected = {p for p in PANELS if getattr(args, p)}
    if args.all or not selected:
        selected = set(PANELS)

    matplotlib.use("TkAgg" if args.show else "Agg")  # noqa: E402  (backend set before any figure)

    runs = C.load_runs(args.ids, folder=args.folder)
    if runs.empty:
        raise ValueError("no runs loaded from the given --ids files")
    ckk = C.load_runs([args.ckk], folder=args.folder)
    if ckk.empty:
        raise ValueError("no runs loaded from the --ckk file")

    D = compute(runs, ckk, args.exponents, args.pcrit, load_speed_eq(args.speed))

    # Convergence table: N, b, exponent, sweeps, P_sat, lo, hi, P_cond, mean_best_energy.
    table = D["pt"][["N", "b", "exponent", "sweeps", "P_sat", "lo", "hi"]].copy()
    ct = D["ct"][["N", "b", "exponent", "P_cond"]]
    table = table.merge(ct, on=["N", "b", "exponent"], how="left")
    table["mean_best_energy"] = table["exponent"].map(D["mean_best_energy"])
    table = table.sort_values(["N", "b", "exponent"]).reset_index(drop=True)

    out_dir = C.FOLDER_PATH
    out_dir.mkdir(parents=True, exist_ok=True)

    if not args.no_save:
        table_path = out_dir / f"convergence_table_{args.tag}.csv"
        table.to_csv(table_path, index=False)
        print(f"+ Table saved: {table_path}")

    saver = lambda panel, figfn: figfn(out_dir / f"convergence_{args.tag}_{panel}.png") if not args.no_save else figfn(None)

    if "kappa" in selected:
        saver("kappa", lambda png: figure_kappa(D, png, args.show))
    if "mean_best_energy" in selected:
        saver("mean_best_energy", lambda png: figure_mean_best_energy(D, png, args.show))

if __name__ == "__main__":
    main()
