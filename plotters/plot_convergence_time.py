"""
plot_convergence_time.py

Convergence with the iterations (Metropolis; H3): how P_sat, the critical
kappa and the conditional success evolve with the budget t = 10^k * N sweeps.

Inputs  : --ids  Metropolis campaign data CSVs (one per timestamp / run set)
          --ckk  CKK data CSV (seed 16) used as the existence ceiling
          --speed  optional benchmark_speed.jl JSON with S_eq(N) (time-matched budget)
          --exponents  checkpoint exponents k (budget 10^k * N sweeps), default 1..7
          --pcrit  P_sat crossing level, default 0.5
Outputs : plotters/Experiments/convergence_<tag>_<panel>.png  (one PNG per panel)
          plotters/Experiments/convergence_table_<tag>.csv     (N, b, exponent, sweeps,
          P_sat, lo, hi, P_cond)

Checkpoint discard policy: a checkpoint exponent k is kept only when EVERY (N, b)
point has reached P_sat >= pcrit by budget 10^k * N sweeps; otherwise k is dropped
("drop exponent k if any (N, b) lacks the P_sat crossing at pcrit"). The surviving
exponents are used by every panel.

Panels (independent, one flag each; --all or no flag runs every panel):
    --classic  P_sat(t) per (N, b) point with Wilson band, CKK ceiling hline and
               vertical mark at S_eq(N)  (GUIDE panel a)
    --breach   gap Δκ(N, t) = κ_c^CKK(N) − κ_c^Met(N, t) vs log10 t  (GUIDE panel c)
    --kappa    κ_c(N, t) vs 1/N for each decade, with κ_c^CKK(N) and a reference  (GUIDE panel b)
    --median   median of best energy per decade (columns best_E_at_1e{k}N)  (GUIDE panel e)
    --cond     P_cond(t) with Wilson band + Kaplan–Meier of solvable instances  (GUIDE panel d)

Usage:
    python plotters/plot_convergence_time.py --ids <c4 marcas> --ckk <CKK seed 16 marca> \
        --speed Experiments/speed_<marca>.json --exponents 1 2 3 4 5 6 7 --pcrit 0.5 --tag C4 --show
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
PANELS = ("classic", "breach", "kappa", "median", "cond")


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
    """Checkpoint discard policy: keep k only if all (N, b) have P_sat(k) >= pcrit."""
    kept, dropped = [], []
    for k in sorted(pt["exponent"].unique()):
        sub = pt[pt["exponent"] == k]
        if len(sub) and float(sub["P_sat"].min()) >= float(pcrit):
            kept.append(int(k))
        else:
            dropped.append(int(k))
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


def median_energy(runs, exponents):
    """Median of best energy per decade from columns best_E_at_1e{k}N (pooled over runs)."""
    out = {}
    for k in exponents:
        col = f"best_E_at_1e{k}N"
        if col in runs.columns:
            vals = pd.to_numeric(runs[col], errors="coerce").dropna()
            out[int(k)] = float(vals.median()) if len(vals) else float("nan")
        else:
            out[int(k)] = float("nan")
    return out


# ==============================================================================
# 3. COMPUTE EVERYTHING ONCE
# ==============================================================================

def compute(runs, ckk, exponents, pcrit, speed_eq):
    """Build all per-exponent quantities; apply the checkpoint discard policy."""
    pt = point_psat_table(runs, exponents)
    kept, dropped = valid_exponents(pt, pcrit)
    if dropped:
        print(f"[checkpoint discard] dropped exponents {dropped} (some (N, b) below pcrit={pcrit}); "
              f"keeping {kept}")
    exponents = kept
    pt = pt[pt["exponent"].isin(exponents)] if exponents else pt.iloc[0:0]

    kc_met = kc_per_decade(runs, exponents, pcrit)
    kc_ckk = ckk_kc(ckk, pcrit)
    ct = cond_table(runs, ckk, exponents)
    ct = ct[ct["exponent"].isin(exponents)] if exponents else ct.iloc[0:0]
    med = median_energy(runs, exponents)

    # CKK ceiling P_CKK per (N, b) (exact existence).
    ceil = ckk[~ckk["limit_hit"].astype(bool)].groupby(["N", "b"])["success"].mean().rename("P_CKK")

    # KM inputs for solvable instances (joined on seed; excludes limit_hit).
    ck = ckk[~ckk["limit_hit"].astype(bool)][["seed", "success"]].rename(columns={"success": "exists"})
    km = runs[["N", "b", "seed", "success", "n_MCS_used"]].merge(ck, on="seed", how="inner")
    km = km[km["exists"].astype(bool)].copy()
    km_times = km["n_MCS_used"].to_numpy(dtype=float)
    km_events = km["success"].to_numpy(dtype=bool)

    return dict(pt=pt, kc_met=kc_met, kc_ckk=kc_ckk, ct=ct, med=med,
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


def panel_classic(ax, D, points):
    """P_sat(t) per (N, b) point: Wilson band, CKK ceiling, S_eq(N) mark."""
    exps = D["exponents"]
    for i, (N, b) in enumerate(points):
        sub = D["pt"][(D["pt"]["N"] == N) & (D["pt"]["b"] == b)].sort_values("exponent")
        if sub.empty:
            continue
        xs = sub["exponent"].to_numpy(dtype=float)
        ys = sub["P_sat"].to_numpy(dtype=float)
        lo = sub["lo"].to_numpy(dtype=float)
        hi = sub["hi"].to_numpy(dtype=float)
        # Guard against Wilson endpoints rounding just outside [0,1] (float noise).
        yerr = np.vstack([np.clip(ys - lo, 0.0, None), np.clip(hi - ys, 0.0, None)])
        ax.errorbar(xs, ys, yerr=yerr, fmt="o-", capsize=3, lw=1.4,
                    label=f"N={N}, b={b} (κ={b / N:.3f})")
        ax.fill_between(xs, lo, hi, alpha=0.15)
        # CKK ceiling for this point.
        pckk = float(D["ceil"].get((N, b), np.nan))
        if np.isfinite(pckk):
            ax.axhline(pckk, color="k", ls="--", lw=1, alpha=0.7)
        # S_eq(N) vertical mark (budget sweeps -> checkpoint exponent).
        seq = D["speed_eq"].get(int(N))
        if seq is not None:
            k_eq = math.log10(seq / N)
            ax.axvline(k_eq, color="tab:purple", ls=":", lw=1.5, alpha=0.9,
                       label=f"S_eq(N) k={k_eq:.2f}" if i == 0 else None)
    ax.set_xticks(exps)
    ax.set_xlim(min(exps) - 0.3, max(exps) + 0.3)
    ax.set_ylim(-0.05, 1.05)
    ax.set_xlabel("checkpoint exponent k  (budget 10^k · N sweeps)")
    ax.set_ylabel("P_sat (Wilson band)")
    ax.set_title("P_sat(t) per point", fontsize=10)
    ax.legend(fontsize=7, loc="lower right")


def panel_kappa(ax, D):
    """κ_c(N, t) vs 1/N per decade, with κ_c^CKK(N) and a reference line."""
    exps = D["exponents"]
    kc_ckk = D["kc_ckk"]
    # Theoretical/reference: CKK asymptote (largest N) as a horizontal reference.
    ck_vals = [v for v in kc_ckk.values() if v is not None]
    ref = float(np.mean(ck_vals)) if ck_vals else None
    for k in sorted(exps):
        kc = D["kc_met"].get(int(k), {})
        xs, ys = [], []
        for N, val in kc.items():
            if val is not None and np.isfinite(val):
                xs.append(1.0 / N); ys.append(val)
        if xs:
            ax.plot(xs, ys, "o-", lw=1.4, label=f"k = {k}  (t = 10^{k}·N)")
    if ck_vals:
        Ns = sorted(int(N) for N in kc_ckk if kc_ckk[N] is not None)
        xs = [1.0 / N for N in Ns]; ys = [float(kc_ckk[N]) for N in Ns]
        ax.plot(xs, ys, "s-", color="k", lw=1.6, label="κ_c^CKK(N)")
    if ref is not None:
        ax.axhline(ref, color="k", ls=":", lw=1.2, alpha=0.7,
                   label=f"CKK mean ref. κ ≈ {ref:.3f}")
    ax.set_xlabel("1 / N")
    ax.set_ylabel("κ_c")
    ax.set_title("κ_c(N, t) vs 1/N per decade", fontsize=10)
    ax.legend(fontsize=7)


def panel_breach(ax, D):
    """Δκ(N, t) = κ_c^CKK(N) − κ_c^Met(N, t) vs log10 t."""
    kc_ckk = D["kc_ckk"]
    for N in sorted({int(N) for k in D["kc_met"] for N in D["kc_met"][k]}):
        xs, ys = [], []
        for k in sorted(D["exponents"]):
            kc_m = D["kc_met"].get(int(k), {}).get(int(N))
            kc_c = kc_ckk.get(int(N))
            if kc_m is None or kc_c is None or not (np.isfinite(kc_m) and np.isfinite(kc_c)):
                continue
            xs.append(k + math.log10(N))   # log10 t, t = 10^k · N
            ys.append(float(kc_c) - float(kc_m))
        if xs:
            ax.plot(xs, ys, "o-", lw=1.4, label=f"N = {N}")
    ax.axhline(0, color="k", ls="--", lw=1, alpha=0.6)
    ax.set_xlabel("log10 t  (t = 10^k · N sweeps)")
    ax.set_ylabel("Δκ = κ_c^CKK − κ_c^Met")
    ax.set_title("Brecha Δκ(N, t) vs log10 t", fontsize=10)
    ax.legend(fontsize=7)


def panel_median(ax, D):
    """Median of best energy per decade (columns best_E_at_1e{k}N)."""
    exps = D["exponents"]
    xs, ys = [], []
    for k in sorted(exps):
        v = D["med"].get(int(k), float("nan"))
        if np.isfinite(v):
            xs.append(float(k)); ys.append(v)
    if xs:
        ax.plot(xs, ys, "o-", lw=1.6, color="tab:brown")
        for x, y in zip(xs, ys):
            ax.annotate(f"{y:.1f}", (x, y), textcoords="offset points", offset=(0, 6),
                        fontsize=7, ha="center")
    ax.set_xticks(sorted(exps))
    ax.set_xlabel("checkpoint exponent k  (budget 10^k · N sweeps)")
    ax.set_ylabel("median best energy")
    ax.set_title("Mediana de la mejor energía por década", fontsize=10)


def panel_cond(ax_p, ax_km, D):
    """P_cond(t) with Wilson band + Kaplan–Meier of solvable instances."""
    exps = D["exponents"]
    # P_cond(k) pooled over all solvable (N, b) points.
    xs, ys, los, his = [], [], [], []
    for k in sorted(exps):
        sub = D["ct"][D["ct"]["exponent"] == k]
        if sub.empty:
            continue
        # Pool: total solved / total solvable across points.
        solved = int((sub["P_cond"] * sub["n_solvable"]).sum())
        n = int(sub["n_solvable"].sum())
        xs.append(float(k)); ys.append(solved / n if n else float("nan"))
        lo, hi = C.wilson_interval(solved, n)
        los.append(lo); his.append(hi)
    if xs:
        ys_a = np.array(ys, dtype=float); los_a = np.array(los, dtype=float); his_a = np.array(his, dtype=float)
        yerr = np.vstack([np.clip(ys_a - los_a, 0.0, None), np.clip(his_a - ys_a, 0.0, None)])
        ax_p.errorbar(xs, ys_a, yerr=yerr, fmt="o-", lw=1.6, capsize=3, color="tab:green")
        ax_p.fill_between(xs, los_a, his_a, alpha=0.15, color="tab:green")
    ax_p.set_xticks(sorted(exps))
    ax_p.set_xlabel("checkpoint exponent k  (budget 10^k · N sweeps)")
    ax_p.set_ylabel("P_cond(t)  (pooled, Wilson band)")
    ax_p.set_ylim(-0.05, 1.05)
    ax_p.set_title("P_cond(t) = P(solto | existe partición perfecta)", fontsize=10)
    ax_p.grid(True, alpha=0.3, which="both")

    # Kaplan–Meier survival of solvable instances (unsolved fraction vs sweeps).
    times, events = D["km_times"], D["km_events"]
    if len(times):
        kt, ks = C.kaplan_meier(times, events)
        kt, ks = kt[1:], ks[1:]  # drop t=0 anchor
        if len(kt):
            ax_km.semilogx(kt, ks, drawstyle="steps-post", color="tab:green", lw=1.6)
    ax_km.set_xlabel("sweeps t (log scale)")
    ax_km.set_ylabel("fraction still unsolved (KM survival)")
    ax_km.set_title("Kaplan–Meier, instancias con partición perfecta", fontsize=10)
    ax_km.grid(True, alpha=0.3, which="both")


# ==============================================================================
# 5. FIGURES
# ==============================================================================

def figure_classic(D, out_png, show):
    points = sorted(map(tuple, D["pt"][["N", "b"]].drop_duplicates().astype(int).values.tolist()))
    if not points:
        print("! classic: no points to plot")
        return
    ncols = min(3, len(points))
    nrows = math.ceil(len(points) / ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(4.4 * ncols, 3.4 * nrows), squeeze=False)
    for ax, (N, b) in zip(axes.flatten(), points):
        sub = D["pt"][(D["pt"]["N"] == N) & (D["pt"]["b"] == b)].sort_values("exponent")
        panel_classic(ax, D, [(N, b)])
        ax.set_title(f"N={N}, b={b} (κ={b / N:.3f})", fontsize=9)
    for ax in axes.flatten()[len(points):]:
        ax.set_visible(False)
    fig.suptitle("P_sat(t) per point (Wilson band, CKK ceiling, S_eq mark)", fontsize=11, y=1.02)
    fig.tight_layout()
    _save(fig, out_png, show)


def figure_kappa(D, out_png, show):
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    panel_kappa(ax, D)
    fig.tight_layout()
    _save(fig, out_png, show)


def figure_breach(D, out_png, show):
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    panel_breach(ax, D)
    fig.tight_layout()
    _save(fig, out_png, show)


def figure_median(D, out_png, show):
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    panel_median(ax, D)
    fig.tight_layout()
    _save(fig, out_png, show)


def figure_cond(D, out_png, show):
    fig, (ax_p, ax_km) = plt.subplots(1, 2, figsize=(10.4, 4.2))
    panel_cond(ax_p, ax_km, D)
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
    ap.add_argument("--classic", action="store_true", help="panel: P_sat(t) per point")
    ap.add_argument("--breach", action="store_true", help="panel: Δκ(N, t) vs log10 t")
    ap.add_argument("--kappa", action="store_true", help="panel: κ_c(N, t) vs 1/N per decade")
    ap.add_argument("--median", action="store_true", help="panel: median best energy per decade")
    ap.add_argument("--cond", action="store_true", help="panel: P_cond(t) + Kaplan–Meier")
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

    # Convergence table: N, b, exponent, sweeps, P_sat, lo, hi, P_cond.
    table = D["pt"][["N", "b", "exponent", "sweeps", "P_sat", "lo", "hi"]].copy()
    ct = D["ct"][["N", "b", "exponent", "P_cond"]]
    table = table.merge(ct, on=["N", "b", "exponent"], how="left")
    table = table.sort_values(["N", "b", "exponent"]).reset_index(drop=True)

    out_dir = C.FOLDER_PATH
    out_dir.mkdir(parents=True, exist_ok=True)

    if not args.no_save:
        table_path = out_dir / f"convergence_table_{args.tag}.csv"
        table.to_csv(table_path, index=False)
        print(f"+ Table saved: {table_path}")

    saver = lambda panel, figfn: figfn(out_dir / f"convergence_{args.tag}_{panel}.png") if not args.no_save else figfn(None)

    if "classic" in selected:
        saver("classic", lambda png: figure_classic(D, png, args.show))
    if "kappa" in selected:
        saver("kappa", lambda png: figure_kappa(D, png, args.show))
    if "breach" in selected:
        saver("breach", lambda png: figure_breach(D, png, args.show))
    if "cond" in selected:
        saver("cond", lambda png: figure_cond(D, png, args.show))
    if "median" in selected:
        saver("median", lambda png: figure_median(D, png, args.show))

if __name__ == "__main__":
    main()
