"""
plot_theta_screening.py

Screening of the Metropolis temperature theta (cooling_strategy = "constant"): P_sat versus theta
at fixed (low) budget, normalised by the exact ceiling (CKK, same instances), plateau detection
and the pre-registered selection of theta_M.

Inputs  : the npp_<timestamp>_data.csv of every theta of the screening (one file per call of
          run_phase_diagram_sweep) and the CKK data CSV of the same points AND the same screening seed.
Outputs : Experiments/theta_screening_<tag>.png and theta_screening_<tag>.json (selection).

Selection rule (fixed before looking at the data):
  1. eta(theta) = mean over points of P_sat(theta, point) / P_CKK(point)      (ceiling-normalised)
  2. theta* = argmax eta
  3. plateau = { theta : pooled paired sign test vs theta* is not significant after Holm correction
                 (adjusted p > 0.05) }, restricted to the contiguous run of grid values around theta*
  4. theta_M = the grid value closest (in log) to the geometric centre of the plateau;
     theta_lo / theta_hi = plateau bounds (they define the SA cooling windows).

Usage:
    python plot_theta_screening.py --ids 20270101_101010 20270101_111111 ... --ckk 20261015_110357
    python plot_theta_screening.py --ids ... --ckk ... --budget-exponent 6 --show
"""

import argparse
import json
import math

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

import npp_common as C


def load_screening(ids, ckk_id):
    runs = C.load_runs(ids)
    runs = runs[runs["cooling_strategy"] == "constant"].copy()
    if runs.empty:
        raise ValueError("no run with cooling_strategy == 'constant' in the given files")
    ckk = C.load_runs([ckk_id])
    ckk = ckk[~ckk["limit_hit"].astype(bool)]
    return runs, ckk


def success_within_budget(runs, exponent):
    """Success flag at budget 10^exponent * N sweeps, rebuilt from n_MCS_used (prefix property)."""
    limit = (10.0 ** exponent) * runs["N"].to_numpy()
    out = runs.copy()
    out["success"] = out["success"].astype(bool) & (out["n_MCS_used"].to_numpy() <= limit)
    return out


def point_table(runs, ckk):
    """P_sat (+Wilson) per (N, b, theta) and the CKK ceiling per (N, b)."""
    ceil = ckk.groupby(["N", "b"])["success"].mean().rename("P_ckk")
    rows = []
    for (N, b, th), g in runs.groupby(["N", "b", "theta_hot"]):
        k, n = int(g["success"].sum()), len(g)
        lo, hi = C.wilson_interval(k, n)
        rows.append(dict(N=int(N), b=int(b), theta=float(th), P=k / n, lo=lo, hi=hi, n=n))
    t = pd.DataFrame(rows).merge(ceil.reset_index(), on=["N", "b"], how="left")
    t["eta"] = t["P"] / t["P_ckk"]
    return t


def select_theta(runs, tab):
    """Apply the pre-registered rule; returns (selection dict, per-theta DataFrame)."""
    thetas = sorted(tab["theta"].unique())
    eta = tab.groupby("theta")["eta"].mean()
    best = float(eta.idxmax())
    pvals, rows = [], []
    for th in thetas:
        if th == best:
            continue
        a = runs[runs["theta_hot"] == th]
        b = runs[runs["theta_hot"] == best]
        s = C.paired_summary(C.paired_table(a, b))
        rows.append((th, s))
        pvals.append(s["p_sign"] if s["delta"] < 0 else 1.0)    # one-sided in spirit: only "worse" matters
    adj = C.holm_adjust(pvals) if pvals else []
    p_adj = {th: float(p) for (th, _), p in zip(rows, adj)}
    in_plateau = {th: (th == best) or (p_adj[th] > 0.05) for th in thetas}
    # contiguous run around the best value
    i0 = thetas.index(best)
    lo_i = hi_i = i0
    while lo_i > 0 and in_plateau[thetas[lo_i - 1]]:
        lo_i -= 1
    while hi_i < len(thetas) - 1 and in_plateau[thetas[hi_i + 1]]:
        hi_i += 1
    plateau = thetas[lo_i:hi_i + 1]
    centre = math.exp(np.mean(np.log(plateau)))
    theta_M = min(thetas, key=lambda t: abs(math.log(t) - math.log(centre)))
    detail = pd.DataFrame(dict(theta=thetas, eta=[float(eta[t]) for t in thetas],
                               p_holm_vs_best=[p_adj.get(t, float("nan")) for t in thetas],
                               in_plateau=[in_plateau[t] for t in thetas]))
    sel = dict(theta_best=best, theta_M=float(theta_M), theta_lo=float(plateau[0]), theta_hi=float(plateau[-1]),
               plateau=[float(t) for t in plateau], eta_best=float(eta.max()))
    return sel, detail


def make_figure(tab, detail, sel, exponent, out_png, show):
    points = tab[["N", "b"]].drop_duplicates().sort_values(["N", "b"]).values.tolist()
    ncols = min(3, len(points))
    nrows = int(math.ceil(len(points) / ncols))
    fig, axes = plt.subplots(nrows + 1, ncols, figsize=(5 * ncols, 3.6 * (nrows + 1)), squeeze=False)
    for ax, (N, b) in zip(axes.flatten(), points):
        g = tab[(tab.N == N) & (tab.b == b)].sort_values("theta")
        ax.errorbar(g["theta"], g["P"], yerr=[g["P"] - g["lo"], g["hi"] - g["P"]], fmt="o-", capsize=3)
        ax.axhline(float(g["P_ckk"].iloc[0]), color="k", ls="--", lw=1, label="CKK ceiling")
        ax.set_xscale("log"); ax.set_ylim(-0.02, 1.02)
        ax.axvspan(sel["theta_lo"] / 1.05, sel["theta_hi"] * 1.05, color="green", alpha=0.12)
        ax.set_title(f"N={N}, b={b} (kappa={b / N:.3f})", fontsize=10)
        ax.set_xlabel("theta = T / <a>"); ax.set_ylabel(f"P_sat at 10^{exponent} N sweeps")
        ax.grid(True, alpha=0.3, which="both"); ax.legend(fontsize=7)
    for ax in axes.flatten()[len(points):nrows * ncols]:
        ax.set_visible(False)
    axb = axes[nrows, 0]
    axb.plot(detail["theta"], detail["eta"], "s-", color="C3")
    axb.axvline(sel["theta_M"], color="green", ls="--", label=f"theta_M = {sel['theta_M']:g}")
    axb.axvspan(sel["theta_lo"] / 1.05, sel["theta_hi"] * 1.05, color="green", alpha=0.12, label="plateau")
    axb.set_xscale("log"); axb.set_xlabel("theta"); axb.set_ylabel("mean P_sat / P_CKK"); axb.grid(True, alpha=0.3, which="both")
    axb.legend(fontsize=8)
    for ax in axes[nrows, 1:]:
        ax.set_visible(False)
    plt.tight_layout()
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    print(f"✓ Plot saved: {out_png}")
    if show:
        plt.show()


def main():
    ap = argparse.ArgumentParser(description="Metropolis temperature screening and theta_M selection.")
    ap.add_argument("--ids", nargs="+", required=True, help="timestamps of the screening data CSVs (one per theta)")
    ap.add_argument("--ckk", required=True, help="timestamp of the CKK data CSV of the same points")
    ap.add_argument("--budget-exponent", type=int, required=True,
                    help="evaluate at 10^k * N sweeps (k <= the exponent of the cap used in the runs)")
    ap.add_argument("--tag", default="screening")
    ap.add_argument("--show", "-s", action="store_true")
    args = ap.parse_args()
    import matplotlib
    matplotlib.use("TkAgg" if args.show else "Agg")

    runs, ckk = load_screening(args.ids, args.ckk)
    exponent = args.budget_exponent
    runs = success_within_budget(runs, exponent)
    tab = point_table(runs, ckk)
    sel, detail = select_theta(runs, tab)

    print(detail.round(4).to_string(index=False))
    print("\nSelection:", json.dumps(sel))
    out_dir = C.FOLDER_PATH
    out_dir.mkdir(exist_ok=True)
    with open(out_dir / f"theta_screening_{args.tag}.json", "w") as f:
        json.dump(sel, f, indent=2)
    make_figure(tab, detail, sel, exponent, out_dir / f"theta_screening_{args.tag}.png", args.show)


if __name__ == "__main__":
    main()
