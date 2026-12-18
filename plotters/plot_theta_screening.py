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
    python plot_theta_screening.py --ids ... --ckk ... --budget-exponent 6 --only-mean
"""

import argparse
import json
import math

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

import npp_common as C


def load_screening(ids, ckk_id, folder=None):
    runs = C.load_runs(ids, folder=folder)
    runs = runs[runs["cooling_strategy"] == "constant"].copy()
    if runs.empty:
        raise ValueError("no run with cooling_strategy == 'constant' in the given files")
    ckk = C.load_runs([ckk_id], folder=folder)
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


def mean_eta_by_theta(tab):
    """Mean eta over all (N, b) points per theta, with a std-error band across points."""
    m = tab.groupby("theta")["eta"].mean()
    s = tab.groupby("theta")["eta"].std(ddof=1)
    n = tab.groupby("theta")["eta"].count()
    out = pd.DataFrame({"theta": m.index, "eta": m.values, "std": s.values, "n": n.values})
    out = out.sort_values("theta").reset_index(drop=True)
    out["sem"] = out["std"] / np.sqrt(out["n"])
    return out


def make_figure(tab, detail, sel, exponent, out_png, show, only_mean=False):
    if only_mean:
        # Simplified view: a single mean eta(theta) curve across all points,
        # plus the CKK ceiling at eta=1 and the theta* argmax marker.
        summary = mean_eta_by_theta(tab)
        fig, ax = plt.subplots(figsize=(7, 4.2))
        # Red mean eta(theta) line with red markers.
        ax.errorbar(summary["theta"], summary["eta"], fmt="o-", color="red")
        # Plateau shading over theta_lo..theta_hi (the `tied` set from select_theta:
        # paired sign test vs theta* not significant after Holm correction). Spans
        # the full y-range of the axes so the error band is not cut off at the edges.
        theta_lo = float(sel["theta_lo"])
        theta_hi = float(sel["theta_hi"])
        ax.axvspan(theta_lo, theta_hi, color="green", alpha=0.10, zorder=0)
        ax.axhline(1.0, color="k", ls="--", lw=1.2)
        ax.axvline(sel["theta_best"], color="red", ls="--", lw=1.4)
        ax.set_xscale("log", base=2)
        ax.set_ylim(0, max(1.05, float((summary["eta"] + summary["sem"]).max()) * 1.1))
        ax.set_xlabel("theta = T / <a>")
        ax.set_ylabel(r"mean $\eta = \overline{P_{sat}/P_{CKK}}$ over all points")
        ax.grid(True, alpha=0.3, which="both")
        # Small x-margin so extreme theta values are not exactly on the plot border.
        ax.margins(x=0.08)
        plt.tight_layout()
        plt.savefig(out_png, dpi=300, bbox_inches="tight")
        print(f"✓ Plot saved: {out_png}")
        if show:
            plt.show()
        return

    points = tab[["N", "b"]].drop_duplicates().sort_values(["N", "b"]).values.tolist()
    ncols = min(3, len(points))
    nrows = int(math.ceil(len(points) / ncols))
    fig, axes = plt.subplots(nrows + 1, ncols, figsize=(5 * ncols, 3.6 * (nrows + 1)), squeeze=False)
    for ax, (N, b) in zip(axes.flatten(), points):
        g = tab[(tab.N == N) & (tab.b == b)].sort_values("theta")
        # Per-point P_sat curve (red), with Wilson / stderr error bars.
        ax.errorbar(g["theta"], g["P"], yerr=[g["P"] - g["lo"], g["hi"] - g["P"]],
                    fmt="o-", color="red", ecolor="red", capsize=3,
                    label=f"P_sat (N={N}, b={b})")
        ax.axhline(float(g["P_ckk"].iloc[0]), color="k", ls="--", lw=1, label="CKK ceiling")
        ax.set_xscale("log"); ax.set_ylim(-0.02, 1.02)
        # Meseta (plateau) shading spans exactly theta_lo..theta_hi so nothing is
        # cut off at the window edges.
        theta_lo_stderr = float(sel["theta_lo"])
        theta_hi_stderr = float(sel["theta_hi"])
        ax.axvspan(theta_lo_stderr, theta_hi_stderr, color="green", alpha=0.12,
                   label="plateau")
        # Small horizontal margin so extreme theta points are not exactly on the
        # window border (pad inward on the log axis).
        th_min, th_max = float(g["theta"].min()), float(g["theta"].max())
        pad = 1.05
        ax.set_xlim(th_min / pad, th_max * pad)
        ax.set_title(f"N={N}, b={b} (kappa={b / N:.3f})", fontsize=10)
        ax.set_xlabel("theta = T / <a>"); ax.set_ylabel(f"P_sat at 10^{exponent} N sweeps")
        ax.grid(True, alpha=0.3, which="both"); ax.legend(fontsize=7)
    for ax in axes.flatten()[len(points):nrows * ncols]:
        ax.set_visible(False)
    axb = axes[nrows, 0]
    axb.plot(detail["theta"], detail["eta"], "s-", color="C3")
    axb.axvline(sel["theta_M"], color="green", ls="--", label=f"theta_M = {sel['theta_M']:g}")
    theta_lo_stderr = float(sel["theta_lo"])
    theta_hi_stderr = float(sel["theta_hi"])
    axb.axvspan(theta_lo_stderr, theta_hi_stderr, color="green", alpha=0.12, label="plateau")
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
    ap.add_argument("--folder", default=None, help="folder holding the run data CSVs (defaults to plotters/Experiments/)")
    ap.add_argument("--show", "-s", action="store_true")
    ap.add_argument("--only-mean", action="store_true",
                    help="plot only the mean eta(theta) across all points instead of one curve per (N, b)")
    args = ap.parse_args()
    import matplotlib
    matplotlib.use("TkAgg" if args.show else "Agg")

    runs, ckk = load_screening(args.ids, args.ckk, folder=args.folder)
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
    make_figure(tab, detail, sel, exponent, out_dir / f"theta_screening_{args.tag}.png", args.show,
                only_mean=args.only_mean)


if __name__ == "__main__":
    main()
