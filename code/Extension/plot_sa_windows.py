"""
plot_sa_windows.py

Screening of SA cooling windows x stabilization schemes, separately for each cooling shape
(geometric / logarithmic): ceiling-normalised success, paired comparison against the best
configuration, heat-map and pre-registered selection of the configuration that goes to the
final campaign.

Inputs  : Experiments/sa_screening_manifest.csv (written by sa_screening_driver.jl) and the
          data CSVs it lists; the CKK data CSV of the same points AND the same screening seed; optionally the
          Metropolis theta_M data CSV of the same points and budget (reference line).
Outputs : Experiments/sa_windows_<tag>.png and sa_windows_<tag>.json (selected configurations).

Selection rule (fixed before looking at the data), per shape:
  1. eta(config) = mean over points of P_sat(config, point) / P_CKK(point)      (cap = screening budget)
  2. best = argmax eta;  tied = configs whose pooled paired sign test against `best` is not
     significant after Holm correction (adjusted p > 0.05)
  3. winner = the member of `tied` with the smallest expected cost per success (total sweeps spent /
     number of successes), i.e. the cheapest among the statistically indistinguishable best ones.
NOTE: windowed SA depends on its budget, so P_sat here refers to the cap of the screening runs;
      it must NOT be rebuilt for smaller budgets (that only holds for constant temperature).

Usage:
    python plot_sa_windows.py --ckk 20261015_110357 [--metropolis 20270102_030405 ...] --tag screening
"""

import argparse
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

import npp_common as C

STAB_ORDER = ["L1", "LN", "LN2"]


def load_configs(manifest_path, ckk_id):
    manifest = pd.read_csv(manifest_path)
    ckk = C.load_runs([ckk_id])
    ckk = ckk[~ckk["limit_hit"].astype(bool)]
    ceil = ckk.groupby(["N", "b"])["success"].mean().rename("P_ckk").reset_index()
    runs = {}
    for _, row in manifest.iterrows():
        d = C.load_runs([row["data_file"].replace("npp_", "").replace("_data.csv", "")])
        d["window"], d["shape"], d["stab"] = row["window"], row["shape"], row["stabilization"]
        d["config"] = f"{row['window']}|{row['stabilization']}"
        runs[(row["shape"], row["window"], row["stabilization"])] = d
    return manifest, runs, ceil


def eta_of(d, ceil):
    t = d.groupby(["N", "b"])["success"].mean().rename("P").reset_index().merge(ceil, on=["N", "b"])
    t["eta"] = t["P"] / t["P_ckk"]
    return float(t["eta"].mean())


def select_for_shape(shape, runs, ceil):
    keys = [k for k in runs if k[0] == shape]
    eta = {k: eta_of(runs[k], ceil) for k in keys}
    best = max(eta, key=eta.get)
    pvals, others = [], []
    for k in keys:
        if k == best:
            continue
        s = C.paired_summary(C.paired_table(runs[k], runs[best]))
        pvals.append(s["p_sign"] if s["delta"] < 0 else 1.0)
        others.append(k)
    adj = C.holm_adjust(pvals) if pvals else []
    p_adj = {k: float(p) for k, p in zip(others, adj)}
    tied = [best] + [k for k in others if p_adj[k] > 0.05]
    cost = {k: C.expected_cost_per_success(runs[k]) for k in tied}
    winner = min(tied, key=lambda k: cost[k])
    table = pd.DataFrame([dict(window=k[1], stabilization=k[2], eta=eta[k],
                               p_holm_vs_best=p_adj.get(k, float("nan")),
                               tied=k in tied, cost_per_success=C.expected_cost_per_success(runs[k]))
                          for k in keys])
    return winner, best, table


def make_figure(tables, winners, out_png, show):
    shapes = list(tables)
    fig, axes = plt.subplots(1, len(shapes), figsize=(6 * len(shapes), 5), squeeze=False)
    for ax, shape in zip(axes[0], shapes):
        t = tables[shape]
        wins = list(dict.fromkeys(t["window"]))
        mat = np.full((len(wins), len(STAB_ORDER)), np.nan)
        for _, r in t.iterrows():
            mat[wins.index(r["window"]), STAB_ORDER.index(r["stabilization"])] = r["eta"]
        im = ax.imshow(mat, vmin=0, vmax=max(1.0, np.nanmax(mat)), cmap="viridis", aspect="auto")
        ax.set_xticks(range(len(STAB_ORDER))); ax.set_xticklabels(["1 sweep/T", "N sweeps/T", "N^2 sweeps/T"])
        ax.set_yticks(range(len(wins))); ax.set_yticklabels(wins, fontsize=8)
        for i in range(len(wins)):
            for j in range(len(STAB_ORDER)):
                if not np.isnan(mat[i, j]):
                    ax.text(j, i, f"{mat[i, j]:.2f}", ha="center", va="center", color="w", fontsize=8)
        w = winners[shape]
        ax.add_patch(plt.Rectangle((STAB_ORDER.index(w[2]) - 0.5, wins.index(w[1]) - 0.5), 1, 1,
                                   fill=False, edgecolor="red", linewidth=2.5))
        ax.set_title(f"{shape}: mean P_sat / P_CKK (winner boxed)", fontsize=10)
        fig.colorbar(im, ax=ax, fraction=0.046)
    plt.tight_layout()
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    print(f"✓ Plot saved: {out_png}")
    if show:
        plt.show()


def main():
    ap = argparse.ArgumentParser(description="SA window x stabilization screening and selection.")
    ap.add_argument("--manifest", default=str(C.FOLDER_PATH / "sa_screening_manifest.csv"))
    ap.add_argument("--ckk", required=True, help="timestamp of the CKK data CSV of the same points")
    ap.add_argument("--tag", default="screening")
    ap.add_argument("--show", "-s", action="store_true")
    args = ap.parse_args()
    import matplotlib
    matplotlib.use("TkAgg" if args.show else "Agg")

    manifest, runs, ceil = load_configs(args.manifest, args.ckk)
    tables, winners, out = {}, {}, {}
    for shape in manifest["shape"].unique():
        winner, best, table = select_for_shape(shape, runs, ceil)
        tables[shape], winners[shape] = table, winner
        print(f"\n=== {shape}: best = {best[1]}|{best[2]}   winner (cheapest among ties) = {winner[1]}|{winner[2]}")
        print(table.sort_values("eta", ascending=False).round(4).to_string(index=False))
        row = manifest[(manifest["shape"] == shape) & (manifest["window"] == winner[1]) & (manifest["stabilization"] == winner[2])].iloc[0]
        out[shape] = dict(window=winner[1], stabilization=winner[2], theta_hot=float(row["theta_hot"]),
                          theta_cold=float(row["theta_cold"]))
    C.FOLDER_PATH.mkdir(exist_ok=True)
    with open(C.FOLDER_PATH / f"sa_windows_{args.tag}.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nSelected:", json.dumps(out))
    make_figure(tables, winners, C.FOLDER_PATH / f"sa_windows_{args.tag}.png", args.show)


if __name__ == "__main__":
    main()
