"""
plot_phase_diagram_SA.py

Phase-diagram visualization for the NPP simulated-annealing study.

Companion script to SA4NPP_phase_diagram.jl. Reads a SINGLE *_aggregated.csv
produced by one run of the Julia script (one row per N, kappa) and plots:

    1. P_sat  (fraction of successful/perfect partitions) vs kappa, one curve per N
    2. U_f    (mean best_energy reached) vs kappa, one curve per N

By default this script finds and plots ONLY the most recent experiment in the
Experiments folder (identified by the timestamp embedded in its filename), NOT
a combination of every run ever saved there. Pass an explicit timestamp/filename
to plot a specific past run instead.

Usage:
    python plot_phase_diagram_SA.py                        # latest experiment only
    python plot_phase_diagram_SA.py npp_20260729_120000    # a specific run
    python plot_phase_diagram_SA.py --show                 # interactive display
    python plot_phase_diagram_SA.py --all                  # regenerate a plot for every experiment in FOLDER_PATH/
    python plot_phase_diagram_SA.py --all --show           # same, but pausing on each interactive window until closed
"""

import sys
import re
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

FOLDER_PATH = Path(__file__).parent / "Experiments"

TIMESTAMP_RE = re.compile(r"npp_(\d{8}_\d{6})_aggregated\.csv$")


def find_latest_aggregated_csv(folder=None):
    """
    Find the most recent *_aggregated.csv file in the folder, using the
    TIMESTAMP embedded in the filename (npp_YYYYMMDD_HHMMSS_aggregated.csv)
    rather than filesystem mtime, so results are stable even if files get
    copied/moved and their mtimes change.

    Arguments:
        folder: Path to search (default: FOLDER_PATH)

    Returns:
        Path: file path of the most recent npp_*_aggregated.csv

    Raises:
        FileNotFoundError: if no aggregated CSV files are found
    """
    if folder is None:
        folder = FOLDER_PATH
    folder = Path(folder)

    candidates = []
    for f in folder.glob("npp_*_aggregated.csv"):
        match = TIMESTAMP_RE.search(f.name)
        if match:
            candidates.append((match.group(1), f))

    if not candidates:
        raise FileNotFoundError(f"No npp_*_aggregated.csv files found in {folder}")

    # Timestamps are zero-padded "YYYYMMDD_HHMMSS" strings, so lexicographic
    # sort is equivalent to chronological sort.
    candidates.sort(key=lambda pair: pair[0])
    return candidates[-1][1]

def find_all_aggregated_csvs(folder=None):
    """
    Find EVERY npp_*_aggregated.csv file in the folder, using the TIMESTAMP
    embedded in each filename (not filesystem mtime, for the same stability
    reason as find_latest_aggregated_csv), sorted oldest-to-newest.

    Used by the --all / -a batch mode to regenerate a figure for every
    experiment on disk, not just the most recent one.

    Arguments:
        folder: Path to search (default: FOLDER_PATH)

    Returns:
        list[Path]: all matching files, sorted chronologically (oldest first)

    Raises:
        FileNotFoundError: if no aggregated CSV files are found
    """
    if folder is None:
        folder = FOLDER_PATH
    folder = Path(folder)

    candidates = []
    for f in folder.glob("npp_*_aggregated.csv"):
        match = TIMESTAMP_RE.search(f.name)
        if match:
            candidates.append((match.group(1), f))

    if not candidates:
        raise FileNotFoundError(f"No npp_*_aggregated.csv files found in {folder}")

    candidates.sort(key=lambda pair: pair[0])
    return [f for _, f in candidates]


def find_aggregated_csv(folder=None, identifier=None):
    """
    Locate a single aggregated CSV to load: either the one matching `identifier`
    (a timestamp, base name, or filename) or, if identifier is None, the most
    recent experiment in the folder (see find_latest_aggregated_csv).

    Arguments:
        folder: Path to search (default: FOLDER_PATH)
        identifier: optional timestamp/basename/filename to match a specific run

    Returns:
        Path

    Raises:
        FileNotFoundError: if no matching file is found
    """
    if folder is None:
        folder = FOLDER_PATH
    folder = Path(folder)

    if identifier is None:
        return find_latest_aggregated_csv(folder)

    identifier = str(identifier).strip()
    if identifier.endswith("_aggregated.csv"):
        candidate = folder / identifier
    elif identifier.endswith(".csv"):
        candidate = folder / identifier
    else:
        candidate = folder / f"{identifier}_aggregated.csv"

    if not candidate.exists():
        raise FileNotFoundError(f"No aggregated CSV matching '{identifier}' found in {folder}")
    return candidate


def load_aggregated_data(csv_file):
    """
    Load a single aggregated CSV into a DataFrame.

    Arguments:
        csv_file: Path to a *_aggregated.csv file

    Returns:
        pd.DataFrame with (at least) columns:
        N, regime, cooling_strategy, kappa_actual, b, A_prefactor,
        cooling_factor, n_MCS, count, P_sat, mean_Uf, std_Uf, stderr_Uf,
        mean_final_energy, std_final_energy

    Note:
        `cooling_strategy` is the current schema's axis distinguishing
        "fixed"/"geometric"/"logarithmic" cooling (added alongside `regime`,
        which before this feature doubled as both the time-scaling exponent
        AND, confusingly, the cooling algorithm name for early geometric
        experiments). Files produced before the migration to this schema
        won't have the column at all; as a safety net for unmigrated files
        (the normal path is to run migrate_legacy_data.py first) it's
        defaulted to "fixed" here so the rest of this script -- which always
        groups by (regime, cooling_strategy) -- still works, though the
        grouping then conflates old-style "geometric" runs with their
        (meaningless, in that case) `regime` value.
    """
    required_columns = ["N", "regime", "kappa_actual", "P_sat", "mean_Uf", "stderr_Uf"]
    df = pd.read_csv(csv_file)
    missing = [c for c in required_columns if c not in df.columns]
    if missing:
        raise ValueError(f"Missing columns in {csv_file}: {missing}")
    if "cooling_strategy" not in df.columns:
        print(f"NOTE: {csv_file} has no 'cooling_strategy' column (pre-migration "
              f"schema) -- assuming 'fixed' for all rows. Run migrate_legacy_data.py "
              f"to resolve this properly.")
        df["cooling_strategy"] = "fixed"
    if "cooling_factor" not in df.columns:
        df["cooling_factor"] = np.nan
    return df.sort_values(["regime", "cooling_strategy", "N", "kappa_actual"]).reset_index(drop=True)


def find_crossing(df_subset_by_N, target=0.5, value_col="P_sat", x_col="kappa_actual"):
    """
    Estimate the kappa at which each N-curve crosses `target` (default: P_sat = 0.5),
    via linear interpolation between the two bracketing points.

    Arguments:
        df_subset_by_N: dict {N: pd.DataFrame sorted by x_col} for a single regime
        target: value to find the crossing of (default 0.5 for P_sat)
        value_col: column to interpolate on
        x_col: column to interpolate against

    Returns:
        dict {N: kappa_crossing_estimate or None if no bracketing found}
    """
    crossings = {}
    for N, df in df_subset_by_N.items():
        x = df[x_col].values
        y = df[value_col].values
        crossing = None
        for i in range(len(x) - 1):
            if (y[i] - target) * (y[i + 1] - target) <= 0 and y[i] != y[i + 1]:
                frac = (target - y[i]) / (y[i + 1] - y[i])
                crossing = x[i] + frac * (x[i + 1] - x[i])
                break
        crossings[N] = crossing
    return crossings


def plot_group_panel(ax_psat, ax_uf, df_group, group_label, colors):
    """
    Plot P_sat and U_f vs kappa for all N values within a single (regime,
    cooling_strategy) group, onto the given pair of axes.

    Grouping is by the PAIR (regime, cooling_strategy), not regime alone,
    since the current schema allows e.g. regime="quadratic" to occur under
    both cooling_strategy="fixed" and cooling_strategy="geometric" -- these
    are physically different experiments and must never share a panel.

    Arguments:
        ax_psat, ax_uf: matplotlib Axes for the P_sat and U_f panels
        df_group: pd.DataFrame filtered to a single (regime, cooling_strategy) pair
        group_label: str, used in titles (e.g. "quadratic / geometric")
        colors: dict {N: color} for consistent coloring across panels
    """
    N_values = sorted(df_group["N"].unique())
    by_N = {}

    # scheme (new column appended by patched SA4NPP_phase_diagram.jl): when
    # present and single-valued in the group, use it in the per-curve label
    # (e.g. "scheme=metropolis:theta=0.25"); when absent (legacy CSVs without
    # a scheme column) fall back to the legacy "N={N}" label.
    scheme_label = None
    if "scheme" in df_group:
        sv = df_group["scheme"].dropna().unique()
        if len(sv) == 1:
            scheme_label = str(sv[0])

    A_values = sorted(df_group["A_prefactor"].unique()) if "A_prefactor" in df_group else []
    if len(A_values) == 1:
        A_label = f", A={A_values[0]:g}"
    elif len(A_values) > 1:
        A_label = f", A in {A_values}"  # mixed A within one group: show all values present
    else:
        A_label = ""

    # cooling_factor only carries meaning for geometric cooling; blank/NaN
    # elsewhere, so this naturally disappears from the label for fixed/log runs
    cf_values = sorted(df_group["cooling_factor"].dropna().unique()) if "cooling_factor" in df_group else []
    if len(cf_values) == 1:
        A_label += f", cooling_factor={cf_values[0]:g}"
    elif len(cf_values) > 1:
        A_label += f", cooling_factor in {cf_values}"

    # scheme (new column appended by patched SA4NPP_phase_diagram.jl): when
    # present it differentiates same-N curves across SA schemes (e.g. different
    # theta values). When absent (legacy CSVs without a scheme column) nothing
    # is added, so labels are unchanged.
    scheme_values = sorted(df_group["scheme"].dropna().unique()) if "scheme" in df_group else []
    if len(scheme_values) == 1:
        A_label += f", scheme={scheme_values[0]}"
    elif len(scheme_values) > 1:
        A_label += f", scheme in {scheme_values}"

    for N in N_values:
        sub = df_group[df_group["N"] == N].sort_values("kappa_actual")
        by_N[N] = sub
        c = colors[N]

        curve_label = f"scheme={scheme_label}" if scheme_label is not None else f"N={N}"

        ax_psat.plot(sub["kappa_actual"], sub["P_sat"], "o-", color=c, label=curve_label, markersize=4)

        stderr = sub["stderr_Uf"] if "stderr_Uf" in sub else np.zeros(len(sub))
        ax_uf.errorbar(sub["kappa_actual"], sub["mean_Uf"], yerr=stderr,
                        fmt="o-", color=c, label=curve_label, markersize=4, capsize=2)

    # P_sat = 0.5 crossing markers (only meaningful with >=2 N curves)
    crossings = find_crossing(by_N, target=0.5, value_col="P_sat")
    for N, kc in crossings.items():
        if kc is not None:
            ax_psat.axvline(kc, color=colors[N], linestyle=":", alpha=0.4, linewidth=1)

    valid_crossings = [v for v in crossings.values() if v is not None]
    if len(valid_crossings) >= 2:
        spread = max(valid_crossings) - min(valid_crossings)
        note = f"kappa_c estimates span {spread:.3f} across N\n(drift => threshold not yet converged)"
    elif len(valid_crossings) == 1:
        note = f"kappa_c ~ {valid_crossings[0]:.3f} (only one N has a bracketed crossing)"
    else:
        note = "No P_sat=0.5 crossing found in this kappa range"

    ax_psat.text(0.02, 0.02, note, transform=ax_psat.transAxes, fontsize=8,
                 verticalalignment="bottom", horizontalalignment="left",
                 bbox=dict(boxstyle="round", facecolor="lightyellow", alpha=0.7))

    ax_psat.set_title(f"P_sat vs kappa -- {group_label}{A_label}", fontsize=12, fontweight="bold")
    ax_psat.set_xlabel("kappa = b / N", fontsize=11)
    ax_psat.set_ylabel("P_sat", fontsize=11)
    ax_psat.set_ylim(-0.05, 1.05)
    ax_psat.grid(True, alpha=0.3)
    ax_psat.axhline(0.5, color="black", linestyle="--", linewidth=0.7, alpha=0.5)
    ax_psat.legend(fontsize=8, loc="best")

    ax_uf.set_title(f"U_f vs kappa -- {group_label}{A_label}", fontsize=12, fontweight="bold")
    ax_uf.set_xlabel("kappa = b / N", fontsize=11)
    ax_uf.set_ylabel("U_f  (mean best_energy)", fontsize=11)
    ax_uf.set_yscale("log")
    ax_uf.grid(True, alpha=0.3, which="both")
    ax_uf.legend(fontsize=8, loc="best")


def create_phase_diagram_figure(df, csv_file, show=True, save=True, output_path=None):
    """
    Build the figure for a single experiment: one row per (regime,
    cooling_strategy) pair present in `df` (normally just one, since one
    Julia run covers a single regime+cooling_strategy combination), two
    columns (P_sat, U_f), one color per N.

    Arguments:
        df: aggregated DataFrame for a single experiment (see load_aggregated_data)
        csv_file: Path to the source CSV (used to derive the output filename/timestamp)
        show: display interactively if True
        save: export to PNG if True
        output_path: explicit output PNG path (default: derived from csv_file's timestamp)

    Returns:
        (fig, axes)
    """
    # Order "fixed" regimes first (linear/quadratic/cubic, as before), then
    # any geometric/logarithmic groups, for a stable and readable row order.
    pairs = sorted(df[["regime", "cooling_strategy"]].drop_duplicates().itertuples(index=False, name=None))
    regime_rank = {"linear": 0, "quadratic": 1, "cubic": 2}
    strategy_rank = {"fixed": 0, "geometric": 1, "logarithmic": 2}
    pairs.sort(key=lambda rc: (strategy_rank.get(rc[1], 99), regime_rank.get(rc[0], 99), rc[0]))

    all_N = sorted(df["N"].unique())
    cmap = plt.colormaps.get_cmap("viridis")
    colors = {N: cmap(i / max(1, len(all_N) - 1)) for i, N in enumerate(all_N)}

    n_rows = len(pairs)
    fig, axes = plt.subplots(n_rows, 2, figsize=(14, 5.5 * n_rows), squeeze=False)

    for row, (regime, cooling_strategy) in enumerate(pairs):
        df_group = df[(df["regime"] == regime) & (df["cooling_strategy"] == cooling_strategy)]
        group_label = regime if cooling_strategy == "fixed" else f"{regime} / {cooling_strategy}"
        plot_group_panel(axes[row][0], axes[row][1], df_group, group_label, colors)

    match = TIMESTAMP_RE.search(Path(csv_file).name)
    timestamp = match.group(1) if match else Path(csv_file).stem

    fig.suptitle(f"NPP Simulated-Annealing Phase Diagram -- experiment {timestamp}",
                 fontsize=15, fontweight="bold", y=1.0)
    plt.tight_layout()

    if save:
        if output_path is None:
            FOLDER_PATH.mkdir(exist_ok=True)
            output_path = FOLDER_PATH / f"npp_{timestamp}_phase_diagram.png"
        plt.savefig(output_path, dpi=300, bbox_inches="tight")
        print(f"✓ Plot saved: {output_path}")

    if show:
        plt.show()

    return fig, axes

def process_one_experiment(csv_file, show_plot):
    """
    Load and plot a single experiment's aggregated CSV, printing the same
    summary/status lines used by the single-experiment code path. Shared by
    both the default (latest-only) and --all (batch) modes so their console
    output and figure-generation logic never drift apart.

    Arguments:
        csv_file: Path to a *_aggregated.csv file
        show_plot: bool - display interactively if True (blocks until closed)

    Returns:
        (fig, axes)
    """
    df = load_aggregated_data(csv_file)
    print(f"\nLoaded {len(df)} (N, kappa) points from this experiment:")
    print(f"  regime(s): {sorted(df['regime'].unique())}")
    print(f"  N values: {sorted(df['N'].unique())}")
    print(f"  kappa range: [{df['kappa_actual'].min():.3f}, {df['kappa_actual'].max():.3f}]")

    print("\nCreating phase-diagram figure...")
    return create_phase_diagram_figure(df, csv_file, show=show_plot, save=True)

def main():
    show_plot = "--show" in sys.argv or "-s" in sys.argv
    batch_mode = "--all" in sys.argv or "-a" in sys.argv

    if show_plot:
        import matplotlib
        matplotlib.use("TkAgg")
    else:
        import matplotlib
        matplotlib.use("Agg")

    if batch_mode:
            csv_files = find_all_aggregated_csvs()
            print(f"Found {len(csv_files)} experiment(s) in {FOLDER_PATH}:")
            for f in csv_files:
                print(f"  - {f.name}")
    
            for i, csv_file in enumerate(csv_files, start=1):
                print(f"\n{'='*80}\n[{i}/{len(csv_files)}] {csv_file.name}\n{'='*80}")
                fig, _ = process_one_experiment(csv_file, show_plot)
                plt.close(fig)
    
            print(f"\nBatch complete: {len(csv_files)} plot(s) generated.")
            return

    csv_args = [arg for arg in sys.argv[1:] if not arg.startswith("-")]
    identifier = csv_args[0] if csv_args else None

    csv_file = find_aggregated_csv(identifier=identifier)
    if identifier is None:
        print(f"Using latest experiment: {csv_file.name}")
    else:
        print(f"Loading: {csv_file.name}")

    process_one_experiment(csv_file, show_plot)

    if not show_plot:
        print("(Use --show or -s flag to display interactively)")
    print("\n✓ Plot complete!")


if __name__ == "__main__":
    main()
