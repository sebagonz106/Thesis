"""
select_points_from_ckk.py

Chooses, for each N, the b whose CKK success probability is closest to the given targets
(default 0.9, 0.7, 0.5: "informative points", neither saturated nor empty) and prints the
Julia `b_values` vector ready to paste into the experiment call. Uses only the exact algorithm,
never the stochastic ones, so the selection cannot be tuned to the algorithm under test.

Usage:
    python select_points_from_ckk.py <ckk_timestamp> --sizes 26 30 35
    python select_points_from_ckk.py 20261015_110357 --sizes 26 30 35 --targets 0.9 0.7 0.5
"""
import argparse
import pandas as pd
import npp_common as C


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ckk_id", help="timestamp of the CKK experiment (aggregated CSV is used)")
    ap.add_argument("--sizes", nargs="+", type=int, required=True)
    ap.add_argument("--targets", nargs="+", type=float, default=[0.9, 0.7, 0.5])
    args = ap.parse_args()
    ident = args.ckk_id if args.ckk_id.startswith("npp_") else f"npp_{args.ckk_id}"
    agg = pd.read_csv(C.FOLDER_PATH / f"{ident}_aggregated.csv")
    sel = C.select_points_from_ckk(agg, targets=tuple(args.targets), sizes=set(args.sizes))
    print(sel.round(3).to_string(index=False))
    print("\n# Julia (paste in main):")
    print("N_values = ", sorted(args.sizes))
    bl = [sorted(sel[sel.N == N]["b"].tolist()) for N in sorted(args.sizes)]
    print("b_values = ", bl)


if __name__ == "__main__":
    main()
