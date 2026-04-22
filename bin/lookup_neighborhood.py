#!/usr/bin/env python3
"""Look up the cells belonging to a LEMUR DE neighborhood.

Two modes:

  1. Single gene in a single cell type:

       lookup_neighborhood.py \\
           --neighborhoods results/lemur \\
           --gene IL2RA --celltype T4

  2. Top-N hits from a LIANA run (expands sender + receiver cells for each):

       lookup_neighborhood.py \\
           --neighborhoods results/lemur \\
           --from-liana    results/ccc/lr_res.csv \\
           --top 20 --output top20_cells.csv

Output columns: interaction, side (sender|receiver), celltype, gene, cell.
"""
import argparse
import sys
from pathlib import Path

import pandas as pd


def lookup(nb_dir: Path, gene: str, celltype: str) -> pd.DataFrame:
    """Return the (gene, cell) rows for one gene inside one cell type's neighborhood file."""
    path = nb_dir / f"deg_neighborhoods_{celltype}.parquet"
    if not path.exists():
        raise FileNotFoundError(
            f"No neighborhood file for cell type '{celltype}': {path}"
        )
    df = pd.read_parquet(path, filters=[("gene", "==", gene)])
    df.insert(0, "celltype", celltype)
    return df


def from_liana(nb_dir: Path, lr_csv: Path, top: int) -> pd.DataFrame:
    """Expand the top-N LIANA interactions into sender/receiver cell lists."""
    lr = pd.read_csv(lr_csv).head(top)
    needed = {"source", "target", "ligand_complex", "receptor_complex"}
    missing = needed - set(lr.columns)
    if missing:
        raise SystemExit(f"LIANA CSV missing columns: {missing}")

    rows = []
    for _, r in lr.iterrows():
        interaction = (
            f"{r['source']}:{r['ligand_complex']}"
            f"->{r['target']}:{r['receptor_complex']}"
        )
        for gene_col, side, ct_col in [
            ("ligand_complex",   "sender",   "source"),
            ("receptor_complex", "receiver", "target"),
        ]:
            # LIANA joins complex subunits with "_"; split and look up each.
            for gene in str(r[gene_col]).split("_"):
                try:
                    sub = lookup(nb_dir, gene, r[ct_col])
                except FileNotFoundError as e:
                    print(f"WARN: {e}", file=sys.stderr)
                    continue
                sub.insert(0, "side", side)
                sub.insert(0, "interaction", interaction)
                rows.append(sub)
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument("--neighborhoods", required=True, type=Path,
                    help="Directory containing deg_neighborhoods_<ct>.parquet files")
    ap.add_argument("--gene",        default=None)
    ap.add_argument("--celltype",    default=None)
    ap.add_argument("--from-liana",  type=Path, default=None,
                    help="Expand top-N interactions from a LIANA result CSV")
    ap.add_argument("--top",         type=int, default=10)
    ap.add_argument("--output",      type=Path, default=None,
                    help="CSV output path (default: stdout)")
    args = ap.parse_args()

    if args.from_liana:
        out = from_liana(args.neighborhoods, args.from_liana, args.top)
    else:
        if not (args.gene and args.celltype):
            ap.error("Provide either --from-liana OR both --gene and --celltype")
        out = lookup(args.neighborhoods, args.gene, args.celltype)

    if args.output:
        out.to_csv(args.output, index=False)
        print(f"Wrote {len(out)} rows to {args.output}", file=sys.stderr)
    else:
        out.to_csv(sys.stdout, index=False)


if __name__ == "__main__":
    main()
