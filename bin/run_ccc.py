#!/usr/bin/env python3
"""Cell-cell communication inference with LIANA using LEMUR DEA statistics."""
import argparse
import os
from pathlib import Path

import pandas as pd
import scanpy as sc
import liana as li


def load_dea(dea_paths: list[Path]) -> pd.DataFrame:
    """Concat LEMUR deg_stats_*.csv files into a single long-format DataFrame."""
    frames = {}
    for p in dea_paths:
        frames[p.name] = pd.read_csv(p, index_col=0)
    dea = pd.concat(frames).reset_index().set_index("name")
    dea.rename(columns={"cell_type": "cg_cov"}, inplace=True)
    return dea


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--h5ad",          required=True)
    parser.add_argument("--dea",           required=True, nargs="+",
                        help="List of deg_stats_*.csv files from LEMUR")
    parser.add_argument("--output",        required=True,
                        help="Output CSV path for ligand-receptor results")
    parser.add_argument("--celltype-col",  default="cg_cov")
    parser.add_argument("--condition-col", default="Condition")
    parser.add_argument("--contrast-a",    required=True)
    parser.add_argument("--expr-prop",     type=float, default=0.1)
    parser.add_argument("--resource",      default="consensus")
    args = parser.parse_args()

    dea_df = load_dea([Path(p) for p in args.dea])
    # Standardize the column used by liana to group cells
    if args.celltype_col != "cg_cov":
        dea_df.rename(columns={"cg_cov": args.celltype_col}, inplace=True)

    adata = sc.read_h5ad(args.h5ad)
    adata = adata[adata.obs[args.condition_col] == args.contrast_a].copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    lr_res = li.multi.df_to_lr(
        adata,
        dea_df=dea_df,
        resource_name=args.resource,
        expr_prop=args.expr_prop,
        groupby=args.celltype_col,
        stat_keys=[
            "pval", "adj_pval", "t_statistic",
            "did_pval", "did_adj_pval", "did_lfc",
        ],
        use_raw=False,
        complex_col="t_statistic",
        verbose=True,
        return_all_lrs=False,
    )

    os.makedirs(os.path.dirname(os.path.abspath(args.output)) or ".", exist_ok=True)
    lr_res.sort_values("interaction_did_adj_pval").to_csv(args.output, index=False)
    print(f"Saved {len(lr_res)} interactions to {args.output}")


if __name__ == "__main__":
    main()
