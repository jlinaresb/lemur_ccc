#!/usr/bin/env python3
"""Print unique cell-type values from an AnnData .obs column, one per line."""
import argparse

import anndata as ad


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--h5ad", required=True)
    parser.add_argument("--celltype-col", required=True)
    parser.add_argument("--output", required=True,
                        help="Output text file, one cell type per line")
    args = parser.parse_args()

    adata = ad.read_h5ad(args.h5ad, backed="r")
    values = adata.obs[args.celltype_col].astype(str).unique().tolist()
    values = sorted(v for v in values if v and v.lower() != "nan")

    with open(args.output, "w") as fh:
        for v in values:
            fh.write(v + "\n")

    print(f"Found {len(values)} cell types in '{args.celltype_col}'")


if __name__ == "__main__":
    main()
