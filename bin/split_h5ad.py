#!/usr/bin/env python3
"""Split an AnnData .h5ad into one file per cell type.

Reads the input in backed mode so only one cell-type slice is held in memory
at a time. Emits `ct_<sanitized_label>.h5ad` files plus a `manifest.tsv` that
maps original → sanitized label → n_cells → filename.
"""
import argparse
import os
import re
import sys

import anndata as ad


def sanitize(name: str) -> str:
    safe = re.sub(r"[^A-Za-z0-9._-]", "_", str(name))
    safe = re.sub(r"_+", "_", safe).strip("._-")
    return safe or "unnamed"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--h5ad",         required=True)
    ap.add_argument("--celltype-col", required=True)
    ap.add_argument("--celltypes",    default=None,
                    help="Optional comma-separated subset of cell types")
    ap.add_argument("--outdir",       default=".")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    adata = ad.read_h5ad(args.h5ad, backed="r")
    col = args.celltype_col
    if col not in adata.obs.columns:
        raise SystemExit(
            f"Column '{col}' not found in obs. Available: {list(adata.obs.columns)}"
        )

    labels = adata.obs[col].astype(str)
    present = set(labels.unique())

    if args.celltypes:
        wanted = {x.strip() for x in args.celltypes.split(",") if x.strip()}
        missing = wanted - present
        if missing:
            print(f"WARN: cell types not in obs: {sorted(missing)}", file=sys.stderr)
        wanted &= present
    else:
        wanted = present

    manifest = []
    for ct in sorted(wanted):
        mask = (labels == ct).values
        n = int(mask.sum())
        if n == 0:
            continue
        safe = sanitize(ct)
        fname = f"ct_{safe}.h5ad"
        out_path = os.path.join(args.outdir, fname)
        sub = adata[mask].to_memory()
        sub.write_h5ad(out_path)
        del sub
        manifest.append((ct, safe, n, fname))
        print(f"  wrote {fname}  ({n} cells)", file=sys.stderr)

    with open(os.path.join(args.outdir, "manifest.tsv"), "w") as fh:
        fh.write("original\tsanitized\tn_cells\tfile\n")
        for row in manifest:
            fh.write("\t".join(map(str, row)) + "\n")

    print(f"Split {len(manifest)} cell types into {args.outdir}", file=sys.stderr)


if __name__ == "__main__":
    main()
