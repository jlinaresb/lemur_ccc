#!/usr/bin/env python3
"""Download a ligand-receptor resource from LIANA and save to CSV."""
import argparse

import liana as li


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resource", default="consensus",
                        help="LIANA resource name (default: consensus)")
    parser.add_argument("--output", required=True,
                        help="Output CSV path")
    args = parser.parse_args()

    lr = li.resource.select_resource(resource_name=args.resource)
    lr.to_csv(args.output)
    print(f"Saved {len(lr)} ligand-receptor pairs to {args.output}")


if __name__ == "__main__":
    main()
