#!/usr/bin/env python3
"""Write a FoldX individual_list.txt from our variants CSV.

FoldX wants one line per mutant, with the mutations separated by commas and
the line closed by a semicolon. Each mutation is written as
<wt one letter><chain><position><mutant one letter>, e.g. KA348N.

Example:
    python3 build_variant_list.py results/AC_variants.csv --chains A C --out individual_list.txt
"""
import argparse
import csv


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("variants_csv")
    p.add_argument("--chains", nargs="+", required=True)
    p.add_argument("--only-reliable", action="store_true",
                   help="skip the variants whose sidechain could not be built")
    p.add_argument("--out", required=True)
    args = p.parse_args()

    rows = list(csv.DictReader(open(args.variants_csv)))
    if args.only_reliable:
        rows = [r for r in rows if r["reliable"] == "1"]

    # one line per variant, the same change applied to every chain
    with open(args.out, "w") as fh:
        for r in rows:
            muts = [f"{r['wt']}{ch}{r['position']}{r['mut']}" for ch in args.chains]
            fh.write(",".join(muts) + ";\n")
    print(f"wrote {len(rows)} mutants to {args.out}")


if __name__ == "__main__":
    main()
