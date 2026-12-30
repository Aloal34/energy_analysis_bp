#!/usr/bin/env python3
"""Read the FoldX output and put it next to our own energies.

Reads the AnalyseComplex summaries of the two interfaces, and the summaries of
every mutant BuildModel produced, and matches each mutant back to its variant
name using the individual_list.txt that was sent to FoldX.

    ddG(FoldX) = interaction energy of the mutant - interaction energy of the
                 wild type, so a positive value means the variant weakens the
                 interface, the same sign convention we use.

Example:
    python3 parse_foldx.py foldx --ours results/AC_variants.csv \
        --out results/foldx_comparison.csv
"""
import argparse
import csv
import glob
import os
import re


def pearson(a, b):
    """Pearson correlation, written out so we do not need scipy."""
    n = len(a)
    ma, mb = sum(a) / n, sum(b) / n
    num = sum((p - ma) * (q - mb) for p, q in zip(a, b))
    den = (sum((p - ma) ** 2 for p in a) * sum((q - mb) ** 2 for q in b)) ** 0.5
    return num / den if den else float("nan")


def rank(v):
    """Ranks of the values, used for the Spearman correlation."""
    order = sorted(range(len(v)), key=lambda i: v[i])
    r = [0] * len(v)
    for pos, i in enumerate(order):
        r[i] = pos + 1
    return r


def interaction_energy(path):
    """Pull the Interaction Energy column out of a FoldX summary."""
    rows = [l.rstrip("\n").split("\t") for l in open(path) if l.strip()]
    for i, r in enumerate(rows):
        if "Interaction Energy" in r:
            return float(rows[i + 1][r.index("Interaction Energy")])
    raise SystemExit(f"no Interaction Energy column in {path}")


def read_variant_order(path):
    """individual_list.txt holds one mutant per line, in the order FoldX numbers them."""
    names = []
    for line in open(path):
        line = line.strip().rstrip(";")
        if not line:
            continue
        # a line looks like  KA348N,KC348N  -> we want K348N
        first = line.split(",")[0]
        m = re.match(r"^([A-Z])([A-Za-z0-9])(\d+)([A-Z])$", first)
        names.append(f"{m.group(1)}{m.group(3)}{m.group(4)}" if m else first)
    return names


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("foldx_dir")
    p.add_argument("--ours", default="results/AC_variants.csv")
    p.add_argument("--out", required=True)
    args = p.parse_args()

    rows = []
    # our own interface numbers, for the side by side
    ours_iface = {"AC": -253.89, "AB": -37.51}
    wt = {}

    # the two interfaces
    for pair in ("AC", "AB"):
        hits = glob.glob(os.path.join(args.foldx_dir, pair, "Summary*.fxout"))
        if not hits:
            print(f"{pair}: no Summary*.fxout, run foldx_commands.sh first")
            continue
        val = interaction_energy(hits[0])
        wt[pair] = val
        rows.append({"what": f"interface {pair}", "foldx": val, "ours": ours_iface[pair]})
        print(f"interface {pair}:  FoldX {val:8.2f}   ours {ours_iface[pair]:9.2f} kcal/mol")

    if "AC" in wt and "AB" in wt:
        print(f"\nA-C is {wt['AC'] / wt['AB']:.1f}x stronger than A-B by FoldX, "
              f"{ours_iface['AC'] / ours_iface['AB']:.1f}x by our raw numbers")

    # the mutants, matched back to their variant names
    list_file = os.path.join(args.foldx_dir, "individual_list.txt")
    mut_dir = os.path.join(args.foldx_dir, "mutants")
    if os.path.exists(list_file) and os.path.isdir(mut_dir):
        names = read_variant_order(list_file)

        # our own ddG, to compare against
        ours_var = {}
        if os.path.exists(args.ours):
            ours_var = {r["variant"]: float(r["ddG_vs_wt"])
                        for r in csv.DictReader(open(args.ours))}

        muts = []
        for path in glob.glob(os.path.join(mut_dir, "Summary*.fxout")):
            m = re.search(r"_(\d+)_AC\.fxout$", os.path.basename(path))
            if not m:
                continue
            idx = int(m.group(1))
            if idx > len(names):
                continue
            name = names[idx - 1]
            ie = interaction_energy(path)
            muts.append({"variant": name, "foldx_dG": ie,
                         "foldx_ddG": ie - wt.get("AC", 0.0),
                         "our_ddG": ours_var.get(name, "")})

        muts.sort(key=lambda r: -r["foldx_ddG"])
        if muts:
            print(f"\n{'variant':10s}{'FoldX ddG':>11s}{'our ddG':>10s}")
            for r in muts:
                ours_txt = f"{r['our_ddG']:10.2f}" if r["our_ddG"] != "" else " " * 10
                print(f"{r['variant']:10s}{r['foldx_ddG']:11.2f}{ours_txt}")
            rows.extend({"what": f"variant {r['variant']}", "foldx": r["foldx_ddG"],
                         "ours": r["our_ddG"]} for r in muts)

            # do the two methods rank the variants the same way?
            both = [(r["foldx_ddG"], r["our_ddG"]) for r in muts if r["our_ddG"] != ""]
            if len(both) > 2:
                x = [b[0] for b in both]
                y = [b[1] for b in both]
                print(f"\nagreement on the {len(both)} variants: "
                      f"Pearson {pearson(x, y):+.2f}, Spearman {pearson(rank(x), rank(y)):+.2f}")
                same = sum(1 for a, b in zip(x, y) if (a > 0) == (b > 0))
                print(f"same sign (both weaken, or neither): {same}/{len(both)}")

    with open(args.out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["what", "foldx_kcal_mol", "ours_kcal_mol"])
        for r in rows:
            w.writerow([r["what"], f"{r['foldx']:.2f}", r["ours"]])
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
