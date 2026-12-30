#!/usr/bin/env python3
"""Define the interface from the interaction energy instead of the distance.

The distance criterion calls a residue "interface" when it has an atom closer
than a cutoff to the other chain. Here a residue is "interface" when the
energy it exchanges with the other chain is larger than a threshold:

    |E_full| = |elec + vdw + solv|  >  --threshold   (kcal/mol)

The two definitions are then compared against each other (report question 2).

Example:
    python3 energy_interface.py results/AC_residues.csv --threshold 0.5 \
        --out results/AC_interface_energy.csv
"""
import argparse
import csv

import numpy as np
from scipy.stats import pearsonr


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("residues_csv", help="*_residues.csv written by energy.py")
    p.add_argument("--threshold", type=float, default=0.5,
                   help="|E_full| above which a residue counts as interface")
    p.add_argument("--clash-vdw", type=float, default=2.0,
                   help="vdw above which a residue is treated as a steric clash")
    p.add_argument("--out", required=True)
    args = p.parse_args()

    # read the per-residue energies
    rows = list(csv.DictReader(open(args.residues_csv)))
    for r in rows:
        for k in ("elec", "vdw", "solv", "E_full"):
            r[k] = float(r[k])
        r["by_distance"] = int(r["interface"])
        r["clash"] = r["vdw"] > args.clash_vdw
        r["by_energy"] = int(abs(r["E_full"]) > args.threshold)

    # confusion between the two definitions
    both = [r for r in rows if r["by_distance"] and r["by_energy"]]
    dist_only = [r for r in rows if r["by_distance"] and not r["by_energy"]]
    ener_only = [r for r in rows if r["by_energy"] and not r["by_distance"]]
    neither = [r for r in rows if not r["by_energy"] and not r["by_distance"]]

    # agreement between the two binary classifications
    x = np.array([r["by_distance"] for r in rows])
    y = np.array([r["by_energy"] for r in rows])
    phi = pearsonr(x, y)[0]
    jaccard = len(both) / max(1, len(both) + len(dist_only) + len(ener_only))

    # how much energy each definition captures
    total = sum(r["E_full"] for r in rows)
    e_dist = sum(r["E_full"] for r in rows if r["by_distance"])
    e_ener = sum(r["E_full"] for r in rows if r["by_energy"])

    print(f"threshold |E_full| > {args.threshold} kcal/mol")
    print(f"  residues in the file          {len(rows)}")
    print(f"  interface by distance (6.0 A) {sum(x)}")
    print(f"  interface by energy           {sum(y)}")
    print(f"  both                          {len(both)}")
    print(f"  distance only                 {len(dist_only)}")
    print(f"  energy only                   {len(ener_only)}")
    print(f"  neither                       {len(neither)}")
    print(f"\n  phi correlation of the two definitions = {phi:.2f}")
    print(f"  Jaccard overlap                        = {jaccard:.2f}")
    print(f"\n  energy captured, distance definition   = {e_dist:.1f} of {total:.1f} "
          f"({100 * e_dist / total:.0f}%)")
    print(f"  energy captured, energy definition     = {e_ener:.1f} of {total:.1f} "
          f"({100 * e_ener / total:.0f}%)")

    # the residues the distance criterion misses, worst first
    missed = sorted(ener_only, key=lambda r: r["E_full"])
    if missed:
        print("\n  residues with real energy that the 6.0 A cutoff misses:")
        for r in missed[:10]:
            print(f"    {r['resname']}{r['resnum']}.{r['chain']:3s} E_full {r['E_full']:7.2f}")

    # write the full table so the report can use it
    with open(args.out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["chain", "resnum", "resname", "elec", "vdw", "solv", "E_full",
                    "by_distance", "by_energy", "agree", "clash"])
        for r in rows:
            w.writerow([r["chain"], r["resnum"], r["resname"],
                        f"{r['elec']:.4f}", f"{r['vdw']:.4f}", f"{r['solv']:.4f}",
                        f"{r['E_full']:.4f}",
                        r["by_distance"], r["by_energy"],
                        int(r["by_distance"] == r["by_energy"]),
                        int(r["clash"])])
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
