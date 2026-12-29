#!/usr/bin/env python3
"""Computational Ala scan from the per-atom energies written by energy.py.

An X->Ala mutation removes every side-chain atom beyond CB, so the change in
the interaction energy is minus the sum of what those atoms contribute:

    ddG(Ala) = dG(mutant) - dG(wild type) = - sum_{side-chain atoms} (elec + vdw + solv)

ddG > 0 : the side chain stabilises the interface (hot spot candidate)
ddG < 0 : the side chain destabilises it

Gly has no side chain, so it cannot be scanned (skipped). The solvation term
of the atoms that are removed is dropped, but the surface areas of the
neighbouring atoms are not recalculated.

Example:
    python3 alascan.py work/AC_atoms.csv work/AC_residues.csv --out work/AC_ala.csv
"""
import argparse
import csv
from collections import OrderedDict

import numpy as np
from scipy.stats import pearsonr, spearmanr

BACKBONE = {"N", "H", "CA", "HA", "HA2", "HA3", "C", "O", "OXT", "OC1", "OC2",
            "CB", "HB", "HB1", "HB2", "HB3", "H1", "H2", "H3"}


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("atoms_csv", help="*_atoms.csv from energy.py")
    p.add_argument("residues_csv", help="*_residues.csv from energy.py")
    p.add_argument("--out", required=True)
    p.add_argument("--only-interface", action="store_true",
                   help="write only residues flagged as interface")
    args = p.parse_args()

    side = OrderedDict()      # (chain, resnum, resname) -> [elec, vdw, solv, n_atoms]
    with open(args.atoms_csv) as fh:
        for r in csv.DictReader(fh):
            key = (r["chain"], int(r["resnum"]), r["resname"])
            side.setdefault(key, [0.0, 0.0, 0.0, 0])
            if r["atom"] not in BACKBONE:
                s = side[key]
                s[0] += float(r["elec"]); s[1] += float(r["vdw"]); s[2] += float(r["solv"])
                s[3] += 1

    rows = []
    with open(args.residues_csv) as fh:
        for r in csv.DictReader(fh):
            key = (r["chain"], int(r["resnum"]), r["resname"])
            e, v, s, n = side[key]
            if n == 0:                       # Gly (or nothing beyond CB)
                continue
            rows.append({
                "chain": key[0], "resnum": key[1], "resname": key[2],
                "side_atoms": n,
                "d_elec": -e, "d_vdw": -v, "d_solv": -s, "ddG_ala": -(e + v + s),
                "E_full": float(r["E_full"]), "interface": r["interface"],
            })
    if args.only_interface:
        rows = [r for r in rows if r["interface"] == "1"]

    with open(args.out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["chain", "resnum", "resname", "side_atoms", "d_elec", "d_vdw",
                    "d_solv", "ddG_ala", "E_full", "interface"])
        for r in rows:
            w.writerow([r["chain"], r["resnum"], r["resname"], r["side_atoms"],
                        *(f"{r[k]:.4f}" for k in ("d_elec", "d_vdw", "d_solv", "ddG_ala", "E_full")),
                        r["interface"]])
    print(f"wrote {len(rows)} residues to {args.out}")

    iface = [r for r in rows if r["interface"] == "1"] or rows
    x = np.array([r["E_full"] for r in iface])
    y = np.array([r["ddG_ala"] for r in iface])
    print(f"\nAla scan vs direct interaction energy, {len(iface)} interface residues")
    print(f"  Pearson  r(E_full, ddG_ala) = {pearsonr(x, y)[0]:.2f}")
    print(f"  Spearman r(E_full, ddG_ala) = {spearmanr(x, y)[0]:.2f}")
    print("  (E_full is negative for stabilising residues, ddG_ala positive, "
          "so a negative correlation means the two methods agree)")

    print("\nTen residues with the largest ddG(Ala):")
    for r in sorted(iface, key=lambda r: -r["ddG_ala"])[:10]:
        print(f"  {r['chain']} {r['resname']}{r['resnum']:<5d} ddG {r['ddG_ala']:7.2f}  "
              f"(elec {r['d_elec']:6.2f}, vdw {r['d_vdw']:6.2f}, solv {r['d_solv']:6.2f})  "
              f"E_full {r['E_full']:7.2f}")


if __name__ == "__main__":
    main()
