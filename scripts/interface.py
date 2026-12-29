#!/usr/bin/env python3
"""List interface residues between chain pairs of a PDB file.

A residue is an interface residue if any of its heavy atoms lies within
--cutoff Angstrom of any heavy atom of the other chain.

Example:
    python3 interface.py 2vgb_nocap.pdb --cutoff 5.0 --out interface_5.0.csv
"""
import argparse
import csv
import itertools

from Bio.PDB import NeighborSearch, PDBParser


def heavy_atoms(chain):
    return [a for a in chain.get_atoms() if a.element != "H"]


def interface_residues(chain1, chain2, cutoff):
    """Return {chain_id: {(resnum, resname): min_distance}} for both chains."""
    found = {chain1.id: {}, chain2.id: {}}
    search = NeighborSearch(heavy_atoms(chain2))
    for a in heavy_atoms(chain1):
        for b in search.search(a.coord, cutoff):
            d = a - b
            r1, r2 = a.get_parent(), b.get_parent()
            k1 = (r1.id[1], r1.get_resname())
            k2 = (r2.id[1], r2.get_resname())
            if d < found[chain1.id].get(k1, 1e9):
                found[chain1.id][k1] = d
            if d < found[chain2.id].get(k2, 1e9):
                found[chain2.id][k2] = d
    return found


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("pdb")
    p.add_argument("--cutoff", type=float, default=5.0, help="distance in Angstrom")
    p.add_argument("--chains", default=None, help="e.g. ABCD (default: all chains)")
    p.add_argument("--out", default=None, help="CSV output file")
    args = p.parse_args()

    model = PDBParser(QUIET=True).get_structure("s", args.pdb)[0]
    ids = list(args.chains) if args.chains else [c.id for c in model]
    rows = []
    print(f"cutoff = {args.cutoff} A")
    for c1, c2 in itertools.combinations(ids, 2):
        found = interface_residues(model[c1], model[c2], args.cutoff)
        n1, n2 = len(found[c1]), len(found[c2])
        print(f"  {c1}-{c2}: {n1} residues in {c1}, {n2} residues in {c2}")
        for ch, other in ((c1, c2), (c2, c1)):
            for (num, name), d in sorted(found[ch].items()):
                rows.append([f"{c1}-{c2}", ch, num, name, round(d, 2)])
    if args.out:
        with open(args.out, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["pair", "chain", "resnum", "resname", "min_dist_A"])
            w.writerows(rows)
        print(f"wrote {len(rows)} rows to {args.out}")


if __name__ == "__main__":
    main()
