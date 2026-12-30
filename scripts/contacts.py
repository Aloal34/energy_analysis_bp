#!/usr/bin/env python3
"""Classify the interactions across a protein-protein interface.

Reads the PDBQT used for the energy calculation and reports, for one chain
pair, the contacts that fall into three classes:

  salt bridge : charged N of Arg/Lys/His  <->  charged O of Asp/Glu   (< 4.0 A)
  hydrogen bond : any side-chain/backbone N or O  <->  N or O         (< 3.5 A)
  hydrophobic : apolar side-chain carbons                             (< 4.5 A)

Example:
    python3 contacts.py data/pklr.pdbqt --chains A C --out results/contacts_AC.csv
"""
import argparse
import csv

import numpy as np

# atoms that carry the positive and negative charges of each side chain
CATION = {("ARG", "NE"), ("ARG", "NH1"), ("ARG", "NH2"),
          ("LYS", "NZ"), ("HIS", "ND1"), ("HIS", "NE2")}
ANION = {("ASP", "OD1"), ("ASP", "OD2"), ("GLU", "OE1"), ("GLU", "OE2")}

# residues whose side chains are apolar
APOLAR = {"ALA", "VAL", "LEU", "ILE", "MET", "PHE", "PRO", "TRP", "CYS"}
BACKBONE = {"N", "CA", "C", "O", "OXT"}

CUT_SALT, CUT_HB, CUT_PHOB = 4.0, 3.5, 4.5


def read_pdbqt(path, chains):
    # keep the heavy atoms of the two chains of interest
    atoms = []
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        ch = line[21]
        name = line[12:16].strip()
        if ch not in chains or name.startswith("H"):
            continue
        atoms.append({
            "chain": ch,
            "resnum": int(line[22:26]),
            "resname": line[17:20].strip(),
            "name": name,
            "xyz": (float(line[30:38]), float(line[38:46]), float(line[46:54])),
        })
    return atoms


def classify(a, b, d):
    # decide which kind of interaction a pair of atoms makes
    ka = (a["resname"], a["name"])
    kb = (b["resname"], b["name"])
    if d <= CUT_SALT and ((ka in CATION and kb in ANION) or (ka in ANION and kb in CATION)):
        return "salt bridge"
    # two like charges facing each other are repulsive, not a hydrogen bond
    if d <= CUT_SALT and ((ka in CATION and kb in CATION) or (ka in ANION and kb in ANION)):
        return "charge repulsion"
    if d <= CUT_HB and a["name"][0] in "NO" and b["name"][0] in "NO":
        return "hydrogen bond"
    if (d <= CUT_PHOB and a["name"][0] == "C" and b["name"][0] == "C"
            and a["resname"] in APOLAR and b["resname"] in APOLAR
            and a["name"] not in BACKBONE and b["name"] not in BACKBONE):
        return "hydrophobic"
    return None


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("pdbqt")
    p.add_argument("--chains", nargs=2, required=True)
    p.add_argument("--out", required=True)
    args = p.parse_args()

    c1, c2 = args.chains
    atoms = read_pdbqt(args.pdbqt, set(args.chains))
    A = [a for a in atoms if a["chain"] == c1]
    B = [a for a in atoms if a["chain"] == c2]
    xa = np.array([a["xyz"] for a in A])
    xb = np.array([a["xyz"] for a in B])

    # all pairwise distances, in blocks to keep the memory sane
    rows = []
    for s in range(0, len(A), 400):
        sl = slice(s, s + 400)
        d = np.linalg.norm(xa[sl, None, :] - xb[None, :, :], axis=2)
        for i, j in zip(*np.where(d <= CUT_PHOB)):
            a, b = A[s + i], B[j]
            kind = classify(a, b, d[i, j])
            if kind:
                rows.append([kind, f"{a['resname']}{a['resnum']}.{a['chain']}", a["name"],
                             f"{b['resname']}{b['resnum']}.{b['chain']}", b["name"],
                             round(float(d[i, j]), 2)])

    rows.sort(key=lambda r: (r[0], r[5]))
    with open(args.out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["type", "residue_1", "atom_1", "residue_2", "atom_2", "distance_A"])
        w.writerows(rows)

    # short summary on screen
    for kind in ("salt bridge", "hydrogen bond", "hydrophobic", "charge repulsion"):
        sel = [r for r in rows if r[0] == kind]
        pairs = {(r[1], r[3]) for r in sel}
        print(f"{kind:15s} {len(sel):4d} atom contacts between {len(pairs)} residue pairs")
        for r in sel[:8]:
            print(f"    {r[1]:12s} {r[2]:4s} -- {r[3]:12s} {r[4]:4s}  {r[5]:.2f} A")
    print(f"\nwrote {len(rows)} contacts to {args.out}")


if __name__ == "__main__":
    main()
