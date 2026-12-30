#!/usr/bin/env python3
"""Effect of known PKLR sequence variants on the interface energy (Step 5).

For every UniProt variant that falls on one of the analysed interfaces, the
sidechain is rebuilt with the PyMOL mutagenesis wizard in BOTH chains of the
pair (the tetramer is a homotetramer, so a patient carries the change in every
subunit) and the interaction energy is recomputed.

    ddG(variant) = dG(mutant) - dG(wild type)      kcal/mol
    ddG > 0 : the variant weakens the interface

Charges come from a united-atom library built from the wild-type PDBQT: the
charge of every hydrogen is folded onto the heavy atom it is bonded to, so a
rebuilt sidechain (which has no hydrogens) can still be given amber charges.
Wild type and mutant are both evaluated with that same model, so the
difference between them is consistent.

Example:
    python3 variants.py data/pklr.pdbqt data/2vgb_fixed.pdb \
        --variants results/pklr_variants_uniprot.csv \
        --vdwprm data/pklr.vdwprm --radii data/vdw.radii \
        --chains A C --interface results/interface_6.0.csv --out results/AC_variants.csv
"""
import argparse
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import energy as E          # the module written for step 2, reused here

AA3 = {"A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "Q": "GLN",
       "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS",
       "M": "MET", "F": "PHE", "P": "PRO", "S": "SER", "T": "THR", "W": "TRP",
       "Y": "TYR", "V": "VAL"}

# gromacs and PyMOL disagree on a few atom names
ALIAS = {("ILE", "CD1"): "CD", ("ILE", "CD"): "CD1"}

N_SPHERE = 480      # points per atom for the surface, lowered for speed


# ------------------------------------------------------------------ input ---
def read_pdbqt_united(path, par):
    """Heavy atoms only, with the charge of each hydrogen folded onto its parent."""
    heavy, hydro = [], []
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        rest = line[54:].split()
        a = {"chain": line[21], "resnum": int(line[22:26]),
             "resname": line[17:20].strip(), "name": line[12:16].strip(),
             "xyz": np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])]),
             "q": float(rest[-2]), "type": rest[-1]}
        (hydro if a["type"].startswith("H") else heavy).append(a)

    # each hydrogen gives its charge to the closest heavy atom of its own residue
    xyz = np.array([a["xyz"] for a in heavy])
    keys = [(a["chain"], a["resnum"]) for a in heavy]
    for h in hydro:
        same = [i for i, k in enumerate(keys) if k == (h["chain"], h["resnum"])]
        d = np.linalg.norm(xyz[same] - h["xyz"], axis=1)
        heavy[same[int(d.argmin())]]["q"] += h["q"]
    return heavy


def build_library(atoms):
    """(resname, atomname) -> (charge, amber type), averaged over the whole structure."""
    acc = {}
    for a in atoms:
        k = (a["resname"], a["name"])
        acc.setdefault(k, [0.0, 0, a["type"]])
        acc[k][0] += a["q"]
        acc[k][1] += 1
    return {k: (v[0] / v[1], v[2]) for k, v in acc.items()}


def read_pdb_heavy(path, chains):
    atoms = []
    for line in open(path):
        if not line.startswith("ATOM"):
            continue
        name = line[12:16].strip()
        if name.startswith("H") or line[21] not in chains:
            continue
        atoms.append({"chain": line[21], "resnum": int(line[22:26]),
                      "resname": line[17:20].strip(), "name": name,
                      "xyz": np.array([float(line[30:38]), float(line[38:46]),
                                       float(line[46:54])])})
    return atoms


# ----------------------------------------------------------------- energy ---
def assign(atoms, lib, par, radii):
    """Give every atom its charge, vdw parameters and radius. Returns arrays."""
    q, eps, sig, fsrf, rad, missing = [], [], [], [], [], 0
    for a in atoms:
        k = (a["resname"], a["name"])
        if k not in lib and (a["resname"], a["name"]) in ALIAS:
            k = (a["resname"], ALIAS[(a["resname"], a["name"])])
        if k not in lib:
            missing += 1
            q.append(0.0); eps.append(0.086); sig.append(3.4); fsrf.append(0.0)
            rad.append(E.FALLBACK_RADII.get(a["name"][0], 1.7))
            continue
        charge, atype = lib[k]
        e, s, f = par[atype]
        q.append(charge); eps.append(e); sig.append(s); fsrf.append(f)
        rname, aname = a["resname"], a["name"]
        if (rname, aname) in radii:
            rad.append(radii[(rname, aname)])
        elif (rname, ALIAS.get((rname, aname), aname)) in radii:
            rad.append(radii[(rname, ALIAS[(rname, aname)])])
        else:
            rad.append(E.FALLBACK_RADII.get(aname[0], 1.7))
    return (np.array([a["xyz"] for a in atoms]), np.array(q), np.array(eps),
            np.array(sig), np.array(fsrf), np.array(rad), missing)


def interaction_energy(atoms, lib, par, radii, c1, c2):
    """dG between the two chains, with the united-atom model."""
    A = [a for a in atoms if a["chain"] == c1]
    B = [a for a in atoms if a["chain"] == c2]
    xa, qa, ea, sa_, fa, ra, m1 = assign(A, lib, par, radii)
    xb, qb, eb, sb_, fb, rb, m2 = assign(B, lib, par, radii)

    # electrostatics and van der Waals across the interface
    el_a, vd_a, _, _ = E.pair_energies(xa, qa, ea, sa_, xb, qb, eb, sb_)
    elec, vdw = el_a.sum(), vd_a.sum()

    # solvation, from the surface each chain loses on binding
    both_xyz = np.vstack([xa, xb])
    both_rad = np.concatenate([ra, rb])
    asa_c = E.sasa(both_xyz, both_rad, n=N_SPHERE)
    asa_a = E.sasa(xa, ra, n=N_SPHERE)
    asa_b = E.sasa(xb, rb, n=N_SPHERE)
    na = len(A)
    solv = (fa * (asa_c[:na] - asa_a)).sum() + (fb * (asa_c[na:] - asa_b)).sum()
    return elec + vdw + solv, elec, vdw, solv, m1 + m2


# -------------------------------------------------------------- mutagenesis --
def _clash_score(coords, tree):
    """How badly a candidate sidechain overlaps its surroundings."""
    if len(coords) == 0:
        return 0.0
    d, _ = tree.query(coords, k=1)
    # anything closer than a normal contact counts, squared so bad ones dominate
    return float((np.clip(3.3 - d, 0, None) ** 2).sum())


def mutate(pdb_in, pdb_out, sites, mut3):
    """Rebuild one residue as mut3 in every chain of `sites`, choosing the
    rotamer that clashes least with the rest of the structure."""
    import pymol
    from pymol import cmd
    from scipy.spatial import cKDTree

    if not getattr(mutate, "_started", False):
        pymol.finish_launching(["pymol", "-qc"])
        mutate._started = True
    cmd.reinitialize()
    cmd.load(pdb_in, "wt")

    picked = []
    for chain, resnum in sites:
        cmd.wizard("mutagenesis")
        cmd.refresh_wizard()
        cmd.get_wizard().set_mode(mut3)
        cmd.get_wizard().do_select(f"/wt//{chain}/{resnum}")

        # everything around the residue we are about to replace
        env = cmd.get_model(f"(wt within 9 of (wt and chain {chain} and resi {resnum})) "
                            f"and not (wt and chain {chain} and resi {resnum}) "
                            f"and not hydro")
        tree = cKDTree(np.array([a.coord for a in env.atom])) if env.atom else None

        # try every rotamer the wizard offers and keep the cleanest one
        best, best_score = 1, None
        n_states = cmd.count_states("mutation") or 1
        for st in range(1, n_states + 1):
            cand = cmd.get_model("mutation", state=st)
            side = np.array([a.coord for a in cand.atom
                             if a.name not in ("N", "CA", "C", "O")
                             and not a.name.startswith("H")])
            score = _clash_score(side, tree) if tree is not None else 0.0
            if best_score is None or score < best_score:
                best, best_score = st, score
        cmd.get_wizard().do_state(best)
        cmd.get_wizard().apply()
        cmd.set_wizard()
        picked.append((best, n_states, best_score))

    cmd.save(pdb_out, "wt")
    # the worst remaining overlap, so the caller can flag a hopeless mutation
    return max(p[2] for p in picked), picked[0][0], picked[0][1]


# ----------------------------------------------------------------- main -----
def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("pdbqt")
    p.add_argument("pdb")
    p.add_argument("--variants", required=True)
    p.add_argument("--vdwprm", required=True)
    p.add_argument("--radii", required=True)
    p.add_argument("--chains", nargs=2, required=True)
    p.add_argument("--interface", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--workdir", default="work_variants")
    args = p.parse_args()

    c1, c2 = args.chains
    os.makedirs(args.workdir, exist_ok=True)
    par = E.read_vdwprm(args.vdwprm)
    radii = E.read_radii(args.radii)

    # the library of charges and atom types, from the wild-type PDBQT
    lib = build_library(read_pdbqt_united(args.pdbqt, par))
    print(f"library: {len(lib)} (residue, atom) entries")

    # the variants that sit on this interface
    flagged = E.read_interface(args.interface, c1, c2)
    positions = {n for ch, n in flagged}
    variants = [v for v in csv.DictReader(open(args.variants))
                if int(v["position"]) in positions]
    print(f"{len(variants)} known variants on the {c1}-{c2} interface")

    # wild-type reference, with the same model
    wt_atoms = read_pdb_heavy(args.pdb, {c1, c2})
    dg_wt, el, vd, so, miss = interaction_energy(wt_atoms, lib, par, radii, c1, c2)
    print(f"wild type: dG = {dg_wt:.2f}  (elec {el:.1f}, vdw {vd:.1f}, solv {so:.1f})"
          f"{'' if not miss else f', {miss} atoms unmatched'}")

    rows = []
    for i, v in enumerate(variants, 1):
        pos, wt1, mut1 = int(v["position"]), v["wt"], v["mut"]
        mut3 = AA3[mut1]
        tag = f"{wt1}{pos}{mut1}"
        out_pdb = os.path.join(args.workdir, f"{c1}{c2}_{tag}.pdb")
        try:
            clash, rot, n_rot = mutate(args.pdb, out_pdb, [(c1, pos), (c2, pos)], mut3)
            atoms = read_pdb_heavy(out_pdb, {c1, c2})
            dg, e_, v_, s_, m_ = interaction_energy(atoms, lib, par, radii, c1, c2)
        except Exception as exc:                      # a rotamer that cannot be built
            print(f"  [{i}/{len(variants)}] {tag}: failed ({exc})")
            continue
        # a rotamer that still overlaps gives a meaningless Lennard-Jones term.
        # we judge that on the sterics alone, not on the size of ddG: losing a
        # salt bridge is a big real number, an overlap is a fake one.
        dvdw = v_ - vd
        reliable = clash < 1.5 and dvdw < 10.0
        rows.append({"variant": tag, "position": pos, "wt": wt1, "mut": mut1,
                     "dG": dg, "ddG": dg - dg_wt, "elec": e_, "vdw": v_, "solv": s_,
                     "clash": clash, "dvdw": dvdw, "rotamer": f"{rot}/{n_rot}",
                     "reliable": int(reliable),
                     "unmatched_atoms": m_, "note": v["note"]})
        flag = "" if reliable else "   <- sidechain does not fit, value not quantitative"
        print(f"  [{i}/{len(variants)}] {tag:8s} ddG {dg - dg_wt:+9.2f}  "
              f"d_vdw {dvdw:+8.2f}  clash {clash:5.2f}{flag}")

    rows.sort(key=lambda r: -r["ddG"])
    with open(args.out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["variant", "position", "wt", "mut", "dG", "ddG_vs_wt",
                    "elec", "vdw", "solv", "d_vdw_vs_wt", "clash_score", "rotamer", "reliable",
                    "unmatched_atoms", "note"])
        for r in rows:
            w.writerow([r["variant"], r["position"], r["wt"], r["mut"],
                        f"{r['dG']:.2f}", f"{r['ddG']:.2f}", f"{r['elec']:.2f}",
                        f"{r['vdw']:.2f}", f"{r['solv']:.2f}",
                        f"{r['dvdw']:.2f}", f"{r['clash']:.2f}", r["rotamer"], r["reliable"],
                        r["unmatched_atoms"], r["note"]])
    print(f"\nwrote {len(rows)} variants to {args.out}  (wild type dG = {dg_wt:.2f})")


if __name__ == "__main__":
    main()
