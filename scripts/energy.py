#!/usr/bin/env python3
"""Interaction energy between two chains of a PDBQT structure.

dG(A-B) = dG_elec + dG_vdw + dG_solv(AB) - dG_solv(A) - dG_solv(B)

  elec : Coulomb, 332.16 qi qj / (eps(r) r), Mehler-Solmajer eps(r)
  vdw  : Lennard-Jones 4 eps ((s/r)^12 - (s/r)^6), Lorentz-Berthelot combination
  solv : sum_i sigma_i * ASA_i   (sigma = 'fsrf' column of the vdwprm file)

Structure of the calculation:
  * elec and vdw are summed over all atom pairs (one atom in each chain).
  * solv is the change of sum(sigma*ASA) when each chain goes from isolated
    to the complex (only the two chains of the pair are present).
  * Everything is first computed per atom, then summed per residue.

Example:
    python3 energy.py work/pklr.pdbqt --vdwprm work/pklr.vdwprm \\
        --radii BioPhysics/Energy_analysis_project/NACCESS/vdw.radii \\
        --chains A C --interface work/interface_6.0.csv --out work/AC
"""
import argparse
import csv
import sys
from collections import OrderedDict

import numpy as np
from scipy.spatial import cKDTree

PROBE = 1.4          # water probe radius (A)
N_POINTS = 960       # points per sphere in the Shrake-Rupley algorithm
CHUNK = 200          # atoms per block in the pairwise sums
FALLBACK_RADII = {"C": 1.76, "N": 1.65, "O": 1.40, "S": 1.85}


# ---------------------------------------------------------------- input ----
def read_pdbqt(path):
    atoms = []
    with open(path) as fh:
        for line in fh:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            rest = line[54:].split()
            atoms.append({
                "name": line[12:16].strip(),
                "resname": line[17:20].strip(),
                "chain": line[21],
                "resnum": int(line[22:26]),
                "xyz": (float(line[30:38]), float(line[38:46]), float(line[46:54])),
                "q": float(rest[-2]),
                "type": rest[-1],
            })
    return atoms


def read_vdwprm(path):
    """type -> (epsilon kcal/mol, sigma A, fsrf)"""
    par = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            t, eps, sig, _mass, fsrf = line.split()[:5]
            par[t] = (float(eps), float(sig), float(fsrf))
    return par


def read_radii(path):
    """NACCESS vdw.radii -> {(resname, atomname): radius}"""
    radii, res = {}, None
    with open(path) as fh:
        for line in fh:
            t = line.split()
            if not t or t[0].startswith("#"):
                continue
            if t[0] == "RESIDUE":
                # only amino-acid residues ("RESIDUE ATOM ALA 5"), not nucleic acids/hetero
                res = t[2] if t[1] == "ATOM" else None
            elif t[0] == "ATOM" and res is not None and len(t) >= 3:
                try:
                    radii[(res, t[1])] = float(t[2])
                except ValueError:
                    pass
    return radii


def read_interface(path, c1, c2):
    """set of (chain, resnum) flagged as interface for this chain pair"""
    flagged = set()
    with open(path) as fh:
        for row in csv.DictReader(fh):
            if row["pair"] in (f"{c1}-{c2}", f"{c2}-{c1}"):
                flagged.add((row["chain"], int(row["resnum"])))
    return flagged


# -------------------------------------------------------------- physics ----
def dielectric(r):
    """Mehler-Solmajer distance-dependent dielectric"""
    return 86.9525 / (1.0 + 7.7839 * np.exp(-0.3153 * r)) - 8.5525


def pair_energies(xa, qa, ea, sa, xb, qb, eb, sb):
    """Per-atom elec and vdw interaction of every atom with the other chain."""
    elec_a, vdw_a = np.zeros(len(xa)), np.zeros(len(xa))
    elec_b, vdw_b = np.zeros(len(xb)), np.zeros(len(xb))
    for s in range(0, len(xa), CHUNK):
        sl = slice(s, s + CHUNK)
        d = np.linalg.norm(xa[sl, None, :] - xb[None, :, :], axis=2)
        el = 332.16 * qa[sl, None] * qb[None, :] / (dielectric(d) * d)
        sig = 0.5 * (sa[sl, None] + sb[None, :])
        eps = np.sqrt(ea[sl, None] * eb[None, :])
        sr6 = (sig / d) ** 6
        lj = 4.0 * eps * (sr6 * sr6 - sr6)
        elec_a[sl], vdw_a[sl] = el.sum(1), lj.sum(1)
        elec_b += el.sum(0)
        vdw_b += lj.sum(0)
    return elec_a, vdw_a, elec_b, vdw_b


def sphere_points(n):
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    theta = np.pi * (1 + 5 ** 0.5) * i
    return np.column_stack([np.cos(theta) * np.sin(phi),
                            np.sin(theta) * np.sin(phi),
                            np.cos(phi)])


def sasa(xyz, radii, probe=PROBE, n=N_POINTS):
    """Shrake-Rupley accessible surface per atom (atoms with radius 0 are ignored)."""
    pts = sphere_points(n)
    big = radii + probe
    out = np.zeros(len(xyz))
    active = np.where(radii > 0)[0]
    tree = cKDTree(xyz[active])
    rmax = big[active].max()
    for k, i in enumerate(active):
        near = tree.query_ball_point(xyz[i], big[i] + rmax)
        nb = active[[j for j in near if j != k]]
        sphere = xyz[i] + big[i] * pts
        if len(nb):
            d2 = ((sphere[:, None, :] - xyz[nb][None, :, :]) ** 2).sum(2)
            free = 1.0 - (d2 < big[nb] ** 2).any(1).mean()
        else:
            free = 1.0
        out[i] = 4.0 * np.pi * big[i] ** 2 * free
    return out


# ----------------------------------------------------------------- main ----
def select_chain(atoms, chain, par, radii):
    sel = [a for a in atoms if a["chain"] == chain]
    if not sel:
        sys.exit(f"Chain {chain} not found in the PDBQT file")
    missing = {a["type"] for a in sel if a["type"] not in par}
    if missing:
        sys.exit(f"Atom types missing in the vdwprm file: {sorted(missing)}")
    rad, n_fallback = [], 0
    for a in sel:
        if a["type"].startswith("H"):
            rad.append(0.0)
        elif (a["resname"], a["name"]) in radii:
            rad.append(radii[(a["resname"], a["name"])])
        else:
            rad.append(FALLBACK_RADII[a["type"][0]])
            n_fallback += 1
    return {
        "atoms": sel,
        "xyz": np.array([a["xyz"] for a in sel]),
        "q": np.array([a["q"] for a in sel]),
        "eps": np.array([par[a["type"]][0] for a in sel]),
        "sig": np.array([par[a["type"]][1] for a in sel]),
        "fsrf": np.array([par[a["type"]][2] for a in sel]),
        "rad": np.array(rad),
        "n_fallback": n_fallback,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("pdbqt")
    p.add_argument("--vdwprm", required=True)
    p.add_argument("--radii", required=True, help="NACCESS vdw.radii file")
    p.add_argument("--chains", nargs=2, required=True, metavar=("C1", "C2"))
    p.add_argument("--interface", default=None,
                   help="CSV from interface.py (marks interface residues)")
    p.add_argument("--out", required=True, help="output prefix")
    args = p.parse_args()

    c1, c2 = args.chains
    atoms = read_pdbqt(args.pdbqt)
    par = read_vdwprm(args.vdwprm)
    radii = read_radii(args.radii)
    A = select_chain(atoms, c1, par, radii)
    B = select_chain(atoms, c2, par, radii)
    print(f"chain {c1}: {len(A['atoms'])} atoms   chain {c2}: {len(B['atoms'])} atoms")
    for c, X in ((c1, A), (c2, B)):
        if X["n_fallback"]:
            print(f"  note: {X['n_fallback']} atoms of chain {c} not in the radii file; "
                  "element radii used")

    # electrostatics and van der Waals
    ea, va, eb, vb = pair_energies(A["xyz"], A["q"], A["eps"], A["sig"],
                                   B["xyz"], B["q"], B["eps"], B["sig"])
    if abs(ea.sum() - eb.sum()) > 1e-6 * max(1.0, abs(ea.sum())) or \
       abs(va.sum() - vb.sum()) > 1e-6 * max(1.0, abs(va.sum())):
        sys.exit("Internal check failed: chain-wise sums differ")

    # solvation
    both_xyz = np.vstack([A["xyz"], B["xyz"]])
    both_rad = np.concatenate([A["rad"], B["rad"]])
    asa_cplx = sasa(both_xyz, both_rad)
    asa_a = sasa(A["xyz"], A["rad"])
    asa_b = sasa(B["xyz"], B["rad"])
    na = len(A["atoms"])
    sa = A["fsrf"] * (asa_cplx[:na] - asa_a)
    sb = B["fsrf"] * (asa_cplx[na:] - asa_b)

    elec_tot, vdw_tot = ea.sum(), va.sum()
    solv_tot = sa.sum() + sb.sum()
    dg = elec_tot + vdw_tot + solv_tot
    print("\nInteraction energy (kcal/mol)")
    print(f"  elec  {elec_tot:10.2f}")
    print(f"  vdw   {vdw_tot:10.2f}")
    print(f"  solv  {solv_tot:10.2f}   (chain {c1}: {sa.sum():.2f}, chain {c2}: {sb.sum():.2f})")
    print(f"  dG    {dg:10.2f}")

    # atom table
    with open(f"{args.out}_atoms.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["chain", "resnum", "resname", "atom", "elec", "vdw", "solv",
                    "asa_complex", "asa_isolated"])
        for X, e, v, s, ac, ai in ((A, ea, va, sa, asa_cplx[:na], asa_a),
                                   (B, eb, vb, sb, asa_cplx[na:], asa_b)):
            for k, at in enumerate(X["atoms"]):
                w.writerow([at["chain"], at["resnum"], at["resname"], at["name"],
                            f"{e[k]:.4f}", f"{v[k]:.4f}", f"{s[k]:.4f}",
                            f"{ac[k]:.2f}", f"{ai[k]:.2f}"])

    # residue table
    flagged = read_interface(args.interface, c1, c2) if args.interface else None
    rows = []
    for X, e, v, s in ((A, ea, va, sa), (B, eb, vb, sb)):
        res = OrderedDict()
        for k, at in enumerate(X["atoms"]):
            key = (at["chain"], at["resnum"], at["resname"])
            r = res.setdefault(key, [0.0, 0.0, 0.0])
            r[0] += e[k]; r[1] += v[k]; r[2] += s[k]
        for (ch, num, name), (re_, rv, rs) in res.items():
            rows.append({
                "chain": ch, "resnum": num, "resname": name,
                "elec": re_, "vdw": rv, "solv": rs,
                "E_full": re_ + rv + rs,                 # what the residue 'sees'
                "dG_share": 0.5 * (re_ + rv) + rs,      # sums to dG over both chains
                "interface": "" if flagged is None else int((ch, num) in flagged),
            })
    with open(f"{args.out}_residues.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["chain", "resnum", "resname", "elec", "vdw", "solv",
                    "E_full", "dG_share", "interface"])
        for r in rows:
            w.writerow([r["chain"], r["resnum"], r["resname"],
                        *(f"{r[k]:.4f}" for k in ("elec", "vdw", "solv", "E_full", "dG_share")),
                        r["interface"]])
    check = sum(r["dG_share"] for r in rows)
    print(f"\n  check: sum of dG_share over all residues = {check:.2f} (should equal dG)")

    if flagged is not None:
        print("\nHow much of the energy is on the interface residues? (kcal/mol)")
        print(f"  {'chain':5s} {'':10s} {'elec':>10s} {'vdw':>10s} {'solv':>10s}")
        for ch in (c1, c2):
            for label, sel in (("all", lambda r: True),
                               ("interface", lambda r: r["interface"] == 1)):
                rr = [r for r in rows if r["chain"] == ch and sel(r)]
                print(f"  {ch:5s} {label:10s} {sum(r['elec'] for r in rr):10.2f} "
                      f"{sum(r['vdw'] for r in rr):10.2f} {sum(r['solv'] for r in rr):10.2f}")

    print("\nTen most favourable residues by E_full:")
    for r in sorted(rows, key=lambda r: r["E_full"])[:10]:
        print(f"  {r['chain']} {r['resname']}{r['resnum']:<5d} elec {r['elec']:8.2f} "
              f"vdw {r['vdw']:8.2f} solv {r['solv']:8.2f}  E_full {r['E_full']:8.2f}")
    print(f"\nwrote {args.out}_residues.csv and {args.out}_atoms.csv")


if __name__ == "__main__":
    main()
