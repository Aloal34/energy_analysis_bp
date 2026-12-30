#!/usr/bin/env python3
"""Render the interface figures of the PKLR tetramer with PyMOL.

Writes three images:
  pymol_fig1_tetramer.png     the whole tetramer and where the two interfaces are
  pymol_fig2_AC_hotspots.png  the A-C hot spots and the interactions they make
  pymol_fig3_AB_clash.png     the Arg442 charge repulsion of the A-B interface

Example:
    python3 interface_figs.py data/2vgb_fixed.pdb --figures figures
"""
import argparse
import os

import pymol
from pymol import cmd


def setup(pdb):
    # start PyMOL without a window and load the structure
    pymol.finish_launching(["pymol", "-qc"])
    cmd.reinitialize()
    cmd.load(pdb, "pklr")
    cmd.hide("everything")
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 1)
    cmd.set("antialias", 2)
    cmd.set("ray_shadows", 0)
    cmd.set("dash_width", 3.0)
    cmd.set("dash_gap", 0.35)
    cmd.set("label_size", 17)
    cmd.set("label_color", "black")
    cmd.set("label_position", (0, 2.2, 2.0))
    cmd.set("label_outline_color", "white")
    cmd.set("cartoon_transparency", 0.0)


def fig_tetramer(out):
    # the four subunits, each in its own colour
    cmd.hide("everything")
    cmd.show("cartoon", "pklr")
    cmd.color("skyblue", "chain A")
    cmd.color("salmon", "chain B")
    cmd.color("palegreen", "chain C")
    cmd.color("wheat", "chain D")

    # the residues of each interface, drawn as a surface patch
    cmd.select("iface_AC", "byres (chain A within 6 of chain C)")
    cmd.select("iface_AB", "byres (chain A within 6 of chain B)")
    cmd.show("surface", "iface_AC or iface_AB")
    cmd.set("transparency", 0.45)
    cmd.color("firebrick", "iface_AC")
    cmd.color("orange", "iface_AB")

    cmd.orient("pklr")
    cmd.zoom("pklr", 3)
    cmd.ray(1500, 1200)
    cmd.png(out, dpi=300)
    print("wrote", out)


def fig_ac_hotspots(out):
    # one copy of the two-fold symmetric site, so the picture stays readable
    cmd.hide("everything")
    cmd.delete("dist*")
    cmd.delete("lab*")
    cmd.select("site", "chain A and resi 348+350 or chain C and resi 427+392")

    # only the cartoon around the site, otherwise the rest of the protein hides it
    cmd.show("cartoon", "byres (polymer within 11 of site)")
    cmd.color("grey70", "chain A")
    cmd.color("skyblue", "chain C")
    cmd.set("cartoon_transparency", 0.8)

    # the sidechains that do the work
    cmd.show("sticks", "site and not (name C+N+O)")
    cmd.color("orange", "site and chain A and elem C")
    cmd.color("marine", "site and chain C and elem C")
    cmd.util.cnc("site")

    # the salt bridge Lys348(A) - Glu427(C)
    cmd.distance("dist_sb", "chain A and resi 348 and name NZ",
                 "chain C and resi 427 and name OE1+OE2")
    cmd.color("red", "dist_sb")

    # the hydrophobic contact Phe350(A) - Ala392(C)
    cmd.distance("dist_phob", "chain A and resi 350 and name CG+CD1+CD2+CE1+CE2+CZ",
                 "chain C and resi 392 and name CB")
    cmd.color("grey20", "dist_phob")
    cmd.hide("labels", "dist_phob")

    # we name each sidechain on the picture
    for ch, num, name in (("A", 348, "Lys348 (A)"), ("A", 350, "Phe350 (A)"),
                          ("C", 427, "Glu427 (C)"), ("C", 392, "Ala392 (C)")):
        sel = f"lab_{ch}{num}"
        cmd.select(sel, f"chain {ch} and resi {num} and name CB")
        cmd.label(sel, f'"{name}"')

    cmd.orient("site")
    cmd.zoom("site", 4.5)
    cmd.ray(1600, 1250)
    cmd.png(out, dpi=300)
    print("wrote", out)


def fig_ab_clash(out):
    # the small interface puts the same charged residue face to face with itself
    cmd.hide("everything")
    cmd.delete("dist*")
    cmd.delete("lab*")
    cmd.select("site", "chain A+B and resi 442+443+439+461")

    cmd.show("cartoon", "byres (polymer within 11 of site)")
    cmd.color("grey70", "chain A")
    cmd.color("lightpink", "chain B")
    cmd.set("cartoon_transparency", 0.8)

    cmd.show("sticks", "site and not (name C+N+O)")
    cmd.color("red", "chain A+B and resi 442 and elem C")
    cmd.color("skyblue", "chain A+B and resi 443+439+461 and elem C")
    cmd.util.cnc("site")

    # the two guanidinium nitrogens that sit far too close
    cmd.distance("dist_clash", "chain A and resi 442 and name NH2",
                 "chain B and resi 442 and name NH2")
    cmd.color("red", "dist_clash")

    # a real salt bridge beside it, for contrast
    cmd.distance("dist_ok", "chain A and resi 443 and name NH1",
                 "chain B and resi 439 and name OE1+OE2")
    cmd.color("marine", "dist_ok")

    for ch, num, name in (("A", 442, "Arg442 (A)"), ("B", 442, "Arg442 (B)"),
                          ("A", 443, "Arg443 (A)"), ("B", 439, "Glu439 (B)")):
        sel = f"lab_{ch}{num}"
        cmd.select(sel, f"chain {ch} and resi {num} and name CB")
        cmd.label(sel, f'"{name}"')

    cmd.orient("chain A+B and resi 442+443+439")
    cmd.zoom("chain A+B and resi 442+443+439", 4.5)
    cmd.ray(1600, 1250)
    cmd.png(out, dpi=300)
    print("wrote", out)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("pdb")
    p.add_argument("--figures", default="figures")
    args = p.parse_args()

    os.makedirs(args.figures, exist_ok=True)
    setup(args.pdb)
    fig_tetramer(os.path.join(args.figures, "pymol_fig1_tetramer.png"))
    fig_ac_hotspots(os.path.join(args.figures, "pymol_fig2_AC_hotspots.png"))
    fig_ab_clash(os.path.join(args.figures, "pymol_fig3_AB_clash.png"))


if __name__ == "__main__":
    main()
