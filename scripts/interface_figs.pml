# ---------------------------------------------------------------------------
# PKLR interfaces - the same three figures as interface_figs.py, for the GUI.
#
#     pymol scripts/interface_figs.pml
# ---------------------------------------------------------------------------

reinitialize
load data/2vgb_fixed.pdb, pklr
hide everything
bg_color white
set ray_opaque_background, 1
set antialias, 2
set ray_shadows, 0
set dash_width, 3
set label_size, 17
set label_color, black
set label_position, (0, 2.2, 2.0)

# Figure 1, the whole tetramer with the two interfaces as a surface patch
show cartoon, pklr
color skyblue, chain A
color salmon, chain B
color palegreen, chain C
color wheat, chain D
select iface_AC, byres (chain A within 6 of chain C)
select iface_AB, byres (chain A within 6 of chain B)
show surface, iface_AC or iface_AB
set transparency, 0.45
color firebrick, iface_AC
color orange, iface_AB
orient pklr
zoom pklr, 3
ray 1500, 1100
png figures/pymol_fig1_tetramer.png, dpi=300

# Figure 2, the A-C hot spots
hide everything
select site, chain A and resi 348+350 or chain C and resi 427+392
show cartoon, byres (polymer within 11 of site)
color grey70, chain A
color skyblue, chain C
set cartoon_transparency, 0.8
show sticks, site and not (name C+N+O)
color orange, site and chain A and elem C
color marine, site and chain C and elem C
util.cnc site
distance dist_sb, chain A and resi 348 and name NZ, chain C and resi 427 and name OE1+OE2
color red, dist_sb
distance dist_phob, chain A and resi 350 and name CG, chain C and resi 392 and name CB
color grey20, dist_phob
orient site
zoom site, 4.5
ray 1600, 1250
png figures/pymol_fig2_AC_hotspots.png, dpi=300

# Figure 3, the Arg442 charge repulsion of the A-B interface
hide everything
delete dist*
select site2, chain A+B and resi 442+443+439+461
show cartoon, byres (polymer within 11 of site2)
color grey70, chain A
color lightpink, chain B
set cartoon_transparency, 0.8
show sticks, site2 and not (name C+N+O)
color red, chain A+B and resi 442 and elem C
color skyblue, chain A+B and resi 443+439+461 and elem C
util.cnc site2
distance dist_clash, chain A and resi 442 and name NH2, chain B and resi 442 and name NH2
color red, dist_clash
distance dist_ok, chain A and resi 443 and name NH1, chain B and resi 439 and name OE1+OE2
color marine, dist_ok
orient chain A+B and resi 442+443+439
zoom chain A+B and resi 442+443+439, 4.5
ray 1600, 1250
png figures/pymol_fig3_AB_clash.png, dpi=300
