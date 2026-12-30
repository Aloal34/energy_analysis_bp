# PKLR protein-protein interfaces and mutational analysis

Energy analysis exercise 2026-27. Erythrocyte/liver pyruvate kinase (PKLR),
PDB **2VGB**

## How to run everything

```bash
# 1. interface residues by distance
python3 scripts/interface.py data/2vgb_nocap.pdb --cutoff 6.0 --out results/interface_6.0.csv

# 2. interaction energy, per atom and per residue
python3 scripts/energy.py data/pklr.pdbqt --vdwprm data/pklr.vdwprm \
    --radii data/vdw.radii --chains A C --interface results/interface_6.0.csv --out results/AC
python3 scripts/energy.py data/pklr.pdbqt --vdwprm data/pklr.vdwprm \
    --radii data/vdw.radii --chains A B --interface results/interface_6.0.csv --out results/AB

# 3. computational Ala scanning
python3 scripts/alascan.py results/AC_atoms.csv results/AC_residues.csv --out results/AC_ala.csv
python3 scripts/alascan.py results/AB_atoms.csv results/AB_residues.csv --out results/AB_ala.csv

# interface defined from the energy instead of the distance
python3 scripts/energy_interface.py results/AC_residues.csv --threshold 0.5 \
    --out results/AC_interface_energy.csv

# which interactions cross the interface, and of what type
python3 scripts/contacts.py data/pklr.pdbqt --chains A C --out results/contacts_AC.csv

# 4. pymol figures
python3 scripts/interface_figs.py data/2vgb_fixed.pdb --figures figures

# 5. known disease variants
python3 scripts/variants.py data/pklr.pdbqt data/2vgb_fixed.pdb \
    --variants results/pklr_variants_uniprot.csv --vdwprm data/pklr.vdwprm \
    --radii data/vdw.radii --chains A C --interface results/interface_6.0.csv \
    --out results/AC_variants.csv

# plots
Rscript scripts/plots_ggplot.R results figures AC
Rscript scripts/plots_ggplot.R results figures AB

# foldx (needs the foldx binary)
bash scripts/foldx_commands.sh
```

## Scripts

| script | what it does | output |
|---|---|---|
| `interface.py` | interface residues by distance, Biopython NeighborSearch | `interface_6.0.csv` |
| `energy.py` | interaction energy: Coulomb with Mehler-Solmajer dielectric, Lennard-Jones, solvation from Shrake-Rupley surfaces | `*_atoms.csv`, `*_residues.csv` |
| `alascan.py` | Ala scanning by subtracting the atoms past CB | `*_ala.csv` |
| `energy_interface.py` | interface defined from the energy, compared with the distance one | `*_interface_energy.csv` |
| `contacts.py` | classifies cross-interface contacts: salt bridge, H bond, hydrophobic, charge repulsion | `contacts_*.csv` |
| `interface_figs.py` | the PyMOL figures | `figures/pymol_*.png` |
| `variants.py` | rebuilds disease variants with the PyMOL mutagenesis wizard and recomputes the energy | `*_variants.csv` |
| `plots_ggplot.R` | all the report figures | `figures/R_*.png` |
| `make_plots.py` | the same figures in matplotlib, as a backup | `figures/fig*.png` |
| `foldx_commands.sh` | the FoldX run (AnalyseComplex, AlaScan, BuildModel) | `foldx/*.fxout` |
| `build_variant_list.py` | writes FoldX's `individual_list.txt` from our variant CSV | text file |
| `parse_foldx.py` | reads the FoldX output and puts it next to ours | `foldx_comparison.csv` |

