# PKLR protein-protein interfaces and mutational analysis

Energy analysis exercise 2026-27. Erythrocyte/liver pyruvate kinase (PKLR),
PDB **2VGB**, a homotetramer of chains A, B, C, D.

The question: which residues hold the four subunits together, how much is each
one worth, and do known disease variants sit there.

---

## What this project actually is, in my own words

Notes to myself, so I can pick this up again without re-reading everything.

**The thing we are looking at.** Pyruvate kinase is the enzyme that makes ATP
at the end of glycolysis. The liver/red cell version is PKLR. Red blood cells
have no mitochondria, so glycolysis is the only ATP they get: break PKLR and
the cell dies early, which is hemolytic anemia. The catch is that PKLR only
works as a **tetramer**, four copies of the same chain stuck together. So the
question is not only "is the active site fine", it is also "do the four
subunits still hold on to each other".

**Step 1, where do the subunits touch.** Load the structure, and for every
residue ask whether any of its heavy atoms is within 6 A of another chain. If
yes, it is an interface residue. Did it for every pair and found something
useful straight away: there are not six different interfaces, there are two.
A-C and B-D are the same interface twice, A-B and C-D are the same interface
twice, and A-D / B-C basically do not touch at all. So only A-C and A-B need
analysing, the rest are copies by symmetry.

**Step 2, how strong is that contact.** For every pair of atoms across the
interface, add up three things: electrostatics (charges attracting or
repelling), van der Waals (atoms liking to be at a certain distance, and
hating being closer) and solvation (how much surface gets buried away from
water). Sum it per residue, and you know who is doing the work.

Careful with one thing: distance decides who is **in** the interface, energy
decides who **matters** inside it. Not the same question. Phe350 is a top hot
spot and has literally zero electrostatics, it is all van der Waals and
burying surface.

I also checked what happens if you define the interface by energy instead of
by distance. They mostly agree (phi 0.90), and the ones distance misses are
charged residues reaching from further away. Good, that is report question 2.

**The clash thing, which I did not expect.** Eleven residues came out with
*positive* van der Waals energy, which physically means their atoms are
overlapping. Arg442 of chain A sits 2.38 A from Arg442 of chain B, and both
are positively charged. That is not chemistry, that is a structure that was
rebuilt with Modeller and never energy minimised. Because the vdw term goes as
r^-12, those few atoms were dominating the whole total: dG of A-B goes from
-107 to -37 just because of them. Worth a whole paragraph in the report.

**Step 3, Ala scanning.** Replace a residue with alanine and see how much the
interface loses. The clever part, which my partner coded: you do not actually
rebuild anything. Alanine's sidechain is contained inside every other
sidechain, so you just **subtract** the atoms past CB and you are done. 258
mutations without modelling a single one.

ddG > 0 means that sidechain was holding things together. The biggest ones are
Phe350, Lys348 and Arg385.

**Step 4, actually looking at it.** Energies are numbers, PyMOL is where you
see whether the number makes sense. Load the tetramer, colour the chains, show
the interface residues as sticks, draw the distances. Lys348 reaching across
to Glu427 at 2.8 A looks exactly like what a +17 kcal/mol salt bridge should
look like, and the two Arg442 pointing straight at each other looks exactly
like the broken thing the energies said it was.

**The contacts script, what kind of interactions these are.** The energies say
how much, this says what. Every contact across the interface gets classified:
salt bridge (plus charge against minus charge under 4 A), hydrogen bond (N or
O pair under 3.5 A), hydrophobic (greasy carbons under 4.5 A), and charge
repulsion (two **same** charges too close, which should not be there).

This is what turns "Lys348 is worth 17" into "Lys348 makes a two pronged salt
bridge with Glu427 at 2.77 A". And it found the real story of the small
interface: A-C has zero charge repulsions, A-B has five. Every clash in the
whole tetramer is on the A-B side.

**Step 5, the part that is actually about people.** UniProt lists 102 known
PKLR mutations from patients. 36 of them land on the two interfaces we
analysed. Rebuild each one and recompute the energy.

The three worst are K348N, E427A and E427D, and the first and the last two are
**the two halves of the same salt bridge**. Reached that from the variant list
and from the Ala scan independently, and both point at the same bond. E427D is
the nice one: it keeps the negative charge and only loses one carbon, and that
alone is enough, because the geometry no longer reaches.

Also 14 of the 30 could not even be built: no rotamer of the new sidechain
fits without hitting something. Mostly Gly->X, where the backbone is in a
conformation that only glycine can do, and X->Pro, which breaks the backbone.
Those are not "weakens the interface", those are "this subunit will not fold
properly". Same disease, different mechanism.

**Step 6, FoldX, the reality check.** FoldX is not more physics than us, it is
**calibrated**: its parameters were fitted against thousands of measured
experimental values, so its output is an actual free energy instead of a raw
energy sum.

On the interfaces it agrees with us: A-C is 3.8 times stronger than A-B for
FoldX, 3.3 for our clash corrected numbers. It even flags the broken structure
by itself, reporting a stability of +236 where a relaxed protein should be
negative.

On the individual variants it **does not** agree: r = +0.39, and 0.00 once you
remove the salt bridge mutations. Our numbers span 45 kcal/mol, FoldX spans 8.

And this is not a bug, it is our approximation showing up. We have no proper
desolvation term, so when we remove a salt bridge we lose the full Coulomb
attraction and pay nothing back. In reality a buried charge pair is also
paying a big penalty just for being buried, so breaking it is much cheaper
than our number says. That is why K348N comes out at +38, which is not a real
free energy.

So: the structural conclusions hold, the per variant magnitudes do not, and we
can name exactly which missing term explains it. Better to write that down
than to pretend everything matched.

**One line summary if someone asks what I did.** Take a tetrameric enzyme,
find where its four subunits touch, work out which amino acids hold them
together and by what kind of force, test what each sidechain is worth by
replacing it with alanine, check whether real disease mutations hit those
exact residues, then run an independent program to see how much of it holds
up.


---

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

---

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

---

## Results

### Which interfaces exist

The tetramer has only **two** different interfaces, not six:

| pair | interface residues | note |
|---|---|---|
| A-C and B-D | 171 each | large interface |
| A-B and C-D | 87 and 88 | small interface |
| A-D and B-C | 2 | not an interface |

The chains are identical, so only **A-C** and **A-B** were analysed; the others
are symmetry copies.

### Interaction energies (kcal/mol)

| | elec | vdw | solv | dG |
|---|---|---|---|---|
| A-C, all residues | -268.3 | -342.0 | +51.2 | **-253.9** |
| A-C, clashes removed | -262.1 | -550.9 | +49.7 | **-356.8** |
| A-B, all residues | -38.2 | -184.4 | +73.8 | **-37.5** |
| A-B, clashes removed | -60.8 | -269.5 | +57.7 | **-107.4** |

The 6.0 A interface carries **92%** of the A-C energy and **86%** of the A-B
energy, so the cutoff is justified.

### The structure was never energy minimised

Eleven residues have positive van der Waals energies, which means their atoms
overlap: Glu347.A with Ala423.C at 2.95 A (+84 and +92 kcal/mol), and
Arg442.A with Arg442.B at 2.38 A (+40 each). Because the Lennard-Jones term
goes as r^-12, those few atoms dominate the totals, as the table above shows.

The cause is that the structure was rebuilt with Modeller and passed through
pdb2gmx, but never minimised.

### Ala scanning

Hot spots of A-C: **Phe350** (+17.8), **Lys348** (+16.9), **Arg385** (+12.1).
Of A-B: **Lys465** (+8.0), **Val454** (+6.3).

Ala scanning and the direct energies agree, but not perfectly:
Pearson **-0.95** (A-C) and **-0.86** (A-B), clashes excluded. With the clashes
in, the correlation looks like -0.98 / -0.99, which is two outliers doing the
work rather than real agreement.

### Interface by distance against interface by energy

| | A-C | A-B |
|---|---|---|
| by distance (6.0 A) | 171 | 87 |
| by energy (abs(E) > 0.5) | 183 | 82 |
| both | 162 | 76 |
| phi correlation | 0.90 | 0.89 |
| Jaccard overlap | 0.84 | 0.82 |

The residues the distance cutoff misses are long-range electrostatic ones
(Asp220, His72, Glu241), and they appear in both chains, which is what a
two-fold symmetric interface should give.

### Which interactions hold each interface together

| | salt bridges | H bonds | hydrophobic | charge repulsions |
|---|---|---|---|---|
| A-C | 10 residue pairs | 21 | 28 | **0** |
| A-B | 4 | 18 | 11 | **5** |

Key contacts: **Lys348-Glu427** (2.77 A, bidentate, on both sides of the
two-fold axis), **His317-Asp79** (2.71 A), **Phe350-Ala392** (3.41 A,
hydrophobic). Every clash found is in A-B, none in A-C.

Phe350 and Lys348 have almost the same total energy but hold the interface by
completely different physics: Phe350 is vdw plus desolvation with no
electrostatics, Lys348 is almost pure electrostatics.

### Disease variants

102 variants were taken from UniProt **P30613**. The PDB and UniProt numbering
are the same. **30** fall on the A-C interface and **6** on the A-B interface.

Most destabilising, A-C:

| variant | ddG | why |
|---|---|---|
| **K348N** (Kamata) | **+38.0** | destroys the Lys348-Glu427 salt bridge |
| **E427A** | **+16.6** | the other half of the same salt bridge |
| **E427D** | **+10.1** | shortens it by one carbon, still costly |
| R337Q | +3.5 | |
| D390N (Mantova) | -6.9 | does not weaken this interface |

The top three hits are the two partners of one salt bridge. That is the
strongest internal consistency check in the whole analysis: the method found
the same interaction from two independent directions.

14 of the 30 A-C variants could not be built without the sidechain overlapping
its neighbours, Gly->X and X->Pro above all. Those are flagged `reliable = 0`;
their numbers are not quantitative, but the fact that no rotamer fits is itself
informative: the position cannot take a larger sidechain at all.

---

## Conclusions, with the figure for each one

Every figure is in `figures/`. The `R_*` ones come from `plots_ggplot.R`, the
`pymol_*` ones from `interface_figs.py`.

### 1. The tetramer has two interfaces, not six
A-C and B-D have 171 interface residues each, A-B and C-D have 87 and 88, and
A-D / B-C have only 2, which is not an interface. The four chains are
identical, so analysing A-C and A-B covers the whole tetramer.

> `figures/pymol_fig1_tetramer.png` - the four chains, with the A-C interface
> in red and the A-B one in orange on chain A.
> Data: `results/interface_6.0.csv`

### 2. The large interface carries almost all the binding energy
dG(A-C) = -254 kcal/mol against dG(A-B) = -37.5. Even after removing the
clashes, -357 against -107. A-C is what holds the tetramer together.

> `figures/R_fig1_interface_energy_AC.png` and `..._AB.png`
> Data: `results/AC_residues.csv`, `results/AB_residues.csv`

### 3. The 6.0 A cutoff is justified
The residues it selects carry 92% of the A-C energy and 86% of the A-B energy.

> `figures/R_fig6_coverage_AC.png` and `..._AB.png`

### 4. Distance and energy pick almost the same residues, but not quite
phi = 0.90 (A-C) and 0.89 (A-B), Jaccard 0.84 and 0.82. What the distance
cutoff misses are charged residues interacting from further away: Asp220,
His72, Glu241, and they appear in both chains, as a two-fold symmetric
interface should give.

> Data: `results/AC_interface_energy.csv`, `results/AB_interface_energy.csv`

### 5. Hot spots hold the interface by different physics
Phe350 (+17.8) is van der Waals plus desolvation with no electrostatics at all,
Lys348 (+16.9) is almost pure electrostatics. Nearly the same total energy,
completely different reason. Arg385 (+12.1) comes third.

> `figures/R_fig2_alascan_AC.png` for the ranking,
> `figures/R_fig1_interface_energy_AC.png` for the elec/vdw/solv split,
> `figures/pymol_fig2_AC_hotspots.png` for the same thing in 3D:
> the Lys348-Glu427 salt bridge at 2.8 A and Phe350 packed on Ala392.
> Data: `results/AC_ala.csv`, `results/contacts_AC.csv`

### 6. Ala scanning agrees with the direct energies, but is not the same thing
Pearson -0.95 (A-C) and -0.86 (A-B) once the clashes are left out. With them in
it looks like -0.98 / -0.99, which is two outliers doing the work. The two
methods ask different questions: the direct energy asks what a residue
contributes, the Ala scan asks what is lost when its sidechain goes, and the
backbone stays behind in the second.

> `figures/R_fig3_ala_vs_direct_AC.png` and `..._AB.png`

### 7. The structure was never energy minimised, and it shows
Eleven residues have positive van der Waals energies, which means overlapping
atoms: Glu347.A with Ala423.C at 2.95 A, Arg442.A with Arg442.B at 2.38 A. They
move dG(A-C) from -357 to -254 and dG(A-B) from -107 to -37.5. Every clash is
in A-B, none in A-C.

> `figures/R_fig4_clashes_AC.png` and `..._AB.png`
> `figures/pymol_fig3_AB_clash.png` - the two Arg442 sidechains facing each
> other across the two-fold axis.

### 8. The small interface puts like charges face to face
A-C has 10 salt bridges, 21 hydrogen bonds, 28 hydrophobic contacts and zero
charge repulsions. A-B has 4, 18, 11 and five repulsions, Arg442 with Arg442
and Glu461 with Glu461 among them. The two-fold symmetry of A-B places the same
charged residue opposite itself.

> Data: `results/contacts_AC.csv`, `results/contacts_AB.csv`

### 9. The interface is a real disease hotspot
36 of the 102 known PKLR variants in UniProt fall on these two interfaces, 30
on A-C and 6 on A-B. Breaking the tetramer is a disease mechanism on its own,
not only breaking the active site.

> Data: `results/pklr_variants_uniprot.csv`

### 10. One salt bridge explains the worst variants
K348N (+38.0), E427A (+16.6) and E427D (+10.1) are the three most destabilising
variants, and they are the two partners of the same salt bridge, reached from
two independent directions. E427D keeps the negative charge and only loses one
carbon, and that alone costs 10 kcal/mol, because the geometry no longer
reaches across.

> `figures/R_fig5_variants_AC.png`
> Data: `results/AC_variants.csv`

### 11. There are two different ways a variant can be pathogenic
16 of the 30 A-C variants weaken the interface energetically. The other 14
cannot be built at all without the sidechain overlapping its neighbours,
Gly->X and X->Pro above all. Those do not weaken the interface, they stop the
subunit from folding properly. Same disease, different physics.

> `figures/R_fig5_variants_AC.png` (only the 16 that could be modelled are
> drawn; the rest are in the CSV with `reliable = 0`)

### 12. Some interface variants are neutral here
A468V, A459V and I357T come out at about zero. They are pathogenic for reasons
outside this interface: catalysis, folding stability, or the allosteric site
that was stripped out of the structure. The method is not calling everything
damaging, which is a good sign.

> `figures/R_fig5_variants_AB.png`

### 13. FoldX agrees on the interfaces, and disagrees on the variants

FoldX 5 was run on the unrepaired structure (`SKIP_REPAIR=1`), so it sees the
same clashes we do.

| | FoldX | ours (raw) | ours (clashes removed) |
|---|---|---|---|
| A-C | -43.8 | -253.9 | -356.8 |
| A-B | -11.4 | -37.5 | -107.4 |

**On the interfaces the two methods agree.** The absolute values differ about
six fold, which is expected: FoldX returns an empirically weighted free energy,
ours is a raw force field sum with no entropy and a surface only solvation
term. What is comparable is the ratio. A-C is 3.8 times stronger than A-B for
FoldX, 3.3 times for our clash corrected numbers and 6.8 times for our raw
ones, so the clash correction moves us towards FoldX, not away from it. FoldX
also reports the strain by itself: intra chain clashes of 128 and 138, and a
stability of +236 where a relaxed protein would be negative.

**On the individual variants they do not agree.** Over the 16 variants both
methods could model: Pearson **+0.39**, Spearman **+0.16**, and the sign is the
same in only **7 of 16**. Taking out the three salt bridge mutations the
correlation falls to **0.00**. FoldX spans 7.7 kcal/mol over the whole set,
our model spans 44.8.

The reason is approximation 3 below. Our solvation term is surface only, so
when a salt bridge is removed we lose the full Coulomb attraction and nothing
is paid back, which is why K348N comes out at +38. In reality, and in FoldX, a
buried charge pair also pays a large desolvation penalty, so breaking it costs
far less than the raw electrostatic term suggests. FoldX also repacks the
neighbouring sidechains when it builds a mutant, while we move one sidechain
and keep everything else fixed.

**What this means for the report.** Our per variant numbers should be read as a
ranking of electrostatic disruption, not as free energies, and the ranking
itself is only partly supported: K348N is second and E427D fourth in FoldX's
own ordering, but E427A comes out slightly stabilising there. The conclusion
that the Lys348-Glu427 salt bridge matters is supported by the contact
geometry, by the Ala scan and by the top of both rankings; the magnitude of
+38 kcal/mol is not defensible and should be presented as the artefact of a
missing desolvation term.

> Data: `results/foldx_comparison.csv`, `foldx/AC/`, `foldx/AB/`,
> `foldx/alascan/`, `foldx/mutants/`


---

## Approximations, and how much they cost

1. **The structure is not minimised.** Measured: it changes dG(A-C) from -254
   to -357 and dG(A-B) from -37 to -107. This is the largest single source of
   error in the whole analysis.
2. **The structure is assumed not to change on binding.** Bonded terms and
   intra-chain non-bonded terms are ignored.
3. **Solvation is surface only.** No Poisson-Boltzmann, so the desolvation
   penalty of burying a charge is underestimated. This is why K348N comes out
   at +38 rather than the few kcal/mol a salt bridge is normally worth.
4. **The variant analysis uses a united-atom model.** Hydrogen charges are
   folded onto the heavy atom they are bonded to, so a rebuilt sidechain with
   no hydrogens can still be given amber charges. Wild type and mutant use the
   same model, so the ddG values are internally consistent, but they are not
   directly comparable to the full-atom numbers in the tables above. Measured
   on the wild type: united-atom dG(A-C) = -236 against -254 full atom, within
   7% on the total, though the elec/vdw split differs.
5. **One rotamer per mutation.** The wizard's rotamer that clashes least is
   chosen; no repacking of the neighbours.
6. **Heteroatoms were removed**, including the allosteric effector site.

---

## FoldX

Run with FoldX 5 on 2026-12-30, on the unrepaired structure:

```bash
SKIP_REPAIR=1 bash scripts/foldx_commands.sh
python3 scripts/parse_foldx.py foldx --ours results/AC_variants.csv \
    --out results/foldx_comparison.csv
```

AnalyseComplex on both interfaces, AlaScan over the whole tetramer, and
BuildModel on the 16 variants our own pipeline could model. Results in
`foldx/` and `results/foldx_comparison.csv`, discussed in conclusion 13.

Still worth doing if the repaired structure turns up: the same run on
`2vgb_fixed_Repair.pdb`, which would put a number on what the clashes cost.
