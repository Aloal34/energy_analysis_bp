#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# FoldX run for the PKLR interfaces.
#
# Needs the foldx binary on the PATH (and rotabase.txt beside it for FoldX 4;
# FoldX 5 does not need it). Run from the project root:
#
#     bash scripts/foldx_commands.sh
#
# RepairPDB on a tetramer of this size takes HOURS. The repair was already run
# once, its log is foldx/2vgb_fixed_Repair.fxout, but the repaired structure
# itself was never committed. If someone in the group still has
# 2vgb_fixed_Repair.pdb, drop it into foldx/ and this script skips that step.
# ---------------------------------------------------------------------------
set -euo pipefail

FOLDX=${FOLDX:-foldx}
ROOT=$(cd "$(dirname "$0")/.." && pwd)
WORK="$ROOT/foldx"
REPAIRED=2vgb_fixed_Repair.pdb

# SKIP_REPAIR=1 analyses the structure as it is, without repairing it first.
# Much faster, but the clashes we found are still in there, so the numbers are
# only good for a rough comparison. Say so in the report if you use it.
SKIP_REPAIR=${SKIP_REPAIR:-0}

# FoldX 4 needs rotabase.txt; version 5 generates it by itself. If we find the
# file we pass its location, otherwise we just run without it.
ROTABASE=${ROTABASE:-$HOME/foldx/rotabase.txt}
if [ -f "$ROTABASE" ]; then
    RB=(--rotabaseLocation="$ROTABASE")
    echo "using rotabase at $ROTABASE"
else
    RB=()
    echo "no rotabase.txt found, assuming FoldX 5"
fi

command -v "$FOLDX" >/dev/null 2>&1 || {
    echo "foldx not found. Put the binary on the PATH, or run: FOLDX=/path/to/foldx bash $0"
    exit 1
}

mkdir -p "$WORK"
cd "$WORK"

# 1. Repair, only if the repaired structure is not already here.
if [ "$SKIP_REPAIR" = "1" ]; then
    echo "SKIP_REPAIR=1, analysing the unrepaired structure."
    cp -n "$ROOT/data/2vgb_fixed.pdb" .
    REPAIRED=2vgb_fixed.pdb
elif [ ! -f "$REPAIRED" ]; then
    echo "No $REPAIRED found. Running RepairPDB, this takes hours."
    cp "$ROOT/data/2vgb_fixed.pdb" .
    $FOLDX --command=RepairPDB --pdb=2vgb_fixed.pdb "${RB[@]}"
fi

# 2. Interaction energy of each interface, each in its own folder so the
#    output files do not overwrite each other.
for pair in AC AB; do
    c1=${pair:0:1}
    c2=${pair:1:1}
    mkdir -p "$pair"
    $FOLDX --command=AnalyseComplex --pdb=$REPAIRED \
           --analyseComplexChains=$c1,$c2 --output-dir="$WORK/$pair" "${RB[@]}"
done

# 3. Ala scanning over the whole structure, FoldX does it in one command.
mkdir -p alascan
$FOLDX --command=AlaScan --pdb=$REPAIRED --output-dir="$WORK/alascan" "${RB[@]}"

# 4. The disease variants of the A-C interface. We only send the ones whose
#    sidechain our own analysis could build, the rest are not comparable.
python3 "$ROOT/scripts/build_variant_list.py" "$ROOT/results/AC_variants.csv" \
    --chains A C --only-reliable --out individual_list.txt
mkdir -p mutants
$FOLDX --command=BuildModel --pdb=$REPAIRED --mutant-file=individual_list.txt \
       --numberOfRuns=1 --output-dir="$WORK/mutants" "${RB[@]}"

# 5. Interaction energy of every mutant, so we get a ddG comparable to ours.
cd mutants
for f in ${REPAIRED%.pdb}_*.pdb; do
    [ -e "$f" ] || continue
    $FOLDX --command=AnalyseComplex --pdb="$f" --analyseComplexChains=A,C "${RB[@]}"
done

echo
echo "Done. Now parse it:"
echo "  python3 $ROOT/scripts/parse_foldx.py $WORK --out $ROOT/results/foldx_comparison.csv"
