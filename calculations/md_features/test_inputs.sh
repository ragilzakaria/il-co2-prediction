#!/bin/bash
# Step 4.4 pre-flight check, light enough for the login node: build every liquid of systems.tsv in test/ at about
# 1,200 atoms and 60 % of the density (same ion files, force field and charge scaling as the real runs), add the
# 10 CO2, and run grompp for every stage and for the Widom insertion with the cut-offs cut to 0.9 nm so the small
# boxes fit; also checks the molecule-index selections of the analysis. Catches missing force-field terms, charge
# errors, CO2 insertion problems and grompp warnings before the real runs. Writes test/summary.txt.
#   bash test_inputs.sh [name ...]          (default: every liquid; test/ can be deleted afterwards)
HERE="$(cd "$(dirname "$0")" && pwd)"
HENRY="$HERE/../md_henry"
T="$HERE/test"; mkdir -p "$T" && cd "$T" || exit 1
ln -sfn ../ions ions
awk -F'\t' 'BEGIN {OFS = "\t"} NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; print; next}
            {$c["n_pairs"] = int(1200 / $c["atoms_per_pair"] + 0.5); $c["rho_est_gcm3"] *= 0.6; print}' \
    ../systems.tsv > systems.tsv   # small and loosely packed, so Packmol is quick on the login node
SYSTEMS="$*"; [ -n "$SYSTEMS" ] || SYSTEMS=$(awk -F'\t' 'NR > 1 {print $1}' systems.tsv)
mkdir -p mdp
for f in ../mdp/*.mdp; do
    sed -E 's/^(rcoulomb|rvdw)( *)= *1\.3/\1\2= 0.9/' "$f" > "mdp/$(basename "$f")"
done
module purge
module load gcc/12.2.0 earth/miniconda3/25.9.1-3 nuclear/packmol/20.14.4
for name in $SYSTEMS; do
    [ -f "$name/topol.top" ] || (unset PYTHONPATH PYTHONHOME; MD_DIR="$T" nice -n 19 python3 ../../md_forcefield/build.py "$name") \
        > "build_$name.log" 2>&1 || echo "$name build FAILED ($T/build_$name.log)"
done
module purge
module load bioinformatics/gromacs/2023.3-mpi
G="nice -n 19 gmx_mpi -quiet"
: > summary.txt
for name in $SYSTEMS; do
    cd "$T/$name" 2>/dev/null || { echo "$name: not built" >> ../summary.txt; continue; }
    r="$name:"
    q=$(grep -h "charges after scaling" ../build_$name.log | sed 's/.*scaling: //')
    cp "$HENRY/co2_epm2.itp" . && python3 "$HENRY/make_top.py" topol.top topol_co2.top 10 > make_top.log
    $G editconf -f conf.pdb -o box.gro -box $(cat box_nm.txt) -noc > editconf.log 2>&1
    $G insert-molecules -f box.gro -ci "$HENRY/co2.gro" -nmol 10 -try 1000 -seed 1 -o start.gro > insert.log 2>&1
    if grep -q "Added 10 molecules" insert.log; then r="$r co2 ok"; else r="$r co2 FAILED"; fi
    for s in em nvt_hot npt_hot npt_cool npt_eq npt_prod; do
        if $G grompp -f ../mdp/$s.mdp -c start.gro -p topol_co2.top -o $s.tpr -maxwarn 5 > $s.grompp.log 2>&1; then
            r="$r $s:$(grep -c '^WARNING' $s.grompp.log)w"; else r="$r $s:FAILED"; fi
    done
    python3 "$HENRY/make_top.py" topol.top topol_tpi.top 11 > /dev/null
    $G insert-molecules -f start.gro -ci "$HENRY/co2.gro" -nmol 1 -try 1000 -seed 2 -o conf_tpi.gro > insert_tpi.log 2>&1
    if $G grompp -f ../mdp/tpi.mdp -c conf_tpi.gro -p topol_tpi.top -o tpi.tpr -maxwarn 5 > tpi.grompp.log 2>&1; then
        r="$r tpi:$(grep -c '^WARNING' tpi.grompp.log)w"; else r="$r tpi:FAILED"; fi
    N=$(awk -F'\t' -v n="$name" 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i} $1 == n {print $c["n_pairs"]}' ../systems.tsv)
    $G select -s npt_prod.tpr -select "molindex 1 to $N" "molindex $((N + 1)) to $((2 * N))" \
        "molindex $((2 * N + 1)) to $((2 * N + 10))" -on sel.ndx > select.log 2>&1
    sizes=$(awk '/^\[/ {if (n) printf "%d/", n; n = 0; next} {n += NF} END {printf "%d", n}' sel.ndx 2>/dev/null)
    r="$r atoms cat/an/co2:${sizes:-FAILED} charges:$q"
    echo "$r" >> ../summary.txt
    rm -f *.tpr mdout.mdp \#*
done
cat "$T/summary.txt"
