#!/bin/bash
# Step 4.4 protocol design: how many ns of NPT production do the MD features need?
# Runs light GROMACS analysis on the finished step 4.1 production runs (20 ns, frames every 20 ps), in 1 ns
# blocks, so that windows of 1, 2, 5, 10 and 20 ns and the block-to-block spread can be compared afterwards
# (scripts/check_md_convergence.py). Run on the Mahameru login node, niced:
#   nohup nice -n 15 ./convergence.sh bmim_bf4_clp bmim_pf6_clp bmim_bf4_opls > convergence.log 2>&1 &
# Output per system: <sys>/conv/{density_prod,density_eq}.xvg; per block k: rdf_c_b<k>.xvg and cn_c_b<k>.xvg
# (reference cation: anion, cation), rdf_a_b<k>.xvg and cn_a_b<k>.xvg (anion-anion); ffv_r0.xvg.
module load bioinformatics/gromacs/2023.3-mpi >/dev/null 2>&1
G=gmx_mpi
CAT="resname c4c BMI"
AN="not resname c4c BMI"
NB=${NB:-20}  # 1 ns blocks of the production run (20 ns in step 4.1; NB=5 for the 5 ns 2 fs check)

for s in "$@"; do
    echo "== $s $(date +%H:%M)"
    mkdir -p "$s/conv"; cd "$s/conv" || exit 1
    T=../npt_prod.tpr; X=../npt_prod.xtc
    # density time series (production, and the 5 ns NPT equilibration after cooling)
    echo Density | $G energy -f ../npt_prod.edr -o density_prod.xvg -quiet >/dev/null 2>&1
    echo Density | $G energy -f ../npt_eq.edr -o density_eq.xvg -quiet >/dev/null 2>&1
    # centre-of-mass RDFs and running coordination numbers per 1 ns block
    for ((k = 0; k < NB; k++)); do
        b=$((k * 1000)); e=$(((k + 1) * 1000 - 10))  # no shared frame between blocks
        $G rdf -f $X -s $T -b $b -e $e -bin 0.005 -rmax 2.0 -selrpos whole_mol_com -seltype whole_mol_com \
            -ref "$CAT" -sel "$AN" "$CAT" -o rdf_c_b$k.xvg -cn cn_c_b$k.xvg -quiet >/dev/null 2>&1
        $G rdf -f $X -s $T -b $b -e $e -bin 0.005 -rmax 2.0 -selrpos whole_mol_com -seltype whole_mol_com \
            -ref "$AN" -sel "$AN" -o rdf_a_b$k.xvg -cn cn_a_b$k.xvg -quiet >/dev/null 2>&1
    done
    # fractional free volume per frame every 100 ps (probe radius 0; a CO2-sized probe of 0.165 nm was killed on
    # the login node within a second, so CO2-sized cavities are left to the Widom insertion, tpi.mdp)
    echo System | $G freevolume -f $X -s $T -dt 100 -radius 0 -o ffv_r0.xvg -quiet >/dev/null 2>&1
    ls | wc -l
    cd ../..
done
echo "CONV_DONE $(date +%H:%M)"
