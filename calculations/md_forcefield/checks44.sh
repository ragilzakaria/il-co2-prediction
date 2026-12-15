#!/bin/bash
# Step 4.4 checks before the 110-liquid runs (calculations/md_forcefield/README.md, "Step 4.4 short protocol").
# Run once at the start of the step 4.2 job (../md_henry/submit.sh calls it), with all ranks of the node:
#  (a) Widom convergence: one EPM2 CO2 inserted 10^6 times into each of the 201 frames (every 100 ps) of the four
#      finished step 4.1 production runs, insertions split over the ranks -> <system>/tpi_full/tpi.xvg
#      (per-frame <exp(-beta U)> and volume, read by scripts/check_md_convergence.py).
#  (b) 2 fs time step: [BMIM][BF4] CL&P from the end of its 1 fs production run, 1 ns at 2 fs, then 5 ns of
#      production at 2 fs (frames every 20 ps), analysed with convergence.sh like the 1 fs run -> bmim_bf4_clp_2fs/.
# Each part skips what is already done; checks44.done is written when both are complete, so follow-on jobs skip it.
#   bash checks44.sh            (inside a job; uses $SLURM_NTASKS ranks)
HERE="$(cd "$(dirname "$0")" && pwd)"
cd "$HERE" || exit 1
[ -f checks44.done ] && { echo "step 4.4 checks already done"; exit 0; }
module load bioinformatics/gromacs/2023.3-mpi >/dev/null 2>&1
GMX="gmx_mpi -quiet"
NP=${SLURM_NTASKS:-64}
ok=1

# (a) Widom insertion
for s in bmim_bf4_clp bmim_pf6_clp bmim_tf2n_clp bmim_bf4_opls; do
    d="$HERE/$s/tpi_full"
    [ -f "$d/tpi.xvg" ] && grep -q "^ *20000" "$d/tpi.xvg" && continue
    mkdir -p "$d" && cd "$d" || { ok=0; continue; }
    cp ~/md_henry/co2_epm2.itp . && python3 ~/md_henry/make_top.py ../topol.top topol_co2.top > /dev/null
    $GMX insert-molecules -f ../npt_prod.gro -ci ~/md_henry/co2.gro -nmol 1 -try 1000 -seed 1 -o conf_co2.gro > insert.log 2>&1
    sed 's/^nsteps .*/nsteps                   = 1000000      ; insertions per frame/' ../../tpi.mdp > tpi.mdp
    $GMX grompp -f tpi.mdp -c conf_co2.gro -p topol_co2.top -o tpi.tpr -maxwarn 2 > grompp.log 2>&1 \
        || { echo "  $s: grompp failed ($d/grompp.log)"; ok=0; cd "$HERE"; continue; }
    echo System | $GMX trjconv -f ../npt_prod.xtc -s ../npt_prod.tpr -dt 100 -o frames.xtc > trjconv.log 2>&1
    t0=$(date +%s)
    mpirun -np $NP $GMX mdrun -s tpi.tpr -rerun frames.xtc -tpi tpi.xvg -tpid tpidist.xvg -deffnm tpi -ntomp 1 \
        > mdrun.out 2>&1
    rm -f frames.xtc
    last=$(grep -v "^[@#]" tpi.xvg 2>/dev/null | tail -1 | awk '{print $1, $2}')
    echo "  Widom $s: $(( ($(date +%s) - t0) / 60 )) min, last frame and running mu_ex: $last"
    grep -q "^ *20000" tpi.xvg 2>/dev/null || ok=0
    cd "$HERE"
done

# (b) 2 fs against 1 fs, [BMIM][BF4] CL&P
d="$HERE/bmim_bf4_clp_2fs"
mkdir -p "$d" && cd "$d" || exit 1
cp -n ../bmim_bf4_clp/topol.top .
sed -e 's/^dt .*/dt                       = 0.002/' -e 's/^nsteps .*/nsteps = 500000/' \
    -e 's/^nstxout-compressed .*/nstxout-compressed = 0/' -e 's/^nstxout .*/nstxout = 0/' -e 's/^nstvout .*/nstvout = 0/' \
    -e 's/^nstenergy .*/nstenergy                = 500/' ../mdp/npt_prod.mdp > npt_eq2.mdp
sed -e 's/^dt .*/dt                       = 0.002/' -e 's/^nsteps .*/nsteps = 2500000/' \
    -e 's/^nstxout-compressed .*/nstxout-compressed = 10000/' -e 's/^nstxout .*/nstxout = 0/' -e 's/^nstvout .*/nstvout = 0/' \
    -e 's/^nstenergy .*/nstenergy                = 500/' ../mdp/npt_prod.mdp > npt_prod.mdp
run() {  # run <stage> <mdp> <start gro> <start cpt>
    local s=$1
    [ -f "$s.gro" ] && return 0
    [ -f "$s.tpr" ] || $GMX grompp -f "$2" -c "$3" -t "$4" -p topol.top -o "$s.tpr" -po "$s.mdout.mdp" -maxwarn 1 \
        > "$s.grompp.log" 2>&1 || { echo "  2 fs: grompp $s failed ($d/$s.grompp.log)"; return 1; }
    mpirun -np $NP $GMX mdrun -deffnm "$s" -cpi "$s.cpt" -ntomp 1 > "$s.mdrun.out" 2>&1
    [ -f "$s.gro" ] || { echo "  2 fs: $s not finished ($d/$s.log)"; return 1; }
    echo "  2 fs $s: $(grep -h "Performance:" "$s.log" | tail -1 | awk '{print $2}') ns/day, LINCS warnings: $(grep -c "LINCS WARNING" "$s.log")"
}
if run npt_eq2 npt_eq2.mdp ../bmim_bf4_clp/npt_prod.gro ../bmim_bf4_clp/npt_prod.cpt \
    && run npt_prod npt_prod.mdp npt_eq2.gro npt_eq2.cpt; then
    cd "$HERE" && NB=5 bash ./convergence.sh bmim_bf4_clp_2fs > convergence_2fs.log 2>&1
    [ -f bmim_bf4_clp_2fs/conv/ffv_r0.xvg ] || ok=0
else
    ok=0
fi
cd "$HERE"
[ $ok = 1 ] && date > checks44.done && echo "  step 4.4 checks done"
