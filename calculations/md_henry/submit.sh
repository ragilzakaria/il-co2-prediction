#!/bin/bash
# Roadmap step 4.2: CO2 Henry constants at 298.15 K from the free energy of decoupling one CO2 (EPM2, co2_epm2.itp) from
# 200 ion pairs of each liquid in systems.tsv (CL&P, charges scaled to 0.8, as in step 4.1; bmim_tf2n_q1 has full
# charges, the closest open stand-in for the full-charge force field of the Kerle et al. 2017 reference).
#   build (../md_forcefield/build.py) -> em -> nvt_hot -> npt_hot -> npt_cool -> npt_eq (5 ns; mdp from step 4.1)
#   -> insert one CO2 (gmx insert-molecules) -> em_co2 -> npt_co2 (0.5 ns, CO2 fully on)
#   -> 21 lambda windows of 6 ns NPT (mdp/fep.mdp), run side by side with mdrun -multidir, 1 rank x 3 threads each
#   -> gmx bar, and fe_analysis.py (TI, BAR, MBAR) -> <system>/results/
# Finished stages are skipped and interrupted ones continue from their checkpoints: submit again after a time-out.
#
# Usage on the login node, in this folder:   sbatch submit.sh [name ...]      (default: every system)
#
#SBATCH --job-name=md42
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --ntasks=64
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=23:00:00
#SBATCH --output=%x_%j.log

NWIN=21            # lambda states in mdp/fep.mdp
                   # the windows are launched by run_windows in fep_launch.sh (1 rank x 3 threads each, 63 cores)
NP_EQ=16           # ranks for the equilibration of the 200-pair boxes (small boxes do not split well over more)
LIMIT_S=$((23 * 3600)); START_S=$(date +%s)
HERE="$SLURM_SUBMIT_DIR"; [ -n "$HERE" ] || HERE="$(cd "$(dirname "$0")" && pwd)"
module purge
module load gcc/12.2.0 earth/miniconda3/25.9.1-3 nuclear/packmol/20.14.4
(cd "$HERE" && unset PYTHONPATH PYTHONHOME && MD_DIR="$HERE" python3 ../md_forcefield/build.py "$@") || exit 1
PY="$(command -v python3)"   # miniconda python with numpy, for fe_analysis.py
module purge
module load bioinformatics/gromacs/2023.3-mpi
GMX="gmx_mpi -quiet"
cd "$HERE" || exit 1
SYSTEMS="$*"; [ -n "$SYSTEMS" ] || SYSTEMS=$(awk 'NR > 1 {print $1}' systems.tsv)
MDP41="$HERE/../md_forcefield/mdp"
# step 4.4 checks (Widom insertion convergence, 2 fs time step; ../md_forcefield/checks44.sh), once, before the
# step 4.2 systems; they take about 1.5 h and write ../md_forcefield/checks44.done when complete
if [ -f "$HERE/../md_forcefield/checks44.sh" ] && [ ! -f "$HERE/../md_forcefield/checks44.done" ]; then
    echo "== step 4.4 checks $(date '+%d %b %H:%M')"
    bash "$HERE/../md_forcefield/checks44.sh"
    cd "$HERE" || exit 1
fi

hours_left() { awk -v s=$(( LIMIT_S - ($(date +%s) - START_S) - 900 )) 'BEGIN {h = s / 3600; print (h > 0 ? h : 0)}'; }

stage() {  # stage <name> <mdp> <previous stage or start> <topology> <ranks>
    local s=$1 mdp=$2 prev=$3 top=$4 np=$5
    [ -f "$s.gro" ] && return 0
    if [ ! -f "$s.tpr" ]; then
        local t=""; [ -f "$prev.cpt" ] && t="-t $prev.cpt"
        $GMX grompp -f "$mdp" -c "$prev.gro" $t -p "$top" -o "$s.tpr" -po "$s.mdout.mdp" -maxwarn 1 \
            > "$s.grompp.log" 2>&1 || { echo "  grompp failed: $PWD/$s.grompp.log"; tail -20 "$s.grompp.log"; return 1; }
    fi
    local h=$(hours_left)
    awk -v h=$h 'BEGIN {exit !(h < 0.1)}' && { echo "  out of time before $s"; return 1; }
    echo "  $(date '+%d %b %H:%M') $s (maxh $h)"
    mpirun -np $np $GMX mdrun -deffnm "$s" -cpi "$s.cpt" -maxh "$h" -ntomp 1 > "$s.mdrun.out" 2>&1
    [ -f "$s.gro" ] || { echo "  $s not finished (time limit or error; $PWD/$s.log)"; return 1; }
    grep -h "Performance:" "$s.log" | tail -1 | awk -v s=$s '{print "  " s ": " $2 " ns/day"}'
}

for name in $SYSTEMS; do
    echo "== $name"
    cd "$HERE/$name" || continue
    if [ ! -f start.gro ]; then
        $GMX editconf -f conf.pdb -o start.gro -box $(cat box_nm.txt) -noc > editconf.log 2>&1 || { echo "  editconf failed"; continue; }
    fi
    stage em "$MDP41/em.mdp" start topol.top $NP_EQ || continue
    stage nvt_hot "$MDP41/nvt_hot.mdp" em topol.top $NP_EQ || continue
    stage npt_hot "$MDP41/npt_hot.mdp" nvt_hot topol.top $NP_EQ || continue
    stage npt_cool "$MDP41/npt_cool.mdp" npt_hot topol.top $NP_EQ || continue
    stage npt_eq "$MDP41/npt_eq.mdp" npt_cool topol.top $NP_EQ || continue
    if [ ! -f co2_start.gro ]; then
        cp ../co2_epm2.itp .
        python3 ../make_top.py topol.top topol_co2.top || continue
        $GMX insert-molecules -f npt_eq.gro -ci ../co2.gro -nmol 1 -try 1000 -seed 1 -o co2_start.gro > insert.log 2>&1 \
            || { echo "  insert-molecules failed: $PWD/insert.log"; continue; }
        grep -h "Added" insert.log | sed 's/^/  /'
    fi
    stage em_co2 "$MDP41/em.mdp" co2_start topol_co2.top $NP_EQ || continue
    stage npt_co2 ../mdp/npt_co2.mdp em_co2 topol_co2.top $NP_EQ || continue
    dirs=""
    for ((i = 0; i < NWIN; i++)); do
        w="lam_$i"; dirs="$dirs $w"; mkdir -p $w
        [ -f $w/fep.tpr ] && continue
        sed "s/LAMBDA/$i/" ../mdp/fep.mdp > $w/fep.mdp
        $GMX grompp -f $w/fep.mdp -c npt_co2.gro -t npt_co2.cpt -p topol_co2.top -o $w/fep.tpr -po $w/fep.mdout.mdp \
            -maxwarn 2 > $w/grompp.log 2>&1 || { echo "  grompp failed: $PWD/$w/grompp.log"; tail -20 $w/grompp.log; continue 2; }
    done
    n_done=$(ls lam_*/fep.gro 2>/dev/null | wc -l)
    if [ "$n_done" -lt $NWIN ]; then
        h=$(hours_left)
        awk -v h=$h 'BEGIN {exit !(h < 0.1)}' && { echo "  out of time before the lambda windows"; break; }
        source "$HERE/fep_launch.sh"   # read now, not at submission, so it can be changed while the job is queued
        echo "  $(date '+%d %b %H:%M') $NWIN lambda windows x $NT_WIN threads (maxh $h)"
        run_windows "$dirs" "$h" > fep.mdrun.out 2>&1
        n_done=$(ls lam_*/fep.gro 2>/dev/null | wc -l)
        grep -h "Performance:" lam_0/fep.log | tail -1 | awk '{print "  per window: " $2 " ns/day"}'
        grep -h -A3 "^Fatal error" fep.mdrun.out | head -4 | sed 's/^/  /'
        [ "$n_done" -lt $NWIN ] && { echo "  windows not finished ($n_done of $NWIN; time limit or error, $PWD/fep.mdrun.out)"; break; }
    fi
    mkdir -p results
    $GMX bar -f lam_*/fep.xvg -b 1000 -o results/bar.xvg -oi results/bar_integral.xvg > results/bar.log 2>&1
    echo Volume | $GMX energy -f lam_0/fep.edr -b 1000 -o results/volume_lam0.xvg > /dev/null 2>&1
    (unset PYTHONPATH PYTHONHOME; "$PY" ../fe_analysis.py . --skip 1000) | sed 's/^/  /'
done
echo "done $(date '+%d %b %H:%M')"
