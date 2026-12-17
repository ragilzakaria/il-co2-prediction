#!/bin/bash
# Roadmap step 4.4: MD features of every dataset liquid that CL&P covers (systems.tsv, written by
# scripts/make_md44_systems.py), with the short protocol from the step 4.4 convergence check
# (../md_forcefield/README.md):
#   build (~15,000 atoms, ../md_forcefield/build.py) -> 10 CO2 (EPM2, ../md_henry) inserted at random -> em
#   -> nvt_hot (0.2 ns, 500 K) -> npt_hot (1 ns, 500 K) -> npt_cool (1 ns to 298.15 K) -> npt_eq (1 ns)
#   -> npt_prod (5 ns, frames every 20 ps)
#   -> Widom insertion of one more CO2 into every production frame (10^6 insertions each, mdp/tpi.mdp)
#   -> density, centre-of-mass RDFs and coordination numbers (cation, anion, CO2), Bondi free volume -> results/
# The features are computed on the laptop from results/ (scripts/extract_md_features.py).
# Liquids run one after another on all ranks, in table order (most data rows first). Finished stages are skipped and
# an interrupted one continues from its checkpoint. At its start the job queues one follow-on (afterany) if liquids are
# left and the previous job of the chain finished at least one stage; touch STOP in this folder to end the chain.
#
# Usage on the login node, in this folder:   sbatch submit.sh [name ...]      (default: every liquid in systems.tsv)
#   DT=0.001 sbatch submit.sh                1 fs time step; default 2 fs (the step 4.4 check, 16 Dec, found the
#                                            features unchanged at 2 fs; ../md_forcefield/README.md).
#                                            A liquid keeps the time step it started with (dt.txt).
#
#SBATCH --job-name=md44
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --ntasks=64
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=23:00:00
#SBATCH --output=%x_%j.log

DT="${DT:-0.002}"   # ps
NCO2=10
HERE="$SLURM_SUBMIT_DIR"; [ -n "$HERE" ] || HERE="$(cd "$(dirname "$0")" && pwd)"
HENRY="$HERE/../md_henry"   # EPM2 CO2 files and make_top.py (step 4.2)
cd "$HERE" || exit 1
SYSTEMS="$*"; [ -n "$SYSTEMS" ] || SYSTEMS=$(awk -F'\t' 'NR > 1 {print $1}' systems.tsv)
START_S=$(date +%s); END_S=$((START_S + 23 * 3600))
if [ -n "$SLURM_JOB_ID" ]; then
    e=$(squeue -h -j "$SLURM_JOB_ID" -o %e 2>/dev/null); [ -n "$e" ] && END_S=$(date -d "$e" +%s)
fi
hours_left() { awk -v s=$(( END_S - $(date +%s) - 900 )) 'BEGIN {h = s / 3600; print (h > 0 ? h : 0)}'; }
left() { for n in $SYSTEMS; do [ -f "$n/results/done" ] || echo "$n"; done; }

# follow-on job: only if work is left, the chain made progress since the last job started, and none is queued
if [ -n "$SLURM_JOB_ID" ] && [ ! -f STOP ]; then
    now=$(ls -- */*.gro */results/done 2>/dev/null | wc -l)
    last=$(cat .chain_progress 2>/dev/null || echo -1)
    queued=$(squeue -h -u "$USER" -n md44 -t PD 2>/dev/null | wc -l)
    if [ "$(left | wc -l)" -gt 0 ] && [ "$now" != "$last" ] && [ "$queued" -eq 0 ]; then
        echo "follow-on: $(sbatch --parsable --dependency=afterany:$SLURM_JOB_ID --export=ALL,DT=$DT submit.sh "$@")"
    elif [ "$now" = "$last" ]; then
        echo "no follow-on: no stage finished since the previous job started (see its log)"
    fi
    echo "$now" > .chain_progress
fi

module purge
module load bioinformatics/gromacs/2023.3-mpi
GMX="gmx_mpi -quiet"
NP=${SLURM_NTASKS:-64}

build() {  # build one liquid with fftool and Packmol (without the GROMACS module: its python hides numpy)
    (module purge; module load gcc/12.2.0 earth/miniconda3/25.9.1-3 nuclear/packmol/20.14.4
     cd "$HERE" && unset PYTHONPATH PYTHONHOME && MD_DIR="$HERE" python3 ../md_forcefield/build.py "$1")
}

mkmdp() {  # mkmdp <stage>: ../mdp/<stage>.mdp with this liquid's time step (step counts scaled to the same ps)
    awk -v dt="$(cat dt.txt)" 'BEGIN {f = 0.001 / dt}
         $1 == "integrator" && $3 != "md" {f = 1}
         $1 == "dt" {print "dt                       = " dt; next}
         f != 1 && ($1 == "nsteps" || $1 == "nstxout-compressed" || $1 == "nstenergy" || $1 == "nstlog" ||
                    $1 == "nstcalcenergy") {print $1 " = " int($3 * f + 0.5); next}
         {print}' "../mdp/$1.mdp" > "$1.mdp"
}

stage() {  # stage <name> <previous stage or start>
    local s=$1 prev=$2
    [ -f "$s.gro" ] && return 0
    if [ ! -f "$s.tpr" ]; then
        mkmdp "$s"
        local t=""; [ -f "$prev.cpt" ] && t="-t $prev.cpt"
        $GMX grompp -f "$s.mdp" -c "$prev.gro" $t -p topol_co2.top -o "$s.tpr" -po "$s.mdout.mdp" -maxwarn 1 \
            > "$s.grompp.log" 2>&1 || { echo "  grompp failed: $PWD/$s.grompp.log"; tail -20 "$s.grompp.log"; return 1; }
    fi
    local h=$(hours_left)
    awk -v h=$h 'BEGIN {exit !(h < 0.1)}' && { echo "  out of time before $s"; return 1; }
    echo "  $(date '+%d %b %H:%M') $s (maxh $h)"
    mpirun -np $NP $GMX mdrun -deffnm "$s" -cpi "$s.cpt" -maxh "$h" -ntomp 1 > "$s.mdrun.out" 2>&1
    [ -f "$s.gro" ] || { echo "  $s not finished (time limit or error; $PWD/$s.log)"; return 1; }
    grep -h "Performance:" "$s.log" | tail -1 | awk -v s=$s '{print "  " s ": " $2 " ns/day"}'
}

for name in $SYSTEMS; do
    cd "$HERE" || exit 1
    [ -f "$name/results/done" ] && continue
    echo "== $name $(date '+%d %b %H:%M')"
    if [ ! -f "$name/topol.top" ]; then
        build "$name" > "build_$name.log" 2>&1 || { echo "  build failed: $HERE/build_$name.log"; tail -5 "build_$name.log"; continue; }
    fi
    cd "$HERE/$name" || continue
    [ -f dt.txt ] || echo "$DT" > dt.txt
    [ "$(cat dt.txt)" = "$DT" ] || { echo "  started with dt $(cat dt.txt) ps, this job has $DT: skipped"; continue; }
    if [ ! -f start.gro ]; then
        cp "$HENRY/co2_epm2.itp" . && python3 "$HENRY/make_top.py" topol.top topol_co2.top $NCO2 > make_top.log || continue
        $GMX editconf -f conf.pdb -o box.gro -box $(cat box_nm.txt) -noc > editconf.log 2>&1 || { echo "  editconf failed"; continue; }
        $GMX insert-molecules -f box.gro -ci "$HENRY/co2.gro" -nmol $NCO2 -try 1000 -seed 1 -o co2_in.gro > insert.log 2>&1
        grep -q "Added $NCO2 molecules" insert.log || { echo "  CO2 insertion failed: $PWD/insert.log"; continue; }
        mv co2_in.gro start.gro
    fi
    stage em start || continue
    stage nvt_hot em || continue
    stage npt_hot nvt_hot || continue
    stage npt_cool npt_hot || continue
    stage npt_eq npt_cool || continue
    stage npt_prod npt_eq || continue
    mkdir -p results

    # Widom insertion: the topology gets an 11th CO2, which mdrun inserts into each frame (frames hold 10)
    if [ ! -f results/tpi.xvg ]; then
        awk -v h=$(hours_left) 'BEGIN {exit !(h < 0.3)}' && { echo "  out of time before the Widom insertion"; continue; }
        mkdir -p tpi && cd tpi || continue
        cp "$HENRY/co2_epm2.itp" . && python3 "$HENRY/make_top.py" ../topol.top topol_tpi.top $((NCO2 + 1)) > make_top.log
        $GMX insert-molecules -f ../npt_prod.gro -ci "$HENRY/co2.gro" -nmol 1 -try 1000 -seed 2 -o conf_tpi.gro > insert.log 2>&1
        $GMX grompp -f ../../mdp/tpi.mdp -c conf_tpi.gro -p topol_tpi.top -o tpi.tpr -po tpi.mdout.mdp -maxwarn 2 \
            > grompp.log 2>&1 || { echo "  Widom grompp failed: $PWD/grompp.log"; cd ..; continue; }
        t0=$(date +%s)
        mpirun -np $NP $GMX mdrun -s tpi.tpr -rerun ../npt_prod.xtc -tpi tpi.xvg -tpid tpidist.xvg -deffnm tpi -ntomp 1 \
            > mdrun.out 2>&1
        nf=$(grep -c -v "^[@#]" tpi.xvg 2>/dev/null)
        echo "  Widom: $nf frames, $(( ($(date +%s) - t0) / 60 )) min"
        cd ..
        [ "${nf:-0}" -gt 200 ] && cp tpi/tpi.xvg results/ || { echo "  Widom incomplete: $PWD/tpi/mdrun.out"; continue; }
    fi

    # structure: molecules are ordered cations, anions, CO2 (fftool and make_top.py)
    N=$(awk -F'\t' -v n="$name" 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i} $1 == n {print $c["n_pairs"]}' ../systems.tsv)
    CAT="molindex 1 to $N"; AN="molindex $((N + 1)) to $((2 * N))"; CO2="molindex $((2 * N + 1)) to $((2 * N + NCO2))"
    X=npt_prod.xtc; T=npt_prod.tpr
    printf 'Density\nVolume\n' | $GMX energy -f npt_prod.edr -o results/energy.xvg > /dev/null 2>&1
    R="-selrpos whole_mol_com -seltype whole_mol_com -rmax 2.0"
    $GMX rdf -f $X -s $T $R -bin 0.005 -ref "$CAT" -sel "$AN" "$CAT" -o results/rdf_cat.xvg -cn results/cn_cat.xvg > rdf.log 2>&1
    $GMX rdf -f $X -s $T $R -bin 0.005 -ref "$AN" -sel "$AN" -o results/rdf_an.xvg -cn results/cn_an.xvg >> rdf.log 2>&1
    $GMX rdf -f $X -s $T $R -bin 0.01 -ref "$CO2" -sel "$AN" "$CAT" -o results/rdf_co2.xvg -cn results/cn_co2.xvg >> rdf.log 2>&1
    echo System | $GMX freevolume -f $X -s $T -radius 0 -o results/ffv.xvg > freevolume.log 2>&1
    {
        echo "name $name"; echo "dt_ps $(cat dt.txt)"; echo "n_pairs $N"; echo "n_co2 $NCO2"
        grep -h "Performance:" npt_prod.log | tail -1 | awk '{print "prod_ns_per_day " $2}'
        echo "finished $(date '+%Y-%m-%d %H:%M')"
    } > results/run_info.txt
    missing=""
    for f in energy rdf_cat cn_cat rdf_an cn_an rdf_co2 cn_co2 ffv tpi; do [ -s results/$f.xvg ] || missing="$missing $f"; done
    if [ -z "$missing" ]; then touch results/done; echo "  done"; else echo "  analysis missing:$missing"; fi
done
cd "$HERE"
echo "finished $(date '+%d %b %H:%M'); liquids left: $(left | wc -l)"
