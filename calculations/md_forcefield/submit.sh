#!/bin/bash
# Roadmap step 4.1: density and viscosity of the benchmark liquids (systems.tsv) at 298.15 K, protocol of
# Doherty et al. 2017 (500 ion pairs, 1 fs, h-bond constraints, PME, 1.3 nm, v-rescale; viscosity by periodic
# perturbation at several amplitudes, extrapolated to zero) with a hot start added because the boxes come from Packmol:
#   em -> nvt_hot (0.2 ns, 500 K) -> npt_hot (2 ns, 500 K) -> npt_cool (1 ns to 298.15 K) -> npt_eq (5 ns)
#      -> npt_prod (20 ns, density) -> visc_<a> (30 ns NVT each, from the production frame nearest the mean volume)
# Systems run one after another with all ranks. Finished stages are skipped and an interrupted stage continues from
# its checkpoint, so if the job hits the time limit, submit it again. Builds missing systems first (build.py).
#
# Usage on the login node, in this folder:   sbatch submit.sh [name ...]      (default: every system)
#
#SBATCH --job-name=md41
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --ntasks=64
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=23:00:00
#SBATCH --output=%x_%j.log

AMPLITUDES="${AMPLITUDES:-0.01 0.02 0.03}"   # nm/ps^2; higher ones shear-thin (see mdp/visc.mdp)
LIMIT_S=$((23 * 3600)); START_S=$(date +%s)
module purge
# build first, without the GROMACS module: it loads python/3.9.16, which hides numpy from fftool
module load gcc/12.2.0 earth/miniconda3/25.9.1-3 nuclear/packmol/20.14.4
(cd "${SLURM_SUBMIT_DIR:-.}" && unset PYTHONPATH PYTHONHOME && python3 build.py "$@") || exit 1
module purge
module load bioinformatics/gromacs/2023.3-mpi
GMX="gmx_mpi -quiet"
NP=${SLURM_NTASKS:-64}
HERE="$SLURM_SUBMIT_DIR"; [ -n "$HERE" ] || HERE="$(cd "$(dirname "$0")" && pwd)"
cd "$HERE" || exit 1
SYSTEMS="$*"; [ -n "$SYSTEMS" ] || SYSTEMS=$(awk 'NR > 1 {print $1}' systems.tsv)

hours_left() { awk -v s=$(( LIMIT_S - ($(date +%s) - START_S) - 900 )) 'BEGIN {h = s / 3600; print (h > 0 ? h : 0)}'; }

stage() {  # stage <name> <mdp> <previous stage or start>
    local s=$1 mdp=$2 prev=$3
    [ -f "$s.gro" ] && return 0
    if [ ! -f "$s.tpr" ]; then
        local t=""; [ -f "$prev.cpt" ] && t="-t $prev.cpt"
        $GMX grompp -f "$mdp" -c "$prev.gro" $t -p topol.top -o "$s.tpr" -po "$s.mdout.mdp" -maxwarn 1 \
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
    echo "== $name"
    cd "$HERE/$name" || continue
    if [ ! -f start.gro ]; then
        $GMX editconf -f conf.pdb -o start.gro -box $(cat box_nm.txt) -noc > editconf.log 2>&1 || { echo "  editconf failed"; continue; }
    fi
    stage em ../mdp/em.mdp start || continue
    stage nvt_hot ../mdp/nvt_hot.mdp em || continue
    stage npt_hot ../mdp/npt_hot.mdp nvt_hot || continue
    stage npt_cool ../mdp/npt_cool.mdp npt_hot || continue
    stage npt_eq ../mdp/npt_eq.mdp npt_cool || continue
    stage npt_prod ../mdp/npt_prod.mdp npt_eq || continue
    if [ ! -f visc_start.gro ]; then  # production frame (every 100 ps, with velocities) nearest the mean volume
        echo Volume | $GMX energy -f npt_prod.edr -o volume.xvg > /dev/null 2>&1
        t=$(awk '!/^[#@]/ {t[NR] = $1; v[NR] = $2; s += $2; n++}
                 END {m = s / n; best = -1; for (i in t) if (t[i] % 100 < 1e-6 && (best < 0 || (v[i] - m)^2 < d)) {d = (v[i] - m)^2; best = t[i]}
                      print best}' volume.xvg)
        echo 0 | $GMX trjconv -f npt_prod.trr -s npt_prod.tpr -dump "$t" -o visc_start.gro > trjconv.log 2>&1 || { echo "  trjconv failed"; continue; }
        echo "  viscosity runs start from t = $t ps"
    fi
    for a in $AMPLITUDES; do
        sed "s/ACC/$a/" ../mdp/visc.mdp > "visc_$a.mdp"
        stage "visc_$a" "visc_$a.mdp" visc_start || break
    done
    mkdir -p results  # small text files for the analysis on the laptop (scripts/analyze_md_forcefield.py)
    for e in Density Volume Temperature Pressure; do
        [ -f npt_prod.edr ] && echo $e | $GMX energy -f npt_prod.edr -o "results/prod_$e.xvg" > /dev/null 2>&1
    done
    for a in $AMPLITUDES; do
        [ -f "visc_$a.edr" ] && printf '1/Viscosity\nTemperature\n' | $GMX energy -f "visc_$a.edr" -o "results/visc_$a.xvg" > /dev/null 2>&1
    done
done
echo "done $(date '+%d %b %H:%M')"
