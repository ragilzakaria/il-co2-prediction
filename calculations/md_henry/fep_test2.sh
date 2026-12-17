#!/bin/bash
# Second diagnostic for the step 4.2 crash ("There are 2 perturbed, excluded non-bonded pair interactions beyond the
# pair-list cut-off", GROMACS 2023.3). It hit the nearly free CO2 windows lam_19 (charges off, 5 % LJ) and lam_20
# (fully off) of bmim_tf2n_q1 after 50-60 ps, with and without domain decomposition (16-17 Dec). This runs both
# windows for 300 ps in three variants, each launched separately so that one crash does not stop the others:
#   B  same CO2, couple-intramol = yes (all CO2 intramolecular pairs are excluded, so the physics is the same)
#   H  same CO2, plain cut-off Lennard-Jones with dispersion correction instead of LJ-PME
#   F  CO2 without virtual sites: C, O1, O2 as real atoms, C=O constrained at 0.1149 nm, O-C-O harmonic angle at
#      180 deg with 1236 kJ/mol/rad^2 (the EPM2 bending term of Harris & Yung 1995); new velocities at 298.15 K
# Usage on the login node, in ~/md_henry:   sbatch fep_test2.sh
#
#SBATCH --job-name=fept2
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --ntasks=18
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:30:00
#SBATCH --output=%x_%j.log

module purge
module load bioinformatics/gromacs/2023.3-mpi
GMX="gmx_mpi -quiet"
HERE="$SLURM_SUBMIT_DIR"; [ -n "$HERE" ] || HERE="$(cd "$(dirname "$0")" && pwd)"
SRC="$HERE/bmim_tf2n_q1"
T="$HERE/fep_test2"
N=300000   # 300 ps at 1 fs
rm -rf "$T"; mkdir -p "$T"; cd "$T" || exit 1
echo "start $(date '+%d %b %H:%M') on $(hostname)"

# variant F inputs: topology with a 3-atom CO2, coordinates without the two mass sites
cat > co2_epm2_flex.itp <<'EOF'
; CO2, EPM2 (Harris & Yung 1995) with real atoms instead of virtual sites: rigid C=O bonds, flexible angle
[ moleculetype ]
CO2     2
[ atoms ]
   1   CO2C  1  CO2  C   1   0.6512  12.0110
   2   CO2O  1  CO2  O1  1  -0.3256  15.9994
   3   CO2O  1  CO2  O2  1  -0.3256  15.9994
[ constraints ]
   1   2   1   0.1149
   1   3   1   0.1149
[ angles ]
   2   1   3   1   180.0   1236.0
EOF
sed -e 's/#include "co2_epm2.itp"/#include "co2_epm2_flex.itp"/' \
    -e 's/^CO2C    6  0.0000  0.000000  V/CO2C    6  12.0110  0.000000  A/' \
    -e 's/^CO2O    8  0.0000  0.000000  V/CO2O    8  15.9994  0.000000  A/' "$SRC/topol_co2.top" > topol_flex.top
awk 'NR == 2 {print $1 - 2; next} !($2 == "M1" || $2 == "M2") || $1 !~ /CO2$/' "$SRC/npt_co2.gro" > start_flex.gro
grep -E "CO2[CO] " topol_flex.top | head -2; grep -c "" start_flex.gro

for lam in 19 20; do
    base="$SRC/lam_$lam/fep.mdp"
    mkdir -p B_$lam H_$lam F_$lam
    sed 's/^couple-intramol .*/couple-intramol          = yes/' "$base" > B_$lam/fep.mdp
    sed -e 's/^vdwtype .*/vdwtype                  = cut-off\nvdw-modifier             = potential-shift\nDispCorr                 = EnerPres/' "$base" > H_$lam/fep.mdp
    sed -e 's/^continuation .*/continuation             = no/' -e 's/^gen-vel .*/gen-vel                  = yes\ngen-temp                 = 298.15\ngen-seed                 = -1/' \
        -e "1i include                  = -I$SRC" "$base" > F_$lam/fep.mdp
    for v in B H; do
        d="${v}_$lam"
        $GMX grompp -f $d/fep.mdp -c "$SRC/npt_co2.gro" -t "$SRC/npt_co2.cpt" -p "$SRC/topol_co2.top" \
            -o $d/fep.tpr -po $d/mdout.mdp -maxwarn 3 > $d/grompp.log 2>&1 || { echo "grompp $d failed"; tail -15 $d/grompp.log; }
    done
    $GMX grompp -f F_$lam/fep.mdp -c start_flex.gro -p topol_flex.top -o F_$lam/fep.tpr -po F_$lam/mdout.mdp \
        -maxwarn 3 > F_$lam/grompp.log 2>&1 || { echo "grompp F $lam failed"; tail -15 F_$lam/grompp.log; }
done
grep -h -E "^(couple-intramol|vdwtype|vdw-modifier|DispCorr|continuation|gen-vel) " B_20/mdout.mdp H_20/mdout.mdp F_20/mdout.mdp | sort | uniq -c

run() { I_MPI_PIN=0 mpirun -np 2 $GMX mdrun -multidir $1_19 $1_20 -deffnm fep -nsteps $N -ntomp 3 -pin off > $1.mdrun.out 2>&1; }
for v in B H F; do [ -f ${v}_19/fep.tpr ] && [ -f ${v}_20/fep.tpr ] && run $v & done
sleep 120
for p in $(pgrep -u "$USER" gmx_mpi); do
    echo "  pid $p: $(ps -o pcpu= -p $p | tr -d ' ')% CPU in $(readlink /proc/$p/cwd | sed 's,.*/,,')"
done
wait
echo "end $(date '+%d %b %H:%M')"
for v in B H F; do
    for lam in 19 20; do
        last=$(grep -E "^ +Step +Time" -A1 ${v}_$lam/fep.log 2>/dev/null | tail -1 | awk '{print $2 " ps"}')
        perf=$(grep -h "Performance:" ${v}_$lam/fep.log 2>/dev/null | awk '{print $2 " ns/day"}')
        echo "$v lam_$lam: last frame ${last:-none}${perf:+, $perf}"
    done
    grep -h -A1 "^Fatal error" $v.mdrun.out 2>/dev/null | head -2 | sed "s/^/  $v: /"
done
