#!/bin/bash
# Anion-CO2 check against Indarto & Palgunadi 2012 (scripts/check_anion_co2_reference.py): 62 single points
# on the step-3.5 complexes of [BF4], [PF6], [DMPO4], [DEPO4] at wB97X-D3/def2-TZVPD, MP2/6-311+G(d) and
# DLPNO-CCSD(T)/aug-cc-pVTZ, with ghost-atom (counterpoise) and relaxed-monomer runs.
# Serial ORCA runs, 16 side by side, DLPNO-CCSD(T) first. Finished outputs are skipped.
#
# Usage on the login node, in this folder (it must contain inputs/):
#   sbatch submit.sh
# then copy outputs/ back and run: python scripts/check_anion_co2_reference.py results
#
#SBATCH --job-name=anion_co2
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=%x_%j.log

module purge
module load nuclear/orca/6.1.1
export ORCA="$(command -v orca)"
export SUBMIT="$SLURM_SUBMIT_DIR"
export WORK="$HOME/_scratch/anion_co2_${SLURM_JOB_ID}"
mkdir -p "$WORK" "$SUBMIT/outputs"
echo "host=$(hostname) tasks=$SLURM_NTASKS orca=$ORCA start=$(date)"

run_one() {
  local name="$1" dir="$WORK/$1"
  [ -s "$SUBMIT/outputs/$name.out" ] && grep -q "ORCA TERMINATED NORMALLY" "$SUBMIT/outputs/$name.out" && return 0
  mkdir -p "$dir" && cp "$SUBMIT/inputs/$name.inp" "$dir/" && cd "$dir" || return 1
  local t0=$(date +%s)
  "$ORCA" "$name.inp" > "$name.out" 2> "$name.err"
  local t=$(( $(date +%s) - t0 ))
  cp "$name.out" "$SUBMIT/outputs/"
  if grep -q "ORCA TERMINATED NORMALLY" "$name.out"; then echo "[done] $name ${t}s"; rm -rf "$dir"; else echo "[FAIL] $name ${t}s"; fi
}
export -f run_one

cd "$SUBMIT/inputs" || exit 1
{ ls *__L3__*.inp | grep DEPO4; ls *__L3__*.inp | grep -v DEPO4; ls *.inp | grep -v __L3__; } | sed 's/\.inp$//' \
  | xargs -P "$SLURM_NTASKS" -I{} bash -c 'run_one "$1"' _ {}

echo "finished $(date)"
echo "normal terminations: $(grep -l 'ORCA TERMINATED NORMALLY' "$SUBMIT"/outputs/*.out | wc -l) of $(ls "$SUBMIT"/inputs/*.inp | wc -l)"
