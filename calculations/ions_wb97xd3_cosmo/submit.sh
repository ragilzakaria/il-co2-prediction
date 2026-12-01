#!/bin/bash
# wB97X-D3/def2-TZVPD single points of the 62 dataset ions on the structures chosen by the lowest
# energy in the COSMO conductor (roadmap step 3.2, 1 Dec 2026; inputs from
# scripts/make_ion_singlepoints.py --structures cosmo). Serial ORCA runs side by side, largest first.
#
# Finished outputs in outputs/ are skipped, so if the job hits its time limit, submit it again.
#
# Usage on the login node, in this folder (it must contain inputs/):
#   sbatch submit.sh
#
#SBATCH --job-name=ionsp_cosmo
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=23:00:00
#SBATCH --output=%x_%j.log

module purge
module load nuclear/orca/6.1.1
module load openmpi4/4.1.4          # needed for %pal (parallel ORCA)
export ORCA="$(command -v orca)"    # parallel ORCA must be called with its full path
export SUBMIT="$SLURM_SUBMIT_DIR"
export WORK="$HOME/_scratch/ionsp_cosmo_${SLURM_JOB_ID}"
mkdir -p "$WORK" "$SUBMIT/outputs"
echo "host=$(hostname) tasks=$SLURM_NTASKS orca=$ORCA mpirun=$(command -v mpirun) start=$(date)"

run_one() {
  local name="$1"
  local dir="$WORK/$name"
  [ -s "$SUBMIT/outputs/$name.out" ] && grep -q "ORCA TERMINATED NORMALLY" "$SUBMIT/outputs/$name.out" && return 0
  mkdir -p "$dir" && cp "$SUBMIT/inputs/$name.inp" "$dir/" && cd "$dir" || return 1
  local t0=$(date +%s)
  "$ORCA" "$name.inp" > "$name.out" 2> "$name.err"
  local t=$(( $(date +%s) - t0 ))
  cp "$name.out" "$SUBMIT/outputs/"
  [ -s "$name.err" ] && cp "$name.err" "$SUBMIT/outputs/"
  if grep -q "ORCA TERMINATED NORMALLY" "$name.out"; then echo "[done] $name ${t}s"; rm -rf "$dir"; else echo "[FAIL] $name ${t}s"; fi
}
export -f run_one

echo "== all ions, serial, $SLURM_NTASKS at a time $(date)"
cd "$SUBMIT/inputs" || exit 1
ls -S *.inp | grep -v "__pal" | sed 's/\.inp$//' \
  | xargs -P "$SLURM_NTASKS" -I{} bash -c 'run_one "$@"' _ {}

echo "finished $(date)"
echo "normal terminations: $(grep -l 'ORCA TERMINATED NORMALLY' "$SUBMIT"/outputs/*.out | wc -l) of $(ls "$SUBMIT"/inputs/*.inp | wc -l)"
