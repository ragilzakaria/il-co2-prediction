#!/bin/bash
# Run step 5.2 baseline commands one after another on one GPU of the BRIN GPU cluster (login node mahoni01).
# The a100 partitions allow one GPU job at a time per account, so a whole batch of runs goes into one job.
#
#   sbatch slurm_gpu.sh "python run_chemprop.py --smoke" "python run_tabpfn.py --smoke"
#   sbatch -p a100-long -t 3-00:00:00 slurm_gpu.sh "python run_chemprop.py --extra tp" ...
#   sbatch -p a1-short --gres=gpu:v100:1 --cpus-per-task=10 --mem=60G slurm_gpu.sh ...   (V100 queue; its own
#        one-job limit, so it does not take the account's A100 slot; at most 10 CPUs and 60 GB)
# The a1 node's driver is CUDA 11.4, so the environment uses the PyTorch build for CUDA 11.8.
#
# Every command runs in this folder with the environment in ../env; its output goes to
# results/log_<job id>_<n>.txt and a one-line status per command to the job log.
#
#SBATCH --job-name=il5.2
#SBATCH --partition=a100-short
#SBATCH --gres=gpu:a100:1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=1-00:00:00
#SBATCH --output=slurm_%x_%j.log

unset PYTHONPATH PYTHONHOME   # the account's PYTHONPATH points at a Python 3.6 site-packages
HERE="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")" && pwd)}"
cd "$HERE" || exit 1
export PATH="$HERE/../env/bin:$PATH"
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-16}
export HF_HOME="$HERE/../hf_cache"   # model downloads stay inside our folder
# The compute nodes have no internet: the TabPFN v2 model is downloaded on the login node into ../tabpfn_models
# (huggingface.co/Prior-Labs/TabPFN-v2-reg, tabpfn-v2-regressor.ckpt, sha256 2ab5a07d...0736).
export TABPFN_MODEL_CACHE_DIR="$HERE/../tabpfn_models"
export HF_HUB_OFFLINE=1
mkdir -p results
echo "$(date '+%d %b %H:%M') job $SLURM_JOB_ID on $(hostname)"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader
python -c "import torch; print('torch', torch.__version__, 'cuda', torch.cuda.is_available())"
n=0
for cmd in "$@"; do
    n=$((n + 1))
    log="results/log_${SLURM_JOB_ID}_${n}.txt"
    echo "$(date '+%d %b %H:%M') [$n] $cmd  -> $log"
    bash -c "$cmd" > "$log" 2>&1
    rc=$?
    echo "$(date '+%d %b %H:%M') [$n] exit $rc; last line: $(tail -1 "$log")"
done
echo "$(date '+%d %b %H:%M') done"
