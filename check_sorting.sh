#!/bin/bash -l
#SBATCH --nodes=1
#SBATCH --time=0-02:00:00
#SBATCH --cluster=gpu
#SBATCH --ntasks-per-node=1
#SBATCH --job-name=check_sorting
#SBATCH --output=/ix1/pmayo/outfiles/check_sorting_%j.out

# Temporary test: which GPU, and how many cores, should sorting use?
#   bash check_sorting.sh <SESSION> <PROTOCOL> [PROBE_ID]     (preprocess must be finished)
# Submits one short job per setup. Each sorts the same 10 minutes of the recording.

if [ -z "$SLURM_JOB_ID" ]; then
    if [ -z "$1" ] || [ -z "$2" ]; then
        echo "Usage: bash check_sorting.sh <SESSION> <PROTOCOL> [PROBE_ID]"; exit 1
    fi
    cd "$(dirname "$0")" || exit 1
    # what submit_sorting.sh asks for now
    sbatch --partition=a100_nvlink --gres=gpu:2 --cpus-per-task=32 --mem=200G check_sorting.sh "$@"
    # one GPU, with that GPU's share of the node's cores
    for PARTITION in a100_nvlink a100 l40s rtx6k; do
        sbatch --partition=$PARTITION --gres=gpu:1 --cpus-per-task=16 --mem=120G check_sorting.sh "$@"
    done
    exit
fi

module purge
module load python/ondemand-jupyter-python3.11
ENV_PATH=$(python -c "import config; print(config.ENV_PATH)")
source activate "$ENV_PATH"

date +"[%H:%M:%S] start"
squeue -M gpu -j "$SLURM_JOB_ID" --noheader -o "partition %P, submitted %V, started %S"
$CONDA_PREFIX/bin/python -u check_sorting.py "$1" "$2" "${3:-0}"
date +"[%H:%M:%S] DONE"
