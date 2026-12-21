#!/bin/bash -l
#SBATCH --nodes=1
#SBATCH --time=0-00:15:00
#SBATCH --cluster=smp
#SBATCH --partition=high-mem
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=32
#SBATCH --job-name=checkcores
#SBATCH --output=/ix1/pmayo/outfiles/check_cores.out

# Same environment as submit_postprocess.sh. Reads and writes no recording data.
module purge
module load python/ondemand-jupyter-python3.11
ENV_PATH=$(python -c "import config; print(config.ENV_PATH)")
source activate "$ENV_PATH"

$CONDA_PREFIX/bin/python check_cores.py
KMP_AFFINITY=disabled $CONDA_PREFIX/bin/python check_cores.py
