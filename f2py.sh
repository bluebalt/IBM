#!/bin/sh
#SBATCH -J MPM-STD
#SBATCH -p eme_h200nv_8
#SBATCH -N 1 # number of node
#SBATCH -n 1 # total process
#SBATCH -o %x_%j.output
#SBATCH -e %x_%j.err
#SBATCH --time=12:00:00
#SBATCH --gres=gpu:1
#SBATCH --comment etc

# >>> conda initialize >>>
source /apps/applications/Miniconda/23.3.1/etc/profile.d/conda.sh
# <<< conda initialize <<<

module purge
module load nvidia_hpc_sdk/24.1

conda deactivate
conda activate mpm-std

make clean
make f2py
make f2py_exe
