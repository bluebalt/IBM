#!/bin/sh
#SBATCH -J caseF
#SBATCH -p batch
#SBATCH -w gpu01
#SBATCH --nodes=1 # number of node
#SBATCH --ntasks-per-node=2 # total process
#SBATCH -o %x_%j.output
#SBATCH -e %x_%j.err
#SBATCH --time=48:00:00
#SBATCH --gres=gpu:2
#SBATCH --comment etc

# # >>> conda initialize >>>
# source /apps/applications/Miniconda/23.3.1/etc/profile.d/conda.sh
# # <<< conda initialize <<<

# module purge
# module load nvidia_hpc_sdk/24.1

# conda activate mpm-std

# make clean
make f2py
make f2py_exe
