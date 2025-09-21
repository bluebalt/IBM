#!/bin/sh
#SBATCH -J YMG_MPI_CUDA
#SBATCH -p amd_a100nv_8
#SBATCH -N 1 # number of node
#SBATCH -n 2 # total process
#SBATCH -o %x_%j.output
#SBATCH -e %x_%j.err
#SBATCH --time=08:00:00
#SBATCH --gres=gpu:2
#SBATCH --comment etc

module purge
module load nvidia_hpc_sdk/24.1

make clean
make all
make exe