#!/bin/bash
#SBATCH -N 1 --exclusive
#SBATCH --mem-per-cpu=4000
#SBATCH -p public
#SBATCH -t 1-00:00:00

module load gcc/15.2.0

hpc_multilauncher jobfile
