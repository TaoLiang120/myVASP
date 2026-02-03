#!/bin/bash
#SBATCH -J Ho2Ti2O7
#SBATCH -A ACF-UTK0035
#SBATCH --partition=condo-hxu8
#SBATCH --qos=condo
##SBATCH --nodes=1
##SBATCH --ntasks-per-node=48
#SBATCH --ntasks=48
##SBATCH --nodelist=clr1135
#SBATCH --time=720:00:00
##SBATCH -e Demonstration.e%j
##SBATCH -o Demonstration.o%j
echo $SLURM_JOB_NODELIST
echo $SLURM_NTASKS
ulimit -s unlimited
module load vasp/5.4.4
which vasp_std
srun -n 48 vasp_std

