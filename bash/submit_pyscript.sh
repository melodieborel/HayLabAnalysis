#!/bin/bash
#SBATCH --job-name=PyJob
#SBATCH --output=logs/PyJob_%A_%a.out
#SBATCH --error=logs/PyJob_%A_%a.err

#SBATCH --cpus-per-task=10
#SBATCH --mem=80G

# ---------- IMPORTANT ----------
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
# --------------------------------

source /home/thea.michel/HayLabAnalysis/venv/bin/activate

python /home/thea.michel/HayLabAnalysis/python/_MINIOE_2_compute_osc_activity.py
