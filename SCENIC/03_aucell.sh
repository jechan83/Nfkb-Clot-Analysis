#!/bin/bash
#SBATCH --job-name=scenic_aucell
#SBATCH --time=8:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=10
#SBATCH --output=scenic_aucell_%j.log
#SBATCH --error=scenic_aucell_%j.err

source activate pyscenic

cd /home/chanj2/GitHub/Nfkb-Clot-Analysis/SCENIC

pyscenic aucell Marjanovic.loom regulons.csv \
            --output auc.loom --num_workers 10

echo "AUCell done: $(date)"
