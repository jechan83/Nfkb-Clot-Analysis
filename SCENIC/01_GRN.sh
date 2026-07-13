#!/bin/bash
#SBATCH --job-name=scenic_grn
#SBATCH --time=48:00:00
#SBATCH --mem=128G
#SBATCH --cpus-per-task=20
#SBATCH --output=scenic_grn_%j.log
#SBATCH --error=scenic_grn_%j.err

source activate pyscenic

cd /home/chanj2/GitHub/Nfkb-Clot-Analysis/Marjanovic_et_al/SCENIC

arboreto_with_multiprocessing.py \
	    Marjanovic.loom \
	        allTFs_mm.txt \
		    --method grnboost2 \
		        --output adj.tsv \
			    --num_workers 20 \
			        --seed 777

echo "GRN done: $(date)"
