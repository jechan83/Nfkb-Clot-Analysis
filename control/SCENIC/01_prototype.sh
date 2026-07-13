#!/bin/bash
#SBATCH --job-name=scenic_test
#SBATCH --time=24:00:00
#SBATCH --mem=80G
#SBATCH --cpus-per-task=20
#SBATCH --output=scenic_test_%j.log

source activate pyscenic
cd /home/chanj2/GitHub/Nfkb-Clot-Analysis/control/SCENIC

arboreto_with_multiprocessing.py control.loom allTFs_mm.txt \
	    --method grnboost2 --output adj.tsv \
	        --num_workers 20 --seed 777

pyscenic ctx adj.tsv \
	    mm10_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather \
	        mm10_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather \
		    --annotations_fname motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl \
		        --expression_mtx_fname control.loom \
			    --mode custom_multiprocessing \
			        --output regulons.csv \
				    --num_workers 20

pyscenic aucell control.loom regulons.csv \
	    --output auc.loom --num_workers 10

echo "Done: $(date)"
