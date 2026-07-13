#!/bin/bash
#SBATCH --job-name=scenic_ctx
#SBATCH --time=24:00:00
#SBATCH --mem=80G
#SBATCH --cpus-per-task=20
#SBATCH --output=scenic_ctx_%j.log
#SBATCH --error=scenic_ctx_%j.err

source activate pyscenic

cd /home/chanj2/GitHub/Nfkb-Clot-Analysis/SCENIC

pyscenic ctx adj.tsv \
	    mm10_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather \
	        mm10_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather \
		    --annotations_fname motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl \
		        --expression_mtx_fname Marjanovic.loom \
			    --mode custom_multiprocessing \
			        --output regulons_test.csv \
				    --num_workers 20


echo "cisTarget done: $(date)"
