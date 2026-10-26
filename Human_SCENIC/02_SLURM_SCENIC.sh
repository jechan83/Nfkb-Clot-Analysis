#!/bin/bash
#SBATCH --job-name=scenic
#SBATCH --time=2-00:00:00
#SBATCH --mem=128G
#SBATCH --cpus-per-task=16
#SBATCH --output=scenic_test_%j.log
#SBATCH --mail-type=END,FAIL
#SBATCH --partition=defq

source activate pyscenic
cd /common/chanj8lab/users/chanj8/Nfkb-Clot-Analysis/Human_SCENIC

arboreto_with_multiprocessing.py write/GSE131907_epi_cells_log_norm.loom allTFs_hg38.txt \
            --method grnboost2 --output adj.tsv \
                --num_workers 16 --seed 777
pyscenic ctx adj.tsv \
            hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather \
                hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather \
                    --annotations_fname motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl \
                        --expression_mtx_fname GSE131907_epi_cells_log_norm.loom \
                            --mode custom_multiprocessing \
                                --output regulons.csv \
                                    --num_workers 16 
pyscenic aucell GSE131907_epi_cells_log_norm.loom regulons.csv \
            --output auc.loom --num_workers 16 
echo "Done: $(date)"
