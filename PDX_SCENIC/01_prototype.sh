#!/bin/bash
#SBATCH --job-name=scenic_test
#SBATCH --time=36:00:00
#SBATCH --mem=80G
#SBATCH --cpus-per-task=20
#SBATCH --output=scenic_test_%j.log
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=chanj2@mskcc.org

source activate pyscenic
cd /home/chanj2/GitHub/Nfkb-Clot-Analysis/PDX_SCENIC
arboreto_with_multiprocessing.py PDX_LX55A_29A_369.loom allTFs_hg38.txt \
            --method grnboost2 --output adj.tsv \
                --num_workers 20 --seed 777
pyscenic ctx adj.tsv \
            hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather \
                hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather \
                    --annotations_fname motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl \
                        --expression_mtx_fname PDX_LX55A_29A_369.loom \
                            --mode custom_multiprocessing \
                                --output regulons.csv \
                                    --num_workers 20
pyscenic aucell PDX_LX55A_29A_369.loom regulons.csv \
            --output auc.loom --num_workers 10
echo "Done: $(date)"
