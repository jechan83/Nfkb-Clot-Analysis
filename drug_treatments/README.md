# Nfkb-Clot-Analysis
Code base for high-plasticity cell state in lung adenocarcinoma study by Krause*, Chan* et. al. 

_Requirements_: SCANPY, AnnData, Scipy

## Part 1 - Processing of 10x Single Cell Mouse Sequencing Data (recommended to run these in the order shown).

All generated sequencing data and count matrices are available at the NCBI Gene-Expression Omnibus under accession record GSExxxxxx. 

The code in these subdirectories are meant to preprocess the scRNA-seq sequencing data from depletion experiments which used diphtheria toxin.

**_IGO18197_** - Jupyter notebook to process _KPfrt Slc4a11<sup>MCD/+</sup> Rosa26<sup>mTmG/+</sup>_ tumors harvested 17 weeks post tumor induction after ~2 weeks of lineage tracing post Tamoxifen under therapeutic pressure with either vehicle, Vorapaxar, or anti-IL1R1 antibody.

**_IGO18200_** - Jupyter notebook to process _KPfrt Slc4a11<sup>MCD/+</sup> Rosa26<sup>mTmG/+</sup>_ tumors harvested 17 weeks post tumor induction after ~2 weeks of lineage tracing post Tamoxifen under therapeutic pressure with either vehicle, Vorapaxar, or anti-IL1R1 antibody.

**_IGO18197\_IGO18200\_combined_** - Contains the Jupyter notebook to concatenate IGO18197 and IGO18200. Run after processing the code in IGO18197 and IGO18200.  

**_IGO18744_1** - Jupyter notebook to process _KPfrt Slc4a11<sup>MCD/+</sup> Rosa26<sup>Cas9/+</sup>_ tumors in mice injected with either AAV-sgControl-Cre or AAV-sgPlg-Cre at 1) 1 week before tumor induction and 2) 6 weeks after tumor induction.  Tumors were induced with PGK-FlpO-EGFP lentivirus and harvested at 10 weeks post tumor induction.  This is the first biological replicate lane.

**_IGO18744_2** -  Jupyter notebook to process _KPfrt Slc4a11<sup>MCD/+</sup> Rosa26<sup>Cas9/+</sup>_ tumors in mice injected with either AAV-sgControl-Cre or AAV-sgPlg-Cre at 1) 1 week before tumor induction and 2) 6 weeks after tumor induction.  Tumors were induced with PGK-FlpO-EGFP lentivirus and harvested at 10 weeks post tumor induction.  This is the second biological replicate lane.

**_IGO18744\_1\__combined_** - Contains the Jupyter notebook to concatenate IGO18744_1 and IGO18744_2. Run after processing the code in IGO18744_1 and IGO18744_2.  