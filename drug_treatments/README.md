# Nfkb-Clot-Analysis
Code base for "Plasminogen activation drives plasticity in lung cancer" by Krause*, Chan* et. al. 

_Requirements_: SCANPY, AnnData, Scipy

## Part 1 - Processing of 10x Single Cell Mouse Sequencing Data (recommended to run these in the order shown).

All generated sequencing data and count matrices are available at the NCBI Gene-Expression Omnibus under accession record GSE318469.

The code in these subdirectories are meant to preprocess the scRNA-seq sequencing data from depletion experiments which used diphtheria toxin.

**_IGO18197_** - Jupyter notebook to process _KPfrt Slc4a11<sup>MCD/+</sup> Rosa26<sup>mTmG/+</sup>_ tumors harvested 17 weeks post tumor induction after ~2 weeks of lineage tracing post Tamoxifen under therapeutic pressure with either vehicle, Vorapaxar, or anti-IL1R1 antibody.

**_IGO18200_** - Jupyter notebook to process _KPfrt Slc4a11<sup>MCD/+</sup> Rosa26<sup>mTmG/+</sup>_ tumors harvested 17 weeks post tumor induction after ~2 weeks of lineage tracing post Tamoxifen under therapeutic pressure with either vehicle, Vorapaxar, or anti-IL1R1 antibody.

**_IGO18197\_IGO18200\_combined_** - Contains the Jupyter notebook to concatenate IGO18197 and IGO18200. Run after processing the code in IGO18197 and IGO18200.  
