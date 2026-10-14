# Nfkb-Clot-Analysis
Code base for high-plasticity cell state in lung adenocarcinoma study by Krause*, Chan* et. al. 

_Requirements_: SCANPY, AnnData, Scipy

## Part 1 - Processing of 10x Single Cell Mouse Sequencing Data (recommended to run these in the order shown).

All generated sequencing data and count matrices are available at the NCBI Gene-Expression Omnibus under accession record GSExxxxxx. 

The code in these subdirectories are meant to preprocess the scRNA-seq sequencing data from depletion experiments which used diphtheria toxin.

**_IGO18197\_IGO18200\.ipynb_** - Contains the Jupyter notebook to concatenate IGO18197 and IGO18200. Run after processing the code in IGO18197 and IGO18200.  
