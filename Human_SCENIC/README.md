# Nfkb-Clot-Analysis
Code base for "Plasminogen activation drives plasticity in lung cancer" by Krause*, Chan* et. al. 

_Requirements_: SCANPY, AnnData, Scipy, pySCENIC

## Part 1 - Processing of 10x Single Cell Mouse Sequencing Data (recommended to run these in the order shown).

## Human_SCENIC analysis

**_01\_Human\_SCENIC.ipynb_** - Contains the Jupyter notebook to process downloaded data from Kim et al., Nat Comm 2020 (GSE131907); output for SCENIC

**_02\_SLURM\_SCENIC.sh_** - Run pySCENIC on SLURM

**_03\_Human\_post\_SCENIC.ipynb_** - Contains the Jupyter notebook to process SCENIC data

**_04\_Human\_SCENIC\_compare.ipynb_** - Contains the Jupyter notebook to compare mouse SCENIC and human SCENIC data
