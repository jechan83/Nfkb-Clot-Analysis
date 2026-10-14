## Processing of SmartSeq2 data from Marjanovic*, Hofree*, and Chan* et al., Cancer Cell 2020 formatted in Chan*, Pan* et al. Nature 2026.

# Nfkb-Clot-Analysis
Code base for analysis of NF-kB and receptor pathways the LUAD study by Krause*, Chan* et. al. 
Note: Run Jupyter-notebooks in the following order (requires data from GSE277777 to be placed in a directory 'data' found in the main folder).

**_01_getLuadAdata.ipynb_** - Jupyter notebook to download data from Marjanovic*, Hofree*, and Chan* et al., Cancer Cell 2020 and Chan*, Pan* et al., Nature 2026 (GSE154989,GSE277777). 

**_02_Marjanovic.ipynb_** - Jupyter notebook creates the ../common_files/genes.joblib used to help classify tumor cells.  Produces Ext. Data Fig. 6.
