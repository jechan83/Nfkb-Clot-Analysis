# Nfkb-Clot-Analysis
Code base for "Plasminogen activation drives plasticity in lung cancer" by Krause*, Chan* et. al. 

_Requirements_: SCANPY, AnnData, Scipy

## Part 1 - Processing of 10x Single Cell Mouse Sequencing Data (recommended to run these in the order shown).

All generated sequencing data and count matrices are available at the NCBI Gene-Expression Omnibus under accession record GSE318469. Data from GSE277777 is used here as well.

**_lentibc_cluster_** - Contains the code to run on a SLURM cluster to call lentiviral barcodes

**_Screen-1_** - Contains the Jupyter notebook to process FACS sorted LUAD tumors 18 weeks post tumor induction derived from _KP Rosa26<sup>RIK/+</sup>_ mice. Tumors were initiated with the shRNA hairping library and mice were treated with Doxycycline for 1 week prior to harvest to induce hairpin expression. First biological replicate.

**_Screen-2_** - Contains the Jupyter notebook to process FACS sorted LUAD tumors 18 weeks post tumor induction derived from _KP Rosa26<sup>RIK/+</sup>_ mice. Tumors were initiated with the shRNA hairping library and mice were treated with Doxycycline for 1 week prior to harvest to induce hairpin expression. Second biological replicate.

**_Combined_** - Contains the Jupyter notebook to process the combined data from the two biological replicates.
