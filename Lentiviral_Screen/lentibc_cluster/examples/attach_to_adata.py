"""Attach lentibc results to an AnnData (run in your own notebook, after the expression data is loaded).

    cd lentibc_cluster            # or: sys.path.insert(0, "/path/to/lentibc_cluster")
"""
import anndata as ad

from lentibc.obs import add_to_adata

adata = ad.read_h5ad("your_expression.h5ad")          # CHANGE ME

# Matches on barcode, so row order does not matter and a missing "-1" suffix is handled.
# For prefixed names like "S1_AAAC...-1" pass barcode=lambda x: x.split("_", 1)[1]
add_to_adata(adata, "out_final", counts=False)        # adds 4 obs columns: lenti_shRNA, lenti_clone, lenti_call, lenti_top_umi
# columns="all" adds the _incl_medium / _incl_all sets and more; counts=True also adds UMI matrices to adata.obsm
# No package needed? Same result in plain pandas:
#   ann = pd.read_csv("out_final/cell_annotations.csv", index_col=0)
#   adata.obs = adata.obs.join(ann[["lenti_shRNA", "lenti_clone", "lenti_call", "lenti_top_umi"]])

print(adata.obs[["lenti_shRNA", "lenti_clone", "lenti_call", "lenti_top_umi"]].head())
print(adata.obs.lenti_call.value_counts(dropna=False))      # NaN = cell not in the lentibc cell list
print(adata.obs.groupby("lenti_shRNA", observed=True).size())

# With counts=True, per-cell UMI counts are also attached:
#   adata.obsm["lenti_shRNA_umi"]   DataFrame, cells x shRNAs
#   adata.obsm["lenti_clone_umi"]   sparse, cells x clones (names in adata.uns["lenti_clone_names"])

# Typical use: keep confidently assigned singlets, then test the knockdown in your expression data
sing = adata[adata.obs.lenti_call == "singlet"].copy()
