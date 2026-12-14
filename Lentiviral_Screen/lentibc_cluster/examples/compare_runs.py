"""Compare two lentibc runs (e.g. the pickle-whitelist run vs the filtered-barcode run).

    python examples/compare_runs.py out_final out_final_filt
"""
import sys

import pandas as pd

old = pd.read_csv(f"{sys.argv[1]}/cell_annotations.csv", index_col=0)
new = pd.read_csv(f"{sys.argv[2]}/cell_annotations.csv", index_col=0)
shared = old.index.intersection(new.index)
print(f"cells: old {len(old):,}  new {len(new):,}  shared {len(shared):,}  only-old {len(old.index.difference(new.index)):,}  only-new {len(new.index.difference(old.index)):,}")
for name, df in (("old", old), ("new", new)):
    print(f"\n{name} calls:", df.lenti_call.value_counts().reindex(["none", "singlet", "multi_same_shRNA", "multi_shRNA"]).to_dict())
o, n = old.loc[shared], new.loc[shared]
print("\ncall change on shared cells (rows = old, columns = new):")
print(pd.crosstab(o.lenti_call, n.lenti_call))
both = (o.lenti_call != "none") & (n.lenti_call != "none")
print(f"\ncalled in both: {both.sum():,} | same shRNA {(o.lenti_shRNA[both] == n.lenti_shRNA[both]).mean():.3f} | same clone {(o.lenti_clone[both] == n.lenti_clone[both]).mean():.3f}")
chg = shared[(o.lenti_call != "none") != (n.lenti_call != "none")]
print(f"cells whose called/not-called status changed: {len(chg):,}")
