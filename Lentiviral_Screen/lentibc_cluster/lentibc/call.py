"""Per-cell calls from the presence table."""
import pandas as pd


def call_cells(d, cells):
    d = d.assign(shRNA=d.clone.str.split("|").str[0])
    rows = []
    pres = d[d.present]
    g = pres.groupby("cb")
    for cb in cells:
        if cb not in g.groups:
            tot = d.loc[d.cb == cb, "umis"].sum() if (d.cb == cb).any() else 0
            rows.append(dict(cell=cb, n_umi_total=tot, top_shRNA="", top_clone="", top_umi=0,
                             second_umi=0, top_frac=0.0, n_clones_present=0, call="none"))
            continue
        p = g.get_group(cb).sort_values("umis", ascending=False)
        s = p.shRNA.nunique()
        n = len(p)
        call = "singlet" if n == 1 else ("multi_same_shRNA" if s == 1 else "multi_shRNA")
        rows.append(dict(cell=cb, n_umi_total=int(p.cell_total.iloc[0]), top_shRNA=p.shRNA.iloc[0],
                         top_clone=p.clone.iloc[0], top_umi=int(p.umis.iloc[0]),
                         second_umi=int(p.umis.iloc[1]) if n > 1 else 0,
                         top_frac=float(p.umis.iloc[0] / p.umis.sum()), n_clones_present=n, call=call))
    return pd.DataFrame(rows)
