"""(cell, clone) UMI-count table from collapsed molecules; shared by the pipeline and the audits."""
import pandas as pd

from .cluster import correct_barcodes, resolve_hash_swaps


def make_pairs(molecules, hashes):
    """molecules: {(CB, UB): (hash, bc15, reads)} -> (df[cb, clone, umis], barcode-correction map, hash-swap stats)."""
    molecules, sstats = resolve_hash_swaps(molecules)
    cmap = correct_barcodes(molecules)
    rows = [(cb, f"{hashes[h]}|{cmap[(h, bc)]}") for (cb, _), (h, bc, _) in molecules.items()]
    df = pd.DataFrame(rows, columns=["cb", "clone"]).value_counts().rename("umis").reset_index()
    return df, cmap, sstats
