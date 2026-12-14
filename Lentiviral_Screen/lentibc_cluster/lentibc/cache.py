"""Save/load the collapsed molecules so the cell list or calling can change without re-reading the BAM."""
import os

import pandas as pd


def save_molecules(path, molecules, fate, ustats, params=None):
    """molecules: {(CB, UB): (hash, bc15, reads)}; fate / ustats: dicts of counts from parsing and collapsing;
    params: the settings that shaped these molecules (see provenance.parse_params), checked on reload."""
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    cols = list(zip(*((cb, ub, h, bc, n) for (cb, ub), (h, bc, n) in molecules.items())))
    df = pd.DataFrame(dict(zip(["cb", "ub", "hash", "bc", "reads"], cols)))
    pd.to_pickle({"molecules": df, "fate": dict(fate), "ustats": dict(ustats), "params": params}, path, compression="gzip")


def load_molecules(path):
    obj = pd.read_pickle(path, compression="gzip")
    df = obj["molecules"]
    molecules = {(cb, ub): (h, bc, n) for cb, ub, h, bc, n in zip(df.cb, df.ub, df.hash, df.bc, df.reads)}
    return molecules, obj["fate"], obj["ustats"], obj.get("params")
