"""Collapse reads to one molecule per (CB, UB) by majority (hash, bc15)."""
from collections import defaultdict


def collapse_umis(mol, min_frac=0.5):
    """mol: {(CB,UB,hash,bc15): reads}. Returns ({(CB,UB): (hash,bc15,reads)}, stats)."""
    groups = defaultdict(list)
    for (cb, ub, h, bc), n in mol.items():
        groups[(cb, ub)].append((n, h, bc))
    out, stats = {}, {"molecules": 0, "chimeric_dropped": 0, "mixed_resolved": 0}
    for key, v in groups.items():
        stats["molecules"] += 1
        tot = sum(n for n, _, _ in v)
        n, h, bc = max(v)
        if len(v) > 1:
            if n / tot <= min_frac:  # a tie is ambiguous, so drop it
                stats["chimeric_dropped"] += 1
                continue
            stats["mixed_resolved"] += 1
        out[key] = (h, bc, tot)
    return out, stats
