"""Directional (UMI-tools style) clustering of clone barcodes, within each shRNA, dataset-wide."""
from collections import Counter, defaultdict

BASES = "ACGT"


def neighbors(bc):
    for i, ch in enumerate(bc):
        for b in BASES:
            if b != ch:
                yield bc[:i] + b + bc[i + 1:]


def correct_barcodes(molecules):
    """molecules: {(CB,UB): (hash,bc15,reads)}. Returns {(hash, raw_bc): corrected_bc}.

    A barcode is merged into its most abundant Hamming-1 neighbour a when count(a) >= 2*count(b)-1,
    and chains resolve to the root. Neighbour lookup keeps this O(n * 45) rather than O(n^2).
    """
    counts = defaultdict(Counter)
    for h, bc, _ in molecules.values():
        counts[h][bc] += 1
    mapping = {}
    for h, c in counts.items():
        parent = {}
        # most abundant first so parents are already resolved; ties broken by sequence so the result
        # does not depend on the order molecules were read in
        for b, nb in sorted(c.items(), key=lambda kv: (-kv[1], kv[0])):
            best = None
            for a in neighbors(b):
                if a in parent and c[a] >= 2 * nb - 1 and (best is None or c[a] > c[best]):
                    best = a
            parent[b] = parent[best] if best else b
        for b, root in parent.items():
            mapping[(h, b)] = root
    return mapping


def resolve_hash_swaps(molecules, min_total=20, min_share=0.9):
    """Barcodes are random, so one bc15 should belong to one shRNA hash.

    Where a well-sampled bc15 (>= min_total molecules) is split across hashes: keep the dominant hash
    if it holds >= min_share of the molecules (the rest are template-switch chimeras), otherwise drop the
    barcode as non-unique (e.g. homopolymer barcodes seen with many shRNAs).
    """
    by_bc = defaultdict(Counter)
    for h, bc, _ in molecules.values():
        by_bc[bc][h] += 1
    keep, stats = {}, {"hash_swap_minority": 0, "nonunique_barcode_molecules": 0, "nonunique_barcodes": 0}
    for bc, c in by_bc.items():
        tot = sum(c.values())
        h0, n0 = c.most_common(1)[0]
        if len(c) == 1 or tot < min_total:
            keep[bc] = None  # no restriction
        elif n0 / tot >= min_share:
            keep[bc] = h0
        else:
            keep[bc] = False
            stats["nonunique_barcodes"] += 1
    out = {}
    for k, (h, bc, n) in molecules.items():
        r = keep[bc]
        if r is None or r == h:
            out[k] = (h, bc, n)
        elif r is False:
            stats["nonunique_barcode_molecules"] += 1
        else:
            stats["hash_swap_minority"] += 1
    return out, stats
