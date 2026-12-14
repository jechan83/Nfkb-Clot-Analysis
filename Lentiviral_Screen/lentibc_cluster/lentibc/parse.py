"""Parse construct reads: primer(23) | GT N5 AA N5 TT N5 AA (23) | hash(8) | anchor."""
import csv
import subprocess
from collections import Counter
from itertools import combinations

PRIMER = "GCTGGAAGATGGCGATTAGCCCG"
SCAFFOLD = "GTNNNNNAANNNNNTTNNNNNAA"
ANCHOR = "ACTAATCACTGG"
N_POS = [i for i, c in enumerate(SCAFFOLD) if c == "N"]
SHIFTS = (0, -1, 1, -2, 2)  # candidate cassette offsets relative to 23 (indel tolerance)


def hamming(a, b):
    return sum(x != y for x, y in zip(a, b))


def load_hashes(path):
    hashes = {}
    with open(path) as f:
        for row in csv.reader(f):
            if row[0].startswith("#"):
                continue
            hashes[row[0]] = row[2].strip()
    for a, b in combinations(hashes, 2):
        assert hamming(a, b) >= 3, f"hashes {a},{b} too close for Hamming<=1 correction"
    return hashes


def correct_hash(h, hashes, max_d=1):
    if h in hashes:
        return h
    best = [k for k in hashes if hamming(h, k) <= max_d]
    return best[0] if len(best) == 1 else None


def _scaffold_mm(seg):
    return sum(c != "N" and c != s for c, s in zip(SCAFFOLD, seg))


def parse_read(seq, qual, hashes, minq=20, max_low=1):
    """Return (hash, bc15, reason). reason is None when the read passes."""
    best = None
    for sh in SHIFTS:
        st = 23 + sh
        seg = seq[st:st + 23]
        hs = seq[st + 23:st + 31]
        if len(seg) < 23 or len(hs) < 8:
            continue
        smm = _scaffold_mm(seg)
        if smm > 1:
            continue
        h = correct_hash(hs, hashes)
        if h is None:
            continue
        amm = hamming(seq[st + 31:st + 43], ANCHOR)
        if amm > 2:
            continue
        cost = smm + amm + abs(sh) + hamming(hs, h)
        if best is None or cost < best[0]:
            best = (cost, st, seg, h)
    if best is None:
        return None, None, "no_cassette"
    _, st, seg, h = best
    bc = "".join(seg[i] for i in N_POS)
    q = [ord(c) - 33 for c in qual[st:st + 31]]
    nq = [q[i] for i in N_POS] + q[23:31]
    # One Q<minq base is tolerated (~4% error, repaired by clustering); two or more are rejected.
    if sum(x < minq for x in nq) > max_low:
        return None, None, "low_quality"
    if "N" in bc:
        return None, None, "ambiguous_base"
    return h, bc, None


def parse_bam(bam, hashes, minq=20, limit=None):
    """Stream `samtools view`; returns (Counter[(CB,UB,hash,bc15)] -> reads, Counter of read fates)."""
    mol, fate = Counter(), Counter()
    p = subprocess.Popen(["samtools", "view", bam], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    for n, line in enumerate(p.stdout):
        if limit and n >= limit:
            p.terminate()
            break
        f = line.split("\t")
        fate["total"] += 1
        cb = ub = None
        for t in f[11:]:
            if t.startswith("CB:Z:"):
                cb = t[5:].strip()
            elif t.startswith("UB:Z:"):
                ub = t[5:].strip()
        if cb is None or ub is None:
            fate["no_CB_UB"] += 1
            continue
        h, bc, why = parse_read(f[9], f[10], hashes, minq)
        if why:
            fate[why] += 1
            continue
        fate["passed"] += 1
        mol[(cb, ub, h, bc)] += 1
    return mol, fate
