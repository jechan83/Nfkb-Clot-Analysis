"""Memory-safe, parallel front end for large BAMs (hundreds of millions of reads).

Cells (16 bp), UMIs (12 bp), barcodes (15 bp) and hashes are packed into integers, reads are parsed in worker
processes, and the per-UMI majority collapse is vectorised. Produces the same `molecules` dict as
parse.parse_bam + umi.collapse_umis ({(CB, UB): (hash, bc15, reads)}), which the rest of the pipeline uses.
"""
import multiprocessing as mp
import subprocess
import sys
from collections import Counter, deque

import numpy as np
import pandas as pd

from .parse import parse_read

_T = str.maketrans("ACGT", "0123")
_ACGT = np.frombuffer(b"ACGT", dtype="S1")
CB_LEN, UB_LEN, BC_LEN = 16, 12, 15
_H = {}


def _init(hashes, minq):
    _H["hashes"], _H["minq"] = hashes, minq
    _H["idx"] = {h: i for i, h in enumerate(hashes)}


def _pack(s):
    return int(s.translate(_T), 4)


def _work(blob):
    """Parse a block of BAM text lines -> (DataFrame m, i, n, fate Counter)."""
    hashes, minq, idx = _H["hashes"], _H["minq"], _H["idx"]
    fate, ms, ids = Counter(), [], []
    for line in blob.split(b"\n"):
        if not line:
            continue
        f = line.decode().split("\t")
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
        if len(cb) != CB_LEN + 2 or not cb.endswith("-1") or len(ub) != UB_LEN:
            fate["unexpected_CB_UB_format"] += 1
            continue
        try:
            m = (_pack(cb[:CB_LEN]) << (2 * UB_LEN)) | _pack(ub)
            i = (idx[h] << (2 * BC_LEN)) | _pack(bc)
        except ValueError:  # N in CB/UB
            fate["N_in_CB_UB"] += 1
            continue
        fate["passed"] += 1
        ms.append(m)
        ids.append(i)
    df = pd.DataFrame({"m": np.array(ms, dtype=np.uint64), "i": np.array(ids, dtype=np.uint64)})
    return df.groupby(["m", "i"], sort=False).size().rename("n").reset_index(), fate


def _merge(parts):
    df = pd.concat(parts, ignore_index=True)
    return df.groupby(["m", "i"], sort=False).n.sum().reset_index()


def parse_bam_packed(bam, hashes, minq=20, limit=None, nproc=6, block=48 << 20, log=True):
    """Stream `samtools view`, parse in `nproc` workers. Returns (DataFrame m, i, n; fate Counter)."""
    p = subprocess.Popen(["samtools", "view", "-@", "2", bam], stdout=subprocess.PIPE, bufsize=1 << 24)
    pool = mp.get_context("spawn").Pool(nproc, initializer=_init, initargs=(dict(hashes), minq))
    pending, parts, fate, done_lines, n_blocks = deque(), [], Counter(), 0, 0

    def collect():
        nonlocal parts
        d, f = pending.popleft().get()
        parts.append(d)
        fate.update(f)
        if len(parts) >= 40:
            parts = [_merge(parts)]

    try:
        while True:
            blob = p.stdout.read(block)
            if not blob:
                break
            if not blob.endswith(b"\n"):
                blob += p.stdout.readline()
            if limit is not None:
                room = limit - done_lines
                if room <= 0:
                    break
                lines = blob.split(b"\n")
                if lines and lines[-1] == b"":
                    lines.pop()
                if len(lines) > room:
                    blob = b"\n".join(lines[:room])
                    done_lines += room
                    pending.append(pool.apply_async(_work, (blob,)))
                    break
                done_lines += len(lines)
            pending.append(pool.apply_async(_work, (blob,)))
            n_blocks += 1
            while len(pending) >= 2 * nproc:
                collect()
            if log and n_blocks % 20 == 0:
                print(f"[fastparse] {n_blocks} blocks submitted, {fate['total']:,} reads parsed", file=sys.stderr, flush=True)
        while pending:
            collect()
    finally:
        p.terminate()
        pool.close()
        pool.join()
    return (_merge(parts) if parts else pd.DataFrame({"m": [], "i": [], "n": []})), fate


def decode(x, length):
    x = np.asarray(x, dtype=np.uint64)
    shifts = (2 * np.arange(length - 1, -1, -1)).astype(np.uint64)
    digits = ((x[:, None] >> shifts) & np.uint64(3)).astype(np.intp)
    return _ACGT[digits].view(f"S{length}").ravel().astype(str)


def collapse_packed(df, hashes, min_frac=0.5):
    """Vectorised equivalent of umi.collapse_umis. Returns ({(CB,UB): (hash, bc15, reads)}, stats)."""
    hlist = list(hashes)
    df = df.sort_values(["m", "n", "i"], ascending=[True, False, False], ignore_index=True)
    g = df.groupby("m", sort=False).n
    tot, cnt = g.transform("sum"), g.transform("size")
    first = ~df.m.duplicated()
    top, tot, cnt = df[first], tot[first], cnt[first]
    keep = (cnt == 1) | (top.n / tot > min_frac)  # a tie is ambiguous, so drop it
    stats = {"molecules": int(len(top)), "chimeric_dropped": int(((cnt > 1) & ~keep).sum()),
             "mixed_resolved": int(((cnt > 1) & keep).sum())}
    top, tot = top[keep], tot[keep]
    m, i = top.m.values, top.i.values
    cb = decode(m >> np.uint64(2 * UB_LEN), CB_LEN)
    ub = decode(m & np.uint64((1 << (2 * UB_LEN)) - 1), UB_LEN)
    bc = decode(i & np.uint64((1 << (2 * BC_LEN)) - 1), BC_LEN)
    h = np.array(hlist)[(i >> np.uint64(2 * BC_LEN)).astype(np.intp)]
    out = {(c + "-1", u): (hh, b, int(r)) for c, u, hh, b, r in zip(cb, ub, h, bc, tot.values)}
    return out, stats
