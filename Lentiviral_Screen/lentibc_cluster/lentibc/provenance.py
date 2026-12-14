"""Run record, cache-compatibility check and cell-list sanity check."""
import hashlib
import json
import os
import platform
import sys
import warnings
from datetime import datetime, timezone

from . import __version__

PACKAGE_DIR = os.path.dirname(os.path.abspath(__file__))


def file_md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def code_fingerprint():
    """md5 over the package's .py files, so a run records exactly which code made it."""
    h = hashlib.md5()
    for name in sorted(os.listdir(PACKAGE_DIR)):
        if name.endswith(".py"):
            with open(os.path.join(PACKAGE_DIR, name), "rb") as f:
                h.update(name.encode() + f.read())
    return h.hexdigest()


def parse_params(minq, min_frac, hashes_md5, limit):
    """Settings that change which molecules come out of the BAM; stored in the molecule cache."""
    return {"minq": minq, "min_frac": min_frac, "hashes_md5": hashes_md5, "limit": limit}


def check_cache_params(cached, current):
    """Raise if the molecule cache was built with different parse settings; warn if it predates the record."""
    if not cached:
        warnings.warn("molecule cache has no recorded settings (made by an older version); cannot verify that "
                      "--minq / --min-frac / the hash file match how it was built")
        return
    bad = [f"{k}: cache {cached.get(k)!r} vs now {current[k]!r}"
           for k in ("minq", "min_frac", "hashes_md5") if cached.get(k) != current[k]]
    if bad:
        raise ValueError("molecule cache was built with different settings (" + "; ".join(bad) + "). Re-run with "
                         "matching options, or rebuild the cache from the BAM.")
    if cached.get("limit"):
        warnings.warn(f"molecule cache was built from only the first {cached['limit']:,} reads")


def check_whitelist(whitelist, observed_cbs, force=False):
    """Sanity-check the cell list against the barcodes seen in the BAM. Returns (stats, warnings)."""
    n, seen = len(whitelist), len(observed_cbs)
    inter = len(whitelist & observed_cbs)
    stats = {"n_cell_list": n, "n_barcodes_in_bam": seen, "n_cells_with_lentiviral_molecules": inter,
             "n_empty_barcodes_for_ambient": seen - inter}
    if n == 0:
        raise ValueError("the cell list is empty")
    if inter == 0:
        raise ValueError("none of the cell-list barcodes occur in the BAM. Check the barcode suffix (e.g. '-1') "
                         "and that the list belongs to this sample.")
    msgs = []
    frac = inter / seen
    if frac >= 0.9 and not force:
        raise ValueError(f"the cell list covers {frac:.0%} of the barcodes seen in the BAM, so there are almost no "
                         "non-cell droplets left to estimate the ambient profile. This looks like the RAW barcode list; use "
                         "filtered_feature_matrix/barcodes.tsv.gz (pass --force to override).")
    if frac >= 0.5:
        msgs.append(f"the cell list covers {frac:.0%} of the barcodes seen in the BAM; the ambient estimate rests on few droplets")
    if n > 60000:
        msgs.append(f"the cell list has {n:,} barcodes, which is unusually many for filtered cells")
    if inter / n < 0.5:
        msgs.append(f"only {inter / n:.0%} of the cell-list barcodes have any lentiviral molecule")
    for m in msgs:
        warnings.warn(m)
    return stats, msgs


def write_run_info(path, args, hashes_path, whitelist_path, whitelist_stats, cache_info, fate, ustats, calls, extra=None):
    import numpy, pandas, scipy, sklearn
    bam = None
    if args.get("bam") and os.path.exists(args["bam"]):
        st = os.stat(args["bam"])
        bam = {"path": os.path.abspath(args["bam"]), "size_bytes": st.st_size,
               "mtime": datetime.fromtimestamp(st.st_mtime, timezone.utc).isoformat()}
    info = {
        "lentibc_version": __version__, "code_fingerprint": code_fingerprint(),
        "finished_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "command": " ".join(sys.argv), "args": args, "bam": bam,
        "hashes": {"path": os.path.abspath(hashes_path), "md5": file_md5(hashes_path)},
        "cell_list": {"path": os.path.abspath(whitelist_path), "md5": file_md5(whitelist_path), **whitelist_stats},
        "molecules": cache_info,
        "read_fate": {k: int(v) for k, v in dict(fate).items()},
        "umi_collapse": {k: int(v) for k, v in dict(ustats).items()},
        "calls_high_confidence": calls,
        "environment": {"python": platform.python_version(), "numpy": numpy.__version__, "pandas": pandas.__version__,
                        "scipy": scipy.__version__, "scikit-learn": sklearn.__version__, "platform": platform.platform()},
    }
    if extra:
        info.update(extra)
    with open(path, "w") as f:
        json.dump(info, f, indent=2, default=str)
    return info
