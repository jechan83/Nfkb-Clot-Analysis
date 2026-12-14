import numpy as np
import pandas as pd
from lentibc.background import call_presence
from lentibc.call import call_cells
from lentibc.cluster import correct_barcodes, resolve_hash_swaps
from lentibc.parse import ANCHOR, PRIMER, load_hashes, parse_read
from lentibc.umi import collapse_umis

def _hash_file():
    import os
    here = os.path.dirname(os.path.abspath(__file__))
    for p in (os.path.join(here, "..", "data", "barcodes.csv"), os.path.join(here, "..", "barcodes.csv"), "barcodes.csv"):
        if os.path.exists(p):
            return p
    raise FileNotFoundError("barcodes.csv not found (expected in data/ or the repo root)")


HASHES = load_hashes(_hash_file())
H = "TGTCTAGT"
BC = ("ACGTA", "CGTAC", "GTACG")  # N5 blocks
CASSETTE = "GT" + BC[0] + "AA" + BC[1] + "TT" + BC[2] + "AA"
RAW15 = "".join(BC)
TAIL = "CTGCCGTGGTCTGTGCC"


def read(cassette=CASSETTE, h=H, primer=PRIMER):
    s = primer + cassette + h + ANCHOR + TAIL
    return s, "F" * len(s)


def test_exact():
    assert parse_read(*read(), HASHES) == (H, RAW15, None)


def test_hash_one_error():
    assert parse_read(*read(h="TGTCTAGA"), HASHES)[0] == H


def test_deletion_in_primer():
    s, q = read(primer=PRIMER[:10] + PRIMER[11:])
    s, q = s + "A", q + "F"
    assert parse_read(s, q, HASHES)[:2] == (H, RAW15)


def test_insertion_in_primer():
    s, q = read(primer=PRIMER[:10] + "T" + PRIMER[10:])
    assert parse_read(s[:89], q[:89], HASHES)[:2] == (H, RAW15)


def test_skewed_barcode_kept_at_parse():
    c = "GT" + "GGGGG" + "AA" + "GGGGG" + "TT" + "GGGGA" + "AA"
    assert parse_read(*read(cassette=c), HASHES)[2] is None


def test_hash_swap_and_nonunique():
    mols = {("c%d" % i, "u"): (H, RAW15, 1) for i in range(30)}
    mols[("x", "u")] = ("CTGAATCT", RAW15, 1)  # template-switch minority
    for i in range(40):
        mols[("g%d" % i, "u")] = ("TGTCTAGT" if i % 2 else "CTGAATCT", "G" * 15, 1)
    out, st = resolve_hash_swaps(mols)
    assert ("x", "u") not in out and st["hash_swap_minority"] == 1
    assert not any(v[1] == "G" * 15 for v in out.values()) and st["nonunique_barcodes"] == 1


def test_low_quality():
    s, q = read()
    q1 = q[:25] + "," + q[26:]
    assert parse_read(s, q1, HASHES)[2] is None  # one low base tolerated
    q2 = q[:25] + "," + q[26:27] + "," + q[28:]
    assert parse_read(s, q2, HASHES)[2] == "low_quality"


def test_chimeric_umi_majority():
    mol = {("c", "u", H, RAW15): 9, ("c", "u", H, "T" * 3 + RAW15[3:]): 1,
           ("c", "v", H, RAW15): 3, ("c", "v", "CTGAATCT", RAW15): 3}
    out, st = collapse_umis(mol)
    assert out[("c", "u")][1] == RAW15 and ("c", "v") not in out
    assert st["chimeric_dropped"] == 1


def test_error_variant_merges():
    parent = RAW15
    err = "C" + RAW15[1:]
    mols = {("c%d" % i, "u"): (H, parent, 1) for i in range(20)}
    mols[("e", "u")] = (H, err, 1)
    m = correct_barcodes(mols)
    assert m[(H, err)] == parent and m[(H, parent)] == parent


def test_ambient_not_called():
    rows = [("empty%d" % i, "S|AAA", 1) for i in range(200)] + [("cell1", "S|AAA", 1), ("cell1", "S|BBB", 9)]
    rows += [("cell2", "S|AAA", 1)] + [("empty%d" % i, "S|BBB", 0) for i in range(0)]
    df = pd.DataFrame(rows, columns=["cb", "clone", "umis"])
    d, _ = call_presence(df, {"cell1", "cell2"}, min_umi=2)
    calls = call_cells(d, ["cell1", "cell2"]).set_index("cell")
    assert calls.loc["cell1", "top_clone"] == "S|BBB" and calls.loc["cell1", "call"] == "singlet"
    assert calls.loc["cell2", "call"] == "none"


def _fake_base(n_clones=60, n_cells=400, seed=1):
    import numpy as np
    rng = np.random.default_rng(seed)
    f = rng.dirichlet(np.ones(n_clones) * 0.5)
    rows = []
    for c in range(n_cells):
        T = int(rng.integers(3, 30))
        cnt = rng.multinomial(T, f)
        for j in np.nonzero(cnt)[0]:
            rows.append((f"b{c}", f"S|{j}", int(cnt[j]), f[j]))
    d = pd.DataFrame(rows, columns=["cb", "clone", "umis", "amb_frac"])
    d["cell_total"] = d.groupby("cb").umis.transform("sum")
    d["expected"] = d.cell_total * d.amb_frac
    return d


def test_evaluate_methods_recover_truth():
    from lentibc.evaluate import run_methods, score, simulate
    # depth_mode="quiet" is the simulator this threshold was set on (EM precision .940 / recall .917 at seed 2)
    s = simulate(_fake_base(), n_cells=600, moi=1.3, sig_mu=3.0, sig_sigma=0.8, seed=2, depth_mode="quiet")
    calls, post, par = run_methods(s)
    sc = score(s, calls)
    assert sc.loc["em", "recall"] > 0.9 and sc.loc["em", "precision"] > 0.9
    assert sc.loc["poisson", "precision"] > 0.9
    assert 0 < par["pi"] < 1 and par["lam"] > 0
    # default simulator (depth drawn from exposure-corrected totals of all cells): a different draw, so looser bounds
    s2 = simulate(_fake_base(), n_cells=600, moi=1.3, sig_mu=3.0, sig_sigma=0.8, seed=2)
    sc2 = score(s2, run_methods(s2)[0])
    assert sc2.loc["em", "f1"] > 0.85 and sc2.loc["em", "f1"] >= sc2.loc["poisson", "f1"]
    assert sc2.loc["poisson", "precision"] > 0.9


def test_bayes_fdr_call():
    import numpy as np
    from lentibc.evaluate import bayes_fdr_call
    post = np.array([0.99, 0.98, 0.6, 0.1, 0.01])
    got = bayes_fdr_call(post, 0.05)
    assert got.tolist() == [True, True, False, False, False]


def test_tiers_from_build():
    import numpy as np
    from lentibc.cli import build
    rng = np.random.default_rng(3)

    def bc():
        return "".join(rng.choice(list("ACGT"), 15))

    pool = []
    while len(pool) < 12:  # barcodes >2 apart so clustering cannot merge them
        c = bc()
        if all(sum(a != b for a, b in zip(c, p)) > 2 for p in pool):
            pool.append(c)
    strong, ambient = pool[0], pool[1:]
    mol = {}
    for e in range(400):  # empty droplets: ambient clones only
        for j in rng.choice(len(ambient), 3):
            mol[(f"e{e}-1", f"u{j}{rng.integers(1e6)}", H, ambient[j])] = 1
    cells = {f"c{i}-1" for i in range(150)}
    strong_cells = {f"c{i}-1" for i in range(30)}
    for cb in cells:
        for j in rng.choice(len(ambient), 2):
            mol[(cb, f"a{j}{rng.integers(1e6)}", H, ambient[j])] = 1
        if cb in strong_cells:
            for u in range(15):
                mol[(cb, f"s{u}", H, strong)] = 2
    df, d, cell_list, mu, ustats, cmap = build(mol, HASHES, cells, 0.5, 1e-3, 2, em_tiers=True)

    assert set(d.tier.unique()) <= {"", "high", "medium", "low"}
    assert ((d.tier == "high") == d.present).all()  # high tier is exactly the Poisson call
    assert d[d.tier == "medium"].p_signal.ge(0.8).all() and d[d.tier == "low"].p_signal.lt(0.8).all()
    assert d.p_signal.between(0, 1).all()
    hi = d[d.tier == "high"]
    assert set(hi.cb) == strong_cells and (hi.clone.str.endswith(strong)).all()  # only the strong clone, only its cells
    assert len(cell_list) == len(cells)  # every whitelist cell is a row


def test_obs_and_add_to_adata(tmp_path):
    import anndata as ad
    import numpy as np
    import scipy.sparse as sp
    from lentibc.cli import write_mtx
    from lentibc.obs import add_to_adata, make_obs

    cells = ["AAA-1", "CCC-1", "GGG-1", "TTT-1"]
    clones = ["Myc (63)|ACGTACGTACGTACG", "Fhl2 (61)|TTTTTAAAAACCCCC"]
    run = str(tmp_path)
    # AAA: Myc clone (high); CCC: Myc high + Fhl2 low; GGG: Fhl2 medium only; TTT: nothing
    m = sp.coo_matrix(np.array([[9, 0], [8, 3], [0, 4], [1, 0]]))
    write_mtx(f"{run}/clone_counts_raw", m, cells, clones)
    write_mtx(f"{run}/shRNA_counts_clean", sp.coo_matrix(np.array([[9, 0], [8, 0], [0, 0], [0, 0]])),
              cells, ["Myc (63)", "Fhl2 (61)"])
    write_mtx(f"{run}/clone_counts_clean", sp.coo_matrix(np.array([[9, 0], [8, 0], [0, 0], [0, 0]])), cells, clones)
    pd.DataFrame([("AAA-1", clones[0], 9, "high"), ("CCC-1", clones[0], 8, "high"),
                  ("CCC-1", clones[1], 3, "low"), ("GGG-1", clones[1], 4, "medium")],
                 columns=["cb", "clone", "umis", "tier"]).to_csv(f"{run}/clone_calls.csv", index=False)

    obs = make_obs(run)
    assert obs.loc["AAA-1", "lenti_call"] == "singlet" and obs.loc["AAA-1", "lenti_shRNA"] == "Myc (63)"
    assert obs.loc["AAA-1", "lenti_clone"] == "ACGTACGTACGTACG"
    assert obs.loc["CCC-1", "lenti_call"] == "singlet" and obs.loc["CCC-1", "lenti_call_incl_all"] == "multi_shRNA"
    assert obs.loc["GGG-1", "lenti_call"] == "none" and obs.loc["GGG-1", "lenti_call_incl_medium"] == "singlet"
    assert obs.loc["TTT-1", "lenti_call_incl_all"] == "none" and obs.loc["TTT-1", "lenti_umi_total"] == 1
    assert pd.isna(obs.loc["TTT-1", "lenti_shRNA"])
    # tiers: AAA is a singlet with 9 UMIs (weak), so it is not a conservative singlet; GGG has no high-tier clone
    assert obs.loc["AAA-1", "lenti_tier"] == "weak" and not obs.loc["AAA-1", "lenti_conservative_singlet"]
    assert obs.loc["GGG-1", "lenti_tier"] == "none" and not obs.loc["GGG-1", "lenti_strong_singlet"]

    # adata with shuffled order, a cell missing from the run, and no '-1' suffix on the barcodes
    a = ad.AnnData(np.zeros((5, 3)), obs=pd.DataFrame(index=["GGG", "ZZZ", "AAA", "TTT", "CCC"]))
    add_to_adata(a, run)
    from lentibc.obs import CORE
    assert list(a.obs.columns) == CORE  # default: only the few core columns
    a = ad.AnnData(np.zeros((5, 3)), obs=pd.DataFrame(index=["GGG", "ZZZ", "AAA", "TTT", "CCC"]))
    add_to_adata(a, run, columns="all")
    assert a.uns["lenti_n_matched"] == 4
    assert a.obs.loc["AAA", "lenti_shRNA"] == "Myc (63)" and a.obs.loc["CCC", "lenti_n_clones_incl_all"] == 2
    assert pd.isna(a.obs.loc["ZZZ", "lenti_call"])
    assert a.obs["lenti_conservative_singlet"].dtype == bool and not a.obs.loc["ZZZ", "lenti_conservative_singlet"]   # outside the run: False
    assert pd.isna(a.obs.loc["ZZZ", "lenti_tier"]) and a.obs.loc["AAA", "lenti_tier"] == "weak"
    assert a.obsm["lenti_shRNA_umi"].loc["CCC", "Myc (63)"] == 8 and a.obsm["lenti_shRNA_umi"].loc["ZZZ"].sum() == 0
    assert a.obsm["lenti_clone_umi"].shape == (5, 2)


def test_molecule_cache_roundtrip(tmp_path):
    from collections import Counter
    from lentibc.cache import load_molecules, save_molecules
    mols = {("AAAC-1", "ACGTACGTACGT"): ("TGTCTAGT", RAW15, 7), ("CCCG-1", "TTTTAAAACCCC"): ("CTGAATCT", RAW15, 1)}
    path = str(tmp_path / "m.pkl.gz")
    save_molecules(path, mols, Counter(total=10, passed=9), {"molecules": 2, "chimeric_dropped": 0})
    got, fate, ustats, params = load_molecules(path)
    assert params is None and got == mols and fate == {"total": 10, "passed": 9} and ustats["molecules"] == 2


def test_cache_params_check():
    import warnings
    from lentibc.provenance import check_cache_params, parse_params
    now = parse_params(20, 0.5, "abc", None)
    check_cache_params(dict(now), now)  # matches: fine
    for k, v in (("minq", 25), ("min_frac", 0.7), ("hashes_md5", "zzz")):
        try:
            check_cache_params({**now, k: v}, now)
            raise AssertionError(f"mismatch in {k} not caught")
        except ValueError as e:
            assert k in str(e)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        check_cache_params(None, now)  # old cache without settings: warn, do not fail
        check_cache_params({**now, "limit": 1000}, now)
    assert len(w) == 2


def test_cell_list_checks():
    import warnings
    from lentibc.provenance import check_whitelist
    seen = {f"B{i}-1" for i in range(1000)}
    stats, msgs = check_whitelist({f"B{i}-1" for i in range(30)}, seen)  # normal: few cells among many droplets
    assert stats["n_empty_barcodes_for_ambient"] == 970 and msgs == []
    for bad, why in (({f"B{i}-1" for i in range(960)}, "RAW"), ({"X1-1"}, "none of the"), (set(), "empty")):
        try:
            check_whitelist(bad, seen)
            raise AssertionError("not caught: " + why)
        except ValueError as e:
            assert why in str(e)
    check_whitelist({f"B{i}-1" for i in range(960)}, seen, force=True)  # --force overrides
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        _, msgs = check_whitelist({f"B{i}-1" for i in range(600)}, seen)
    assert msgs and w


def test_run_info(tmp_path):
    import json
    from collections import Counter
    from lentibc.provenance import write_run_info
    wl = tmp_path / "wl.txt"
    wl.write_text("A-1\n")
    info = write_run_info(str(tmp_path / "run_info.json"), {"bam": None, "minq": 20}, _hash_file(), str(wl),
                          {"n_cell_list": 1}, {"path": None, "reused": False}, Counter(total=5), {"molecules": 2}, {"singlet": 1})
    got = json.load(open(tmp_path / "run_info.json"))
    assert got["lentibc_version"] and len(got["code_fingerprint"]) == 32 and got["cell_list"]["n_cell_list"] == 1
    assert got["calls_high_confidence"] == {"singlet": 1} and "pandas" in got["environment"] and info["args"]["minq"] == 20


def test_bh_universe_size():
    import numpy as np
    from lentibc.background import bh
    p = np.array([1e-8, 1e-5, 1e-4, 3e-4, 0.2, 0.9])
    q1, qm = bh(p), bh(p, m=60)
    assert np.allclose(q1, bh(p, m=len(p)))
    assert (qm >= q1).all() and (qm > q1).any()  # zeros not in p only enlarge the hypothesis count
    assert ((qm < 1e-3).sum() <= (q1 < 1e-3).sum())


def test_poisson_exposure_excl_called():
    import numpy as np
    from lentibc.background import poisson_test
    # one deep cell: real clone X (3000 UMIs) inflates the cell total; Y is a real 2nd clone, Z and W are pure ambient
    d = pd.DataFrame({"cb": "A", "clone": ["X", "Y", "Z", "W"], "umis": [3000, 25, 50, 20],
                      "amb_frac": [0.01, 0.05, 0.5, 0.2]})
    d["cell_total"] = d.umis.sum()
    tot = poisson_test(d, exposure="total")
    exc = poisson_test(d, exposure="excl_called")
    assert list(tot.clone[tot.present]) == ["X"]            # Y is masked by the inflated exposure
    assert list(exc.clone[exc.present]) == ["X", "Y"]       # regained, and pure ambient is still not called
    assert exc.exposure.iloc[0] == d.umis.sum() - 3000 - 25  # exposure excludes the called clones' UMIs


def test_simulate_depth_modes_and_overdispersion():
    from lentibc.evaluate import simulate
    base = _fake_base()
    a = simulate(base, n_cells=300, seed=1, nb_phi=0.0)
    b = simulate(base, n_cells=300, seed=1, nb_phi=2.0)
    assert a.truth.any() and b.truth.any() and {"cb", "clone", "umis", "expected"} <= set(a.columns)
    var_mean = lambda s: (lambda x: x.var() / x.mean())(s[~s.truth].umis)
    assert var_mean(b) > var_mean(a)  # gamma-Poisson background is overdispersed relative to the multinomial one
    simulate(base, n_cells=50, seed=1, depth_mode="quiet")  # old behaviour still available


def _null_table(n, K, phi, depth_mean, seed):
    import numpy as np
    rng = np.random.default_rng(seed)
    f = rng.dirichlet(np.ones(K) * 0.7)
    rows = []
    for i in range(n):
        T = max(int(rng.poisson(depth_mean)), 1)
        lam = T * f * (rng.gamma(1 / phi, phi, size=K) if phi > 0 else 1.0)
        counts = rng.poisson(lam)
        for j in np.nonzero(counts)[0]:
            rows.append((f"e{i}", f"S|{j}", int(counts[j])))
    return pd.DataFrame(rows, columns=["cb", "clone", "umis"])


def test_null_audit_detects_calibration_and_overdispersion():
    from lentibc.audit import null_audit
    good = null_audit(_null_table(6000, 30, 0.0, 3.0, 1), set(), seed=0)[0].loc["held-out empties (all)"]
    bad = null_audit(_null_table(6000, 30, 2.0, 3.0, 1), set(), seed=0)[0].loc["held-out empties (all)"]
    assert good["ratio_0.01"] <= 1.3 and good["ratio_0.001"] <= 2.0       # Poisson null: calibrated (discrete => <= 1)
    assert 0.8 < good["dispersion_index"] < 1.3 and abs(good["mean_observed_over_expected"] - 1) < 0.1
    assert bad["ratio_0.001"] > 3 * max(good["ratio_0.001"], 0.2)          # gamma-Poisson background: inflated tail
    # the Pearson index is a weak diagnostic at depth ~3 (1.15 vs 0.91 here); the tail ratio above is the sensitive one
    assert bad["dispersion_index"] > 1.1 * good["dispersion_index"]


def test_negative_binomial_null_and_phi_estimate():
    import numpy as np
    import scipy.sparse as sp
    from lentibc.audit import estimate_phi
    from lentibc.background import _tail, call_presence
    k, e = np.array([5, 20]), np.array([1.0, 3.0])
    assert np.allclose(_tail(k, e, 0.0), _tail(k, e, 1e-9), rtol=1e-4)        # phi -> 0 is Poisson
    assert (_tail(k, e, 0.5) > _tail(k, e, 0.0)).all()                         # heavier tail, so less significant
    rng = np.random.default_rng(0)
    f = rng.dirichlet(np.ones(20))
    depth = rng.poisson(40, size=3000) + 1
    for phi in (0.0, 1.0):
        lam = depth[:, None] * f[None, :] * (rng.gamma(1 / phi, phi, size=(3000, 20)) if phi else 1.0)
        got = estimate_phi(sp.csr_matrix(rng.poisson(lam)), f)
        assert abs(got - phi) < 0.25
    # ambient_max_depth drops deep "empties" from the ambient profile
    rows = [(f"e{i}", "S|A", 1) for i in range(50)] + [("deep", "S|B", 40)] + [("c1", "S|A", 3), ("c1", "S|B", 3)]
    df = pd.DataFrame(rows, columns=["cb", "clone", "umis"])
    full, _ = call_presence(df, {"c1"}, min_umi=2)
    capped, _ = call_presence(df, {"c1"}, min_umi=2, ambient_max_depth=5)
    fb = lambda d: float(d.amb_frac[d.clone == "S|B"].iloc[0])
    assert fb(capped) < fb(full) / 5


def test_thinning_and_expected_retention():
    import numpy as np
    from lentibc.robustness import expected_retention, thin_molecules
    mols = {(f"c{i}", f"u{i}"): ("H", "B", 1) for i in range(20000)}
    a, b = thin_molecules(mols, 0.75, 0), thin_molecules(mols, 0.75, 0)
    assert a == b and abs(len(a) / len(mols) - 0.75) < 0.02 and thin_molecules(mols, 0.75, 1) != a
    assert np.isclose(expected_retention(2, 0.5, 2), 0.25) and np.isclose(expected_retention(3, 1.0, 2), 1.0)
    assert expected_retention(1, 0.9, 2) == 0 and expected_retention(100, 0.5, 2) > 0.999


def test_empty_droplet_calls_finds_clone_dominated_droplets():
    from lentibc.audit import empty_droplet_calls
    base = _null_table(3000, 20, 0.0, 2.0, 5)
    base = base[base.umis < 6]                                   # no accidental strong calls in the Poisson-null empties
    extra = pd.DataFrame({"cb": "debris1", "clone": "S|3", "umis": 60}, index=[0])   # one clone-dominated "empty"
    cells = {"cellX"}
    calls, summ = empty_droplet_calls(pd.concat([base, extra], ignore_index=True), cells)
    assert "debris1" in set(calls.barcode) and summ["droplets_with_a_call"] <= 5
    assert calls[calls.barcode == "debris1"].clone_share_of_droplet.iloc[0] > 0.9


def test_em_multistart_is_deterministic_and_reported():
    import warnings
    from lentibc.evaluate import em_call, em_report, poisson_call, simulate
    s = simulate(_fake_base(), n_cells=300, seed=3, depth_mode="quiet")
    ep1, _, par1 = em_call(s, init_present=poisson_call(s))
    pc = poisson_call(s).copy()
    pc[: len(pc) // 50] ^= True                      # a perturbed start must not change the result
    ep2, _, par2 = em_call(s, init_present=pc)
    assert np.array_equal(ep1, ep2) and abs(par1["loglik"] - par2["loglik"]) < 1.0
    assert par1["loglik"] >= max(x["loglik"] for x in par1["starts"]) - 0.1    # the best start was kept (record is rounded to 0.1)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        info = em_report(par1)
    assert {"starts", "n_starts_at_best", "distinct_optima", "median_signal_UMIs"} <= set(info) and len(info["starts"]) >= 2


def test_expression_qc_and_depth_matching(tmp_path):
    import h5py
    import numpy as np
    from lentibc.expression import barcode_expression_qc, matched_uncalled, summarize_groups
    # 4 barcodes x 5 features (CSC by barcode); features 3,4 are mitochondrial / antibody capture
    bcs = ["A-1", "B-1", "C-1", "D-1"]
    cols = {0: [(0, 10), (1, 5), (3, 5)], 1: [(0, 1)], 2: [], 3: [(2, 100), (4, 7)]}
    indptr, indices, data = [0], [], []
    for j in range(4):
        for g, v in cols[j]:
            indices.append(g); data.append(v)
        indptr.append(len(indices))
    p = str(tmp_path / "raw.h5")
    with h5py.File(p, "w") as f:
        m = f.create_group("matrix")
        m["barcodes"] = np.array([b.encode() for b in bcs])
        m["indptr"], m["indices"], m["data"] = np.array(indptr), np.array(indices), np.array(data)
        m["shape"] = np.array([5, 4])
        ft = m.create_group("features")
        ft["feature_type"] = np.array([b"Gene Expression"] * 4 + [b"Antibody Capture"])
        ft["name"] = np.array([b"Actb", b"Gapdh", b"Myc", b"mt-Co1", b"HTO1"])
    qc = barcode_expression_qc(p)
    assert qc.loc["A-1", "n_counts"] == 20 and qc.loc["A-1", "n_mito"] == 5 and qc.loc["A-1", "pct_mito"] == 25
    assert qc.loc["D-1", "n_counts"] == 100 and qc.loc["D-1", "n_genes"] == 1  # antibody capture feature excluded
    assert qc.loc["C-1", "n_counts"] == 0 and np.isnan(qc.loc["C-1", "pct_mito"])
    depth = pd.Series({f"x{i}": d for i, d in enumerate([1] * 50 + [5] * 20 + [60] * 5)})
    called = pd.Series([1, 1, 5, 60, 60])
    chosen, short = matched_uncalled(called, depth, seed=0)
    assert len(chosen) == 5 and not short and sorted(depth[chosen].tolist()) == [1, 1, 5, 60, 60]
    s = summarize_groups(qc, {"g": ["A-1", "ZZ-1"]}, cell_floor=10)   # ZZ-1 absent from the matrix counts as 0
    assert s.loc["g", "in_raw_matrix_%"] == 50.0 and s.loc["g", "%_zero_UMIs"] == 50.0


def test_hairpin_group_names():
    from lentibc.knockdown import hairpin_group
    assert hairpin_group("Fosl2 (60)") == "Fosl2" and hairpin_group("Relb (73) ") == "Relb"
    assert hairpin_group("1660-Fosl2.752") == "Fosl2" and hairpin_group("1999-Cldn4-951") == "Cldn4"
    assert hairpin_group("shRenilla-1") == "control" and hairpin_group("patch4.4-2") == "control" and hairpin_group("shPatch") == "control"
    assert hairpin_group("negative") is np.nan or np.isnan(hairpin_group("negative")) and np.isnan(hairpin_group(None))


def test_knockdown_detects_planted_effect_and_not_null():
    from lentibc.knockdown import combine_targets, knockdown_table
    rng = np.random.default_rng(1)
    n = 900
    mouse = rng.choice(["m1", "m2", "m3"], n)
    obs = pd.DataFrame({"Classification": mouse, "total_counts": rng.integers(2000, 20000, n),
                        "pct_counts_mt": rng.uniform(0, 9, n)}, index=[f"c{i}" for i in range(n)])
    label = pd.Series(rng.choice(["control", "T1", "T2"], n, p=[0.4, 0.3, 0.3]), index=obs.index)
    base = 1.5 + 0.3 * (mouse == "m2") + 0.0001 * obs.total_counts.values
    t1 = np.clip(base + rng.normal(0, 0.5, n) - 0.8 * (label == "T1").values, 0, None)   # planted knockdown of T1
    t2 = np.clip(base + rng.normal(0, 0.5, n), 0, None)                                   # no effect
    X = np.column_stack([t1, t2])
    res = knockdown_table(X, obs, label, ["T1", "T2", "T9"], ["T1", "T2"], "synthetic", n_perm=200)
    assert list(res.target) == ["T1", "T2"]                                               # T9 is not a gene: skipped
    r1, r2 = res.set_index("target").loc["T1"], res.set_index("target").loc["T2"]
    assert r1.beta_log1p < -0.6 and r1.p < 1e-6 and r1.perm_p < 0.02 and r1.ci_high < 0
    assert abs(r2.beta_log1p) < 0.15 and r2.p > 0.01
    pooled = combine_targets(res)
    assert pooled["targets_tested"] == 2 and pooled["targets_with_negative_effect"] >= 1


def test_assignment_sets_partitions():
    from lentibc.knockdown import assignment_sets
    idx = pd.Index(["a", "b", "c", "d", "e", "f"])
    obs = pd.DataFrame({"cLibrary": ["1660-Fosl2.752", "1660-Fosl2.752", "shRenilla", "negative", "1661-Fhl2.467", "negative"]}, index=idx)
    core = pd.DataFrame({"lenti_shRNA": ["Fosl2 (60)", "Myc (63)", "shRenilla-1", None, None, None],
                         "lenti_call": ["singlet", "singlet", "singlet", "none", "none", "none"],
                         "lenti_top_umi": [150, 20, 60, 0, 0, 0]}, index=idx)
    tiers = pd.DataFrame({"cb": ["f"], "clone": ["Nfkb1 (2118)|ACGTACGTACGTACG"], "tier": ["medium"]})
    amb = pd.Series({"d": "Itga2 (1811)", "e": "Fhl2 (61)"})
    s = assignment_sets(obs, core, tiers, "cLibrary", amb)
    assert s["Poisson singlets (all)"].dropna().to_dict() == {"a": "Fosl2", "b": "Myc", "c": "control"}
    assert s["Poisson singlets, top clone >133 (above any non-cell droplet)"].dropna().to_dict() == {"a": "Fosl2"}
    assert s["Poisson singlets, top clone <=30 UMIs"].dropna().to_dict() == {"b": "Myc"}
    assert s["agreement: Poisson singlet AND your assignment"].dropna().to_dict() == {"a": "Fosl2", "c": "control"}  # c: both say control
    assert s["Poisson singlet only (your assignment disagrees or negative)"].dropna().to_dict() == {"b": "Myc"}
    assert s["your assignment only (no Poisson singlet)"].dropna().to_dict() == {"e": "Fhl2"}
    assert s["EM-only extras (no Poisson call; medium/low tier)"].dropna().to_dict() == {"f": "Nfkb1"}
    assert set(s["NEGATIVE CONTROL: no call, labelled by its unique top ambient clone"].dropna().index) == {"d", "e"}
    assert s["Poisson singlets, top clone 10-30"].dropna().to_dict() == {"b": "Myc"}    # the weakest bin is split further


def test_confinement_real_vs_ambient_clones():
    from lentibc.confinement import confinement
    rng = np.random.default_rng(0)
    cells = [f"c{i}" for i in range(900)]
    mouse = pd.Series(np.repeat(["A", "B", "C"], 300), index=cells)
    real = [(c, f"R{k}") for k in range(60) for c in rng.choice(cells[(k % 3) * 300:(k % 3) * 300 + 300], 5, replace=False)]   # each in ONE mouse
    ambient = [(c, f"X{k}") for k in range(60) for c in rng.choice(cells, 5, replace=False)]                                   # scattered
    r = confinement(pd.DataFrame(real, columns=["cb", "clone"]), mouse, n_perm=300)
    a = confinement(pd.DataFrame(ambient, columns=["cb", "clone"]), mouse, n_perm=300)
    assert r["clones_tested(>=2 cells)"] == 60 and r["confined_%"] == 100.0 and r["null_mean_%"] < 5 and r["perm_p"] < 0.01
    assert r["enrichment"] > 15 and r["pairs_in_multi_mouse_clones_%"] == 0
    assert abs(a["confined_%"] - a["null_mean_%"]) < 8 and a["perm_p"] > 0.01 and a["enrichment"] < 3
    assert np.isnan(confinement(pd.DataFrame({"cb": ["c1"], "clone": ["S1"]}), mouse)["confined_%"])   # singletons are not testable


def test_knockdown_pooling_with_no_testable_target():
    from lentibc.knockdown import combine_targets, knockdown_table
    obs = pd.DataFrame({"Classification": ["m1"] * 6, "total_counts": [1000] * 6, "pct_counts_mt": [1.0] * 6}, index=list("abcdef"))
    label = pd.Series(["control", "control", "T1", "T1", np.nan, np.nan], index=obs.index)
    tab = knockdown_table(np.ones((6, 1)), obs, label, ["T1"], ["T1"], "tiny", min_cells=8)   # too few cells everywhere
    assert combine_targets(tab) == {"targets_tested": 0} and combine_targets(pd.DataFrame()) == {"targets_tested": 0}


def test_clean_controls_and_frontier():
    from lentibc.knockdown import clean_control_mask, frontier_table, with_clean_controls
    idx = pd.Index(list("abcdef"))
    L = pd.Series(["control", "control", "control", "T1", "T1", np.nan], index=idx)
    umi = pd.Series([500, 50, 400, 300, 20, 0], index=idx)
    prior = pd.Series(["control", "control", np.nan, "T1", np.nan, np.nan], index=idx)
    clean = clean_control_mask(L, umi, prior)
    assert clean.tolist() == [True, False, False, False, False, False]          # c lacks the earlier call, b is weak
    assert clean_control_mask(L, umi).tolist() == [True, False, True, False, False, False]
    out = with_clean_controls(L, clean)
    assert out.tolist()[:3] == ["control", np.nan, np.nan] or (out["a"] == "control" and pd.isna(out["b"]) and pd.isna(out["c"]))
    assert out["d"] == "T1"
    rng = np.random.default_rng(3)
    n = 400
    obs = pd.DataFrame({"Classification": rng.choice(["m1", "m2"], n), "total_counts": rng.integers(2000, 9000, n),
                        "pct_counts_mt": rng.uniform(0, 8, n)}, index=[f"c{i}" for i in range(n)])
    Lg = pd.Series(rng.choice(["control", "T1"], n, p=[0.4, 0.6]), index=obs.index)
    ug = pd.Series(rng.integers(5, 600, n), index=obs.index)
    # knockdown only in strong T1 cells (> 133 UMIs): effect must grow with the UMI threshold along the frontier
    expr = (1.5 + rng.normal(0, 0.4, n) - 0.9 * ((Lg == "T1") & (ug > 133)).values)[:, None]
    clean_g = clean_control_mask(Lg, ug)
    fr = frontier_table(Lg, ug, {"earlier": Lg.where(ug > 133)}, clean_g, expr, obs, ["T1"], ["T1"], thresholds=(2, 150))
    b = fr.set_index("method").pooled_beta
    assert b["Poisson singlets, top clone >= 150 UMIs"] < b["Poisson singlets, top clone >= 2 UMIs"] < 0
    assert set(fr.kind) == {"lentibc", "earlier"}


def test_default_run_has_no_em_tiers(tmp_path):
    import numpy as np
    import scipy.sparse as sp
    from lentibc.cli import build, write_mtx
    from lentibc.obs import make_obs
    rng = np.random.default_rng(3)
    pool = ["ACGTACGTACGTACG", "TTTTAAAACCCCGGG", "GGGGCCCCAAAATTT", "CATGCATGCATGCAT"]
    mol = {}
    for e in range(200):
        mol[(f"e{e}-1", f"u{e}", H, pool[1 + int(rng.integers(3))])] = 1
    cells = {f"c{i}-1" for i in range(40)}
    for i in range(40):
        for u in range(12 if i < 15 else 1):
            mol[(f"c{i}-1", f"s{u}", H, pool[0] if i < 15 else pool[1])] = 2
    df, d, cell_list, mu, ustats, cmap = build(mol, HASHES, cells, 0.5, 1e-3, 2)          # em_tiers defaults to False
    assert set(d.tier.unique()) <= {"", "high"} and "p_signal" not in d.columns and "em_mixture" not in d.attrs
    assert d[d.tier == "high"].cb.nunique() == 15 and ((d.tier == "high") == d.present).all()
    # an obs table for a high-tier-only run has no _incl_ columns
    run = str(tmp_path)
    write_mtx(f"{run}/clone_counts_raw", sp.coo_matrix(np.array([[9, 0], [0, 1]])), ["AAA-1", "CCC-1"], ["Myc (63)|ACGTACGTACGTACG", "Fhl2 (61)|TTTTTAAAAACCCCC"])
    pd.DataFrame([("AAA-1", "Myc (63)|ACGTACGTACGTACG", 9, "high")], columns=["cb", "clone", "umis", "tier"]).to_csv(f"{run}/clone_calls.csv", index=False)
    obs = make_obs(run)
    assert not any("_incl_" in c for c in obs.columns) and obs.loc["AAA-1", "lenti_call"] == "singlet"


def test_confinement_by_size_and_nonconfined_listing():
    from lentibc.confinement import confinement_by_size, nonconfined_clones
    rng = np.random.default_rng(1)
    cells = [f"c{i}" for i in range(1200)]
    mouse = pd.Series(np.repeat(["A", "B", "C", "D"], 300), index=cells)
    rows = []
    for k, size in enumerate([2] * 40 + [3] * 30 + [5] * 30 + [8] * 20):
        m = k % 4
        rows += [(c, f"R{k}|ACGTACGTACGTACG") for c in rng.choice(cells[m * 300:(m + 1) * 300], size, replace=False)]      # confined
    real = pd.DataFrame(rows, columns=["cb", "clone"])
    amb = pd.DataFrame([(c, f"X{k}|TTGCATTGCATTGCA") for k, size in enumerate([2] * 40 + [3] * 30 + [5] * 30 + [8] * 20)
                        for c in rng.choice(cells, size, replace=False)], columns=["cb", "clone"])
    r = confinement_by_size(real, mouse, n_perm=300)
    a = confinement_by_size(amb, mouse, n_perm=300)
    assert list(r.index) == ["2", "3", "4-5", ">=6"] or "2" in r.index
    assert (r["confined_%"] == 100.0).all() and (r["perm_p"] < 0.01).all() and (r["pairs_in_dominant_mouse_%"] == 100.0).all()
    assert r.loc["2", "null_mean_%"] > 15 and r.loc[">=6", "null_mean_%"] < 5       # the null depends on clone size and mouse sizes
    assert (a["enrichment"] < 3).all() and (a["pairs_in_dominant_mouse_%"] < 100).all()
    assert (a["confined_%"] - a["null_mean_%"]).abs().max() < 25
    low = pd.DataFrame([("c1", "Z1|GGGGGGGGGAGGGGG"), ("c500", "Z1|GGGGGGGGGAGGGGG")], columns=["cb", "clone"])   # one clone seen in 2 mice
    nc = nonconfined_clones(low, mouse)
    assert len(nc) == 1 and bool(nc.iloc[0].low_complexity) and nc.iloc[0].mice == 2


def test_clustered_standard_errors_account_for_shared_clones():
    from lentibc.knockdown import ols_effect
    rng = np.random.default_rng(2)
    g, per = 60, 8                                           # 60 clones of 8 cells; the hairpin is assigned per clone
    cl = np.repeat(np.arange(g), per)
    treat = np.repeat((np.arange(g) % 2).astype(float), per)
    y = np.repeat(rng.normal(0, 1.0, g), per) + rng.normal(0, 0.3, g * per)      # strong within-clone correlation, no true effect
    b, se_hc, p_hc, *_ = ols_effect(y, treat, np.zeros((len(y), 0)))
    b2, se_cl, p_cl, lo, hi = ols_effect(y, treat, np.zeros((len(y), 0)), cl)
    assert b == b2 and se_cl > 2 * se_hc                      # cells of one clone are not independent: HC3 is far too optimistic
    y2 = rng.normal(0, 1, g * per)                           # independent cells: both SEs agree
    _, s1, *_ = ols_effect(y2, treat, np.zeros((len(y2), 0)))
    _, s2, *_ = ols_effect(y2, treat, np.zeros((len(y2), 0)), np.arange(g * per))
    assert abs(s1 - s2) / s1 < 0.15


def test_spikein_calls_large_bursts_and_not_small_ones():
    from lentibc.burst import spikein
    rows = []
    for i in range(40):                                   # 40 cells, 100 UMIs of clone A (f = 0.99) each
        rows.append((f"c{i}", "S|A", 100, 100, 0.99))
    rows.append(("zz", "S|Z", 1, 1, 0.01))                # makes clone Z known (ambient fraction 1%) in a different cell
    d = pd.DataFrame(rows, columns=["cb", "clone", "umis", "cell_total", "amb_frac"])
    big, _ = spikein(d, pd.DataFrame({"clone": ["S|Z"], "umis": [60]}), universe=41 * 2, eps_grid=(0.25,), n_rep=3)
    small, _ = spikein(d, pd.DataFrame({"clone": ["S|Z"], "umis": [2]}), universe=41 * 2, eps_grid=(0.25,), n_rep=3)
    assert big.bursts_called_mean.iloc[0] == big.bursts_added.iloc[0] > 0                   # expected ~1 UMI, 60 added: called
    assert small.bursts_called_mean.iloc[0] == 0 and small.bursts_added.iloc[0] > 0          # 2 UMIs at expected ~1 is ordinary noise


def test_burst_mixture_tail():
    from lentibc.background import _tail
    k, e = np.array([5, 10, 40]), np.array([1.0, 1.0, 1.0])
    sizes = np.array([3, 8, 10, 12, 30])                                                    # the largest burst is 30 UMIs
    assert np.allclose(_tail(k, e, 0.0, (0.0, sizes)), _tail(k, e, 0.0))                  # eps = 0 is the Poisson tail
    mix = _tail(k, e, 0.0, (0.02, sizes))
    assert mix[0] > _tail(k, e, 0.0)[0] and mix[1] > _tail(k, e, 0.0)[1]                     # a burst floor makes small counts less significant
    assert np.isclose(mix[2], 0.98 * _tail(k, e, 0.0)[2])                                    # above the largest burst only the Poisson part remains


def test_assign_tiers_boundaries_and_flags():
    from lentibc.tiers import assign_tiers
    calls = pd.DataFrame({"cell": list("abcdefg"),
                          "call": ["singlet"] * 5 + ["multi_shRNA", "none"],
                          "top_umi": [30, 31, 133, 134, 2, 500, 0]})
    t = assign_tiers(calls).set_index("cell")
    assert list(t.tier.astype(str)) == ["weak", "moderate", "moderate", "strong", "weak", "strong", "none"]
    assert list(t.conservative_singlet) == [False, True, True, True, False, False, False]   # multi and none are never conservative singlets
    assert list(t.strong_singlet) == [False, False, False, True, False, False, False]


def test_estimate_false_cross_mouse():
    from lentibc.tiers import assign_tiers, estimate_false
    rows, mouse = [], {}
    for prefix, clone, n, umis, m in [("a", "A|x", 5, 200, "m1"), ("am", "A|x", 10, 50, "m1"),
                                      ("b", "B|y", 5, 200, "m1"), ("bw", "B|y", 10, 5, "m2")]:
        for i in range(n):
            cb = f"{prefix}{i}"
            rows.append((cb, clone, umis, "high"))
            mouse[cb] = m
    cc = pd.DataFrame(rows, columns=["cb", "clone", "umis", "tier"])
    calls = assign_tiers(pd.DataFrame({"cell": cc.cb, "call": "singlet", "top_umi": cc.umis}))
    est = estimate_false(calls, cc, pd.Series(mouse)).set_index("tier")
    assert est.loc["moderate", "est_false_rate"] == 0.0     # moderate calls sit in the clone's home mouse
    assert est.loc["weak", "est_false_rate"] == 1.0         # weak calls all land in the other mouse
    assert est.loc["strong", "est_false_rate"] == 0.0       # strong cells of a clone agree on one mouse
    assert est.loc["strong", "cells"] == 10 and est.loc["weak", "cells"] == 10


def test_multiplets_helpers_and_lineage_scan():
    from lentibc.multiplets import hamming, lambda_table, lineage_scan, poisson_binomial_sf, sensitivity
    assert abs(poisson_binomial_sf([0.5, 0.5], 2) - 0.25) < 1e-12 and poisson_binomial_sf([0.3], 0) == 1.0
    assert hamming("AAA", "ABA") == 1 and hamming("AAA", "AAA") == 0
    assert abs(float(lambda_table((0.036,)).expected_multi_pct[0]) - 1.8) < 0.05      # lambda 0.036 -> about 1.8% multiplets
    rng = np.random.default_rng(0)
    clones = [f"c{i}" for i in range(40)]
    amb = pd.Series(np.full(40, 0.001), index=clones)
    cells = [f"s{i}" for i in range(12)]
    rows = [(cb, "c0", 50) for cb in cells] + [(cb, "c1", 2) for cb in cells]              # lineage clone c0; inherited second clone c1
    for i in range(60):                                                                    # unrelated cells with ambient-level counts
        rows += [(f"b{i}", f"c{j}", 1) for j in rng.choice(np.arange(2, 40), 3, replace=False)]
    raw = pd.DataFrame(rows, columns=["cb", "clone", "umis"])
    scan, n_tests = lineage_scan(raw, amb, {"c0": cells}, min_cells=3)
    assert n_tests == 39
    hit = scan[scan.q < 0.01]
    assert list(hit.clone) == ["c1"] and int(hit.k.iloc[0]) == 12                          # only the inherited clone is flagged
    # a deeper cell makes a planted clone harder to call; a larger one easier
    p_cut = 3e-7
    big = sensitivity([100] * 50, np.full(40, 0.001), np.ones(40), [40], p_cut, n_rep=20)
    small = sensitivity([100] * 50, np.full(40, 0.001), np.ones(40), [2], p_cut, n_rep=20)
    assert big.detected.mean() > 0.95 and small.detected.mean() < 0.05


def test_multiplets_pooled_umi_scan_and_min_detectable():
    from lentibc.multiplets import lineage_scan_umi, min_detectable_umi
    rng = np.random.default_rng(1)
    clones = [f"c{i}" for i in range(40)]
    amb = pd.Series(np.full(40, 0.001), index=clones)
    cells = [f"s{i}" for i in range(12)]
    rows = [(cb, "c0", 50) for cb in cells] + [(cb, "c1", 2) for cb in cells]
    for i in range(60):
        rows += [(f"b{i}", f"c{j}", 1) for j in rng.choice(np.arange(2, 40), 3, replace=False)]
    raw = pd.DataFrame(rows, columns=["cb", "clone", "umis"])
    hits, n_tests = lineage_scan_umi(raw, amb, {"c0": cells}, min_cells=3)
    assert n_tests == 39 and list(hits[hits.q < 0.01].clone) == ["c1"]
    # a single burst in one sister must not create a lineage hit (the top sister is trimmed)
    burst = raw.copy()
    burst.loc[(burst.cb == "s0") & (burst.clone == "c1"), "umis"] = 40
    burst = burst[~((burst.clone == "c1") & (burst.cb != "s0"))]
    hits2, _ = lineage_scan_umi(burst, amb, {"c0": cells}, min_cells=3)
    assert len(hits2) == 0 or hits2.q.min() > 0.05
    # a common ambient clone or a deeper cell needs more UMIs to be called
    k = min_detectable_umi([100, 100, 1000], [1e-4, 1e-2, 1e-2], 3e-7)
    assert k[0] < k[1] < k[2]
