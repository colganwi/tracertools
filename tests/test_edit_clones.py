from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from tracertools import edit_clones as ec
from tracertools import edit_clones_sim as sim

KP_TDATA = Path("/lab/solexa_weissman/fame/261118_tumor_trace/results/KP-tumor/KP-tumor_stump.h5td")
KP_CALLS = Path("/lab/solexa_weissman/fame/261118_tumor_trace/results/KP-tumor/KP-tumor_clones.csv")


def synthetic_calibration(n_int=32, sites=("RNF2", "HEK3", "EMX1"), seed=0):
    """A PETS-like recorder: 32 integrations x 3 sites, 8 biased insertion states plus '!'."""
    rng = np.random.default_rng(seed)
    columns = [f"intID{i}-{s}" for i in range(n_int) for s in sites]
    S = len(columns)
    states = [str(i) for i in range(1, 9)] + ["!"]
    K = len(states) + 1
    state_probs = np.zeros((S, K))
    state_probs[:, 1:] = rng.dirichlet(np.full(K - 1, 0.7), size=S)
    edit_frac = rng.uniform(0.2, 0.95, S)
    marginal = np.column_stack([1 - edit_frac, edit_frac[:, None] * state_probs[:, 1:]])
    return {
        "columns": columns,
        "states": states,
        "missing_state": "-",
        "unedited_state": "*",
        "int_idx": np.repeat(np.arange(n_int), len(sites)),
        "detection": rng.uniform(0.6, 0.95, n_int),
        "site_missing": rng.uniform(0.0, 0.1, S),
        "edit_frac": edit_frac,
        "state_probs": state_probs,
        "marginal": marginal,
    }


@pytest.fixture(scope="module")
def small_sim():
    cal = synthetic_calibration()
    return sim.simulate(cal, n_cells=1000, n_tumors=100, g0=2, eps=0.01, doublet_rate=0.02, seed=0)


# ------------------------------------------------------------------------------------------------
# Unit tests
# ------------------------------------------------------------------------------------------------


def test_encode_roundtrip():
    chars = pd.DataFrame({"a": ["*", "1", "-", "10"], "b": ["2", "!", "*", np.nan], "c": ["x", "*", "1", "2"]})
    A, states = ec.encode_characters(chars)
    assert states == ["1", "2", "10", "!", "x"]
    assert A.dtype == np.int8
    assert A[0, 0] == 0 and A[2, 0] == -1 and A[3, 1] == -1
    back = ec.decode_characters(A, states)
    expected = chars.fillna("-").to_numpy()
    assert (back == expected).all()
    # a fixed alphabet rejects unknown states
    with pytest.raises(ValueError):
        ec.encode_characters(chars, states=["1", "2"])
    # custom symbols
    A2, states2 = ec.encode_characters(
        chars.fillna("-").replace({"-": "N", "*": "0"}), missing_state="N", unedited_state="0"
    )
    assert states2 == states and (A2 == A).all()


def test_llr_leave_one_out_symmetry():
    rng = np.random.default_rng(1)
    n, S = 40, 30
    A = rng.integers(0, 4, size=(n, S)).astype(np.int8)
    A[:10, :12] = 2  # unit 0 shares state 2 at 12 characters
    A[10:20, 12:24] = 3  # unit 1 shares state 3 at 12 characters
    A[rng.random((n, S)) < 0.05] = -1
    labels = np.full(n, -1, np.int64)
    labels[:10] = 0
    labels[10:20] = 1
    P = ec.state_freqs(A, 4)
    sig = ec.signatures(A, labels, 2, 4)
    L = ec._llr_matrix(A, labels, sig.state, sig.count, sig.nobs, P, 0.5, 0.5, 0.95)
    # LOO: a member's score equals the score of an identical non-member against the signature without it
    for i in [0, 5, 13]:
        k = labels[i]
        rest = labels.copy()
        rest[i] = -1
        st = sig.state
        cnt = np.stack([((A[rest == u] == st[u]) & (st[u] > 0)).sum(0) for u in range(2)]).astype(np.int32)
        nobs = np.stack([(A[rest == u] >= 0).sum(0) for u in range(2)]).astype(np.int32)
        Lr = ec._llr_matrix(A[[i]], np.array([-1]), st, cnt, nobs, P, 0.5, 0.5, 0.95)
        assert np.isclose(L[i, k], Lr[0, k])
    # identical cells in the same unit get identical scores
    A[1] = A[0]
    sig = ec.signatures(A, labels, 2, 4)
    L = ec._llr_matrix(A, labels, sig.state, sig.count, sig.nobs, P, 0.5, 0.5, 0.95)
    assert np.isclose(L[0, 0], L[1, 0])
    # fused best/second kernel agrees with the full matrix
    group = np.array([0, 1])
    bu, bl, sl, sg = ec._llr_best(A, labels, sig.state, sig.count, sig.nobs, P, 0.5, 0.5, 0.95, group, 2)
    assert (bu == L.argmax(1)).all() and np.allclose(bl, L.max(1))
    assert np.allclose(sl, L[np.arange(n), 1 - L.argmax(1)]) and (sg == 1 - bu).all()


def test_merge_links_identical_vs_permuted():
    rng = np.random.default_rng(0)
    S, K_states = 96, 10
    P = np.full((S, K_states), 1 / K_states)
    base = rng.integers(1, K_states, size=(20, S)).astype(np.int8)
    base[rng.random(base.shape) < 0.7] = 0  # sparse signatures
    state = np.vstack([base, base[:3]])  # signatures 20, 21, 22 duplicate 0, 1, 2
    sig = ec.Signatures(state, np.full(state.shape, 5, np.int32), np.full(state.shape, 5, np.int32))
    links = {tuple(x) for x in ec.merge_links(sig, P, rng).tolist()}
    assert {(0, 20), (1, 21), (2, 22)} <= links
    assert len(links) <= 4
    # unrelated signatures: few or no links
    sig_null = ec.Signatures(base, np.full(base.shape, 5, np.int32), np.full(base.shape, 5, np.int32))
    assert len(ec.merge_links(sig_null, P, rng)) <= 2
    # count method finds the duplicates too
    links_c = {tuple(x) for x in ec.merge_links(sig, P, rng, method="count").tolist()}
    assert {(0, 20), (1, 21), (2, 22)} <= links_c


def test_leiden_does_not_chain_bridged_cliques():
    pytest.importorskip("leidenalg")
    # two 15-cliques (0-14, 15-29) and a bridging node 30 (a doublet) connected to all of them.
    # CPM merges two communities only if the edges between them exceed resolution * n1 * n2.
    edges = [(a, b) for c in (range(15), range(15, 30)) for a in c for b in c if a < b]
    edges += [(i, 30) for i in range(30)]
    I, J = np.array(edges).T
    lab = ec.leiden_seeds(31, I, J, resolution=0.1, seed=0)
    assert len(set(lab[:15])) == 1 and len(set(lab[15:30])) == 1
    assert lab[0] != lab[15]
    comp = ec.components(31, I, J)
    assert len(set(comp)) == 1  # components would chain them


def test_relabel():
    lab = np.array([5, 5, 2, -1, 7, 2, 2])
    out, m = ec.relabel(lab, min_size=2, return_map=True)
    assert out.tolist() == [1, 1, 0, -1, -1, 0, 0]
    assert m[5] == 1 and m[2] == 0 and m[7] == -1


# ------------------------------------------------------------------------------------------------
# Simulation
# ------------------------------------------------------------------------------------------------


def test_small_simulation(small_sim):
    chars, truth, dbl = small_sim
    calls, det = ec.call_edit_clones_df(chars, return_details=True)
    res = sim.evaluate(truth, calls["clone"].values, dbl)
    assert res["pair_precision"] >= 0.95, res
    assert res["ari"] >= 0.8, res
    assert set(calls["status"]) <= {"assigned", "ambiguous", "unassigned"}
    assert ((calls["clone"] >= 0) == (calls["status"] == "assigned")).all()
    assert det["history"]["merges"].iloc[-1] == 0 or len(det["history"]) == ec.EditCloneParams().max_iter
    # the baseline runs and is less precise or less complete
    base = sim.evaluate(truth, sim.peclonecall_baseline(chars))
    assert base["ari"] <= res["ari"] + 0.05


def test_tdata_wrapper_and_assign(small_sim, tmp_path):
    td = pytest.importorskip("treedata")
    chars, truth, _ = small_sim
    tdata = td.TreeData(obs=pd.DataFrame(index=chars.index), obsm={"characters": chars})
    det = ec.call_edit_clones(tdata, prefix="T", return_details=True)
    obs = tdata.obs
    assert obs["clone"].dtype == "category"
    assert obs["clone"].notna().sum() == (obs["clone_status"] == "assigned").sum()
    names = obs["clone"].cat.categories
    assert names[0].startswith("T-C") and len({len(x) for x in names}) == 1
    sizes = obs["clone"].value_counts()
    assert sizes[names[0]] == sizes.max()
    sig = tdata.uns["clone_signatures"]
    assert {"clone", "character", "state", "support", "n_obs", "background_freq"} <= set(sig.columns)
    assert set(sig["clone"]) <= set(names)
    assert (det["calls"]["clone"].fillna("NA").values == obs["clone"].astype(object).fillna("NA").values).all()
    # round trip through h5td, then re-assign the same cells against the stored model
    path = tmp_path / "t.h5td"
    tdata.write_h5td(path)
    back = td.read_h5td(path)
    again = ec.assign_edit_clones(chars, back.uns["clone_model"])
    assigned = obs["clone_status"] == "assigned"
    agree = (again["clone"][assigned].values == obs["clone"][assigned].astype(object).values).mean()
    assert agree > 0.95
    # a few new cells (subset) still score against existing clones
    sub = ec.assign_edit_clones(chars.iloc[:50], tdata.uns["clone_model"])
    assert len(sub) == 50 and sub.attrs["llr_threshold"] >= tdata.uns["clone_model"]["llr_threshold"]
    # copy and plots
    out = ec.call_edit_clones(tdata, key_added="c2", copy=True)
    assert "c2" in out.obs and "c2" not in tdata.obs
    import matplotlib

    matplotlib.use("Agg")
    figs = ec.plot_edit_clones(tdata)
    assert set(figs) == {"sizes", "llr", "heatmap"}


def test_degenerate_inputs():
    # no shared signal: everything unassigned, no crash
    rng = np.random.default_rng(0)
    chars = pd.DataFrame(rng.choice(["*", "-"], size=(30, 10)))
    calls = ec.call_edit_clones_df(chars)
    assert (calls["clone"] == -1).all() and (calls["status"] == "unassigned").all()


# ------------------------------------------------------------------------------------------------
# Regression on real data (slow; run through Slurm with `pytest -m slow`)
# ------------------------------------------------------------------------------------------------


@pytest.mark.slow
@pytest.mark.skipif(not KP_TDATA.exists(), reason="KP-tumor data not available")
def test_kp_tumor_regression():
    td = pytest.importorskip("treedata")
    from sklearn.metrics import adjusted_rand_score

    tdata = td.read_h5td(KP_TDATA)
    chars = tdata.obsm["characters"]
    calls, det = ec.call_edit_clones_df(chars, ec.EditCloneParams(seed=0), return_details=True, verbose=True)
    print(det["history"].to_string())
    sizes = calls.loc[calls.clone >= 0, "clone"].value_counts()
    status = calls["status"].value_counts()
    # exact reference numbers (same RNG call order, igraph 1.0.0 / leidenalg 0.11.0)
    assert round(det["seed_threshold"], 2) == 25.89
    assert det["n_edges"] == 21928
    assert len(det["history"]) == 7
    assert len(sizes) == 646
    assert status["assigned"] == 4808 and status["unassigned"] == 940 and status.get("ambiguous", 0) == 4
    assert sizes.min() == 2 and sizes.max() == 74 and (sizes == 2).sum() == 174 and (sizes > 20).sum() == 41
    # agreement with the reference output
    ref = pd.read_csv(KP_CALLS, index_col=0).reindex(chars.index)
    ref_lab = ref["clone"].astype("category").cat.codes.values
    ref_lab = np.where(ref["clone"].isna(), -1 - np.arange(len(ref)), ref_lab)
    lab = np.where(calls["clone"] >= 0, calls["clone"], -1 - np.arange(len(calls)))
    assert adjusted_rand_score(ref_lab, lab) >= 0.95
