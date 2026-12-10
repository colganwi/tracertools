"""Simulate character matrices of many small clones and benchmark clone callers.

Used to validate :mod:`tracertools.edit_clones` and to check its defaults on a new dataset: calibrate the
simulator on the real data (:func:`calibrate`), simulate (:func:`simulate`), call clones and score the calls
against the truth (:func:`evaluate`).

Model (one clone = one tumor):

* Editing starts at transformation. The founder is exposed for ``g0`` generation-equivalents before its first
  division (truncal edits), then the clone grows by binary division for ``G`` generations.
* Sampled cells are random ``G``-bit paths; cells share ancestors as long as their path prefixes agree.
* Per character ``s``, an unedited site is edited each generation with probability ``lambda_s`` such that
  ``1 - (1 - lambda_s) ** (g0 + G)`` equals the observed edit fraction. Edited states are drawn from that
  character's observed state distribution (keeps integration-specific bias).
* Observation: whole integrations drop out with the observed detection rate, single sites with the observed
  residual missingness; a fraction ``eps`` of observed sites are miscalled (redrawn from the character's
  marginal); a fraction of cells are doublets (each integration's allele from either of two cells of different
  clones).
* Cells per clone ~ multinomial with lognormal clone weights.
"""

from __future__ import annotations

import numba
import numpy as np
import pandas as pd

from .edit_clones import _pb_upper, components, encode_characters, state_freqs


def _integration_index(columns, sep="-", integrations=None):
    if integrations is None:
        ints = [str(c).split(sep)[0] for c in columns]
    else:
        ints = [integrations[c] for c in columns]
    uniq = list(dict.fromkeys(ints))
    lookup = {u: j for j, u in enumerate(uniq)}
    return np.array([lookup[i] for i in ints])


def calibrate(
    characters: pd.DataFrame,
    sep: str = "-",
    integrations: dict | None = None,
    missing_state: str = "-",
    unedited_state: str = "*",
) -> dict:
    """Estimate simulation parameters from a real character matrix.

    Parameters
    ----------
    characters
        Cells x characters matrix of string states.
    sep
        Character names are ``<integration><sep><site>``; used to group characters by integration.
    integrations
        Explicit character -> integration mapping (overrides ``sep``).
    missing_state, unedited_state
        Symbols for missing and unedited.

    Returns
    -------
    Calibration dict for :func:`simulate`: per-character edit fraction, edited-state distribution (pseudocount
    0.1), per-integration detection, per-site residual missingness given detection, and marginal state
    distribution (for miscalls).
    """
    A, states = encode_characters(characters, missing_state=missing_state, unedited_state=unedited_state)
    K = len(states) + 1
    S = A.shape[1]
    int_idx = _integration_index(characters.columns, sep, integrations)
    obs = A >= 0
    int_detected = np.stack([obs[:, int_idx == j].any(axis=1) for j in range(int_idx.max() + 1)], axis=1)
    detection = int_detected.mean(axis=0)
    site_missing = np.array([1 - obs[int_detected[:, int_idx[s]], s].mean() for s in range(S)])
    edit_frac = np.array([(A[obs[:, s], s] > 0).mean() for s in range(S)])
    state_probs = np.zeros((S, K))
    for s in range(S):
        col = A[:, s]
        state_probs[s] = np.bincount(col[col > 0], minlength=K) + 0.1
        state_probs[s, 0] = 0
        state_probs[s] /= state_probs[s].sum()
    return {
        "columns": [str(c) for c in characters.columns],
        "states": states,
        "missing_state": missing_state,
        "unedited_state": unedited_state,
        "int_idx": int_idx,
        "detection": detection,
        "site_missing": site_missing,
        "edit_frac": edit_frac,
        "state_probs": state_probs,
        "marginal": state_freqs(A, K, pseudo=0.1),
    }


def _edit(state, lam, state_probs, rng, exposure=1.0):
    """Edit unedited sites with probability ``1 - (1 - lam) ** exposure``; edited sites keep their state."""
    un = state == 0
    hit = un & (rng.random(len(state)) < 1 - (1 - lam) ** exposure)
    K = state_probs.shape[1]
    for s in np.where(hit)[0]:
        state[s] = rng.choice(K, p=state_probs[s])
    return state


def _grow(paths, depth, G, state, lam, state_probs, rng, out, idx):
    if depth == G or len(idx) == 0:
        out[idx] = state
        return
    bit = paths[idx, depth]
    for b in (0, 1):
        sub = idx[bit == b]
        if len(sub):
            child = _edit(state.copy(), lam, state_probs, rng)
            _grow(paths, depth + 1, G, child, lam, state_probs, rng, out, sub)


def simulate(
    cal: dict,
    n_cells: int = 5750,
    n_tumors: int = 400,
    size_sigma: float = 1.2,
    g0: float = 1.0,
    G: int = 15,
    eps: float = 0.01,
    doublet_rate: float = 0.02,
    seed: int = 0,
):
    """Simulate a character matrix of many small clones.

    Parameters
    ----------
    cal
        Output of :func:`calibrate`.
    n_cells
        Number of sampled cells.
    n_tumors
        Number of clones (some get no or one sampled cell).
    size_sigma
        Sigma of the lognormal clone weights.
    g0
        Founder exposure before the first division, in generations (sets the number of truncal edits).
    G
        Generations of binary growth after the founder.
    eps
        Fraction of observed sites miscalled.
    doublet_rate
        Fraction of cells that are doublets of two clones.
    seed
        Random seed.

    Returns
    -------
    chars
        Cells x characters string DataFrame; ``chars.attrs["founder_edits"]`` is the founder edit count per clone.
    truth
        True clone of each cell.
    is_doublet
        Whether each cell is a doublet.
    """
    rng = np.random.default_rng(seed)
    S = len(cal["columns"])
    lam = 1 - (1 - np.clip(cal["edit_frac"], 1e-4, 0.999)) ** (1.0 / (g0 + G))
    w = rng.lognormal(0, size_sigma, n_tumors)
    sizes = rng.multinomial(n_cells, w / w.sum())
    truth = np.repeat(np.arange(n_tumors), sizes)
    A = np.zeros((n_cells, S), np.int8)
    founder_edits = np.zeros(n_tumors, int)
    start = 0
    for t, nt in enumerate(sizes):
        if nt == 0:
            continue
        founder = _edit(np.zeros(S, np.int8), lam, cal["state_probs"], rng, exposure=g0)
        founder_edits[t] = int((founder > 0).sum())
        paths = rng.integers(0, 2, size=(nt, G))
        out = np.zeros((nt, S), np.int8)
        _grow(paths, 0, G, founder, lam, cal["state_probs"], rng, out, np.arange(nt))
        A[start : start + nt] = out
        start += nt
    # doublets: per integration, allele from the cell itself or a partner from another clone
    is_doublet = np.zeros(n_cells, bool)
    n_d = int(round(doublet_rate * n_cells))
    if n_d:
        d_idx = rng.choice(n_cells, n_d, replace=False)
        for i in d_idx:
            partner = rng.choice(np.where(truth != truth[i])[0])
            take = rng.random(cal["int_idx"].max() + 1) < 0.5
            m = take[cal["int_idx"]]
            A[i, m] = A[partner, m]
        is_doublet[d_idx] = True
    # missingness
    n_int = cal["int_idx"].max() + 1
    int_missing = rng.random((n_cells, n_int)) > cal["detection"][None, :]
    miss = int_missing[:, cal["int_idx"]] | (rng.random((n_cells, S)) < cal["site_missing"][None, :])
    # miscalls on observed sites
    err = (~miss) & (rng.random((n_cells, S)) < eps)
    K = cal["marginal"].shape[1]
    for s in range(S):
        r = np.where(err[:, s])[0]
        if len(r):
            A[r, s] = rng.choice(K, size=len(r), p=cal["marginal"][s])
    A[miss] = -1
    alphabet = np.array([cal["unedited_state"], *cal["states"], cal["missing_state"]], dtype=object)
    chars = pd.DataFrame(
        alphabet[np.where(A < 0, K, A)], columns=cal["columns"], index=[f"cell{i}" for i in range(n_cells)]
    )
    chars.attrs["founder_edits"] = founder_edits
    return chars, truth, is_doublet


# ----------------------------------------------------------------------------------------------------------------
# Baseline: peclonecallR-style pairwise test + connected components
# ----------------------------------------------------------------------------------------------------------------


@numba.njit(parallel=True, cache=True)
def _pb_pairs(A, pm, thr_p):
    n, S = A.shape
    keep = np.zeros((n, n), np.bool_)
    for a in numba.prange(n):
        probs = np.empty(S)
        for b in range(a + 1, n):
            k = 0
            m = 0
            for s in range(S):
                if A[a, s] >= 0 and A[b, s] >= 0:
                    probs[m] = pm[s]
                    m += 1
                    if A[a, s] > 0 and A[a, s] == A[b, s]:
                        k += 1
            if k > 0 and _pb_upper(probs, m, k) < thr_p:
                keep[a, b] = True
    return keep


def peclonecall_baseline(characters: pd.DataFrame, alpha: float = 0.05, missing_state="-", unedited_state="*"):
    """Baseline caller: Poisson-binomial shared-edit count test per pair, Bonferroni, connected components.

    Returns integer clone labels (``-1`` unassigned). Uses ``O(n^2)`` memory.
    """
    A, states = encode_characters(characters, missing_state=missing_state, unedited_state=unedited_state)
    P = state_freqs(A, len(states) + 1, pseudo=0.0)
    pm = (P[:, 1:] ** 2).sum(axis=1)
    n = len(A)
    keep = _pb_pairs(A, pm, alpha / (n * (n - 1) / 2))
    I, J = np.nonzero(keep)
    return components(n, I, J, min_size=2)


# ----------------------------------------------------------------------------------------------------------------
# Metrics
# ----------------------------------------------------------------------------------------------------------------


def evaluate(truth: np.ndarray, called: np.ndarray, is_doublet: np.ndarray | None = None) -> dict:
    """Score a clone call against the truth.

    Parameters
    ----------
    truth
        True clone of each cell.
    called
        Called integer clone labels (``-1`` unassigned).
    is_doublet
        Unused; kept for call compatibility.

    Returns
    -------
    Dict with ``ari``, ``pair_precision`` and ``pair_recall`` (unassigned cells count as singletons),
    ``frac_assigned_callable`` (cells of true clones with >= 2 cells that are assigned), ``n_called``,
    ``n_true_ge2``, ``clone_purity90`` (fraction of called clones >= 90% pure) and ``tumor_split_frac``
    (fraction of true clones with >= 5 cells split across > 1 called clone).
    """
    from sklearn.metrics import adjusted_rand_score

    truth = np.asarray(truth)
    called = np.asarray(called)
    single = called < 0
    lab = called.copy()
    lab[single] = called.max() + 1 + np.arange(single.sum())
    ari = adjusted_rand_score(truth, lab)
    ct = pd.crosstab(lab, truth)
    same_called = (ct.values * (ct.values - 1) / 2).sum()
    called_pairs = (ct.sum(axis=1).values * (ct.sum(axis=1).values - 1) / 2).sum()
    true_pairs = (ct.sum(axis=0).values * (ct.sum(axis=0).values - 1) / 2).sum()
    tsize = pd.Series(truth).value_counts()
    callable_cells = np.isin(truth, tsize.index[tsize >= 2])
    clones = pd.crosstab(called[~single], truth[~single]) if (~single).any() else pd.DataFrame()
    pure = (clones.max(axis=1) / clones.sum(axis=1) >= 0.9).mean() if len(clones) else np.nan
    tumor_split = np.nan
    if len(clones):
        big = tsize.index[tsize >= 5]
        n_parts = (clones.loc[:, clones.columns.intersection(big)] >= 2).sum(axis=0)
        tumor_split = (n_parts > 1).mean()
    return {
        "ari": ari,
        "pair_precision": same_called / max(called_pairs, 1),
        "pair_recall": same_called / max(true_pairs, 1),
        "frac_assigned_callable": (~single[callable_cells]).mean(),
        "n_called": len(clones),
        "n_true_ge2": int((tsize >= 2).sum()),
        "clone_purity90": pure,
        "tumor_split_frac": tumor_split,
    }


def called_summary(called: np.ndarray) -> dict:
    """Statistics of a clone call that can be compared between real and simulated data (for PPC fits)."""
    called = np.asarray(called)
    sz = pd.Series(called[called >= 0]).value_counts()
    return {
        "n_clones": len(sz),
        "frac_assigned": (called >= 0).mean(),
        "size_median": sz.median(),
        "size_q90": sz.quantile(0.9),
        "size_max": sz.max(),
        "frac_clones_size2": (sz == 2).mean(),
    }


def split_by_founder(truth, called, founder_edits, min_cells=5) -> dict:
    """Fraction of clones (>= ``min_cells`` sampled) split into > 1 called clone, by founder edit count."""
    truth = np.asarray(truth)
    called = np.asarray(called)
    tsize = np.bincount(truth)
    rows = []
    for t in np.where(tsize >= min_cells)[0]:
        lab = called[truth == t]
        parts = pd.Series(lab[lab >= 0]).value_counts()
        rows.append(
            {
                "founder_edits": founder_edits[t],
                "split": int((parts >= 2).sum() > 1),
                "largest_frac": parts.max() / len(lab) if len(parts) else 0.0,
            }
        )
    df = pd.DataFrame(rows)
    df["bin"] = pd.cut(df.founder_edits, [-1, 1, 3, 6, 100], labels=["0-1", "2-3", "4-6", "7+"])
    g = df.groupby("bin", observed=False)
    return (
        {f"split_f{b}": v for b, v in g.split.mean().items()}
        | {f"largest_f{b}": v for b, v in g.largest_frac.mean().items()}
        | {f"n_f{b}": v for b, v in g.size().items()}
    )


@numba.njit(parallel=True, cache=True)
def _shared_counts(A):
    n, S = A.shape
    out = np.zeros(n * (n - 1) // 2, np.int16)
    for a in numba.prange(n - 1):
        base = a * n - a * (a + 1) // 2
        for b in range(a + 1, n):
            k = 0
            for s in range(S):
                if A[a, s] > 0 and A[a, s] == A[b, s]:
                    k += 1
            out[base + b - a - 1] = k
    return out


def kstats(characters: pd.DataFrame, missing_state="-", unedited_state="*") -> dict:
    """Quantiles (0.5, 0.9, 0.99, 0.999) of the shared-edit count over all cell pairs (calibration statistic)."""
    A, _ = encode_characters(characters, missing_state=missing_state, unedited_state=unedited_state)
    return pd.Series(_shared_counts(A)).quantile([0.5, 0.9, 0.99, 0.999]).to_dict()


BENCHMARK_GRID = [
    {"g0": g0, "n_tumors": nt, "eps": eps, "doublet_rate": 0.02}
    for g0 in [0.5, 1, 2]
    for nt in [400, 800]
    for eps in [0.01, 0.03]
]
"""Benchmark grid used to validate the defaults (12 configurations)."""


def benchmark(
    characters: pd.DataFrame,
    grid: list[dict] | None = None,
    reps: int = 2,
    params=None,
    baseline: bool = True,
    verbose: bool = True,
) -> pd.DataFrame:
    """Benchmark :func:`~tracertools.edit_clones.call_edit_clones_df` on simulations calibrated to ``characters``.

    Parameters
    ----------
    characters
        Real cells x characters matrix to calibrate on; simulations have the same number of cells.
    grid
        List of :func:`simulate` keyword dicts; defaults to :data:`BENCHMARK_GRID`.
    reps
        Replicates per grid point (replicate ``r`` uses ``seed=r`` for both simulation and calling).
    params
        :class:`~tracertools.edit_clones.EditCloneParams` (its ``seed`` is overridden per replicate).
    baseline
        Also run :func:`peclonecall_baseline`.
    verbose
        Print each result.

    Returns
    -------
    One row per (grid point, replicate, method) with the :func:`evaluate` metrics and run time.
    """
    import time
    from dataclasses import replace

    from .edit_clones import EditCloneParams, call_edit_clones_df

    cal = calibrate(characters)
    params = params or EditCloneParams()
    rows = []
    for cfg in grid or BENCHMARK_GRID:
        for rep in range(reps):
            sim, truth, dbl = simulate(cal, n_cells=len(characters), seed=rep, **cfg)
            results = []
            if baseline:
                t0 = time.time()
                results.append(("peclonecall_bonf", peclonecall_baseline(sim), time.time() - t0))
            t0 = time.time()
            calls = call_edit_clones_df(sim, replace(params, seed=rep))
            results.append(("edit_clones", calls["clone"].values, time.time() - t0))
            for name, lab, tt in results:
                r = dict(cfg, rep=rep, method=name, seconds=round(tt, 1), **evaluate(truth, lab, dbl))
                rows.append(r)
                if verbose:
                    print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()}, flush=True)
    return pd.DataFrame(rows)
