"""Edit-based clone calling for many small, independently initiated clones (e.g. tumors).

Editing starts at transformation, so a clone (one tumor) is the set of cells descended from one transformed cell,
marked by the edits that cell and its first descendants installed. Integration presence carries no clonal
information here, so :func:`tracertools.clones.call_clones` (integration-set clustering) does not apply.

The method works around the two main failure modes of shared-edit tests on prime-editing recorders:

* **Homoplasy.** Few, strongly biased edit states mean unrelated cells share many edits by chance. Shared edits are
  weighted by rarity (``-log`` frequency of the state at that character), conflicting edits are penalized, and every
  threshold is calibrated against column-permuted data (same per-character state frequencies, no lineage).
* **Errors and doublets.** Pairwise edges only *seed* units (Leiden CPM communities, so a doublet bridging two
  tumors does not chain them). Each unit is summarized by a consensus signature, and every cell is (re)assigned by a
  likelihood ratio against the unit signatures (leave-one-out, with an error floor). Units that are pieces of one
  tumor are joined into clones by permutation-calibrated signature-vs-signature merge tests. Cells are only ever
  assigned to units, never to pooled clone signatures.

Main entry points:

* :func:`call_edit_clones` - TreeData wrapper; writes ``obs`` columns and ``uns`` tables.
* :func:`call_edit_clones_df` - the same on a cells x characters DataFrame; returns per-cell calls.
* :func:`assign_edit_clones` - score new cells against the unit signatures of an existing call.
* :func:`plot_edit_clones` - QC figures.

Simulation and benchmarking utilities live in :mod:`tracertools.edit_clones_sim`.
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass, field

import numba
import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

# ----------------------------------------------------------------------------------------------------------------
# Encoding and background frequencies
# ----------------------------------------------------------------------------------------------------------------


def _state_sort_key(s: str):
    """Sort edited states: integers numerically, then everything else lexically."""
    return (0, int(s), "") if s.isdigit() else (1, 0, s)


def encode_characters(
    characters: pd.DataFrame,
    states: list[str] | None = None,
    missing_state: str = "-",
    unedited_state: str = "*",
) -> tuple[np.ndarray, list[str]]:
    """Encode a string character matrix as integer codes.

    Parameters
    ----------
    characters
        Cells x characters matrix of string states.
    states
        Edited states in code order (code ``i + 1`` is ``states[i]``). If ``None``, every symbol other than
        ``missing_state`` and ``unedited_state`` found in the data, with integer-like states first in numeric order.
        Pass the states of an existing call to score new cells on the same alphabet.
    missing_state
        Symbol for missing data. ``NaN`` is also treated as missing.
    unedited_state
        Symbol for the unedited state.

    Returns
    -------
    codes
        ``int8`` array: ``-1`` missing, ``0`` unedited, ``1..K-1`` edited states.
    states
        The edited states, so that ``states[c - 1]`` is the symbol of code ``c``.
    """
    X = characters.astype(object).where(characters.notna(), missing_state).astype(str).to_numpy()
    uniq, inv = np.unique(X, return_inverse=True)
    inv = inv.reshape(X.shape)
    found = [u for u in uniq.tolist() if u not in (missing_state, unedited_state)]
    if states is None:
        states = sorted(found, key=_state_sort_key)
    else:
        states = [str(s) for s in states]
        unknown = sorted(set(found) - set(states))
        if unknown:
            raise ValueError(f"Unknown character states: {unknown[:10]}")
    if len(states) + 1 > np.iinfo(np.int8).max:
        raise ValueError(f"Too many edited states ({len(states)}); at most 126 are supported.")
    lookup = {missing_state: -1, unedited_state: 0} | {s: i + 1 for i, s in enumerate(states)}
    codes = np.array([lookup[u] for u in uniq.tolist()], dtype=np.int8)
    return codes[inv], states


def decode_characters(
    codes: np.ndarray, states: list[str], missing_state: str = "-", unedited_state: str = "*"
) -> np.ndarray:
    """Inverse of :func:`encode_characters`: integer codes to a string array."""
    alphabet = np.array([unedited_state, *states, missing_state], dtype=object)
    return alphabet[np.where(codes < 0, len(states) + 1, codes)]


def state_freqs(A: np.ndarray, n_states: int, pseudo: float = 0.5) -> np.ndarray:
    """Background state frequencies.

    Parameters
    ----------
    A
        Encoded character matrix (see :func:`encode_characters`).
    n_states
        Number of states including unedited (``len(states) + 1``).
    pseudo
        Pseudocount added to every state.

    Returns
    -------
    ``P[s, c]``: frequency of state ``c`` at character ``s`` among cells observed at ``s``.
    """
    S = A.shape[1]
    P = np.zeros((S, n_states))
    for s in range(S):
        col = A[:, s]
        col = col[col >= 0]
        P[s] = np.bincount(col, minlength=n_states) + pseudo
        P[s] /= P[s].sum()
    return P


def permute_columns(A: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Null data: shuffle each character independently across cells (keeps frequencies, removes lineage)."""
    B = A.copy()
    for s in range(A.shape[1]):
        B[:, s] = A[rng.permutation(A.shape[0]), s]
    return B


def pair_weights(P: np.ndarray, max_weight: float = 8.0) -> np.ndarray:
    """``W[s, c]``: information of two cells sharing edited state ``c`` at character ``s`` (``W[s, 0] = 0``)."""
    W = -np.log(P)
    W[:, 0] = 0.0
    return np.minimum(W, max_weight)


# ----------------------------------------------------------------------------------------------------------------
# Pairwise scores (seeding)
# ----------------------------------------------------------------------------------------------------------------


@numba.njit(inline="always")
def _pair_score(A, a, b, W, beta):
    sc = 0.0
    for s in range(A.shape[1]):
        xa = A[a, s]
        xb = A[b, s]
        if xa > 0 and xb > 0:
            if xa == xb:
                sc += W[s, xa]
            else:
                sc -= beta
    return sc


@numba.njit(parallel=True, cache=True)
def _count_edges(A, W, beta, thr):
    n = A.shape[0]
    cnt = np.zeros(n, np.int64)
    for a in numba.prange(n):
        c = 0
        for b in range(a + 1, n):
            if _pair_score(A, a, b, W, beta) >= thr:
                c += 1
        cnt[a] = c
    return cnt


@numba.njit(parallel=True, cache=True)
def _fill_edges(A, W, beta, thr, offs, I, J, V):
    n = A.shape[0]
    for a in numba.prange(n):
        c = offs[a]
        for b in range(a + 1, n):
            sc = _pair_score(A, a, b, W, beta)
            if sc >= thr:
                I[c] = a
                J[c] = b
                V[c] = sc
                c += 1


@numba.njit(parallel=True, cache=True)
def _row_top(A, W, beta, top):
    """Per row, the ``top`` highest scores against later rows (for null tail estimation)."""
    n = A.shape[0]
    out = np.full((n, top), -1e9)
    for a in numba.prange(n):
        for b in range(a + 1, n):
            sc = _pair_score(A, a, b, W, beta)
            if sc > out[a, top - 1]:
                j = top - 1
                while j > 0 and out[a, j - 1] < sc:
                    out[a, j] = out[a, j - 1]
                    j -= 1
                out[a, j] = sc
    return out


def pairwise_edges(A: np.ndarray, W: np.ndarray, beta: float, thr: float):
    """All cell pairs with a rarity-weighted pair score ``>= thr``.

    Returns
    -------
    I, J, V
        Edge endpoints (``I < J``) and scores.
    """
    cnt = _count_edges(A, W, beta, thr)
    offs = np.concatenate([[0], np.cumsum(cnt)[:-1]]).astype(np.int64)
    m = int(cnt.sum())
    I = np.empty(m, np.int64)
    J = np.empty(m, np.int64)
    V = np.empty(m, np.float64)
    _fill_edges(A, W, beta, thr, offs, I, J, V)
    return I, J, V


def null_edge_threshold(
    A: np.ndarray,
    W: np.ndarray,
    beta: float,
    rng: np.random.Generator,
    n_perm: int = 2,
    false_edges: float = 1.0,
    top: int = 4,
) -> float:
    """Pair-score threshold with about ``false_edges`` expected false edges among all pairs.

    Estimated from the upper tail of the pair scores of ``n_perm`` column-permuted copies of ``A``, keeping the
    ``top`` best scores per row. Raise ``top`` together with ``false_edges``.
    """
    pooled = np.concatenate([_row_top(permute_columns(A, rng), W, beta, top).ravel() for _ in range(n_perm)])
    pooled = np.sort(pooled[pooled > -1e8])[::-1]
    if len(pooled) == 0:
        return math.inf
    k = max(1, int(round(false_edges * n_perm)))
    return float(pooled[min(k, len(pooled)) - 1]) + 1e-9


# ----------------------------------------------------------------------------------------------------------------
# Signatures and likelihood-ratio assignment
# ----------------------------------------------------------------------------------------------------------------


@dataclass
class Signatures:
    """Consensus signatures of a set of units or clones.

    Attributes
    ----------
    state
        ``(K, S)`` consensus edited state; ``0`` means the character is not in the signature.
    count
        ``(K, S)`` members observed with the most common edited state.
    nobs
        ``(K, S)`` members observed at the character.
    size
        ``(K,)`` members per unit.
    """

    state: np.ndarray
    count: np.ndarray
    nobs: np.ndarray
    size: np.ndarray = field(default=None)


def signatures(
    A: np.ndarray, labels: np.ndarray, K: int, n_states: int, min_count: int = 2, min_support: float = 0.5
) -> Signatures:
    """Consensus signature of each label.

    A character is in the signature of label ``k`` if its most common edited state is carried by at least
    ``min_count`` members and at least ``min_support`` of the members observed there.
    """
    S = A.shape[1]
    N = np.zeros((K, S, n_states), np.int32)
    m = labels >= 0
    rows = np.repeat(labels[m], S)
    cols = np.tile(np.arange(S), m.sum())
    vals = A[m].ravel()
    ok = vals >= 0
    np.add.at(N, (rows[ok], cols[ok], vals[ok]), 1)
    nobs = N.sum(axis=2)
    if n_states < 2:
        zeros = np.zeros((K, S), np.int32)
        return Signatures(zeros.astype(np.int8), zeros, nobs.astype(np.int32), np.bincount(labels[m], minlength=K))
    top = N[:, :, 1:].argmax(axis=2) + 1
    cnt = np.take_along_axis(N, top[:, :, None], axis=2)[:, :, 0]
    keep = (cnt >= min_count) & (cnt >= min_support * np.maximum(nobs, 1))
    state = np.where(keep, top, 0).astype(np.int8)
    size = np.bincount(labels[m], minlength=K)
    return Signatures(state, cnt.astype(np.int32), nobs.astype(np.int32), size)


@numba.njit(inline="always")
def _llr_one(A, i, li, k, sig_state, sig_cnt, sig_nobs, P, a0, b0, phi_max):
    """LLR of cell i against unit k (log P(cell | unit) - log P(cell | background)), leave-one-out if i is in k."""
    tot = 0.0
    for s in range(A.shape[1]):
        c = sig_state[k, s]
        if c == 0:
            continue
        x = A[i, s]
        if x < 0:
            continue
        cnt = sig_cnt[k, s]
        no = sig_nobs[k, s]
        if li == k:
            no -= 1
            if x == c:
                cnt -= 1
        phi = (cnt + a0) / (no + a0 + b0)
        if phi > phi_max:
            phi = phi_max
        p = P[s, c]
        if phi <= p:
            continue  # character carries no evidence for this unit
        if x == c:
            tot += math.log(phi / p)
        else:
            tot += math.log((1.0 - phi) / (1.0 - p))
    return tot


@numba.njit(parallel=True, cache=True)
def _llr_matrix(A, labels, sig_state, sig_cnt, sig_nobs, P, a0, b0, phi_max):
    """Full ``(n, K)`` LLR matrix (tests and diagnostics; the driver uses :func:`_llr_best`)."""
    n = A.shape[0]
    K = sig_state.shape[0]
    out = np.zeros((n, K))
    for i in numba.prange(n):
        for k in range(K):
            out[i, k] = _llr_one(A, i, labels[i], k, sig_state, sig_cnt, sig_nobs, P, a0, b0, phi_max)
    return out


@numba.njit(parallel=True, cache=True)
def _llr_best(A, labels, sig_state, sig_cnt, sig_nobs, P, a0, b0, phi_max, group, G):
    """Per cell: best unit and its LLR, and the best LLR over units of a *different* group and that group.

    Equivalent to an argmax over the ``(n, K)`` LLR matrix followed by a group-wise max with the best unit's group
    masked, without storing the matrix (memory is ``O(n + G)`` per thread instead of ``O(n K)``).
    """
    n = A.shape[0]
    K = sig_state.shape[0]
    best_u = np.full(n, -1, np.int64)
    best = np.full(n, -np.inf)
    second = np.full(n, -np.inf)
    second_g = np.full(n, -1, np.int64)
    for i in numba.prange(n):
        gmax = np.full(G, -np.inf)
        bu = -1
        bl = -np.inf
        for k in range(K):
            v = _llr_one(A, i, labels[i], k, sig_state, sig_cnt, sig_nobs, P, a0, b0, phi_max)
            if bu < 0 or v > bl:
                bu = k
                bl = v
            g = group[k]
            if v > gmax[g]:
                gmax[g] = v
        if bu >= 0:
            gb = group[bu]
            sg = -1
            sl = -np.inf
            for g in range(G):
                if g != gb and (sg < 0 or gmax[g] > sl):
                    sg = g
                    sl = gmax[g]
            best_u[i] = bu
            best[i] = bl
            second[i] = sl
            second_g[i] = sg
    return best_u, best, second, second_g


# ----------------------------------------------------------------------------------------------------------------
# Signature-level merge tests
# ----------------------------------------------------------------------------------------------------------------


@numba.njit(cache=True)
def _pb_upper(probs, m, k):
    """Upper tail ``P(X >= k)`` of a Poisson-binomial with success probabilities ``probs[:m]``."""
    if k <= 0:
        return 1.0
    if k > m:
        return 0.0
    dp = np.zeros(k + 1)
    dp[0] = 1.0
    cur = 0
    for idx in range(m):
        p = probs[idx]
        q = 1.0 - p
        if cur < k:
            cur += 1
        t = cur
        if t == k:
            dp[k] += dp[k - 1] * p
            t -= 1
        while t >= 1:
            dp[t] = dp[t] * q + dp[t - 1] * p
            t -= 1
        dp[0] *= q
    return dp[k]


@numba.njit(parallel=True, cache=True)
def _signature_pvalues(sig_state, Q):
    """P-value that signatures k and l agree on at least the observed number of shared characters by chance."""
    K, S = sig_state.shape
    out = np.ones((K, K))
    for k in numba.prange(K):
        probs = np.empty(S)
        for l in range(k + 1, K):
            m = 0
            a = 0
            for s in range(S):
                ck = sig_state[k, s]
                cl = sig_state[l, s]
                if ck > 0 and cl > 0:
                    probs[m] = Q[s]
                    m += 1
                    if ck == cl:
                        a += 1
            if a > 0:
                out[k, l] = _pb_upper(probs, m, a)
    return out


@numba.njit(parallel=True, cache=True)
def _signature_scores(sig_state, Wm, beta):
    """Rarity-weighted agreement between signatures (``+Wm`` per shared state, ``-beta`` per conflict)."""
    K, S = sig_state.shape
    out = np.zeros((K, K))
    for k in numba.prange(K):
        for l in range(k + 1, K):
            sc = 0.0
            for s in range(S):
                ck = sig_state[k, s]
                cl = sig_state[l, s]
                if ck > 0 and cl > 0:
                    if ck == cl:
                        sc += Wm[s, ck]
                    else:
                        sc -= beta
            out[k, l] = sc
    return out


def _permute_signatures(state, rng):
    """Null: at each character, shuffle consensus states among the signatures that have one."""
    B = state.copy()
    for s in range(state.shape[1]):
        idx = np.where(state[:, s] > 0)[0]
        B[idx, s] = state[rng.permutation(idx), s]
    return B


def merge_links(
    sig: Signatures,
    P: np.ndarray,
    rng: np.random.Generator,
    false_merges: float = 0.5,
    beta: float = 0.5,
    n_perm: int = 20,
    method: str = "weighted",
    alpha: float = 0.01,
) -> np.ndarray:
    """Pairs of signatures that agree beyond chance (pieces of one clone sharing truncal edits).

    Parameters
    ----------
    sig
        Unit or clone signatures.
    P
        Background state frequencies (:func:`state_freqs`).
    rng
        Random generator for the permutation null.
    false_merges
        ``method="weighted"``: expected number of false links per call.
    beta
        ``method="weighted"``: penalty per conflicting signature character.
    n_perm
        ``method="weighted"``: number of signature permutations.
    method
        ``"weighted"``: rarity-weighted agreement with a permutation-calibrated threshold (default).
        ``"count"``: Poisson-binomial count test with Bonferroni ``alpha`` (underpowered; for comparison).
    alpha
        ``method="count"``: family-wise error rate.

    Returns
    -------
    ``(m, 2)`` array of linked signature index pairs.
    """
    K = sig.state.shape[0]
    if K < 2 or P.shape[1] < 2:
        return np.empty((0, 2), int)
    Pe = P[:, 1:] / P[:, 1:].sum(axis=1, keepdims=True)
    if method == "count":
        pv = _signature_pvalues(sig.state, (Pe**2).sum(axis=1))
        hit = np.triu(pv < alpha / (K * (K - 1) / 2), 1)
    elif method == "weighted":
        Wm = np.zeros_like(P)
        Wm[:, 1:] = np.minimum(-np.log(Pe), 8.0)
        obs = _signature_scores(sig.state, Wm, beta)
        iu = np.triu_indices(K, 1)
        null = np.concatenate(
            [_signature_scores(_permute_signatures(sig.state, rng), Wm, beta)[iu] for _ in range(n_perm)]
        )
        k = min(max(1, int(round(false_merges * n_perm))), len(null))
        thr = np.partition(null, len(null) - k)[len(null) - k] + 1e-9
        hit = np.triu(obs >= thr, 1)
    else:
        raise ValueError(f"Unknown merge method {method!r}; use 'weighted' or 'count'.")
    return np.column_stack(np.where(hit))


# ----------------------------------------------------------------------------------------------------------------
# Graph utilities
# ----------------------------------------------------------------------------------------------------------------


def relabel(labels: np.ndarray, min_size: int = 1, return_map: bool = False):
    """Consecutive ids; labels smaller than ``min_size`` become ``-1``.

    With ``return_map``, also returns old id -> new id (``-1`` if dropped) for old ids ``0..max``.
    """
    out = np.full_like(labels, -1)
    m = labels >= 0
    remap_full = np.full(int(labels.max()) + 1 if m.any() else 0, -1)
    if m.any():
        uniq, inv, counts = np.unique(labels[m], return_inverse=True, return_counts=True)
        keep = counts >= min_size
        remap = np.full(len(uniq), -1)
        remap[keep] = np.arange(keep.sum())
        out[m] = remap[inv]
        remap_full[uniq] = remap
    return (out, remap_full) if return_map else out


def _import_leiden():
    try:
        import igraph as ig
        import leidenalg as la
    except ImportError as e:
        raise ImportError(
            "Leiden seeding needs `igraph` and `leidenalg`: `pip install 'tracertools[clones]'` "
            "or `pip install igraph leidenalg`."
        ) from e
    return ig, la


def leiden_seeds(n: int, I: np.ndarray, J: np.ndarray, resolution: float, seed: int = 0, min_size: int = 2):
    """CPM Leiden communities of an unweighted graph (each community must be denser than ``resolution``).

    Unlike connected components, a node bridging two dense communities (a doublet) does not chain them.
    """
    ig, la = _import_leiden()
    g = ig.Graph(n=n, edges=list(zip(I.tolist(), J.tolist(), strict=True)))
    part = la.find_partition(g, la.CPMVertexPartition, resolution_parameter=resolution, seed=seed, n_iterations=-1)
    return relabel(np.asarray(part.membership), min_size=min_size)


def components(n: int, I: np.ndarray, J: np.ndarray, min_size: int = 2):
    """Connected components of an undirected graph, dropping those smaller than ``min_size``."""
    g = coo_matrix((np.ones(len(I)), (I, J)), shape=(n, n))
    _, lab = connected_components(g, directed=False)
    return relabel(lab, min_size=min_size)


def _n_moved(old, new):
    """Cells assigned in both labelings whose clone changed (clone ids matched by majority overlap)."""
    m = (old >= 0) & (new >= 0)
    if not m.any():
        return 0
    ct = pd.crosstab(new[m], old[m])
    return int(m.sum() - ct.max(axis=1).sum())


# ----------------------------------------------------------------------------------------------------------------
# Driver
# ----------------------------------------------------------------------------------------------------------------


@dataclass
class EditCloneParams:
    """Parameters of :func:`call_edit_clones`.

    Attributes
    ----------
    beta
        Penalty per conflicting edited character in pairwise seed scores.
    false_edges
        Expected false seed edges over all pairs (permutation-calibrated).
    seed_method
        ``"leiden"`` (CPM communities) or ``"components"`` (connected components; chains tumors via doublets).
    leiden_resolution
        CPM resolution: minimum edge density of a seed community.
    min_support, min_count
        A character is in a signature if its consensus state is carried by ``>= min_support`` of the observed
        members and by ``>= min_count`` members.
    phi_max
        Error floor: members show the signature state with probability at most ``phi_max``.
    a0, b0
        Beta smoothing of signature support.
    null_quantile
        Assignment LLR threshold: this quantile of the best LLR of column-permuted null cells.
    min_margin
        Nats by which the best unit must beat the best unit of any other clone.
    merge_method
        ``"weighted"`` (permutation-calibrated) or ``"count"`` (Bonferroni Poisson-binomial).
    merge_alpha
        Family-wise alpha for ``merge_method="count"``.
    false_merges
        Expected false merge links per test for ``merge_method="weighted"`` (two tests per round).
    merge_beta
        Penalty per conflicting signature character in merge scores.
    merge_perm
        Number of signature permutations for the merge threshold.
    max_iter, tol
        Stop after ``max_iter`` rounds, or when a round makes no merges and changes ``<= tol * n`` cells.
    seed
        Seed for permutations and Leiden.
    """

    beta: float = 1.0
    false_edges: float = 1.0
    seed_method: str = "leiden"
    leiden_resolution: float = 0.1
    min_support: float = 0.5
    min_count: int = 2
    phi_max: float = 0.95
    a0: float = 0.5
    b0: float = 0.5
    null_quantile: float = 0.999
    min_margin: float = 3.0
    merge_method: str = "weighted"
    merge_alpha: float = 0.01
    false_merges: float = 0.5
    merge_beta: float = 0.5
    merge_perm: int = 20
    max_iter: int = 20
    tol: float = 0.002
    seed: int = 0


@dataclass
class EditCloneModel:
    """Fitted clone model: what is needed to score new cells (see :func:`assign_edit_clones`).

    Attributes
    ----------
    characters
        Character names, in the order of the signature columns.
    states
        Edited states (code ``c`` is ``states[c - 1]``).
    missing_state, unedited_state
        Symbols used for missing and unedited.
    P
        ``(S, len(states) + 1)`` background state frequencies.
    unit_state, unit_count, unit_nobs, unit_size
        Unit signatures (see :class:`Signatures`).
    unit_clone
        ``(K,)`` clone id (``0..G-1``) of each unit.
    llr_threshold
        Null LLR threshold of the final assignment.
    seed_threshold
        Pair-score threshold used for seeding.
    params
        The :class:`EditCloneParams` as a dict.
    """

    characters: list[str]
    states: list[str]
    missing_state: str
    unedited_state: str
    P: np.ndarray
    unit_state: np.ndarray
    unit_count: np.ndarray
    unit_nobs: np.ndarray
    unit_size: np.ndarray
    unit_clone: np.ndarray
    llr_threshold: float
    seed_threshold: float
    params: dict

    def to_dict(self) -> dict:
        """Plain dict (storable in ``tdata.uns``)."""
        d = asdict(self)
        d["characters"] = np.asarray(self.characters, dtype=str)
        d["states"] = np.asarray(self.states, dtype=str)
        return d

    @classmethod
    def from_dict(cls, d: dict) -> EditCloneModel:
        """Inverse of :meth:`to_dict`."""
        d = dict(d)
        d["characters"] = [str(c) for c in np.asarray(d["characters"]).tolist()]
        d["states"] = [str(c) for c in np.asarray(d["states"]).tolist()]
        for k in ["P", "unit_state", "unit_count", "unit_nobs", "unit_size", "unit_clone"]:
            d[k] = np.asarray(d[k])
        d["unit_state"] = d["unit_state"].astype(np.int8)
        d["unit_count"] = d["unit_count"].astype(np.int32)
        d["unit_nobs"] = d["unit_nobs"].astype(np.int32)
        d["unit_clone"] = d["unit_clone"].astype(np.int64)
        d["llr_threshold"] = float(d["llr_threshold"])
        d["seed_threshold"] = float(d["seed_threshold"])
        d["params"] = dict(d["params"])
        return cls(**d)

    @property
    def n_clones(self) -> int:
        """Number of clones."""
        return int(self.unit_clone.max()) + 1 if len(self.unit_clone) else 0


def _score(A, labels, usig, P, p, group, G):
    return _llr_best(A, labels, usig.state, usig.count, usig.nobs, P, p.a0, p.b0, p.phi_max, group, G)


def _null_threshold(A_null, usig, P, p, group, G):
    if usig.state.shape[0] == 0:
        return math.inf
    _, null_best, _, _ = _score(A_null, np.full(A_null.shape[0], -1, np.int64), usig, P, p, group, G)
    return float(np.quantile(null_best, p.null_quantile))


def _call_codes(A, n_states, p: EditCloneParams, log, truth=None):
    """Core iteration on encoded characters. See :func:`call_edit_clones_df`."""
    rng = np.random.default_rng(p.seed)
    n = A.shape[0]
    P = state_freqs(A, n_states)
    W = pair_weights(P)
    merge_kw = {
        "false_merges": p.false_merges,
        "beta": p.merge_beta,
        "n_perm": p.merge_perm,
        "method": p.merge_method,
        "alpha": p.merge_alpha,
    }
    if p.seed_method == "leiden":
        seed_fn = lambda I_, J_: leiden_seeds(n, I_, J_, p.leiden_resolution, seed=p.seed)
    elif p.seed_method == "components":
        seed_fn = lambda I_, J_: components(n, I_, J_)
    else:
        raise ValueError(f"Unknown seed_method {p.seed_method!r}; use 'leiden' or 'components'.")

    # 1. seed units: permutation-calibrated pairwise edges -> communities
    thr = null_edge_threshold(A, W, p.beta, rng, false_edges=p.false_edges)
    I, J, _ = pairwise_edges(A, W, p.beta, thr)
    units = seed_fn(I, J)
    group = np.arange(units.max() + 1)  # unit -> clone group
    log(
        f"[edit_clones] seed edge threshold {thr:.2f}; {len(I)} edges; {units.max() + 1} seed units "
        f"covering {(units >= 0).sum()} / {n} cells"
    )
    if truth is not None:
        log("[edit_clones] seeds:", _debug_precision(units, truth))

    A_null = permute_columns(A, rng)  # null cells for the assignment threshold
    history = []
    clones = np.where(units >= 0, group[np.maximum(units, 0)], -1) if len(group) else np.full(n, -1)
    for it in range(p.max_iter):
        K = units.max() + 1
        if K == 0:
            break
        usig = signatures(A, units, K, n_states, p.min_count, p.min_support)
        # 2. merge links: unit-vs-unit and clone-vs-clone (pooled) signatures; earlier merges are kept
        glab, gmap = relabel(np.where(units >= 0, group[np.maximum(units, 0)], -1), return_map=True)
        group = gmap[group]
        G = glab.max() + 1
        gsig = signatures(A, glab, G, n_states, p.min_count, p.min_support)
        lu = merge_links(usig, P, rng, **merge_kw)
        lg = merge_links(gsig, P, rng, **merge_kw)
        rep = np.full(G, -1)
        rep[group[::-1]] = np.arange(K)[::-1]  # a representative unit per group
        e = np.vstack(
            [
                np.column_stack([np.arange(K), rep[group]]),
                lu,
                np.column_stack([rep[lg[:, 0]], rep[lg[:, 1]]]) if len(lg) else np.empty((0, 2), int),
            ]
        )
        _, new_group = connected_components(
            coo_matrix((np.ones(len(e)), (e[:, 0], e[:, 1])), shape=(K, K)), directed=False
        )
        n_merge = G - (new_group.max() + 1)
        group = new_group
        G = group.max() + 1
        # 3. assign cells to units; the margin is against the best unit of a *different* clone
        best, best_llr, second_llr, _ = _score(A, units, usig, P, p, group, G)
        llr_thr = _null_threshold(A_null, usig, P, p, group, G)
        new_units = np.where((best_llr >= llr_thr) & (best_llr - second_llr >= p.min_margin), best, -1)
        # 4. re-seed units among unassigned cells (e.g. a tumor released from a chained seed)
        un = new_units < 0
        new_group = group
        if un.any():
            keep = un[I] & un[J]
            reseed = seed_fn(I[keep], J[keep])
            add = reseed >= 0
            new_units[add] = reseed[add] + K
            new_group = np.concatenate([group, G + np.arange(reseed.max() + 1)])
        new_units, umap = relabel(new_units, min_size=2, return_map=True)
        g2 = np.full(new_units.max() + 1, -1)
        g2[umap[umap >= 0]] = new_group[np.where(umap >= 0)[0]]
        units, group = new_units, g2
        new_clones = relabel(np.where(units >= 0, group[np.maximum(units, 0)], -1))
        changed = int(((new_clones >= 0) != (clones >= 0)).sum() + _n_moved(clones, new_clones))
        clones = new_clones
        history.append(
            {
                "iter": it,
                "units": int(units.max() + 1),
                "clones": int(clones.max() + 1),
                "assigned": int((clones >= 0).sum()),
                "merges": int(n_merge),
                "llr_threshold": llr_thr,
                "changed": changed,
            }
        )
        log(
            f"[edit_clones] iter {it}: {n_merge} merges, LLR threshold {llr_thr:.2f}, {units.max() + 1} units in "
            f"{clones.max() + 1} clones, {(clones >= 0).sum()} assigned, {changed} changed"
        )
        if truth is not None:
            log(f"[edit_clones] iter {it}:", _debug_precision(clones, truth))
        if n_merge == 0 and changed <= p.tol * n:
            break

    # final scoring for reporting
    K = units.max() + 1
    usig = signatures(A, units, K, n_states, p.min_count, p.min_support)
    clone_of_unit = relabel(group) if K else np.zeros(0, np.int64)
    G = clone_of_unit.max() + 1 if K else 0
    best, best_llr, second_llr, second = _score(A, units, usig, P, p, clone_of_unit, G)
    llr_thr = _null_threshold(A_null, usig, P, p, clone_of_unit, G)
    clones = np.where(units >= 0, clone_of_unit[np.maximum(units, 0)], -1) if K else np.full(n, -1)
    clone_best = np.where(best >= 0, clone_of_unit[np.maximum(best, 0)], -1) if K else np.full(n, -1)
    with np.errstate(invalid="ignore"):
        ambiguous = (best_llr >= llr_thr) & (best_llr - second_llr < p.min_margin)
    status = np.where(clones >= 0, "assigned", np.where(ambiguous, "ambiguous", "unassigned"))
    calls = pd.DataFrame(
        {
            "clone": clones,
            "unit": units,
            "status": status,
            "llr_best": best_llr,
            "clone_best": clone_best,
            "llr_second": second_llr,
            "clone_second": second,
        }
    )
    gsig = signatures(A, clones, G, n_states, p.min_count, p.min_support)
    details = {
        "signatures": gsig,
        "unit_signatures": usig,
        "unit_clone": clone_of_unit,
        "llr_threshold": llr_thr,
        "seed_threshold": thr,
        "n_edges": len(I),
        "history": pd.DataFrame(history),
        "P": P,
    }
    return calls, details


def _debug_precision(labels, truth):
    """Pairwise precision / recall of labels vs a known truth (simulation debugging only)."""
    m = labels >= 0
    ct = pd.crosstab(labels[m], truth[m]).values
    same = (ct * (ct - 1) / 2).sum()
    called = (ct.sum(1) * (ct.sum(1) - 1) / 2).sum()
    tv = np.bincount(truth)
    return f"precision {same / max(called, 1):.3f} recall {same / max((tv * (tv - 1) / 2).sum(), 1):.3f}"


def call_edit_clones_df(
    characters: pd.DataFrame,
    params: EditCloneParams | None = None,
    missing_state: str = "-",
    unedited_state: str = "*",
    verbose: bool = False,
    return_details: bool = False,
    _truth: np.ndarray | None = None,
):
    """Call clones from a cells x characters state matrix.

    Two levels: cells are assigned to *units* (pieces with a coherent consensus signature, so the membership
    likelihood is valid), and units are joined into *clones* by persistent merge links (unit-vs-unit and
    clone-vs-clone signature tests). Pooled clone signatures are only used to test merges, never to assign cells.

    Parameters
    ----------
    characters
        Cells x characters matrix of string states.
    params
        Algorithm parameters; defaults to :class:`EditCloneParams()`.
    missing_state
        Symbol for missing data.
    unedited_state
        Symbol for the unedited state. Every other symbol is an edited state.
    verbose
        Print progress.
    return_details
        Also return a dict with ``model`` (:class:`EditCloneModel`), ``signatures`` and ``unit_signatures``
        (:class:`Signatures` of clones and units), ``llr_threshold``, ``seed_threshold``, ``n_edges`` and
        ``history`` (per-round convergence DataFrame).

    Returns
    -------
    Per-cell DataFrame indexed like ``characters``:

    * ``clone``: clone id ``0..G-1`` (``-1`` unassigned)
    * ``unit``: unit id (``-1`` unassigned)
    * ``status``: ``assigned``, ``ambiguous`` (passes the LLR threshold but not the margin) or ``unassigned``
    * ``llr_best``, ``clone_best``: best unit LLR and that unit's clone
    * ``llr_second``, ``clone_second``: best unit LLR among other clones, and that clone (``-1`` if none)
    """
    p = params or EditCloneParams()
    if characters.shape[0] < 2:
        raise ValueError("Need at least two cells.")
    A, states = encode_characters(characters, missing_state=missing_state, unedited_state=unedited_state)
    log = print if verbose else (lambda *a, **k: None)
    calls, det = _call_codes(A, len(states) + 1, p, log, truth=_truth)
    calls.index = characters.index
    if not return_details:
        return calls
    usig = det["unit_signatures"]
    det["model"] = EditCloneModel(
        characters=[str(c) for c in characters.columns],
        states=states,
        missing_state=missing_state,
        unedited_state=unedited_state,
        P=det.pop("P"),
        unit_state=usig.state,
        unit_count=usig.count,
        unit_nobs=usig.nobs,
        unit_size=np.asarray(usig.size),
        unit_clone=np.asarray(det.pop("unit_clone"), dtype=np.int64),
        llr_threshold=det["llr_threshold"],
        seed_threshold=det["seed_threshold"],
        params=asdict(p),
    )
    det["states"] = states
    return calls, det


# ----------------------------------------------------------------------------------------------------------------
# Output tables and naming
# ----------------------------------------------------------------------------------------------------------------


def signature_table(sig: Signatures, model: EditCloneModel) -> pd.DataFrame:
    """Long table of clone signature edits.

    Returns
    -------
    DataFrame with columns ``clone`` (integer id), ``character``, ``state``, ``support`` (fraction of observed
    members with the state), ``n_obs`` and ``background_freq``.
    """
    k_idx, s_idx = np.nonzero(sig.state > 0)
    c = sig.state[k_idx, s_idx].astype(int)
    return pd.DataFrame(
        {
            "clone": k_idx,
            "character": np.asarray(model.characters, dtype=object)[s_idx],
            "state": np.asarray(model.states, dtype=object)[c - 1],
            "support": sig.count[k_idx, s_idx] / np.maximum(sig.nobs[k_idx, s_idx], 1),
            "n_obs": sig.nobs[k_idx, s_idx].astype(int),
            "background_freq": model.P[s_idx, c],
        }
    )


def clone_names(calls: pd.DataFrame, prefix: str | None = None) -> dict:
    """Map clone ids to ``<prefix>-C<rank>`` by decreasing size (zero-padded; ``C<rank>`` without prefix)."""
    sizes = calls.loc[calls["clone"] >= 0, "clone"].value_counts()
    width = len(str(len(sizes)))
    head = f"{prefix}-C" if prefix else "C"
    return {int(k): f"{head}{r + 1:0{width}d}" for r, k in enumerate(sizes.index)}


def name_clones(calls: pd.DataFrame, sig_table: pd.DataFrame | None = None, prefix: str | None = None):
    """Rename integer clone ids to names (see :func:`clone_names`); unassigned become ``NaN``.

    Returns
    -------
    The renamed ``calls`` and, if given, ``sig_table``.
    """
    names = clone_names(calls, prefix)
    calls = calls.copy()
    for col in ["clone", "clone_best", "clone_second"]:
        if col in calls:
            calls[col] = calls[col].map(names)
    if sig_table is None:
        return calls
    sig_table = sig_table.copy()
    sig_table["clone"] = sig_table["clone"].map(names)
    return calls, sig_table.dropna(subset=["clone"]).reset_index(drop=True)


# ----------------------------------------------------------------------------------------------------------------
# TreeData API
# ----------------------------------------------------------------------------------------------------------------


def _get_characters(tdata, key):
    chars = tdata.obsm[key]
    if not isinstance(chars, pd.DataFrame):
        raise TypeError(f"tdata.obsm[{key!r}] must be a DataFrame of string states.")
    return chars


def call_edit_clones(
    tdata,
    key: str = "characters",
    key_added: str = "clone",
    params: EditCloneParams | None = None,
    prefix: str | None = None,
    missing_state: str = "-",
    unedited_state: str = "*",
    verbose: bool = False,
    copy: bool = False,
    return_details: bool = False,
):
    """Call clones from shared edits, for many small, independently initiated clones.

    See the module docstring of :mod:`tracertools.edit_clones` for the method. Defaults were validated on a
    32 integration x 3 site PETS recorder with ~5,750 cells; rerun the calibrated benchmark in
    :mod:`tracertools.edit_clones_sim` before trusting them on a different recorder or dataset size.

    Parameters
    ----------
    tdata
        TreeData (or AnnData) with a cells x characters DataFrame of string states in ``obsm[key]``. Restrict the
        characters beforehand (e.g. with :func:`tracertools.utils.select_characters`) if needed.
    key
        ``obsm`` key of the character matrix.
    key_added
        Prefix of the output keys.
    params
        Algorithm parameters; defaults to :class:`EditCloneParams()`.
    prefix
        Clone names are ``<prefix>-C<rank by size>`` (``C<rank>`` if ``None``).
    missing_state
        Symbol for missing data.
    unedited_state
        Symbol for the unedited state. Every other symbol is an edited state.
    verbose
        Print progress.
    copy
        Return a copy instead of writing to ``tdata``.
    return_details
        Also return the details dict of :func:`call_edit_clones_df`.

    Returns
    -------
    Returns ``tdata`` if ``copy``, the details dict if ``return_details``, a tuple if both, else ``None``.
    Sets the following fields:

    * ``obs[key_added]``: clone name (categorical; ``NaN`` = not assigned)
    * ``obs[f"{key_added}_status"]``: ``assigned``, ``ambiguous`` or ``unassigned``
    * ``obs[f"{key_added}_llr"]``: best LLR of the cell against any unit signature
    * ``uns[f"{key_added}_signatures"]``: long table ``clone, character, state, support, n_obs, background_freq``
    * ``uns[f"{key_added}_history"]``: per-round convergence table
    * ``uns[f"{key_added}_model"]``: :class:`EditCloneModel` as a dict (for :func:`assign_edit_clones`), with
      ``clone_names`` added
    * ``uns[f"{key_added}_params"]``: the parameters
    """
    tdata = tdata.copy() if copy else tdata
    chars = _get_characters(tdata, key)
    p = params or EditCloneParams()
    calls, det = call_edit_clones_df(
        chars, p, missing_state=missing_state, unedited_state=unedited_state, verbose=verbose, return_details=True
    )
    model = det["model"]
    names = clone_names(calls, prefix)
    named, sig_table = name_clones(calls, signature_table(det["signatures"], model), prefix)
    order = [names[k] for k in sorted(names, key=lambda k: names[k])]
    tdata.obs[key_added] = pd.Categorical(named["clone"].values, categories=order)
    tdata.obs[f"{key_added}_status"] = pd.Categorical(
        calls["status"].values, categories=["assigned", "ambiguous", "unassigned"]
    )
    tdata.obs[f"{key_added}_llr"] = calls["llr_best"].values
    tdata.uns[f"{key_added}_signatures"] = sig_table
    tdata.uns[f"{key_added}_history"] = det["history"]
    model_dict = model.to_dict()
    model_dict["clone_names"] = np.array([names[k] for k in range(model.n_clones)], dtype=str)
    tdata.uns[f"{key_added}_model"] = model_dict
    tdata.uns[f"{key_added}_params"] = asdict(p)
    det["calls"] = named
    if copy and return_details:
        return tdata, det
    if return_details:
        return det
    return tdata if copy else None


def assign_edit_clones(
    data,
    model: EditCloneModel | dict,
    key: str = "characters",
    key_added: str = "clone",
    null_quantile: float | None = None,
    seed: int = 0,
    copy: bool = False,
):
    """Assign new cells to the units of an existing clone call (no re-seeding, no merging).

    Useful for cells that were left out of the call, e.g. low-detection cells. Each cell is scored against every
    unit signature with the model's background frequencies. A cell is assigned to its best unit's clone if the LLR
    passes the threshold and beats the best unit of any other clone by ``min_margin``. The threshold is the larger
    of the model's threshold and the ``null_quantile`` of the best LLR of column-permuted new cells (which keeps the
    new cells' missingness), so it stays conservative for cells with few observed characters.

    Parameters
    ----------
    data
        TreeData/AnnData with ``obsm[key]``, or a cells x characters DataFrame. Must contain the model's characters.
    model
        :class:`EditCloneModel`, or the dict stored in ``uns[f"{key_added}_model"]`` by :func:`call_edit_clones`.
    key
        ``obsm`` key of the character matrix (TreeData input).
    key_added
        Prefix of the output ``obs`` keys (TreeData input).
    null_quantile
        Quantile for the null threshold; defaults to the model's ``null_quantile``.
    seed
        Seed for the column permutation.
    copy
        Return a copy instead of writing to ``data`` (TreeData input).

    Returns
    -------
    For a DataFrame, a per-cell DataFrame with ``clone`` (name, or id if the model has no names), ``status``,
    ``llr_best``, ``clone_best``, ``llr_second`` and ``clone_second``. For TreeData, writes ``obs[key_added]``,
    ``obs[f"{key_added}_status"]`` and ``obs[f"{key_added}_llr"]`` and returns ``tdata`` if ``copy``.
    """
    names = None
    if isinstance(model, dict):
        model = dict(model)
        if "clone_names" in model:
            names = [str(c) for c in np.asarray(model.pop("clone_names")).tolist()]
        model = EditCloneModel.from_dict(model)
    is_df = isinstance(data, pd.DataFrame)
    target = data if is_df else (data.copy() if copy else data)
    chars = data if is_df else _get_characters(target, key)
    missing = [c for c in model.characters if c not in chars.columns]
    if missing:
        raise ValueError(f"Characters missing from the data: {missing[:10]}")
    chars = chars[model.characters]
    A, _ = encode_characters(chars, model.states, model.missing_state, model.unedited_state)
    p = EditCloneParams(**model.params)
    if null_quantile is not None:
        p.null_quantile = null_quantile
    usig = Signatures(model.unit_state, model.unit_count, model.unit_nobs, model.unit_size)
    G = model.n_clones
    n = A.shape[0]
    labels = np.full(n, -1, np.int64)
    best, best_llr, second_llr, second = _score(A, labels, usig, model.P, p, model.unit_clone, G)
    thr = model.llr_threshold
    if n >= 2 and len(model.unit_clone):
        A_null = permute_columns(A, np.random.default_rng(seed))
        thr = max(thr, _null_threshold(A_null, usig, model.P, p, model.unit_clone, G))
    clone_best = np.where(best >= 0, model.unit_clone[np.maximum(best, 0)], -1)
    passes = best_llr >= thr
    ok = passes & (best_llr - second_llr >= p.min_margin)
    clone = np.where(ok, clone_best, -1)
    status = np.where(ok, "assigned", np.where(passes, "ambiguous", "unassigned"))
    calls = pd.DataFrame(
        {
            "clone": clone,
            "status": status,
            "llr_best": best_llr,
            "clone_best": clone_best,
            "llr_second": second_llr,
            "clone_second": second,
        },
        index=chars.index,
    )
    calls.attrs["llr_threshold"] = thr
    if names is not None:
        lut = dict(enumerate(names))
        for col in ["clone", "clone_best", "clone_second"]:
            calls[col] = calls[col].map(lut)
    if is_df:
        return calls
    cats = names if names is not None else sorted(calls["clone"].dropna().unique().tolist())
    target.obs[key_added] = pd.Categorical(calls["clone"].where(calls["clone"] != -1).values, categories=cats)
    target.obs[f"{key_added}_status"] = pd.Categorical(status, categories=["assigned", "ambiguous", "unassigned"])
    target.obs[f"{key_added}_llr"] = best_llr
    return target if copy else None


# ----------------------------------------------------------------------------------------------------------------
# Plots
# ----------------------------------------------------------------------------------------------------------------


def plot_edit_clones(
    tdata,
    key: str = "characters",
    key_added: str = "clone",
    top: int = 30,
    integration_sep: str | None = "-",
) -> dict:
    """QC figures for :func:`call_edit_clones`.

    Parameters
    ----------
    tdata
        TreeData after :func:`call_edit_clones`.
    key
        ``obsm`` key of the character matrix.
    key_added
        ``key_added`` used for :func:`call_edit_clones`.
    top
        Number of largest clones in the character heatmap.
    integration_sep
        Character names are ``<integration><sep><site>``; used to group heatmap columns by integration.
        ``None`` disables grouping.

    Returns
    -------
    Dict of matplotlib figures: ``sizes`` (clones and cells per clone-size bin), ``llr`` (best-LLR histogram,
    assigned vs not, with the threshold) and ``heatmap`` (characters of the ``top`` largest clones).
    """
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap

    from .config import colors, edit_palette

    clone = tdata.obs[key_added]
    status = tdata.obs[f"{key_added}_status"].astype(str)
    llr = tdata.obs[f"{key_added}_llr"].astype(float)
    model = tdata.uns[f"{key_added}_model"]
    llr_threshold = float(model["llr_threshold"])
    c1, c2 = colors[1], colors[2]
    figs = {}

    # 1. clone sizes
    sizes = clone.value_counts()
    sizes = sizes[sizes > 0]
    bins = [2, 3, 4, 6, 11, 21, 51, np.inf]
    labels = ["2", "3", "4-5", "6-10", "11-20", "21-50", "51+"]
    cut = pd.cut(sizes, bins, right=False, labels=labels)
    fig, axes = plt.subplots(1, 2, figsize=(8, 3), layout="constrained")
    for ax, vals, ylab in [
        (axes[0], cut.value_counts().reindex(labels), "clones"),
        (axes[1], sizes.groupby(cut, observed=False).sum().reindex(labels), "cells"),
    ]:
        ax.bar(labels, vals.values, color=c1, width=0.7)
        for x, v in enumerate(vals.values):
            ax.text(x, v, f"{int(v)}", ha="center", va="bottom", fontsize=7)
        ax.set_xlabel("cells per clone")
        ax.set_ylabel(ylab)
    n_un = int((status != "assigned").sum())
    fig.suptitle(f"{len(sizes)} clones, {int(sizes.sum())} cells assigned, {n_un} not assigned")
    figs["sizes"] = fig

    # 2. best LLR, assigned vs not
    fig, ax = plt.subplots(figsize=(4.5, 3), layout="constrained")
    finite = llr[np.isfinite(llr)]
    if len(finite):
        lo, hi = np.percentile(finite, [0.5, 99.5])
        edges = np.linspace(lo, hi if hi > lo else lo + 1, 60)
        for m, color, label in [(status == "assigned", c1, "assigned"), (status != "assigned", c2, "not assigned")]:
            ax.hist(finite[m[np.isfinite(llr)]].clip(lo, hi), bins=edges, color=color, alpha=0.8, label=label)
    ax.axvline(llr_threshold, color="black", linestyle="--", linewidth=1)
    ax.set_xlabel("best log-likelihood ratio")
    ax.set_ylabel("cells")
    ax.legend()
    figs["llr"] = fig

    # 3. character heatmap of the largest clones
    chars = _get_characters(tdata, key)
    top_clones = sizes.index[:top]
    obs = pd.DataFrame({"clone": clone.astype(object), "llr": llr})
    obs = obs[obs["clone"].isin(top_clones)]
    obs["rank"] = obs["clone"].map({c: i for i, c in enumerate(top_clones)})
    order = obs.sort_values(["rank", "llr"], ascending=[True, False]).index
    states = [str(s) for s in np.asarray(model["states"]).tolist()]
    missing_state, unedited_state = str(model["missing_state"]), str(model["unedited_state"])
    A, _ = encode_characters(chars.loc[order], states, missing_state, unedited_state)
    alphabet = [missing_state, unedited_state, *states]
    cmap = ListedColormap([edit_palette.get(s, "#505050") for s in alphabet])
    fig, ax = plt.subplots(figsize=(10, 7), layout="constrained")
    ax.imshow(A.astype(int) + 1, aspect="auto", interpolation="nearest", cmap=cmap, vmin=-0.5, vmax=len(alphabet) - 0.5)
    bounds = np.cumsum(obs["clone"].value_counts().reindex(top_clones).values)
    for b in bounds[:-1]:
        ax.axhline(b - 0.5, color="black", linewidth=0.5)
    mids = np.concatenate([[0], bounds[:-1]]) + np.diff(np.concatenate([[0], bounds])) / 2
    ax.set_yticks(mids - 0.5)
    ax.set_yticklabels([f"{c} (n={sizes[c]})" for c in top_clones], fontsize=6)
    if integration_sep is not None:
        ints = [str(c).split(integration_sep)[0] for c in chars.columns]
        starts = [i for i in range(len(ints)) if i == 0 or ints[i] != ints[i - 1]]
        for x in starts[1:]:
            ax.axvline(x - 0.5, color="white", linewidth=0.5)
        ax.set_xticks(starts)
        ax.set_xticklabels([ints[s] for s in starts], rotation=90, fontsize=6)
        ax.set_xlabel("integration")
    else:
        ax.set_xlabel("character")
    handles = [plt.Rectangle((0, 0), 1, 1, color=cmap(i)) for i in range(len(alphabet))]
    ax.legend(handles, ["missing", "unedited", *states], bbox_to_anchor=(1.01, 1), loc="upper left", fontsize=7)
    ax.set_title(f"Characters of the {len(top_clones)} largest clones")
    figs["heatmap"] = fig
    return figs
