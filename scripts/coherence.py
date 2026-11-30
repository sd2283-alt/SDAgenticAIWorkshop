"""Spatial coherence and organizational zones on the Visium hexagonal grid.

Own Python implementation of Greenwald et al. 2024 (Cell 187:2485), STAR Methods "Spatial
coherence score" and "Defining organizational zones", following the authors' R code
github.com/tiroshlab/Spatial_Glioma/Module2_spatial_coherence_org_zones.R (functions
obs_program_spatial_score, one_val, zero_val, all_scores_fx and the zone sections).
Places where this code deliberately differs from theirs are marked "DIFF:".
"""
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.sparse.csgraph import dijkstra

# Visium neighbours of (row, col): same row col +-2, adjacent rows col +-1.
HEX_OFFSETS = [(-1, -1), (-1, 1), (0, -2), (0, 2), (1, -1), (1, 1)]


def hex_neighbors(array_row, array_col):
    """n x 6 int array of neighbour indices among the given spots (-1 = none)."""
    r = np.asarray(array_row, int); c = np.asarray(array_col, int)
    key = pd.Index(r * 1000 + c)
    nb = np.full((len(r), 6), -1, dtype=int)
    for k, (dr, dc) in enumerate(HEX_OFFSETS):
        nb[:, k] = key.get_indexer((r + dr) * 1000 + (c + dc))
    return nb


def adjacency(nb):
    n = nb.shape[0]
    i = np.repeat(np.arange(n), 6); j = nb.ravel(); ok = j >= 0
    return sp.csr_matrix((np.ones(ok.sum()), (i[ok], j[ok])), shape=(n, n))


def same_count(codes, nb):
    """Number of the 6 neighbours with the same label code as the spot."""
    lab = np.where(nb >= 0, codes[np.clip(nb, 0, None)], -1)
    return (lab == codes[:, None]).sum(1)


def one_val(n):
    """Mean same-label neighbour count of n spots packed in a regular hexagon (authors' one_val)."""
    n = np.asarray(n, float)
    a = np.sqrt(4 * n / (6 * np.sqrt(3)))
    with np.errstate(divide="ignore", invalid="ignore"):
        return (6 * n - 12 * a - 6) / n


def scale_score(obs, zero, one):
    """(obs - zero) / (one - zero) with obs clipped to [zero, one] (authors' rule)."""
    o = np.minimum(np.maximum(obs, zero), one)
    with np.errstate(divide="ignore", invalid="ignore"):
        return (o - zero) / (one - zero)


# ---------------------------------------------------------------------------------------------
# Sample-level coherence per program (Fig. 4A-C)
# ---------------------------------------------------------------------------------------------
def program_coherence(labels, array_row, array_col, n_perm=100, null="tissue",
                      n_array=(78, 128), seed=0):
    """Per-program spatial coherence for one sample.

    null="tissue": shuffle labels among the labelled spots, positions fixed (task brief).
    null="array":  DIFF-check variant reproducing the authors' code, which reassigns every
                   barcode to a random one of the 4,992 capture-array positions (on- or
                   off-tissue), so labelled spots get scattered and have fewer neighbours.
    Returns (per-program DataFrame, null matrix programs x n_perm of mean same-label counts).
    """
    rng = np.random.default_rng(seed)
    labels = np.asarray(labels)
    progs, codes = np.unique(labels, return_inverse=True)
    nb = hex_neighbors(array_row, array_col)
    obs_sc = same_count(codes, nb)
    K = len(progs)
    nper = np.bincount(codes, minlength=K)
    obs = np.bincount(codes, weights=obs_sc, minlength=K) / nper

    if null == "array":
        # all array positions on the Visium hex lattice (row + col even)
        rr, cc = np.meshgrid(np.arange(n_array[0]), np.arange(n_array[1]), indexing="ij")
        lat = (rr + cc) % 2 == 0
        all_r, all_c = rr[lat], cc[lat]

    perm = np.empty((K, n_perm))
    for b in range(n_perm):
        if null == "tissue":
            pc = rng.permutation(codes)
            sc = same_count(pc, nb)
            perm[:, b] = np.bincount(pc, weights=sc, minlength=K) / nper
        else:
            idx = rng.choice(len(all_r), size=len(codes), replace=False)
            nbp = hex_neighbors(all_r[idx], all_c[idx])
            sc = same_count(codes, nbp)
            perm[:, b] = np.bincount(codes, weights=sc, minlength=K) / nper

    zero = perm.mean(1); sd = perm.std(1, ddof=1); one = one_val(nper)
    df = pd.DataFrame({
        "program": progs, "n_spots": nper, "abundance": nper / len(codes),
        "obs": obs, "null_mean": zero, "null_sd": sd, "one": one,
        "z": (obs - zero) / sd,
        "p_perm": ((perm >= obs[:, None]).sum(1) + 1) / (n_perm + 1),
        "coherence": scale_score(obs, zero, one),
    })
    return df, perm, obs_sc, codes, progs


# ---------------------------------------------------------------------------------------------
# Window coherence and zones (Fig. 4D-E)
# ---------------------------------------------------------------------------------------------
def hop_distances(nb, limit):
    """Graph hop distance between labelled spots (inf beyond `limit`)."""
    return dijkstra(adjacency(nb), directed=False, unweighted=True, limit=limit)


def window_coherence(labels, array_row, array_col, radii=(5, 8, 11), min_n=10, D=None, exclude=()):
    """Per-spot window coherence for each radius.

    Window = labelled spots within r hops on the labelled-spot hex graph (authors: iterated
    neighbour expansion over labelled spots). For each program with >= min_n spots in the
    window: obs = mean same-label neighbour count over its window spots, counting neighbours in
    the whole section (authors use the full-sample neighbour table); one = one_val(n_c);
    zero = expected obs when labels are permuted among the window's spots, neighbours restricted
    to the window. If the program makes up >= 60% of the window, score = min(obs, one)/one.
    Spot score = mean over programs. Programs in `exclude` still count as labels (they shape the
    neighbourhoods) but are left out of the mean (used in Section 2 to drop MES-Hyp).
    DIFF: zero is computed exactly as mean_internal_degree * (n_c - 1) / (N - 1), the expectation
    the authors estimate with 100 random permutations per window (checked against explicit
    permutations in 10_spatial_coherence.py).
    """
    labels = np.asarray(labels)
    progs, codes = np.unique(labels, return_inverse=True)
    nb = hex_neighbors(array_row, array_col)
    N, K = len(codes), len(progs)
    if D is None:
        D = hop_distances(nb, max(radii))
    sc = same_count(codes, nb)
    Adj = adjacency(nb)
    H = sp.csr_matrix((np.ones(N), (np.arange(N), codes)), shape=(N, K))
    Hs = sp.csr_matrix((sc.astype(float), (np.arange(N), codes)), shape=(N, K))
    out = {}
    for r in radii:
        A = sp.csr_matrix(D <= r, dtype=float)
        nW = np.asarray(A.sum(1)).ravel()
        nC = (A @ H).toarray()
        sC = (A @ Hs).toarray()
        degW = np.asarray((A @ Adj).multiply(A).sum(1)).ravel() / nW
        with np.errstate(divide="ignore", invalid="ignore"):
            obs = sC / nC
            one = one_val(nC)
            zero = degW[:, None] * (nC - 1) / (nW[:, None] - 1)
            ab = nC / nW[:, None]
            s = np.where(ab >= 0.6, np.minimum(obs, one) / one, scale_score(obs, zero, one))
        s[nC < min_n] = np.nan
        s[:, np.isin(progs, list(exclude))] = np.nan
        with np.errstate(all="ignore"):
            out[f"r{r}"] = np.nanmean(np.where(np.isnan(s), np.nan, s), axis=1)
    return pd.DataFrame(out), D


def window_null_mc(labels, array_row, array_col, spot, r, n_perm=100, seed=0):
    """Explicit-permutation window null for one spot (used only to validate the exact formula)."""
    rng = np.random.default_rng(seed)
    labels = np.asarray(labels)
    progs, codes = np.unique(labels, return_inverse=True)
    nb = hex_neighbors(array_row, array_col)
    D = hop_distances(nb, r)
    w = np.where(D[spot] <= r)[0]
    nbw = hex_neighbors(np.asarray(array_row)[w], np.asarray(array_col)[w])
    cw = codes[w]; K = len(progs)
    sims = []
    for _ in range(n_perm):
        pc = rng.permutation(cw)
        s = same_count(pc, nbw)
        n = np.bincount(pc, minlength=K)
        with np.errstate(invalid="ignore"):
            sims.append(np.bincount(pc, weights=s, minlength=K) / n)
    nC = np.bincount(cw, minlength=K)
    degW = (nbw >= 0).sum(1).mean()
    exact = degW * (nC - 1) / (len(w) - 1)
    return pd.DataFrame({"program": progs, "n": nC, "mc": np.nanmean(sims, 0), "exact": exact})


def assign_zones(scores, th, D, smooth_r=4):
    """Authors' zone rule.

    struct0: score >= th at every radius; dis0: score <= th at every radius (NaN -> neither).
    Each class is smoothed separately: a spot is dis (struct) if >= 50% of spots within
    smooth_r hops are dis0 (struct0). Final: dis only -> disorganized, struct only ->
    structured, both or neither -> intermediate.
    """
    S = scores.to_numpy(); t = np.asarray(th)[None, :]
    struct0 = np.all(S >= t, axis=1)            # NaN compares False
    dis0 = np.all(S <= t, axis=1)
    A = sp.csr_matrix(D <= smooth_r, dtype=float)
    nW = np.asarray(A.sum(1)).ravel()
    dis = (A @ dis0.astype(float)) / nW >= 0.5
    st = (A @ struct0.astype(float)) / nW >= 0.5
    z = np.where(dis & ~st, "disorganized", np.where(st & ~dis, "structured", "intermediate"))
    return z, struct0, dis0
