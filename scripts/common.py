"""Settings and helpers shared by the analysis scripts."""
import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.sparse.csgraph import dijkstra

warnings.filterwarnings("ignore")  # dividing by zero is expected when a program is absent

# ---- Settings ----
RADII = (5, 8, 11)          # window sizes, in spots
ZONE_QUANTILE = 0.40        # cut-off between structured and disorganized
FOCUS_QUANTILE = 0.95       # spots above this hypoxia percentile are "hypoxic foci"
N_SHUFFLES = 100
SEED = 1
HYPOXIA_SEED = 7            # for the core-hypoxia gene score
MIN_ABUNDANCE = 0.05        # ignore programs rarer than this when averaging coherence
# Programs averaged in the paper's Fig. 4B
FIG4B_PROGRAMS = ["AC", "NPC", "OPC", "MES", "Chromatin.Reg", "MES.Ast", "Inflammatory.Mac",
                  "Mac", "Vasc", "Oligo", "Reactive.Ast"]

# ---- Folders ----
ROOT = Path(__file__).resolve().parents[1]
VISIUM = ROOT / "data" / "visium"
AUTHORS = ROOT / "data" / "authors_inputs"
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"
SECTIONS = sorted(p.name for p in VISIUM.iterdir())
GBM = [s for s in SECTIONS if s.startswith("GBM_")]
IDHM = [s for s in SECTIONS if s.startswith("IDHm_")]

# ---- Plot style ----
BLUE, ORANGE, TEXT, MUTED, GRID = "#257de0", "#f47230", "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 8, "axes.edgecolor": MUTED, "axes.labelcolor": TEXT,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False,
                     "axes.spines.right": False, "font.family": "DejaVu Sans"})


def save(table, name, number_format="%.4g"):
    """Write a table to results/."""
    # The fixed time stamp keeps zipped files identical on every rerun
    zipped = {"method": "gzip", "mtime": 0} if name.endswith(".gz") else None
    table.to_csv(RESULTS / name, index=False, float_format=number_format, compression=zipped)


# ---- Loading ----
def load_positions(section):
    """Grid position of every spot, indexed by barcode."""
    folder = VISIUM / section / "outs" / "spatial"
    file = folder / "tissue_positions_list.csv"     # older format, no header
    header = None
    if not file.exists():
        file = folder / "tissue_positions.csv"      # newer format
    if file.open().readline().startswith("barcode"):
        header = 0
    positions = pd.read_csv(file, header=header)
    positions.columns = ["barcode", "in_tissue", "array_row", "array_col", "pixel_row", "pixel_col"]
    return positions.set_index("barcode")


def load_section(section):
    """Gene counts of one section, with spot positions in .obs."""
    data = sc.read_10x_h5(VISIUM / section / "outs" / "filtered_feature_bc_matrix.h5")
    data.var_names_make_unique()
    data.obs = data.obs.join(load_positions(section))
    return data


def score_gene_sets(data, gene_sets, rng):
    """Score each spot for each gene set, as in the paper: mean expression of the set minus
    that of 100 random control genes per gene, drawn from genes expressed at a similar level."""
    counts = data.X.tocsr()
    total = np.asarray(counts.sum(1)).ravel()
    mito = np.asarray(counts[:, data.var_names.str.startswith("MT-")].sum(1)).ravel() / total
    keep = (total >= 1000) & (mito <= 0.20)
    per_million = sp.diags(1e6 / total[keep]) @ counts[keep]

    average = np.asarray(per_million.mean(0)).ravel()
    top = np.argsort(-average)[:7000]
    expression = np.log2(1 + per_million[:, top].toarray() / 10)
    expression -= expression.mean(0)
    genes = pd.Index(data.var_names[top])
    level = pd.qcut(pd.Series(np.log2(1 + average[top] / 10)).rank(method="first"), 30, labels=False).to_numpy()

    scores = {}
    for name, gene_set in gene_sets.items():
        found = genes.get_indexer(gene_set)
        found = found[found >= 0]
        control = np.concatenate([rng.choice(np.where(level == level[g])[0], 100) for g in found])
        scores[name] = expression[:, found].mean(1) - expression[:, control].mean(1)
    return pd.DataFrame(scores, index=data.obs_names[keep].rename("barcode"))


# ---- Neighbors ----
def find_neighbors(row, col):
    """Index of each spot's 6 neighbors on the hexagonal grid (-1 = no spot there)."""
    row, col = np.asarray(row), np.asarray(col)
    spot_id = pd.Index(row * 1000 + col)
    steps = [(-1, -1), (-1, 1), (0, -2), (0, 2), (1, -1), (1, 1)]
    return np.column_stack([spot_id.get_indexer((row + r) * 1000 + col + c) for r, c in steps])


def count_same(codes, neighbors):
    """How many of each spot's neighbors have the same label as the spot."""
    return ((codes[neighbors] == codes[:, None]) & (neighbors >= 0)).sum(1)


# ---- Coherence: 0 = random, 1 = one compact patch ----
def compact_patch(n):
    """Mean number of same-label neighbors if n spots formed one compact hexagon."""
    return (6 * n - 12 * np.sqrt(4 * n / (6 * np.sqrt(3))) - 6) / n


def rescale(observed, random, compact):
    return (np.clip(observed, random, compact) - random) / (compact - random)


def section_coherence(labels, row, col, shuffle="tissue"):
    """Coherence of each program in a section, plus a one-row summary of the section.

    shuffle="tissue" shuffles labels among the tissue spots. shuffle="array" copies the authors'
    code, which scatters the spots over the whole capture slide."""
    rng = np.random.default_rng(SEED)
    programs, codes = np.unique(np.asarray(labels), return_inverse=True)
    n = np.bincount(codes)
    neighbors = find_neighbors(row, col)

    def mean_same(codes, neighbors):
        return np.bincount(codes, weights=count_same(codes, neighbors)) / n

    observed = mean_same(codes, neighbors)
    slide = np.array([(r, c) for r in range(78) for c in range(128) if (r + c) % 2 == 0])
    shuffled = []
    for _ in range(N_SHUFFLES):
        if shuffle == "tissue":
            shuffled.append(mean_same(rng.permutation(codes), neighbors))
        else:
            spots = slide[rng.choice(len(slide), size=len(codes), replace=False)]
            shuffled.append(mean_same(codes, find_neighbors(spots[:, 0], spots[:, 1])))
    shuffled = np.array(shuffled)

    table = pd.DataFrame({"program": programs, "abundance": n / len(codes), "null_mean": shuffled.mean(0),
                          "coherence": rescale(observed, shuffled.mean(0), compact_patch(n))})
    common = table[table["abundance"] >= MIN_ABUNDANCE]
    real = (observed * n).sum() / n.sum()
    null = (shuffled * n).sum(1) / n.sum()
    summary = {
        "n_spots": len(codes), "n_programs_5pct": len(common),
        "mean_coherence_all": common["coherence"].mean(),
        "mean_coherence_fig4b_set": common.loc[common["program"].isin(FIG4B_PROGRAMS), "coherence"].mean(),
        "obs_same_nb": real, "null_same_nb_mean": null.mean(), "null_same_nb_sd": null.std(ddof=1),
        "z": (real - null.mean()) / null.std(ddof=1),
        "p_perm": ((null >= real).sum() + 1) / (N_SHUFFLES + 1)}
    return table, summary


def window_coherence(labels, row, col, radii=RADII, leave_out=None):
    """Coherence in a window around every spot, one column per radius.

    Also returns the distance (in steps) between every pair of spots, which assign_zones needs.
    A program counts if it has at least 10 spots in the window; leave_out drops one program."""
    programs, codes = np.unique(np.asarray(labels), return_inverse=True)
    neighbors = find_neighbors(row, col)
    spot, slot = np.where(neighbors >= 0)
    touching = sp.csr_matrix((np.ones(len(spot)), (spot, neighbors[spot, slot])), shape=(len(codes),) * 2)
    steps = dijkstra(touching, unweighted=True, limit=max(radii))
    is_program = np.eye(len(programs))[codes]       # spots x programs, 1 where the label matches
    same = is_program * count_same(codes, neighbors)[:, None]

    scores = {}
    for radius in radii:
        window = sp.csr_matrix(steps <= radius, dtype=float)
        size = np.asarray(window.sum(1))
        n = window @ is_program
        observed = (window @ same) / n
        compact = compact_patch(n)
        # Expected value if labels were shuffled inside the window
        neighbors_inside = np.asarray((window @ touching).multiply(window).sum(1)) / size
        random = neighbors_inside * (n - 1) / (size - 1)
        score = np.where(n / size >= 0.6, np.minimum(observed, compact) / compact,
                         rescale(observed, random, compact))
        score[n < 10] = np.nan
        score[:, programs == leave_out] = np.nan
        scores[f"r{radius}"] = np.nanmean(score, axis=1)
    return pd.DataFrame(scores), steps


def assign_zones(scores, cutoffs, steps):
    """Structured = above the cut-off at every radius, disorganized = below at every radius,
    then smoothed by majority vote among the spots within 4 steps."""
    nearby = sp.csr_matrix(steps <= 4, dtype=float)
    size = np.asarray(nearby.sum(1)).ravel()
    structured = nearby @ np.all(scores.to_numpy() >= cutoffs, axis=1).astype(float) / size >= 0.5
    disorganized = nearby @ np.all(scores.to_numpy() <= cutoffs, axis=1).astype(float) / size >= 0.5
    return np.select([structured & ~disorganized, disorganized & ~structured],
                     ["structured", "disorganized"], "intermediate")
