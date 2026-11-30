"""Tirosh-lab (scalop-style) gene-set scoring of Visium spots, as in Greenwald et al. 2024 STAR Methods.

  QC     spots with >= 1000 UMI and <= 20% mitochondrial UMI
  E      log2(1 + CPM/10); keep the 7,000 most highly expressed genes per sample; centre per gene (Er)
  score  SC_j(i) = mean Er(G_j, i) - mean Er(G_j^ctrl, i); control = 100 genes from the same
         aggregate-expression bin (30 bins) for every signature gene
"""
import numpy as np
import pandas as pd
import scipy.sparse as sp

N_GENES, N_BINS, N_CTRL = 7000, 30, 100


def prepare(ad):
    """QC + relative expression. Returns (Er, genes, bins, kept barcodes)."""
    X = ad.X.tocsr() if sp.issparse(ad.X) else sp.csr_matrix(ad.X)
    umi = np.asarray(X.sum(1)).ravel()
    mt = np.asarray(X[:, ad.var_names.str.startswith("MT-")].sum(1)).ravel() / umi
    keep = (umi >= 1000) & (mt <= 0.20)
    X = X[keep]; umi = umi[keep]
    cpm = sp.diags(1e6 / umi) @ X
    mean_cpm = np.asarray(cpm.mean(0)).ravel()
    top = np.argsort(-mean_cpm)[:N_GENES]
    E = np.log2(1 + cpm[:, top].toarray() / 10)
    Er = E - E.mean(0)
    Ea = np.log2(1 + mean_cpm[top] / 10)
    bins = pd.qcut(pd.Series(Ea).rank(method="first"), N_BINS, labels=False).to_numpy()
    return Er, pd.Index(ad.var_names[top]), bins, ad.obs_names[keep]


def score_sets(Er, genes, bins, gene_sets, rng):
    """Dict name -> gene list. Returns (DataFrame spots x sets, dict name -> n genes used)."""
    scores, used = {}, {}
    for name, gl in gene_sets.items():
        gi = genes.get_indexer(gl); gi = gi[gi >= 0]
        ctrl = np.concatenate([rng.choice(np.where(bins == bins[g])[0], N_CTRL, replace=True) for g in gi])
        scores[name] = Er[:, gi].mean(1) - Er[:, ctrl].mean(1)
        used[name] = len(gi)
    return pd.DataFrame(scores), used
