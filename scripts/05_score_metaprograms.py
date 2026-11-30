"""Independent spot labels: score every spot on the authors' 14 GBM metaprograms (MPs).

Follows the paper's STAR Methods ("Alignment, processing, and QC of Visium data"; "Spot scoring and
assignment of spots to MPs"), reimplemented in numpy (the authors use the scalop R package):
  QC       spots with >= 1000 UMI and <= 20% mitochondrial UMI
  E        log2(1 + CPM/10); keep the 7,000 most highly expressed genes per sample
  Er       E centred per gene within the sample
  score    SC_j(i) = mean Er(G_j, i) - mean Er(G_j^ctrl, i), control = 100 genes drawn from the
           same aggregate-expression bin (30 bins) for every signature gene
  label    the MP with the highest score; homogeneity = top score - second score
Gene lists: MP/clean_spatial_gbm_metaprograms_124.rds (Inputs.zip, via 04_convert_authors_inputs.py).
IDH-mutant spots are scored on the same 14 GBM MPs (the paper's IDH-mutant-specific MPs are not in
Inputs.zip); see results/LOG.md.

Outputs: results/mp_scores.csv.gz (all spots x 14 MP scores + label), results/mp_label_qc.csv
Run: python scripts/05_score_metaprograms.py
"""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from visium_io import ROOT, VISIUM, load_sample  # noqa: E402

warnings.filterwarnings("ignore")
RES = ROOT / "results"
N_GENES, N_BINS, N_CTRL, SEED = 7000, 30, 100, 1

mps = pd.read_csv(ROOT / "data/authors_inputs/csv/metaprograms.csv")
mps["mp"] = mps["mp"].replace({"chromatin.reg": "Chromatin.Reg"})  # match the label spelling
mp_genes = mps.groupby("mp")["gene"].apply(list).to_dict()


def score_sample(ad, rng):
    X = ad.X.tocsr() if sp.issparse(ad.X) else sp.csr_matrix(ad.X)
    umi = np.asarray(X.sum(1)).ravel()
    mt = np.asarray(X[:, ad.var_names.str.startswith("MT-")].sum(1)).ravel() / umi
    keep = (umi >= 1000) & (mt <= 0.20)
    X = X[keep]; umi = umi[keep]
    cpm = sp.diags(1e6 / umi) @ X
    mean_cpm = np.asarray(cpm.mean(0)).ravel()
    top = np.argsort(-mean_cpm)[:N_GENES]
    genes = ad.var_names[top]
    E = np.log2(1 + cpm[:, top].toarray() / 10)
    Er = E - E.mean(0)
    Ea = np.log2(1 + mean_cpm[top] / 10)                     # aggregate expression per gene
    bins = pd.qcut(pd.Series(Ea).rank(method="first"), N_BINS, labels=False).to_numpy()
    gidx = pd.Index(genes)
    scores, used = {}, {}
    for mp, gl in mp_genes.items():
        gi = gidx.get_indexer(gl); gi = gi[gi >= 0]
        ctrl = np.concatenate([rng.choice(np.where(bins == bins[g])[0], N_CTRL, replace=True) for g in gi])
        scores[mp] = Er[:, gi].mean(1) - Er[:, ctrl].mean(1)
        used[mp] = len(gi)
    S = pd.DataFrame(scores, index=ad.obs_names[keep])
    srt = np.sort(S.to_numpy(), 1)
    S["label"] = S.iloc[:, :len(mp_genes)].idxmax(1)
    S["homogeneity"] = srt[:, -1] - srt[:, -2]
    qc = {"spots_total": ad.n_obs, "spots_qc": int(keep.sum()),
          **{f"genes_{k}": v for k, v in used.items()}}
    return S, qc


rng = np.random.default_rng(SEED)
all_s, qcs = [], []
for sdir in sorted(p for p in VISIUM.iterdir() if p.is_dir()):
    ad = load_sample(sdir.name)
    S, qc = score_sample(ad, rng)
    S.insert(0, "sample", sdir.name); S.index.name = "barcode"
    all_s.append(S.reset_index()); qcs.append({"sample": sdir.name, **qc})
    print(f"{sdir.name}: {qc['spots_qc']}/{qc['spots_total']} spots pass QC")

scores = pd.concat(all_s, ignore_index=True)
scores.to_csv(RES / "mp_scores.csv.gz", index=False, float_format="%.4f")
pd.DataFrame(qcs).to_csv(RES / "mp_label_qc.csv", index=False)
print("Label counts (all samples):\n", scores.groupby(scores["sample"].str[:4])["label"]
      .value_counts(normalize=True).unstack(0).round(3))
