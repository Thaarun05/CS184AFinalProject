"""Post-hoc AUC diagnostic (docs/posthoc_auc_rule.md). Descriptive only; the 0.64 headline does not change.

Written by Claude Code at the student's explicit request (a logged exception to tutor mode, like nested_mrna.py).
No refit, no threshold tuning, no existing file in results/metabric/ is touched or overwritten.
The METABRIC labels are read (again) only inside load_metabric(), which runs from __main__.
"""
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.stats import rankdata
from sklearn.metrics import confusion_matrix, roc_auc_score

import metabric_score as ms  # reuse script 2's loader, label map and constants; importing opens nothing


# ---------------------------------------------------------------- piece A: constants, loading, joining
CLASS_NAMES = ms.CLASS_NAMES                                   # ["LumA", "Her2", "LumB", "Normal", "Basal"]
LABELS = ms.LABELS                                             # [0, 1, 2, 3, 4]
PROB_COLS = ["p_LumA", "p_Her2", "p_LumB", "p_Normal", "p_Basal"]  # must line up with LABELS (checked below)
SEED = 42
N_BOOT = 2000
TCGA_PATH = "results/metabric/tcga_shared_cv/oof_predictions.csv"
CONFUSION_PATH = "results/metabric/score_confusion_matrix.csv"  # script 2's saved matrix, read-only here
OUT_PATH = Path("results/metabric/posthoc_auc.csv")


def load_metabric():
    """METABRIC probabilities and true integer labels for the 1,756 scored patients, joined on patient ID."""
    joined = ms.load_joined()  # joins predictions to CLAUDIN_SUBTYPE ON PATIENT ID, sorted by ID, asserts counts
    scored = joined[joined["CLAUDIN_SUBTYPE"].isin(ms.LABEL_MAP)]  # drop claudin-low and NC (rule section 1)
    assert len(scored) == ms.N_SCORED
    t = scored["CLAUDIN_SUBTYPE"].map(ms.LABEL_MAP).to_numpy()
    return scored.index.to_numpy(), t, scored[PROB_COLS].to_numpy(), scored["y_pred"].to_numpy()


def load_tcga():
    """TCGA shared-gene out-of-fold probabilities and true labels, all 671, sorted by patient ID."""
    oof = pd.read_csv(TCGA_PATH, index_col="patient_id").sort_index()
    assert oof.index.is_unique and len(oof) == 671
    return oof.index.to_numpy(), oof["y_true"].to_numpy(), oof[PROB_COLS].to_numpy(), oof["y_pred"].to_numpy()


# ---------------------------------------------------------------- piece B: AUC, and the four checks
def auc_per_class(t, P):
    """One-vs-rest AUC for each class: positives are t == k, score is probability column k (never y_pred)."""
    return np.array([roc_auc_score(t == k, P[:, k]) for k in LABELS])


def auc_mann_whitney(pos, score):
    """AUC from ranks: (sum of positive ranks - n1(n1+1)/2) / (n1*n0). Ties get average ranks."""
    ranks = rankdata(score)
    n1 = int(pos.sum())
    n0 = len(pos) - n1
    return (ranks[pos].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def checks(ids, t, P, y_pred, name):
    """Rule section 6. Any failure raises; no AUC is reported until the code is fixed."""
    # check 1 (plus basic sanity): column order matches the integers, probabilities are probabilities
    assert PROB_COLS == [f"p_{c}" for c in CLASS_NAMES], "column names do not follow class order"
    assert np.allclose(P.sum(axis=1), 1, atol=1e-6) and not np.isnan(P).any()
    assert (P.argmax(axis=1) == y_pred).all(), f"{name}: stored y_pred is not the argmax of the columns"
    # positive-label direction, independent of any AUC code: class k patients should get higher p_k on average
    for k in LABELS:
        assert P[t == k, k].mean() > P[t != k, k].mean(), f"{name}: class {k} mean probability is not higher for its own patients"
    # check 2: Mann-Whitney = sklearn to 1e-9, on the class FARTHEST from 0.5 (a flipped label cannot hide near 0.5)
    sk = auc_per_class(t, P)
    k = int(np.argmax(np.abs(sk - 0.5)))
    assert abs(sk[k] - 0.5) > 0.2, f"{name}: no class is clearly away from 0.5, check 2 cannot detect a flip"
    mw = auc_mann_whitney(t == k, P[:, k])
    assert abs(mw - sk[k]) < 1e-9, f"{name}: Mann-Whitney {mw} vs sklearn {sk[k]}"
    # check 3: shuffled labels (seed 42) give about 0.5 per class and in the mean
    shuf = auc_per_class(np.random.default_rng(SEED).permutation(t), P)
    assert abs(shuf.mean() - 0.5) < 0.03 and (np.abs(shuf - 0.5) < 0.12).all(), f"{name}: shuffled AUCs {shuf}"
    print(f"[{name}] checks pass: column order, argmax=y_pred, direction, Mann-Whitney on {CLASS_NAMES[k]} "
          f"({mw:.6f} = {sk[k]:.6f}), shuffled macro {shuf.mean():.3f}")


def check_scored_set(ids, t, y_pred):
    """Check 4: our 1,756 are script 2's 1,756. Compared through script 2's SAVED confusion matrix (read-only)."""
    saved = pd.read_csv(CONFUSION_PATH, index_col=0).to_numpy()
    mine = confusion_matrix(t, y_pred, labels=LABELS)
    assert len(ids) == ms.N_SCORED and len(set(ids)) == ms.N_SCORED
    assert (mine == saved).all(), "confusion matrix from this scored set differs from script 2's saved one"
    print(f"[METABRIC] scored set matches script 2: {len(ids)} patients, confusion matrix identical to {CONFUSION_PATH}")


# ---------------------------------------------------------------- piece C: bootstrap and output
def boot_auc(t, P):
    """2,000 resamples of patients, seed 42. Returns (2.5th, 97.5th percentile) for 5 classes + macro, and skip count."""
    rng = np.random.default_rng(SEED)
    n = len(t)
    draws, skipped = [], 0
    for _ in range(N_BOOT):
        idx = rng.integers(0, n, n)
        tb = t[idx]
        counts = np.bincount(tb, minlength=5)
        if (counts == 0).any() or (counts == n).any():  # a class with no positive or no negative: AUC undefined
            skipped += 1
            continue
        a = auc_per_class(tb, P[idx])
        draws.append(np.append(a, a.mean()))
    low, high = np.percentile(np.array(draws), [2.5, 97.5], axis=0)
    return low, high, skipped


def summarise(t, P):
    point = auc_per_class(t, P)
    point = np.append(point, point.mean())
    low, high, skipped = boot_auc(t, P)
    n_pos = np.append(np.bincount(t, minlength=5), np.nan)
    n_neg = np.append(len(t) - np.bincount(t, minlength=5), np.nan)
    return point, low, high, n_pos, n_neg, skipped


def main():
    assert not OUT_PATH.exists(), f"{OUT_PATH} already exists; this script never overwrites"
    m_ids, m_t, m_P, m_pred = load_metabric()
    t_ids, t_t, t_P, t_pred = load_tcga()
    checks(m_ids, m_t, m_P, m_pred, "METABRIC")
    check_scored_set(m_ids, m_t, m_pred)
    checks(t_ids, t_t, t_P, t_pred, "TCGA")

    m = summarise(m_t, m_P)
    c = summarise(t_t, t_P)
    out = pd.DataFrame({
        "class": CLASS_NAMES + ["macro"],
        "metabric_auc": m[0], "metabric_low": m[1], "metabric_high": m[2],
        "metabric_n_pos": m[3], "metabric_n_neg": m[4],
        "tcga_auc": c[0], "tcga_low": c[1], "tcga_high": c[2],
        "tcga_n_pos": c[3], "tcga_n_neg": c[4],
        "diff_metabric_minus_tcga": m[0] - c[0],  # point values, not tested
    })
    out["seed"], out["n_boot"] = SEED, N_BOOT
    out["metabric_skipped_resamples"], out["tcga_skipped_resamples"] = m[5], c[5]
    out["headline_unchanged"] = ("The METABRIC headline is unchanged by this table: externally tested on METABRIC, "
                                 "macro-F1 0.64, does not transfer well.")
    out["evidence_label"] = ("post-hoc, descriptive; re-read METABRIC labels after scoring; no refit, no tuning; "
                             "see docs/posthoc_auc_rule.md")
    out.to_csv(OUT_PATH, index=False)
    print(out[["class", "metabric_auc", "metabric_low", "metabric_high", "tcga_auc", "tcga_low", "tcga_high",
               "diff_metabric_minus_tcga"]].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
