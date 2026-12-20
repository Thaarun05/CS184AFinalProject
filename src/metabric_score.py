"""Script 2 (docs/external_rule.md, sections 7 to 9): score the committed METABRIC predictions.

Nothing here opens a METABRIC file at import time. The labels are read only inside load_joined(),
which runs from the __main__ block. This script never changes a prediction.
"""
import numpy as np
import pandas as pd
from pathlib import Path
from sklearn.metrics import confusion_matrix, f1_score, precision_score, recall_score


LABELS = [0, 1, 2, 3, 4]
CLASS_NAMES = ["LumA", "Her2", "LumB", "Normal", "Basal"]
SEED = 42
N_BOOT = 2000

CLINICAL_PATH = "data/raw/METABRIC/brca_metabric/data_clinical_patient.txt"
PRED_PATH = "results/metabric/predictions.csv"
SHARED_SCORES_PATH = "results/metabric/tcga_shared_cv/modality_scores.csv"  # shared-gene TCGA CV (rule section 4)
ORIGINAL_SCORES_PATH = "results/modality_scores.csv"  # the 0.819 run on all 18,206 genes
OUT_DIR = Path("results/metabric")
LABEL_MAP = {"LumA": 0, "Her2": 1, "LumB": 2, "Normal": 3, "Basal": 4}
EXPECTED = {"LumA": 700, "LumB": 475, "Her2": 224, "Basal": 209,
            "Normal": 148, "claudin-low": 218, "NC": 6}  # rule section 1
N_SCORED = 1756  # the five-class subset (rule section 1)


def scores(t, p):
    macro = f1_score(t, p, labels=LABELS, average="macro", zero_division=0)
    rec = recall_score(t, p, labels=LABELS, average=None, zero_division=0)
    return np.concatenate([[macro], rec, [rec.mean()]])  # [macro-F1, five recalls, macro-recall]


def bootstrap(t, p):
    rng = np.random.default_rng(SEED)
    n = len(t)
    boot = []
    for _ in range(N_BOOT):
        idx = rng.integers(0, n, n)
        boot.append(scores(t[idx], p[idx]))
    return np.percentile(np.array(boot), [2.5, 97.5], axis=0)


def evaluate(t, p):
    point = scores(t, p)
    low, high = bootstrap(t, p)
    precision = precision_score(t, p, labels=LABELS, average=None, zero_division=0)
    cm = confusion_matrix(t, p, labels=LABELS)
    majority_f1 = scores(t, np.zeros_like(t))[0]
    return {"point": point, "low": low, "high": high,
            "precision": precision, "confusion": cm, "majority_f1": majority_f1}


def load_joined():
    """Predictions joined to CLAUDIN_SUBTYPE on patient ID (the only METABRIC clinical read)."""
    lab = pd.read_csv(CLINICAL_PATH, sep="\t", comment="#", dtype=str,
                      usecols=["PATIENT_ID", "CLAUDIN_SUBTYPE"], index_col="PATIENT_ID")
    pred = pd.read_csv(PRED_PATH, index_col="patient_id")
    assert lab.index.is_unique and pred.index.is_unique and len(pred) == 1980
    # sorted by patient ID, so the bootstrap (which resamples positions) is reproducible
    joined = pred.join(lab, how="left").sort_index()
    assert len(joined) == 1980 and joined["CLAUDIN_SUBTYPE"].notna().all()
    assert joined["CLAUDIN_SUBTYPE"].value_counts().to_dict() == EXPECTED
    return joined


def band(macro_f1):
    """Rule section 8; the unrounded point estimate picks the band."""
    if macro_f1 >= 0.77:
        return "transfers"
    if macro_f1 >= 0.65:
        return "transfers with loss"
    return "does not transfer well"


def score_joined(joined, out_dir, n_scored):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    summary_path = out_dir / "score_summary.csv"
    confusion_path = out_dir / "score_confusion_matrix.csv"
    claudin_path = out_dir / "claudin_low_predicted_counts.csv"
    for path in (summary_path, confusion_path, claudin_path):
        assert not path.exists(), f"{path} already exists; a rerun is allowed only for a bug (rule section 8)"

    # drop claudin-low and NC for scoring only (rule section 1)
    scored = joined[joined["CLAUDIN_SUBTYPE"].isin(LABEL_MAP)]
    assert len(scored) == n_scored, f"{len(scored)} scored patients, expected {n_scored}"
    t = scored["CLAUDIN_SUBTYPE"].map(LABEL_MAP).to_numpy()
    p = scored["y_pred"].to_numpy()
    r = evaluate(t, p)
    f1 = r["point"][0]

    # the two TCGA reference rows are read from files, never typed
    shared = pd.read_csv(SHARED_SCORES_PATH)
    shared = shared[shared["model"] == "elasticnet_k2000_shared"].iloc[0]
    original = pd.read_csv(ORIGINAL_SCORES_PATH)
    original = original[(original["model"] == "elasticnet_k2000") & (original["modality"] == "mRNA")].iloc[0]

    row = {"n_scored": len(scored), "seed": SEED, "n_boot": N_BOOT,
           "macro_f1": f1, "macro_f1_low": r["low"][0], "macro_f1_high": r["high"][0],
           "macro_recall": r["point"][6], "macro_recall_low": r["low"][6], "macro_recall_high": r["high"][6]}
    for i, name in enumerate(CLASS_NAMES):
        row[f"recall_{name}"] = r["point"][i + 1]
        row[f"recall_{name}_low"] = r["low"][i + 1]
        row[f"recall_{name}_high"] = r["high"][i + 1]
        row[f"precision_{name}"] = r["precision"][i]
    row["majority_macro_f1"] = r["majority_f1"]
    row["band"] = band(f1)
    row["wording"] = f"externally tested on METABRIC, macro-F1 {f1:.2f}, {band(f1)}"
    row["tcga_shared_macro_f1"] = shared["macro_f1"]
    row["tcga_shared_macro_f1_low"] = shared["macro_f1_low"]
    row["tcga_shared_macro_f1_high"] = shared["macro_f1_high"]
    row["tcga_original_macro_f1"] = original["macro_f1"]
    row["tcga_original_macro_f1_low"] = original["macro_f1_low"]
    row["tcga_original_macro_f1_high"] = original["macro_f1_high"]
    row["diff_external_minus_tcga_shared"] = f1 - shared["macro_f1"]  # point values, not tested
    row["diff_tcga_shared_minus_original"] = shared["macro_f1"] - original["macro_f1"]
    pd.DataFrame([row]).to_csv(summary_path, index=False)

    pd.DataFrame(r["confusion"], index=[f"true_{c}" for c in CLASS_NAMES],
                 columns=[f"pred_{c}" for c in CLASS_NAMES]).to_csv(confusion_path)

    # claudin-low description, kept apart from every score (rule section 1)
    cl = joined[joined["CLAUDIN_SUBTYPE"] == "claudin-low"]
    counts = cl["y_pred"].value_counts().reindex(LABELS, fill_value=0)
    pd.DataFrame({"class": CLASS_NAMES, "n_predicted": counts.to_numpy()}).to_csv(claudin_path, index=False)

    print(row["wording"])
    print(f"macro-F1 {f1:.4f} ({r['low'][0]:.4f} to {r['high'][0]:.4f}) | majority baseline {r['majority_f1']:.4f}")
    print(f"vs shared-gene TCGA CV {shared['macro_f1']:.4f}: difference {row['diff_external_minus_tcga_shared']:+.4f}")
    print(f"shared-gene TCGA CV minus 0.819 run: {row['diff_tcga_shared_minus_original']:+.4f}")
    return row


if __name__ == "__main__":
    score_joined(load_joined(), OUT_DIR, N_SCORED)
