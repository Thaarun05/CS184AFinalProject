"""Plumbing check (docs/external_rule.md, section 9). TCGA only; METABRIC is not read.

All 671 TCGA patients, shared genes only, are written to a temporary file in the
METABRIC layout (rows and columns shuffled, a random positive scale and offset per
gene, seed 42). The same load, clean, zscore and align code that script 1 will use
runs on it, and the saved fold 0 pipeline predicts. For fold 0's 135 test patients
the classes must equal the saved ones exactly and the probabilities must match
within 1e-6.
"""
from pathlib import Path
import hashlib

import joblib
import numpy as np
import pandas as pd
import pytest

from src.metabric_clean import load_raw, clean, zscore, align

ROOT = Path(__file__).resolve().parents[1]
MRNA = ROOT / "data/processed/mRNA_original.parquet"
CV = ROOT / "results/metabric/tcga_shared_cv"
PROB_COLS = ["p_LumA", "p_Her2", "p_LumB", "p_Normal", "p_Basal"]
TCGA_ID = r"TCGA-\w{2}-\w{4}"


def write_disguised(path, shared):
    """Write TCGA (shared genes) as a METABRIC-layout tab-separated file."""
    tcga = pd.read_parquet(MRNA)
    genes = tcga[shared].T                                   # genes x patients
    rng = np.random.default_rng(42)
    scale = pd.Series(rng.uniform(0.1, 3.0, len(genes)), index=genes.index)
    offset = pd.Series(rng.uniform(4, 14, len(genes)), index=genes.index)
    genes = genes.mul(scale, axis=0).add(offset, axis=0)     # per-gene scale and offset
    genes = genes.sample(frac=1, random_state=42)            # shuffle gene rows
    genes = genes.sample(frac=1, random_state=42, axis=1)    # shuffle patient columns
    genes.insert(0, "Entrez_Gene_Id", 0)                     # dummy column, load_raw drops it
    genes.index.name = "Hugo_Symbol"
    genes.to_csv(path, sep="\t")                             # default float output, no rounding
    return tcga.index


@pytest.mark.skipif(not MRNA.exists(), reason="data/processed/mRNA_original.parquet is missing; the raw and processed data are not committed")
def test_plumbing_fold0_matches_saved_predictions(tmp_path):
    shared = pd.read_csv(ROOT / "results/metabric/shared_genes.csv")["gene"].tolist()
    assert len(shared) == 15455

    # the saved model must be the file whose hash was recorded
    model_path = CV / "fold0_pipeline.joblib"
    recorded = (CV / "fold0_pipeline.sha256").read_text().split()[0]
    assert hashlib.sha256(model_path.read_bytes()).hexdigest() == recorded
    pipe = joblib.load(model_path)
    assert list(pipe.classes_) == [0, 1, 2, 3, 4]

    # disguised file, then the real loading code
    fake = tmp_path / "fake_metabric_layout.txt"
    tcga_ids = write_disguised(fake, shared)
    raw = load_raw(fake, n_patients=671, id_pattern=TCGA_ID)
    assert list(raw.columns) != list(tcga_ids)               # patient columns really are shuffled
    log = {}
    cleaned = clean(raw, log)
    assert log["after_sd_filter"] == 15455                   # nothing dropped, nothing merged
    z = zscore(cleaned)
    X = align(z, shared, pipe.feature_names_in_)
    assert X.shape == (671, 15455)
    assert X.index.is_unique and set(X.index) == set(tcga_ids)

    # predict for all 671, then compare fold 0 only, joined on patient ID
    pred = pd.DataFrame(pipe.predict_proba(X), index=X.index, columns=PROB_COLS)
    pred["y_pred"] = pipe.predict(X)

    folds = pd.read_csv(ROOT / "results/folds.csv")
    fold0_ids = folds.loc[folds["fold"] == 0, "patient_id"]
    assert len(fold0_ids) == 135
    saved = pd.read_csv(CV / "oof_predictions.csv").set_index("patient_id")
    assert set(saved.index[saved["fold"] == 0]) == set(fold0_ids)

    got = pred.loc[fold0_ids]
    want = saved.loc[fold0_ids]
    assert (got["y_pred"] == want["y_pred"]).all()
    max_prob_diff = np.abs(got[PROB_COLS].to_numpy() - want[PROB_COLS].to_numpy()).max()
    print("fold 0 patients:", len(fold0_ids), "max probability difference:", max_prob_diff)
    assert max_prob_diff <= 1e-6
