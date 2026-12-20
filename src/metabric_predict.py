import hashlib
import joblib
import numpy as np
import pandas as pd
from pathlib import Path
from src.metabric_clean import load_raw, clean, zscore, align

MODEL_PATH = Path("results/metabric/final_model.joblib")
HASH_PATH = Path("results/metabric/final_model.sha256")

SHARED_GENES_PATH = "results/metabric/shared_genes.csv"


expected = HASH_PATH.read_text().split()[0]
actual = hashlib.sha256(MODEL_PATH.read_bytes()).hexdigest()
assert actual == expected, "final model file changed since its hash was committed"
model = joblib.load(MODEL_PATH)
print(type(model).__name__, model.n_features_in_)


def build_input(expr_path, n_patients, id_pattern):
    shared = list(pd.read_csv(SHARED_GENES_PATH)["gene"])
    raw = load_raw(expr_path, n_patients, id_pattern)
    X = align(zscore(clean(raw)), shared, model.feature_names_in_)
    assert X.shape == (n_patients, len(shared)) and X.index.is_unique
    assert not X.isna().any().any()
    return X


PROB_COLS = ["p_LumA", "p_Her2", "p_LumB", "p_Normal", "p_Basal"]  # same names and order as oof_predictions.csv


def predict(expr_path, out_path, n_patients, id_pattern):
    out_path = Path(out_path)
    assert not out_path.exists(), f"{out_path} already exists; predictions are never overwritten"
    X = build_input(expr_path, n_patients, id_pattern)

    # the patient IDs in the file header, read without any values (nrows=0)
    header = pd.read_csv(expr_path, sep="\t", nrows=0).columns.drop(["Hugo_Symbol", "Entrez_Gene_Id"])
    assert len(X) == n_patients and set(X.index) == set(header)

    assert list(model.classes_) == [0, 1, 2, 3, 4]
    proba = model.predict_proba(X)
    labels = model.predict(X)
    out = pd.DataFrame(proba, index=X.index, columns=PROB_COLS)
    out.insert(0, "y_pred", labels)

    # the four mechanical checks allowed by rule section 9 (the row count and ID checks are above)
    assert not out.isna().any().any()
    assert np.abs(proba.sum(axis=1) - 1).max() <= 1e-6
    assert (model.classes_[proba.argmax(axis=1)] == labels).all()

    out.to_csv(out_path, index_label="patient_id")
    print(f"wrote {len(out)} rows to {out_path}")
    return out



if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--expr", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--n-patients", type=int, default=1980)
    parser.add_argument("--id-pattern", default=r"MB-\d{4}")
    args = parser.parse_args()
    predict(args.expr, args.out, args.n_patients, args.id_pattern)



