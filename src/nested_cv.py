"""Nested CV for PAM50 from one omics modality (PLAN 5.5).

Same protocol as src/nested_mrna.py (which stays unchanged): impute, scale,
SelectKBest(f_classif, k=min(2000, n_features)), elastic-net logistic regression,
inner 3-fold grid search on outer-training patients only, outer folds from
results/folds.csv. Also holds the shared helpers used by inner_oof.py and
shuffle_check.py.

Run from the repo root:  python -m src.nested_cv miRNA
"""
import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import confusion_matrix, f1_score, precision_score, recall_score
from sklearn.model_selection import GridSearchCV, StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

from src.data import load_xy

SEED = 42
MAX_K = 2000
CLASS_NAMES = ["LumA", "Her2", "LumB", "Normal", "Basal"]
LABELS = [0, 1, 2, 3, 4]
PROBA_COLS = [f"p_{name}" for name in CLASS_NAMES]
GRID = {"model__C": [0.01, 0.1, 1.0], "model__l1_ratio": [0.2, 0.8]}  # same as mRNA
N_BOOT = 2000
MODALITIES = ["mRNA", "miRNA", "Methy", "CNV"]


# ---------------- shared helpers ----------------
def cv_dir_for(out, modality):
    """Folder for one modality's outputs, lower case to match results/mrna_cv/."""
    return Path(out) / f"{modality.lower()}_cv"


def inner_cv():
    """The inner splitter. An integer seed makes it give the same splits every call."""
    return StratifiedKFold(n_splits=3, shuffle=True, random_state=SEED)


def load_data(modality):
    """X, y for one modality and each patient's outer fold, joined by patient ID."""
    X, y = load_xy([modality])
    folds = pd.read_csv("results/folds.csv").set_index("patient_id")
    assert folds.index.is_unique, "a patient appears more than once"
    assert set(folds.index) == set(y.index), "fold IDs and label IDs differ"
    fold = folds.loc[y.index, "fold"]
    assert fold.index.equals(y.index)
    return X, y, fold


def choose_k(n_features):
    return min(MAX_K, n_features)


def make_pipeline(k, max_iter, C=0.1, l1_ratio=0.5):
    """Impute, scale, ANOVA screen, elastic-net logistic regression. Every step is
    learned only from the rows passed to fit()."""
    return Pipeline([
        ("impute", SimpleImputer(strategy="median")), # replace any missing values (NaN) in dataset and fills with median of feature column (only training rows)
        ("scale", StandardScaler()), # standardizes every feature to have mean 0 and std 1 (z-score normalization) (only training rows)
        ("screen", SelectKBest(f_classif, k=k)), # filter down to k best features, uses ANOVA F-test to score and keep highest scoring features
        ("model", LogisticRegression(solver="saga", l1_ratio=l1_ratio, C=C,
                                     max_iter=max_iter, random_state=SEED)), # saga optimizer
    ])


def _scores(t, p):
    macro = f1_score(t, p, labels=LABELS, average="macro", zero_division=0)
    rec = recall_score(t, p, labels=LABELS, average=None, zero_division=0)
    return np.concatenate([[macro], rec])


def pooled_scores(y_true, y_pred):
    """Point scores, bootstrap 95% intervals (resampling patients, no refit) and precision.
    Returns a dict with macro_f1 (+ low/high), recall_<class> (+ low/high), precision_<class>."""
    y_true, y_pred = np.asarray(y_true), np.asarray(y_pred)
    point = _scores(y_true, y_pred)
    precision = precision_score(y_true, y_pred, labels=LABELS, average=None, zero_division=0)
    rng = np.random.default_rng(SEED)
    n = len(y_true)
    boot = [_scores(y_true[idx], y_pred[idx])
            for idx in (rng.integers(0, n, n) for _ in range(N_BOOT))]
    low, high = np.percentile(np.array(boot), [2.5, 97.5], axis=0)
    row = {"macro_f1": point[0], "macro_f1_low": low[0], "macro_f1_high": high[0]}
    for i, name in enumerate(CLASS_NAMES):
        row[f"recall_{name}"] = point[i + 1]
        row[f"recall_{name}_low"] = low[i + 1]
        row[f"recall_{name}_high"] = high[i + 1]
        row[f"precision_{name}"] = precision[i]
    return row


def write_score_row(out, row):
    """Add or replace this model+modality row in modality_scores.csv; keep all other rows."""
    path = Path(out) / "modality_scores.csv"
    new = pd.DataFrame([row])
    if path.exists():
        old = pd.read_csv(path)
        same = (old["model"] == row["model"]) & (old["modality"] == row["modality"])
        new = pd.concat([old[~same], new], ignore_index=True)
    new.to_csv(path, index=False)
    check = pd.read_csv(path)
    assert (check["model"] == "majority").any(), "majority row lost"
    assert ((check["model"] == "elasticnet_k2000") & (check["modality"] == "mRNA")).any(), "mRNA row lost"


# ---------------- nested CV for one modality ----------------
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("modality", choices=["miRNA", "Methy", "CNV"])  # mRNA is done (nested_mrna.py)
    parser.add_argument("--max-iter", type=int, default=5000)
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--out", default="results")
    args = parser.parse_args()

    cv_dir = cv_dir_for(args.out, args.modality)
    cv_dir.mkdir(parents=True, exist_ok=True)

    X, y, fold = load_data(args.modality)
    k = choose_k(X.shape[1])
    print(f"{args.modality}: {X.shape[0]} patients x {X.shape[1]} features; k={k}", flush=True)
    if k == X.shape[1]:
        print(f"k equals the number of features, so the screen keeps all {k} (no-op)", flush=True)

    pipe = make_pipeline(k, args.max_iter)
    oof, fold_rows, search_tables, coef_tables = [], [], [], []

    for f in sorted(fold.unique()):
        train, test = fold != f, fold == f
        assert not (train & test).any() and (train | test).all()
        print(f"=== outer fold {f}: {train.sum()} train, {test.sum()} test ===", flush=True)

        '''
        pipe: the preprocessing and elastic-net model pipeline.
        GRID: tries six parameter combinations:
        C: 0.01, 0.1, 1.0
        l1_ratio: 0.2, 0.8
        scoring="f1_macro": averages F1 equally across all five PAM50 classes.
        cv=inner_cv(): splits the outer-training patients into three stratified inner folds.
        n_jobs: runs folds/parameter combinations on multiple CPU processes.
        refit=True: after selecting the best parameters, retrains the pipeline on all outer-training patients.
        verbose=2: prints detailed grid-search progress.
        Each outer fold therefore tests:

        6 parameter combinations
        3 inner folds
        18 model fits
        5 outer folds overall, producing up to 90 inner fits
        '''
        search = GridSearchCV(pipe, GRID, scoring="f1_macro", cv=inner_cv(),
                              n_jobs=args.jobs, refit=True, verbose=2) 
        
        start = time.perf_counter()
        search.fit(X[train], y[train])  # test rows never reach fit
        seconds = time.perf_counter() - start

        best = search.best_estimator_
        model = best.named_steps["model"]
        assert list(model.classes_) == LABELS

        table = pd.DataFrame(best.predict_proba(X[test]), index=y.index[test], columns=PROBA_COLS)
        table.insert(0, "y_pred", best.predict(X[test]))
        table.insert(0, "y_true", y[test])
        table.insert(0, "fold", f)
        oof.append(table)

        n_iter = int(model.n_iter_[0])
        fold_rows.append({
            "fold": f, "C": search.best_params_["model__C"],
            "l1_ratio": search.best_params_["model__l1_ratio"],
            "inner_macro_f1": search.best_score_, "refit_n_iter": n_iter,
            "refit_converged": n_iter < args.max_iter,
            "n_genes": int((model.coef_ != 0).any(axis=0).sum()),
            "seconds": seconds, "max_iter": args.max_iter, "k": k, "seed": SEED,
        })

        results = pd.DataFrame(search.cv_results_)
        results.insert(0, "outer_fold", f)
        search_tables.append(results.drop(columns="params"))

        features = X.columns[best.named_steps["screen"].get_support()]
        weights = pd.DataFrame(model.coef_, index=CLASS_NAMES, columns=features).T
        weights = weights.rename_axis("gene").reset_index().melt(
            id_vars="gene", var_name="class", value_name="weight")
        weights = weights[weights["weight"] != 0]
        weights.insert(0, "fold", f)
        coef_tables.append(weights)

        # save after every fold so a crash keeps finished work
        pd.concat(oof).to_csv(cv_dir / "oof_predictions.csv", index_label="patient_id")
        pd.DataFrame(fold_rows).to_csv(cv_dir / "fold_params.csv", index=False)
        pd.concat(search_tables).to_csv(cv_dir / "inner_search.csv", index=False)
        pd.concat(coef_tables).to_csv(cv_dir / "coefficients.csv", index=False)
        print(f"fold {f} done in {seconds:.0f} s: {fold_rows[-1]}", flush=True)

    pooled = pd.concat(oof)
    assert pooled.index.is_unique and set(pooled.index) == set(y.index)
    pooled = pooled.loc[y.index]

    row = {"model": f"elasticnet_k{k}", "modality": args.modality, "n": len(pooled), "seed": SEED}
    row.update(pooled_scores(pooled["y_true"], pooled["y_pred"]))
    write_score_row(args.out, row)

    pd.DataFrame(confusion_matrix(pooled["y_true"], pooled["y_pred"], labels=LABELS),
                 index=[f"true_{c}" for c in CLASS_NAMES],
                 columns=[f"pred_{c}" for c in CLASS_NAMES]).to_csv(cv_dir / "confusion_matrix.csv")
    print("ALL DONE", flush=True)


if __name__ == "__main__":
    main()
