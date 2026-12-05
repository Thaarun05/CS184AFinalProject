"""Inner out-of-fold probabilities for one modality (needed by Phase 6 fusion and Phase 7 calibration).

For each outer fold, take the setting that fold's grid search chose (fold_params.csv),
split the OUTER-TRAINING patients with the same inner 3-fold splitter as the tuning run,
fit on 2 parts and predict probabilities for the 3rd. Outer-test patients are never used.
Every outer-training patient gets exactly one probability vector per outer fold.

Outputs in results/<modality>_cv/: inner_oof_proba.csv, inner_fits.csv (convergence).
Run from the repo root:  python -m src.inner_oof mRNA
"""
import argparse

import pandas as pd
from joblib import Parallel, delayed

from src.nested_cv import (LABELS, MODALITIES, PROBA_COLS, cv_dir_for, inner_cv,
                           load_data, make_pipeline)


def fit_one(outer_fold, split, k, C, l1_ratio, max_iter, X_fit, y_fit, X_pred):
    """Fit one inner model and predict the held-out inner part."""
    pipe = make_pipeline(k, max_iter, C=C, l1_ratio=l1_ratio)
    pipe.fit(X_fit, y_fit)
    model = pipe.named_steps["model"]
    assert list(model.classes_) == LABELS
    return outer_fold, split, X_pred.index, pipe.predict_proba(X_pred), int(model.n_iter_[0]), max_iter


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("modality", choices=MODALITIES)
    parser.add_argument("--max-iter", type=int, default=None, help="override, for dry runs only")
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--out", default="results")
    args = parser.parse_args()

    cv_dir = cv_dir_for(args.out, args.modality)
    X, y, fold = load_data(args.modality)
    params = pd.read_csv(cv_dir / "fold_params.csv").set_index("fold")
    assert sorted(params.index) == sorted(fold.unique()), "fold_params does not cover every outer fold"

    jobs = []
    for f in sorted(fold.unique()):
        train_ids = y.index[fold != f]  # outer-training patients only
        X_tr, y_tr = X.loc[train_ids], y.loc[train_ids]
        p = params.loc[f]
        max_iter = args.max_iter or int(p["max_iter"])
        print(f"outer fold {f}: {len(train_ids)} training patients, C={p['C']}, "
              f"l1_ratio={p['l1_ratio']}, k={int(p['k'])}, max_iter={max_iter}", flush=True)
        for split, (a, b) in enumerate(inner_cv().split(X_tr, y_tr)):
            jobs.append((f, split, int(p["k"]), float(p["C"]), float(p["l1_ratio"]), max_iter,
                         X_tr.iloc[a], y_tr.iloc[a], X_tr.iloc[b]))

    print(f"{len(jobs)} inner fits", flush=True)
    results = Parallel(n_jobs=args.jobs, verbose=10)(delayed(fit_one)(*job) for job in jobs)

    tables, fits = [], []
    for f, split, ids, proba, n_iter, max_iter in results:
        t = pd.DataFrame(proba, index=ids, columns=PROBA_COLS)
        t.insert(0, "y_true", y.loc[ids].to_numpy())
        t.insert(0, "inner_split", split)
        t.insert(0, "fold", f)
        tables.append(t)
        fits.append({"fold": f, "inner_split": split, "n_fit": len(y.loc[fold != f]) - len(ids),
                     "n_pred": len(ids), "n_iter": n_iter, "converged": n_iter < max_iter})

    table = pd.concat(tables).rename_axis("patient_id").reset_index()
    for f in sorted(fold.unique()):
        ids = table.loc[table["fold"] == f, "patient_id"]
        assert ids.is_unique, f"a patient is predicted twice in outer fold {f}"
        assert set(ids) == set(y.index[fold != f]), f"outer fold {f}: not exactly the training patients"
        assert not set(ids) & set(y.index[fold == f]), f"outer fold {f}: a test patient leaked in"

    table.sort_values(["fold", "patient_id"]).to_csv(cv_dir / "inner_oof_proba.csv", index=False)
    fits = pd.DataFrame(fits).sort_values(["fold", "inner_split"])
    fits.to_csv(cv_dir / "inner_fits.csv", index=False)
    print(fits.to_string(index=False), flush=True)
    print("ALL DONE", flush=True)


if __name__ == "__main__":
    main()
