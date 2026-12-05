"""Label-shuffle check (PLAN 5.4): the mRNA pipeline on permuted PAM50 labels.

If nothing leaks, pooled out-of-fold macro-F1 against the shuffled labels is near chance,
far below the real 0.819. One fixed setting, no grid, nothing retuned afterwards.
Outputs: results/shuffle_check.csv, results/shuffle_check_folds.csv.
Run from the repo root:  python -m src.shuffle_check
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from sklearn.metrics import accuracy_score, f1_score

from src.nested_cv import LABELS, SEED, load_data, make_pipeline, pooled_scores

K, C, L1_RATIO = 2000, 0.1, 0.2  # fixed; see results/leakage_audit.md


def fit_fold(f, X_tr, y_tr, X_te, max_iter):
    pipe = make_pipeline(K, max_iter, C=C, l1_ratio=L1_RATIO)
    pipe.fit(X_tr, y_tr)
    model = pipe.named_steps["model"]
    assert list(model.classes_) == LABELS
    return f, X_te.index, pipe.predict(X_te), int(model.n_iter_[0])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-iter", type=int, default=5000)
    parser.add_argument("--jobs", type=int, default=5)
    parser.add_argument("--out", default="results")
    args = parser.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    X, y, fold = load_data("mRNA")
    rng = np.random.default_rng(SEED)
    y_shuf = pd.Series(rng.permutation(y.to_numpy()), index=y.index, name="Label")  # values move, IDs stay
    assert (y_shuf.value_counts().sort_index() == y.value_counts().sort_index()).all()
    print(f"labels unchanged by the shuffle: {(y_shuf == y).mean():.3f} of patients", flush=True)

    jobs = [(f, X[fold != f], y_shuf[fold != f], X[fold == f], args.max_iter)
            for f in sorted(fold.unique())]
    results = Parallel(n_jobs=args.jobs, verbose=10)(delayed(fit_fold)(*job) for job in jobs)

    pred = pd.Series(index=y.index, dtype="Int64")
    fold_rows = []
    for f, ids, p, n_iter in results:
        pred.loc[ids] = p
        fold_rows.append({"fold": f, "n_test": len(ids), "n_iter": n_iter,
                          "converged": n_iter < args.max_iter,
                          "macro_f1": f1_score(y_shuf.loc[ids], p, labels=LABELS, average="macro", zero_division=0)})
    assert pred.notna().all()
    pred = pred.astype(int)

    row = {"check": "label_shuffle", "modality": "mRNA", "k": K, "C": C, "l1_ratio": L1_RATIO,
           "max_iter": args.max_iter, "seed": SEED, "n": len(y),
           "accuracy": accuracy_score(y_shuf, pred)}
    row.update(pooled_scores(y_shuf, pred))
    pd.DataFrame([row]).to_csv(out / "shuffle_check.csv", index=False)
    pd.DataFrame(fold_rows).sort_values("fold").to_csv(out / "shuffle_check_folds.csv", index=False)
    print("ALL DONE", flush=True)


if __name__ == "__main__":
    main()
