import pandas as pd
import joblib
import hashlib
import json
import sys
import numpy as np
import scipy
import sklearn
from src.metabric_clean import align
from src.data import load_xy
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GridSearchCV, StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from pathlib import Path


SEED = 42
SHARED_GENES_PATH = "results/metabric/shared_genes.csv"
K_GENES = 2000
MAX_ITER = 5000
GRID = {"model__C": [0.01, 0.1, 1.0], "model__l1_ratio": [0.2, 0.8]}

X, y = load_xy(["mRNA"])
shared = pd.read_csv(SHARED_GENES_PATH)["gene"]
cols = ["mRNA__" + g for g in shared]
X = X[cols]

assert len(shared) == 15455 and shared.is_unique
assert X.shape == (671, 15455) and list(X.columns) == cols
assert X.index.equals(y.index) and X.index.is_unique

# print("shared:", len(shared), "unique:", shared.is_unique)
# print("X shape:", X.shape)
# print("y length:", len(y))
# print(y.value_counts().sort_index())

# unfitted pipeline and the search
pipe = Pipeline([
    ("impute", SimpleImputer(strategy="median")),
    ("scale", StandardScaler()),
    ("screen", SelectKBest(f_classif, k=K_GENES)),
    ("model", LogisticRegression(solver="saga", l1_ratio=0.5, C=0.1, max_iter=MAX_ITER, random_state=SEED))
])

search = GridSearchCV(
    pipe, GRID, scoring="f1_macro",
    cv=StratifiedKFold(n_splits=3, shuffle=True, random_state=SEED),
    n_jobs=8, refit=True
)

print(search.scoring, search.cv, search.refit, search.n_jobs)
# print(len(GRID["model__C"]) * len(GRID["model__l1_ratio"]), "settings;", search.cv.get_n_splits(), "inner folds")


# protocol check against the fold 0 pipeline
fold0 = joblib.load("results/metabric/tcga_shared_cv/fold0_pipeline.joblib")
a, b = fold0.get_params(), pipe.get_params()

assert a.keys() == b.keys()
step_names = {"steps", "impute", "scale", "screen", "model"}
diffs = {k: (a[k], b[k]) for k in a if k not in step_names and repr(a[k]) != repr(b[k])}
assert set(diffs) == {"model__C", "model__l1_ratio"}, diffs
# print(diffs)
# Path("results/metabric/final_model_param_diff.txt").write_text(f"{diffs}\n")


# fit the model
search.fit(X, y)
best = search.best_estimator_
model = best.named_steps["model"]
assert list(model.classes_) == [0, 1, 2, 3, 4]

print(search.best_params_, search.best_score_, int(model.n_iter_[0]))
print(pd.DataFrame(search.cv_results_)[
    ["param_model__C", "param_model__l1_ratio", "mean_test_score", "rank_test_score"]])


# save model and its hash
OUT = Path("results/metabric")
model_path = OUT / "final_model.joblib"
joblib.dump(best, model_path)
digest = hashlib.sha256(model_path.read_bytes()).hexdigest()
(OUT / "final_model.sha256").write_text(f"{digest}  {model_path.name}\n")
print(digest)


# feature-name check: align() on a made-up frame, no METABRIC data is read
dummy = pd.DataFrame(0.0, index=list(shared), columns=["d0", "d1"])
check = align(dummy, list(shared), best.feature_names_in_)
assert list(check.columns) == list(best.feature_names_in_)
assert len(best.feature_names_in_) == 15455

# final_model.json
CLASS_NAMES = ["LumA", "Her2", "LumB", "Normal", "Basal"]
nonzero = (model.coef_ != 0).sum(axis=1)
info = {
    "sha256": digest,
    "C": search.best_params_["model__C"],
    "l1_ratio": search.best_params_["model__l1_ratio"],
    "best_inner_macro_f1_tuning_score_not_a_result": float(search.best_score_),
    "n_iter": int(model.n_iter_[0]),
    "max_iter": MAX_ITER,
    "nonzero_coefficients_per_class": {n: int(c) for n, c in zip(CLASS_NAMES, nonzero)},
    "n_features": len(best.feature_names_in_),
    "classes": [int(c) for c in model.classes_],
    "versions": {
        "python": sys.version.split()[0],
        "sklearn": sklearn.__version__,
        "pandas": pd.__version__,
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "joblib": joblib.__version__,
    },
}
(OUT / "final_model.json").write_text(json.dumps(info, indent=2))
print(json.dumps(info, indent=2))