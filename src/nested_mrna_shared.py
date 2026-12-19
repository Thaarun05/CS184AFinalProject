"""Nested CV for PAM50 from mRNA with elastic-net logistic regression (PLAN 5.2, 5.3).

Outer folds come from results/folds.csv. The inner 3-fold search runs on outer-training
patients only. Run from the repo root:  python -m src.nested_mrna
"""
import argparse  # reads options typed after the command, like --max-iter 5000
import time  # gives us a stopwatch (time.perf_counter) to time each outer fold
import hashlib # computes the SHA-256 fingerprint of the saved fold 0 model file
import joblib  # saves the fitted fold 0 pipeline to disk, and loads it back for the plumbing check
from pathlib import Path  # Path objects make folder/file paths safe and easy to join

import numpy as np  # fast arrays; used for the bootstrap and for stacking numbers together
import pandas as pd  # tables (DataFrames) for patients, predictions and the saved CSVs
from sklearn.feature_selection import SelectKBest, f_classif  # SelectKBest keeps the k best genes; f_classif is the ANOVA F-test it scores them with
from sklearn.impute import SimpleImputer  # fills in missing values (does nothing here: our matrix has none)
from sklearn.linear_model import LogisticRegression  # the model itself: multinomial logistic regression
from sklearn.metrics import confusion_matrix, f1_score, precision_score, recall_score, accuracy_score  # the scoring functions we report
from sklearn.model_selection import GridSearchCV, StratifiedKFold  # GridSearchCV = try every setting with cross-validation; StratifiedKFold = the inner splitter
from sklearn.pipeline import Pipeline  # chains steps so each is fit on training rows only (prevents leakage)
from sklearn.preprocessing import StandardScaler  # rescales every gene to mean 0, standard deviation 1

from src.data import load_xy  # our own loader from src/data.py: returns the gene table X and the labels y

SEED = 42  # one seed used everywhere randomness appears (inner splits, solver, bootstrap) so reruns match
K_GENES = 2000  # how many genes the ANOVA screen keeps; chosen for speed, not by looking at scores
CLASS_NAMES = ["LumA", "Her2", "LumB", "Normal", "Basal"]  # subtype names in label order: 0=LumA, 1=Her2, 2=LumB, 3=Normal, 4=Basal
LABELS = [0, 1, 2, 3, 4]  # the integer labels in that same order; passed to scorers so their output order is fixed
# fixed before any outer score was seen (see results/leakage_audit.md)
GRID = {"model__C": [0.01, 0.1, 1.0], "model__l1_ratio": [0.2, 0.8]}  # settings to try; "model__" means "the step named model inside the Pipeline"; 3 x 2 = 6 combinations
N_BOOT = 2000  # how many resampled copies of the patients the bootstrap makes for the confidence intervals
SHARED_GENES_PATH = "results/metabric/shared_genes.csv"  # the genes shared between TCGA and METABRIC, found by src/metabric_overlap.py

parser = argparse.ArgumentParser()  # creates the object that knows which command-line options exist
parser.add_argument("--max-iter", type=int, default=5000)  # option: cap on epochs per fit (a smoke test can use 5 instead)
parser.add_argument("--jobs", type=int, default=8)  # option: how many fits to run at the same time on separate CPU cores
parser.add_argument("--out", default="results/metabric/tcga_shared_cv")  # option: folder to write outputs into (a dry run can point elsewhere)
args = parser.parse_args()  # reads what was typed on the command line; missing options get the defaults above

out = Path(args.out)  # turn the folder name into a Path object
cv_dir = out  # the sub-folder for this run's detailed outputs (the "/" joins path pieces)
assert out.resolve() != Path("results").resolve(), "out must not be results/ itself"
assert Path("results/mrna_cv").resolve() not in [out.resolve(), *out.resolve().parents], "out must not be results/mrna_cv or inside it"
cv_dir.mkdir(parents=True, exist_ok=True)  # create it; parents=True makes missing parent folders, exist_ok=True means no error if it already exists

# ---- data and folds, joined on patient ID ----
X, y = load_xy(["mRNA"])  # X: 671 patients x 18,206 mRNA genes, y: PAM50 label 0-4 per patient; both indexed by 12-character patient ID

shared = pd.read_csv(SHARED_GENES_PATH)["gene"]
assert len(shared) == 15455 and shared.is_unique, "shared gene list is not 15,455 unique symbols"
cols = ["mRNA__" + g for g in shared]
missing = [c for c in cols if c not in X.columns]
assert not missing, f"{len(missing)} shared genes not in X, e.g. {missing[:3]}"
X = X[cols]
assert list(X.columns) == cols and X.shape == (len(y), 15455), "gene order or shape changed"

folds = pd.read_csv("results/folds.csv").set_index("patient_id")  # the saved outer-fold assignment, with patient_id as the row key
assert folds.index.is_unique, "a patient appears more than once"  # each patient must have exactly one fold
assert set(folds.index) == set(y.index), "fold IDs and label IDs differ"  # the fold file and the labels must cover exactly the same patients
fold = folds.loc[y.index, "fold"]  # look up each patient's fold BY ID, in the same order as y (never by row position)
assert fold.index.equals(y.index)  # confirms the order matches y exactly, so masks built from fold line up with X and y

pipe = Pipeline([  # the full model recipe; every step is learned from the rows passed to fit() only
    ("impute", SimpleImputer(strategy="median")),  # step 1: replace blanks with each gene's training median (no blanks exist here)
    ("scale", StandardScaler()),  # step 2: z-score each gene using the training rows' mean and standard deviation
    ("screen", SelectKBest(f_classif, k=K_GENES)),  # step 3: keep the 2,000 genes whose means differ most between subtypes (uses labels, so it must stay inside the Pipeline)
    ("model", LogisticRegression(solver="saga", l1_ratio=0.5, C=0.1,  # step 4: the classifier; saga is the solver that supports elastic net; l1_ratio and C here are placeholders the grid overrides
                                 max_iter=args.max_iter, random_state=SEED)),  # max_iter = epoch cap; random_state = seed for the solver's random patient order
])

oof, fold_rows, search_tables, coef_tables = [], [], [], []  # four empty lists that collect, per outer fold: predictions, chosen settings, tuning results, nonzero weights

for k in sorted(fold.unique()):  # one pass per outer fold: k = 0, 1, 2, 3, 4 (k is the fold that is held out)
    train, test = fold != k, fold == k  # True/False masks by patient: train = every patient not in fold k, test = fold k
    assert not (train & test).any() and (train | test).all()  # no patient is in both sets, and every patient is in one of them
    print(f"=== outer fold {k}: {train.sum()} train, {test.sum()} test ===", flush=True)  # progress message; flush=True prints it immediately instead of waiting

    search = GridSearchCV(  # the tuner: tries each grid setting using inner cross-validation, then refits the best
        pipe, GRID, scoring="f1_macro",  # which recipe to tune, which settings to try, and the score used to compare them (macro-F1)
        cv=StratifiedKFold(n_splits=3, shuffle=True, random_state=SEED),  # inner splits: 3 folds keeping class proportions, shuffled with the seed
        n_jobs=args.jobs, refit=True, verbose=2,  # n_jobs = fits at the same time; refit=True retrains the best setting on ALL training patients; verbose=2 prints progress
    )
    start = time.perf_counter()  # read the stopwatch before training
    search.fit(X[train], y[train])  # run the whole search on training patients only; the test fold is never passed in
    seconds = time.perf_counter() - start  # elapsed time for this outer fold, in seconds

    best = search.best_estimator_  # the final Pipeline: best setting, retrained on all of this fold's training patients

    if k == 0:
        model_path = cv_dir / "fold0_pipeline.joblib"
        joblib.dump(best, model_path)
        digest = hashlib.sha256(model_path.read_bytes()).hexdigest()
        (cv_dir / "fold0_pipeline.sha256").write_text(f"{digest}  {model_path.name}\n")
        print(f"fold 0 pipeline saved, sha256 {digest}", flush=True)

    model = best.named_steps["model"]  # pull the fitted LogisticRegression out of that Pipeline by its step name
    assert list(model.classes_) == LABELS  # make sure the model's class order is 0-4, so probability columns match CLASS_NAMES

    proba = best.predict_proba(X[test])  # for each test patient, 5 probabilities (one per subtype); the Pipeline applies the training-fitted steps to the test rows
    table = pd.DataFrame(proba, index=y.index[test],  # build a table of those probabilities, with the test patients' IDs as the row labels
                         columns=[f"p_{name}" for name in CLASS_NAMES])  # column names p_LumA, p_Her2, p_LumB, p_Normal, p_Basal
    table.insert(0, "y_pred", best.predict(X[test]))  # add the predicted subtype (highest probability) as the first column
    table.insert(0, "y_true", y[test])  # add the true subtype as the first column (pushes y_pred to second)
    table.insert(0, "fold", k)  # add the fold number as the first column; final order: fold, y_true, y_pred, p_...
    oof.append(table)  # store this fold's predictions; after 5 folds every patient has exactly one out-of-fold prediction

    n_iter = int(model.n_iter_[0])  # epochs the final fit actually used (an array holding one number, so [0])
    fold_rows.append({  # record this fold's choices and diagnostics as one row of a table
        "fold": k,  # which outer fold this row describes
        "C": search.best_params_["model__C"],  # the C value the search chose (smaller = stronger penalty)
        "l1_ratio": search.best_params_["model__l1_ratio"],  # the l1_ratio the search chose (0 = all ridge, 1 = all lasso)
        "inner_macro_f1": search.best_score_,  # the best inner-CV macro-F1: a tuning score, not the final result
        "refit_n_iter": n_iter,  # epochs used by the final fit
        "refit_converged": n_iter < args.max_iter,  # True if it stopped before the cap, meaning the weights settled
        "n_genes": int((model.coef_ != 0).any(axis=0).sum()),  # genes with a nonzero weight for at least one subtype (coef_ is 5 x 2000)
        "seconds": seconds,  # how long this outer fold took
        "max_iter": args.max_iter,  # the epoch cap used, kept for the record
        "k": K_GENES,  # the number of genes the screen kept, kept for the record
        "seed": SEED,  # the seed, kept for the record
    })  # end of the row

    results = pd.DataFrame(search.cv_results_)  # the full tuning log: one row per grid setting with its inner scores and fit times
    results.insert(0, "outer_fold", k)  # label every row with the outer fold it came from
    search_tables.append(results.drop(columns="params"))  # drop the "params" column (a dict that does not save well to CSV) and store the rest

    # nonzero weights, kept for the later coefficient-stability step (PLAN 7.3)
    genes = X.columns[best.named_steps["screen"].get_support()]  # get_support() is True for the 2,000 kept genes; this picks their names out of X's columns
    weights = pd.DataFrame(model.coef_, index=CLASS_NAMES, columns=genes).T  # table of weights: rows = subtypes, columns = genes; .T flips it so rows = genes
    weights = weights.rename_axis("gene").reset_index().melt(  # name the gene column, then melt into a long table: one row per (gene, subtype) pair
        id_vars="gene", var_name="class", value_name="weight")  # keep "gene" as is; the subtype names go in "class" and the numbers in "weight"
    weights = weights[weights["weight"] != 0]  # keep only the nonzero weights (most are zero, which keeps the file small)
    weights.insert(0, "fold", k)  # label every row with the outer fold
    coef_tables.append(weights)  # store this fold's weights

    # save after every fold so a crash does not lose finished work
    pd.concat(oof).to_csv(cv_dir / "oof_predictions.csv", index_label="patient_id")  # stack the folds so far and save; index_label names the patient-ID column
    pd.DataFrame(fold_rows).to_csv(cv_dir / "fold_params.csv", index=False)  # save the chosen settings and diagnostics (index=False drops row numbers)
    pd.concat(search_tables).to_csv(cv_dir / "inner_search.csv", index=False)  # save the full tuning log
    pd.concat(coef_tables).to_csv(cv_dir / "coefficients.csv", index=False)  # save the nonzero weights
    print(f"fold {k} done in {seconds:.0f} s: {fold_rows[-1]}", flush=True)  # progress line with the time rounded to whole seconds and this fold's row

# ---- pooled out-of-fold scores ----
pooled = pd.concat(oof)  # stack the 5 folds' prediction tables into one table of 671 rows
assert pooled.index.is_unique and set(pooled.index) == set(y.index)  # every patient appears exactly once, and no one is missing
pooled = pooled.loc[y.index]  # reorder the rows to match y's patient order
y_true = pooled["y_true"].to_numpy()  # true labels as a plain array
y_pred = pooled["y_pred"].to_numpy()  # predicted labels as a plain array


def scores(t, p):  # a helper: given true labels t and predictions p, return 6 numbers in a fixed order
    macro = f1_score(t, p, labels=LABELS, average="macro", zero_division=0)  # F1 for each subtype, then their plain average; zero_division=0 scores an undefined class as 0
    rec = recall_score(t, p, labels=LABELS, average=None, zero_division=0)  # recall per subtype (average=None gives all 5), in label order
    return np.concatenate([[macro], rec])  # join into one array: [macro-F1, recall LumA, Her2, LumB, Normal, Basal]


point = scores(y_true, y_pred)  # the actual scores on all 671 pooled predictions
precision = precision_score(y_true, y_pred, labels=LABELS, average=None, zero_division=0)  # precision per subtype (reported as a point value only)

# bootstrap: resample patients from the pooled predictions, no refitting
rng = np.random.default_rng(SEED)  # a seeded random number generator, so the intervals are reproducible
n = len(y_true)  # number of patients (671)
boot = []  # will hold the scores from each resampled copy
for _ in range(N_BOOT):  # repeat 2,000 times (the underscore means we do not use the loop counter)
    idx = rng.integers(0, n, n)  # draw 671 patient positions at random WITH replacement (some patients repeat, some are left out)
    boot.append(scores(y_true[idx], y_pred[idx]))  # score that resampled set and keep the result
low, high = np.percentile(np.array(boot), [2.5, 97.5], axis=0)  # for each of the 6 scores, the 2.5th and 97.5th percentile across the 2,000 copies = a 95% interval

row = {"model": "elasticnet_k2000_shared", "modality": "mRNA", "n": n, "seed": SEED, "accuracy": accuracy_score(y_true, y_pred),  # start the results row: what model, which data, how many patients, which seed
       "macro_f1": point[0], "macro_f1_low": low[0], "macro_f1_high": high[0]}  # macro-F1 with its lower and upper interval ends (index 0 of the 6 scores)
for i, name in enumerate(CLASS_NAMES):  # go through the five subtypes; i = 0..4, name = LumA..Basal
    row[f"recall_{name}"] = point[i + 1]  # that subtype's recall (+1 because index 0 is macro-F1)
    row[f"recall_{name}_low"] = low[i + 1]  # lower end of its 95% interval
    row[f"recall_{name}_high"] = high[i + 1]  # upper end of its 95% interval
    row[f"precision_{name}"] = precision[i]  # that subtype's precision


# keep the other rows (majority baseline); replace only this model's row
path = out / "modality_scores.csv"  # the shared results table
new = pd.DataFrame([row])  # turn our one dict into a one-row table
if path.exists():  # if a results file is already there (it holds the majority baseline)...
    old = pd.read_csv(path)  # ...load it
    old = old[~((old["model"] == row["model"]) & (old["modality"] == row["modality"]))]  # drop any earlier row for this same model and modality (~ means "not"), so reruns replace instead of duplicating
    new = pd.concat([old, new], ignore_index=True)  # put the kept rows and the new row together; columns missing in the old rows become blank
new.to_csv(path, index=False)  # write the table back to disk

pd.DataFrame(confusion_matrix(y_true, y_pred, labels=LABELS),  # count patients for every (true subtype, predicted subtype) pair; rows = true, columns = predicted
             index=[f"true_{c}" for c in CLASS_NAMES],  # label the rows true_LumA ... true_Basal
             columns=[f"pred_{c}" for c in CLASS_NAMES]).to_csv(cv_dir / "confusion_matrix.csv")  # label the columns pred_LumA ... pred_Basal, then save
print("ALL DONE", flush=True)  # final message so the log shows the script reached the end
