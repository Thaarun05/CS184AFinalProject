import pandas as pd
import time
from pathlib import Path
from src.data import load_xy
from sklearn.metrics import f1_score, recall_score, precision_score
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import Pipeline
from sklearn.feature_selection import SelectKBest, f_classif # for screening before nested CV


X, y = load_xy(["mRNA"])
folds = pd.read_csv("results/folds.csv")

# print(X.shape, y.shape)
# print(y.value_counts().sort_index())
# print(folds.head())
# print(folds.dtypes)

# print(len(folds), folds["patient_id"].nunique())
# print(folds["fold"].value_counts().sort_index())

folds = folds.set_index("patient_id")
assert folds.index.is_unique, "a patient appears more than once"
assert set(folds.index) == set(y.index), "fold IDs and label IDs differ"
fold = folds.loc[y.index, "fold"]
assert fold.index.equals(y.index)



# # 1.) Baseline: Majority Model
# pred = pd.Series(index=y.index, dtype="Int64") # empty prediction solt for each patient
# for k in sorted(fold.unique()): # one pass per outer fold, 0 to 4
#     # true false series indexed by patient id
#     train = fold != k
#     test = fold == k # k is the test fold
#     majority = y[train].mode()[0] # most common label among training patients only, take first (smallest) label
#     # print(f"y[train].mode(): {y[train].mode()}, majority: {majority}")
#     pred.loc[test] = majority # fill only this fold's test patients
#     # print(k, train.sum(), test.sum(), majority) # train + test = 671

# # precision = TP/(TP + FP) --> hits/predicted_positives --> when false alarms are costly
# # recall = TP/(TP + FN) --> hits/actual_positives --> when missing positive cases is costly
# # F1 = 2 x (precision x recall)/(precision + recall)

# assert pred.notna().all()
# pred = pred.astype(int)
# macro_f1 = f1_score(y, pred, average="macro", zero_division=0)
# recall = recall_score(y, pred, labels = [0, 1, 2, 3, 4], average=None, zero_division=0) # true positive rate TP/(TP + FN)
# precision = precision_score(y, pred, labels=[0, 1, 2, 3, 4], average=None, zero_division=0) # TP/predicted_positives
# # print(f"macro: {macro_f1}, recall: {recall}")

# modality_scores = {
#     "model": "majority",
#     "modality": "none",
#     "n": len(y),
#     "seed": 42,
#     "macro_f1": macro_f1
# }

# class_names = ["LumA", "Her2", "LumB", "Normal", "Basal"]
# for name, r, p in zip(class_names, recall, precision):
#     modality_scores[f"recall_{name}"] = r
#     modality_scores[f"precision_{name}"] = p

# rows = [modality_scores]
# # print(rows)

# pd.DataFrame(rows).to_csv("results/modality_scores.csv", index=False)




# 2.) Elastic Net Fit
# Multinomical logistic regression with elastic net penalty
# takes one patient's feature values and outputs probabilites for each class target
# score each class: each class has its own weight for every gene plus intercept -->: $$z_k = b_k + w_{k,1}x_1 + w_{k,2}x_2 + \dots + w_{k,18206}x_{18206}$$
    # positive weight --> higher expression pushes towards class k, negative weight --> pushes away, zero --> gene is ignored for that class
# turn scores into probabilities with softmax --> $p_k = e^{z_k} / \sum_j e^{z_j}$
# prediction is class with highest probability
# training looks for weights that minimize loss function for logistic regression with elastic net regularization --> $$C \sum_{\text{patients}} -\log(p_{\text{true class}}) \;+\; \text{l1\_ratio}\sum|w| \;+\; \frac{1-\text{l1\_ratio}}{2}\sum w^2$$
    # lasso and ridge penalty:                                                                                       (log loss --> large when true class gets low probability)             penalty of large weights --> prevents overfitting
        # If l1_ratio = 1, the second half disappears, leaving pure L1 (Lasso) regularization --> sets many weights to exactly 0.
        # If l1_ratio = 0, the first half disappears, leaving pure L2 (Ridge) regularization --> shrinks all weights but no weights become exactly zero.

# Pipeline chains steps into one object (name, object) to retrieve later
# SimpleImputer(strat="median") learns each gene's median and uses it to fill blanks
# StandardScaler() learns each gene's mean and SD, then computes Z score --> z = (x - mean)/SD 
# LogisticRegression settings --> solver = "saga" --> Stochastic average gradient --> algorithm that finds the weight
    # start from zero and repeatedly
        # picks training patient and computes gradient (direction weights should move to reduce that patient's loss)
        # corrects it using stored previos gradient for that patient and the average over all patients --> makes step less noisy
        # takes step, then apply penalty; L1 sets very small weights to exactly zero
    # l1_ration = 0.5 splits penalty between L2 and L1 regularization --> elastic net
    # C multiplies loss term --> small C, strong penalty (risk of underfitting); large C, weak penalty (risk of overfitting)
    # max_iter --> number of epochs (pass through all patients)



train = fold != 0 # all patients where fold != 0 (training patients)

# v = X[train].var() # variance of each gene, training patients only
# print(v.describe())



pipe = Pipeline([
    ("impute", SimpleImputer(strategy="median")),
    ("scale", StandardScaler()),
    ("screen", SelectKBest(f_classif, k=2000)), # keeps only k highest scoring columns (num of genes kept), f_classif --> anova f-test scoring function
    ("model", LogisticRegression(solver="saga", l1_ratio=0.5, C=0.1, max_iter=5000, random_state=42)),
])


start = time.perf_counter()
pipe.fit(X[train], y[train])
seconds = time.perf_counter() - start

model = pipe.named_steps["model"]
n_iter = model.n_iter_[0]
converged = n_iter < model.max_iter
n_genes = (model.coef_ != 0).any(axis=0).sum()
print(seconds, n_iter, converged, n_genes)

timing = {
    "fold": 0, # held-out fold
    "n_train": train.sum(),
    "n_features": X.shape[1],
    "k": pipe.named_steps["screen"].k,
    "C": model.C,
    "l1_ratio": model.l1_ratio,
    "max_iter": model.max_iter,
    "seed": model.random_state,
    "seconds": seconds,
    "n_iter": n_iter,
    "converged": converged,
    "n_genes": n_genes,
}

path = Path("results/mrna_timing_2.csv")
# append a new row each run; write the header only when the file is new
pd.DataFrame([timing]).to_csv(path, mode="a", header=not path.exists(), index=False)