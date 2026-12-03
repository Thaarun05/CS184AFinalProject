import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from sklearn.metrics import log_loss
import time
from pathlib import Path
from src.data import load_xy
from sklearn.metrics import f1_score, recall_score, precision_score
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import Pipeline
from sklearn.feature_selection import SelectKBest, f_classif



X, y = load_xy(["mRNA"])

folds = pd.read_csv("results/folds.csv")

folds = folds.set_index("patient_id")
assert folds.index.is_unique, "a patient appears more than once"
assert set(folds.index) == set(y.index), "fold IDs and label IDs differ"
fold = folds.loc[y.index, "fold"]
assert fold.index.equals(y.index)


prep = Pipeline([
    ("impute", SimpleImputer(strategy="median")),
    ("scale", StandardScaler()),
    ("screen", SelectKBest(f_classif, k=2000))
])

train = fold != 0 

Xt = prep.fit_transform(X[train], y[train])

clf = LogisticRegression(solver="saga", l1_ratio=0.5, C=0.1, max_iter=50, warm_start=True, random_state=42)

history, epochs = [], 0
for step in range(20): # 20 chunks of 50 epochs = 1000 epochs total
    clf.fit(Xt, y[train])
    epochs += clf.n_iter_[0]
    w = clf.coef_ # one weight per subtype per gene --> 5 x 2000 = 10000 weights
    loss = log_loss(y[train], clf.predict_proba(Xt), normalize=False)
    objective = clf.C * loss + clf.l1_ratio * np.abs(w).sum() + (1 - clf.l1_ratio) / 2 * (w ** 2).sum()
    history.append({"epochs": epochs, "objective": objective,
                    "n_genes": (w != 0).any(axis=0).sum()})
    print(history[-1])

hist = pd.DataFrame(history)
hist.to_csv("results/mrna_convergence.csv", index=False)
hist.plot(x="epochs", y=["objective", "n_genes"], subplots=True, marker="o")
plt.savefig("results/mrna_convergence.png", dpi=150)