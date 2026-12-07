"""Make slide figures and slide-number tables from files already on disk (pilot).

Written by Claude Code at the student's explicit request (an exception to tutor
mode, like src/nested_mrna.py). It fits no model and reruns nothing: every number
comes from a file in results/ or data/processed/. The PCA in fig_data.png is a
visualization only and is not used for training.

Run from the repo root:
    python -m src.make_figures            # stage 1 and stage 2
    python -m src.make_figures --stage 1  # figures 1-4 and results/slide_numbers.csv
    python -m src.make_figures --stage 2  # results/top_classifier_genes.csv and fig_classifier_genes.png
"""

import argparse  # reads the --stage option from the command line
from pathlib import Path  # file paths that work on any operating system

import matplotlib  # plotting library; imported first so the backend can be set
matplotlib.use("Agg")  # draw to files only, no window (works without a display)
import matplotlib.pyplot as plt  # the figure / axes interface
import numpy as np  # arrays and math
import pandas as pd  # tables
from sklearn.decomposition import PCA  # principal component analysis, for the visualization only

# ------------------------------------------------------------------ paths
RESULTS = Path("results")  # every result file lives here
FIG_DIR = RESULTS / "figures"  # all PNGs go here
COHORT = Path("data/processed/cohort.csv")  # one row per patient: label and subtype name
MRNA = Path("data/processed/mRNA_original.parquet")  # patients x genes, z-scored upstream
CONVERGENCE = RESULTS / "mrna_convergence.csv"  # saved by src/plot_convergence.py (epochs, objective, n_genes)
INNER_SEARCH = RESULTS / "mrna_cv/inner_search.csv"  # GridSearchCV results, one row per outer fold x setting
MODALITY_SCORES = RESULTS / "modality_scores.csv"  # macro-F1, recall and CIs per modality
SHUFFLE = RESULTS / "shuffle_check.csv"  # the label-shuffle check
CONFUSION = RESULTS / "mrna_cv/confusion_matrix.csv"  # pooled out-of-fold confusion matrix for mRNA
OOF = RESULTS / "mrna_cv/oof_predictions.csv"  # per-patient out-of-fold predictions (to cross-check accuracy)
REDISCOVERY = RESULTS / "rediscovery_results.csv"  # final ranks of the four held-out targets
SINGLE_SIGNAL = RESULTS / "single_signal_ranks.csv"  # each target's rank under each signal alone
COEFS = RESULTS / "mrna_cv/coefficients.csv"  # nonzero weights of each outer fold's final mRNA fit
TARGET_RANKS = {g: RESULTS / f"target_ranks_{g}.csv" for g in ["basal", "luminal", "her2"]}  # full rankings per group

# ------------------------------------------------------------------ fixed constants
CLASS_NAMES = ["LumA", "Her2", "LumB", "Normal", "Basal"]  # label order 0..4 (PROJECT_CONTEXT.MD)
SIGNALS = ["attribution", "contrast", "depmap", "driver", "druggability", "safety"]  # the six ranking signals
N_FOLDS = 5  # outer folds used for selection frequency
SEED = 42  # seed for the PCA solver (the only random step here)

# One fixed colour per modality, used in every figure (validated categorical slots).
MODALITY_COLORS = {"mRNA": "#257de0", "miRNA": "#f47230", "Methy": "#00b894", "CNV": "#6a4ce2"}
BASELINE_COLOR = "#8a8a8a"  # majority and shuffled labels are baselines, drawn in gray
# One fixed colour and marker per PAM50 class (distinct from the modality colours).
CLASS_COLORS = {"LumA": "#f2a600", "Her2": "#ee7fac", "LumB": "#008a17", "Normal": "#8a8a8a", "Basal": "#ec4647"}
CLASS_MARKERS = {"LumA": "o", "Her2": "s", "LumB": "^", "Normal": "D", "Basal": "v"}  # shape is a second cue besides colour
PASS_FILL, FAIL_FILL = "#cdebd3", "#eeeeee"  # pale fills; every cell also says "pass" or "fail" in text

# Large fonts so the figures read from the back of a room.
plt.rcParams.update({
    "font.size": 18,  # default text size
    "axes.titlesize": 20,  # panel titles
    "axes.labelsize": 18,  # axis labels
    "xtick.labelsize": 16,  # tick labels
    "ytick.labelsize": 16,
    "legend.fontsize": 15,
    "axes.spines.top": False,  # remove the top and right box lines (less clutter)
    "axes.spines.right": False,
})
DPI = 200  # resolution requested for slides


# ------------------------------------------------------------------ helpers
def require(path):
    """Raise a clear error if an input file is missing."""
    if not Path(path).exists():  # check before reading anything
        raise FileNotFoundError(f"Missing input file: {path}. Produce it with its own script first; make_figures does not rerun anything.")
    return Path(path)  # return the path so calls can be chained


def load_csv(path, **kwargs):
    """Read a CSV after checking it exists, and print its columns before use."""
    df = pd.read_csv(require(path), **kwargs)  # read the file (raises above if missing)
    print(f"{path}: {df.shape[0]} rows | columns: {list(df.columns)}")  # columns printed before any use
    return df  # hand the table back


def need_columns(df, cols, path):
    """Raise if any expected column is absent (no guessing of names)."""
    missing = [c for c in cols if c not in df.columns]  # list every absent column
    if missing:  # stop with a clear message rather than a KeyError deep inside a plot
        raise KeyError(f"{path} lacks columns {missing}")


def save(fig, name):
    """Save a figure as a 200 dpi PNG in results/figures/ and close it."""
    FIG_DIR.mkdir(parents=True, exist_ok=True)  # create the folder on first use
    out = FIG_DIR / name  # full output path
    fig.savefig(out, dpi=DPI, bbox_inches="tight", facecolor="white")  # white background for projectors
    plt.close(fig)  # free memory
    print("wrote", out)  # report the path
    return out  # returned for the final summary


def caption(fig, text):
    """Put a caption line under the figure."""
    fig.text(0.01, -0.02, text, ha="left", va="top", fontsize=14, color="#444444", wrap=True)  # small gray text below the axes


# ------------------------------------------------------------------ figure 1: data
def fig_data():
    cohort = load_csv(COHORT)  # patient table
    need_columns(cohort, ["patient_id", "Label", "subtype"], COHORT)  # the three columns used here
    cohort = cohort.set_index("patient_id")  # index by the 12-character ID
    assert cohort.index.is_unique, "cohort.csv has a repeated patient ID"  # one row per patient

    mrna = pd.read_parquet(require(MRNA))  # patients x genes matrix
    print(f"{MRNA}: shape {mrna.shape} | first columns: {list(mrna.columns[:5])} | index name: {mrna.index.name}")  # print before use
    assert mrna.index.is_unique, "mRNA index has a repeated patient ID"  # IDs must be unique
    assert set(mrna.index) == set(cohort.index), "mRNA and cohort patient IDs differ"  # same patients
    labels = cohort.loc[mrna.index, "subtype"]  # align labels to the matrix by ID, never by row order
    assert labels.index.equals(mrna.index)  # confirm the alignment

    counts = cohort["subtype"].value_counts().reindex(CLASS_NAMES)  # class counts in label order 0..4
    pca = PCA(n_components=2, random_state=SEED)  # 2 components; the seed fixes the solver
    pcs = pca.fit_transform(mrna.to_numpy())  # all 671 patients, unsupervised; visualization only
    var = pca.explained_variance_ratio_ * 100  # percent of variance on each axis

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(20, 8), gridspec_kw={"width_ratios": [1, 1.3]})  # two panels side by side
    bars = ax1.bar(CLASS_NAMES, counts.values, color=[CLASS_COLORS[c] for c in CLASS_NAMES], edgecolor="white", linewidth=2)  # one bar per class
    ax1.bar_label(bars, labels=[str(int(v)) for v in counts.values], padding=4, fontsize=18)  # print each count on its bar
    ax1.set_ylabel("Patients")  # y axis meaning
    ax1.set_title(f"PAM50 classes (n = {int(counts.sum())}), pilot")  # total patients in the title
    ax1.set_ylim(0, counts.max() * 1.15)  # headroom for the labels

    for c in CLASS_NAMES:  # draw each class separately so the legend has one entry per class
        m = (labels == c).to_numpy()  # rows of this class
        ax2.scatter(pcs[m, 0], pcs[m, 1], s=40, alpha=0.75, c=CLASS_COLORS[c], marker=CLASS_MARKERS[c],
                    edgecolors="white", linewidths=0.5, label=f"{c} ({m.sum()})")  # points with a thin white ring
    ax2.set_xlabel(f"PC1 ({var[0]:.1f}% of variance)")  # axis label with explained variance
    ax2.set_ylabel(f"PC2 ({var[1]:.1f}% of variance)")
    ax2.set_title("PCA of mRNA (18,206 genes), pilot")  # what the panel shows
    ax2.legend(loc="best", frameon=False, markerscale=1.6)  # legend; markers enlarged for legibility
    caption(fig, "PCA is visualization only, not used for training. Source: data/processed/cohort.csv, data/processed/mRNA_original.parquet. Pilot.")
    return save(fig, "fig_data.png")  # write the PNG


# ------------------------------------------------------------------ figure 2: training
def fig_training():
    conv = load_csv(CONVERGENCE)  # saved loss curve; no fit is rerun
    need_columns(conv, ["epochs", "objective"], CONVERGENCE)  # columns used
    grid = load_csv(INNER_SEARCH)  # inner tuning scores
    need_columns(grid, ["outer_fold", "param_model__C", "param_model__l1_ratio", "mean_test_score"], INNER_SEARCH)

    # Mean inner-CV macro-F1 over the 5 outer folds, rows = l1_ratio, columns = C.
    heat = grid.pivot_table(index="param_model__l1_ratio", columns="param_model__C", values="mean_test_score", aggfunc="mean")
    n_folds = grid["outer_fold"].nunique()  # how many folds went into each mean (printed in the title)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(20, 8))  # two panels
    ax1.plot(conv["epochs"], conv["objective"], color=MODALITY_COLORS["mRNA"], linewidth=3, marker="o", markersize=8)  # loss vs epochs in the mRNA colour
    ax1.set_xlabel("Epochs (saga passes over the data)")  # x meaning
    ax1.set_ylabel("Training objective (lower is better)")  # y meaning
    ax1.set_title("mRNA elastic-net convergence, pilot")  # title with pilot
    ax1.grid(alpha=0.3)  # light grid

    im = ax2.imshow(heat.to_numpy(), cmap="Blues", vmin=0, vmax=1, aspect="auto")  # one-hue sequential scale, fixed 0..1
    ax2.set_xticks(range(heat.shape[1]), [f"{c:g}" for c in heat.columns])  # C values on x
    ax2.set_yticks(range(heat.shape[0]), [f"{r:g}" for r in heat.index])  # l1_ratio values on y
    ax2.set_xlabel("C (inverse regularization)")
    ax2.set_ylabel("l1_ratio")
    for i in range(heat.shape[0]):  # write each cell's value so colour is not the only cue
        for j in range(heat.shape[1]):
            v = heat.iat[i, j]  # mean inner macro-F1
            ax2.text(j, i, f"{v:.3f}", ha="center", va="center", fontsize=20, color="white" if v > 0.6 else "black")  # readable on dark and light cells
    ax2.set_title(f"Inner-CV macro-F1 (mean of {n_folds} outer folds), pilot")
    fig.colorbar(im, ax=ax2, fraction=0.046, pad=0.04, label="macro-F1")  # colour key
    caption(fig, "Left: results/mrna_convergence.csv (fold-0 training rows, k=2000 ANOVA screen, C=0.1, l1_ratio=0.5; see src/plot_convergence.py). "
                 "Right: results/mrna_cv/inner_search.csv. Tuning scores only, never outer-test scores. Pilot.")
    return save(fig, "fig_training.png")


# ------------------------------------------------------------------ figure 3: performance
def performance_tables():
    """Load and check the score tables once (used by figure 3 and slide_numbers)."""
    scores = load_csv(MODALITY_SCORES)  # one row per model/modality
    need_columns(scores, ["model", "modality", "macro_f1", "macro_f1_low", "macro_f1_high"], MODALITY_SCORES)
    shuffle = load_csv(SHUFFLE)  # one row
    need_columns(shuffle, ["check", "macro_f1", "macro_f1_low", "macro_f1_high", "accuracy"], SHUFFLE)
    cm = load_csv(CONFUSION, index_col=0)  # rows true_X, columns pred_X
    expected_rows = [f"true_{c}" for c in CLASS_NAMES]  # expected row names
    expected_cols = [f"pred_{c}" for c in CLASS_NAMES]  # expected column names
    if list(cm.index) != expected_rows or list(cm.columns) != expected_cols:  # do not guess the layout
        raise KeyError(f"{CONFUSION} rows/columns are {list(cm.index)} / {list(cm.columns)}, expected {expected_rows} / {expected_cols}")
    return scores, shuffle, cm


def score_rows(scores, shuffle):
    """Rows for the macro-F1 panel, in the order requested (bottom row first in the list = drawn at top)."""
    def row(modality):  # one modality row from modality_scores.csv
        r = scores[scores["modality"] == modality]  # filter
        if len(r) != 1:  # exactly one row expected
            raise ValueError(f"{MODALITY_SCORES}: expected one row for modality {modality}, found {len(r)}")
        return r.iloc[0]
    rows = [("Majority class", row("none"), BASELINE_COLOR),  # baseline
            ("Shuffled labels (mRNA)", shuffle.iloc[0], BASELINE_COLOR),  # shuffle check
            ("CNV", row("CNV"), MODALITY_COLORS["CNV"]),
            ("Methylation", row("Methy"), MODALITY_COLORS["Methy"]),
            ("miRNA", row("miRNA"), MODALITY_COLORS["miRNA"]),
            ("mRNA (RNA-only line)", row("mRNA"), MODALITY_COLORS["mRNA"])]
    return rows


def fig_performance(scores, shuffle, cm):
    rows = score_rows(scores, shuffle)  # six rows
    mrna = scores[scores["modality"] == "mRNA"].iloc[0]  # the mRNA row for recall

    fig, axes = plt.subplots(1, 3, figsize=(30, 9), gridspec_kw={"width_ratios": [1.3, 1, 1]})  # three panels
    ax = axes[0]  # panel A: macro-F1 with CIs
    for y, (name, r, color) in enumerate(rows):  # y position = order in the list
        f1, lo, hi = r["macro_f1"], r["macro_f1_low"], r["macro_f1_high"]  # point and interval
        if pd.notna(lo):  # majority has no interval (it predicts one class for everyone)
            ax.errorbar(f1, y, xerr=[[f1 - lo], [hi - f1]], fmt="none", ecolor=color, elinewidth=4, capsize=8)  # CI bar
        ax.plot(f1, y, "o", color=color, markersize=16, markeredgecolor="white", markeredgewidth=2)  # point estimate
        label = f"{f1:.3f}" + (f"  [{lo:.3f}, {hi:.3f}]" if pd.notna(lo) else "  (no CI)")  # value text
        ax.text(min(f1, hi if pd.notna(hi) else f1) + 0.03, y + 0.22, label, fontsize=15, va="bottom")  # direct label above-right of the point
    ax.set_yticks(range(len(rows)), [r[0] for r in rows])  # row names on y
    ax.set_xlim(0, 1.05)  # macro-F1 is between 0 and 1
    ax.set_ylim(-0.6, len(rows) - 0.2)  # room for labels
    ax.set_xlabel("Macro-F1 (pooled out-of-fold, bootstrap 95% CI)")
    ax.set_title("Macro-F1 by input, pilot")
    ax.grid(axis="x", alpha=0.3)

    ax = axes[1]  # panel B: confusion matrix
    mat = cm.to_numpy()  # counts
    ax.imshow(mat, cmap="Blues")  # one-hue scale (mRNA colour family)
    ax.set_xticks(range(5), CLASS_NAMES, rotation=30)  # predicted classes
    ax.set_yticks(range(5), CLASS_NAMES)  # true classes
    ax.set_xlabel("Predicted")
    ax.set_ylabel("True")
    for i in range(5):  # write every count
        for j in range(5):
            ax.text(j, i, str(mat[i, j]), ha="center", va="center", fontsize=18,
                    color="white" if mat[i, j] > mat.max() / 2 else "black")  # readable on dark cells
    ax.set_title("mRNA confusion matrix (n = %d), pilot" % mat.sum())
    ax.spines[:].set_visible(False)  # no frame around the heatmap

    ax = axes[2]  # panel C: per-class recall with CIs
    rec = np.array([mrna[f"recall_{c}"] for c in CLASS_NAMES])  # point estimates
    lo = np.array([mrna[f"recall_{c}_low"] for c in CLASS_NAMES])  # lower bounds
    hi = np.array([mrna[f"recall_{c}_high"] for c in CLASS_NAMES])  # upper bounds
    support = mat.sum(axis=1)  # true patients per class, from the confusion matrix
    x = np.arange(5)  # bar positions
    ax.bar(x, rec, width=0.6, color=MODALITY_COLORS["mRNA"], edgecolor="white", linewidth=2)  # recall bars in the mRNA colour
    ax.errorbar(x, rec, yerr=[rec - lo, hi - rec], fmt="none", ecolor="#222222", elinewidth=2.5, capsize=8)  # CI whiskers
    for xi, r, h in zip(x, rec, hi):  # direct value labels above the whiskers
        ax.text(xi, h + 0.02, f"{r:.2f}", ha="center", va="bottom", fontsize=16)
    ax.set_xticks(x, [f"{c}\n(n={n})" for c, n in zip(CLASS_NAMES, support)])  # class and its size
    ax.set_ylim(0, 1.12)
    ax.set_ylabel("Recall (bootstrap 95% CI)")
    ax.set_title("mRNA per-class recall, pilot")
    ax.grid(axis="y", alpha=0.3)

    caption(fig, "Sources: results/modality_scores.csv, results/shuffle_check.csv, results/mrna_cv/confusion_matrix.csv. Nested 5-fold CV, seed 42. "
                 "PAM50 is defined from mRNA, so the mRNA line is partly circular. CIs resample pooled predictions and ignore fold-to-fold variation. Pilot.")
    return save(fig, "fig_performance.png")


# ------------------------------------------------------------------ figure 4: targets
def target_tables():
    red = load_csv(REDISCOVERY)  # one row per held-out target
    need_columns(red, ["gene", "group", "n_genes", "cutoff_rank", "final_rank", "pass", "informative"], REDISCOVERY)
    single = load_csv(SINGLE_SIGNAL)  # one row per target x signal
    need_columns(single, ["gene", "group", "signal", "rank", "cutoff_rank", "pass"], SINGLE_SIGNAL)
    return red, single


def fig_targets(red, single):
    genes = list(red["gene"])  # PARP1, CDK4, CDK6, ERBB2 in file order
    cutoff = red["cutoff_rank"].unique()  # the 910 cutoff, read from the file
    assert len(cutoff) == 1, "targets have different cutoffs"
    cutoff = float(cutoff[0])
    n_genes = int(red["n_genes"].iloc[0])  # size of the gene universe

    # Druggability ranks only the genes that have a druggability value; scale the cutoff to that count.
    basal = load_csv(TARGET_RANKS["basal"], usecols=["gene", "druggability"])  # one group is enough: presence is per gene
    n_drug = int(basal["druggability"].notna().sum())  # genes with a druggability value
    drug_cutoff = cutoff * n_drug / n_genes  # about 804 (rediscovery_rule.md, correction 2026-12-06)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(26, 8), gridspec_kw={"width_ratios": [1, 1.5]})
    ys = np.arange(len(genes))[::-1]  # first gene at the top
    for y, (_, r) in zip(ys, red.iterrows()):  # one dot per target
        ax1.hlines(y, 1, r["final_rank"], color="#bbbbbb", linewidth=3)  # stem from rank 1 to the gene's rank
        ax1.plot(r["final_rank"], y, "o", markersize=18, color=MODALITY_COLORS["mRNA"] if r["informative"] else BASELINE_COLOR,
                 markeredgecolor="white", markeredgewidth=2)  # gray dot for the non-informative sanity check
        ax1.text(r["final_rank"] * 1.25, y, f"{int(r['final_rank'])}", va="center", fontsize=18)  # rank value
    ax1.axvline(cutoff, color="#222222", linestyle="--", linewidth=2.5)  # the top-5% cutoff
    ax1.text(cutoff * 1.08, ys.max() + 0.45, f"top 5% cutoff = {int(cutoff)} of {n_genes:,}", fontsize=16)  # name the line
    ax1.set_xscale("log")  # ranks span 1 to 18,206
    ax1.set_xlim(1, n_genes)
    ax1.set_ylim(-0.6, len(genes) - 0.2)
    ax1.set_yticks(ys, [f"{g} ({grp})" + ("" if inf else "\nsanity check") for g, grp, inf in zip(red["gene"], red["group"], red["informative"])])
    ax1.set_xlabel("Final rank (log scale, 1 = best)")
    ax1.set_title("Masked rediscovery: final rank, pilot")
    ax1.grid(axis="x", alpha=0.3, which="both")

    # 4 x 6 table: rank per signal, cell filled by pass/fail at the cutoff recorded in the file (910).
    tab = single.pivot(index="gene", columns="signal", values="rank").reindex(index=genes, columns=SIGNALS)  # ranks
    ok = single.pivot(index="gene", columns="signal", values="pass").reindex(index=genes, columns=SIGNALS)  # pass flags from the file
    assert not tab.isna().any().any(), "single_signal_ranks.csv is missing a gene x signal cell"
    ax2.set_xlim(0, len(SIGNALS))  # one unit per column
    ax2.set_ylim(0, len(genes))  # one unit per row
    ax2.invert_yaxis()  # first gene at the top
    for i, g in enumerate(genes):  # rows
        for j, s in enumerate(SIGNALS):  # columns
            passed = bool(ok.loc[g, s])  # pass at 910 as recorded
            ax2.add_patch(plt.Rectangle((j + 0.03, i + 0.05), 0.94, 0.9, color=PASS_FILL if passed else FAIL_FILL))  # cell with a white gap
            ax2.text(j + 0.5, i + 0.5, f"{tab.loc[g, s]:g}\n{'pass' if passed else 'fail'}", ha="center", va="center", fontsize=17,
                     fontweight="bold" if passed else "normal")  # rank and pass/fail in text, not colour alone
    ax2.set_xticks(np.arange(len(SIGNALS)) + 0.5, SIGNALS, rotation=20)
    ax2.set_yticks(np.arange(len(genes)) + 0.5, genes)
    ax2.tick_params(length=0)  # no tick marks on a table
    ax2.spines[:].set_visible(False)
    ax2.set_title(f"Rank under each signal alone (pass = rank <= {int(cutoff)}), pilot")
    caption(fig, f"Sources: results/rediscovery_results.csv, results/single_signal_ranks.csv. Gray dot = ERBB2 in Her2, close to circular (sanity check). "
                 f"Druggability ranks only {n_drug:,} genes, so its scaled cutoff is about {drug_cutoff:.0f}; all four druggability ranks also pass at that cutoff. "
                 f"DepMap, driver and safety also rank fewer genes (median rank for missing); cells are coloured at {int(cutoff)} as recorded. Pilot.")
    return save(fig, "fig_targets.png"), drug_cutoff


# ------------------------------------------------------------------ slide numbers
def slide_numbers(scores, shuffle, cm, red):
    rows = []  # one dict per number quoted on a slide
    def add(name, value, source, field):  # small helper to keep each row's source next to its value
        rows.append({"name": name, "value": value, "source_file": str(source), "source_field": field, "evidence": "pilot"})

    cohort = load_csv(COHORT, usecols=["patient_id", "subtype"])  # class counts come from the cohort table
    for c, n in cohort["subtype"].value_counts().reindex(CLASS_NAMES).items():  # in label order
        add(f"n_{c}", int(n), COHORT, "subtype value_counts")
    add("n_patients", len(cohort), COHORT, "row count")

    for name, r, _ in score_rows(scores, shuffle):  # macro-F1 and CI for every line in figure 3
        src = SHUFFLE if name.startswith("Shuffled") else MODALITY_SCORES  # which file it came from
        add(f"macro_f1 | {name}", r["macro_f1"], src, "macro_f1")
        add(f"macro_f1_low | {name}", r["macro_f1_low"], src, "macro_f1_low")  # NaN for the majority baseline
        add(f"macro_f1_high | {name}", r["macro_f1_high"], src, "macro_f1_high")

    mrna = scores[scores["modality"] == "mRNA"].iloc[0]  # per-class recall for mRNA
    for c in CLASS_NAMES:
        for suffix in ["", "_low", "_high"]:  # point and both CI bounds
            add(f"mRNA recall{suffix} | {c}", mrna[f"recall_{c}{suffix}"], MODALITY_SCORES, f"recall_{c}{suffix}")

    mat = cm.to_numpy()  # confusion counts
    correct, total = int(np.trace(mat)), int(mat.sum())  # diagonal = correct predictions
    oof = load_csv(OOF, usecols=["patient_id", "y_true", "y_pred"])  # cross-check accuracy against per-patient predictions
    assert int((oof["y_true"] == oof["y_pred"]).sum()) == correct, "confusion matrix and oof_predictions.csv disagree"
    add("mRNA accuracy", correct / total, CONFUSION, "trace / sum (checked against oof_predictions.csv)")
    lum = int(cm.loc["true_LumA", "pred_LumB"] + cm.loc["true_LumB", "pred_LumA"])  # LumA<->LumB confusions
    add("mRNA LumA/LumB errors", lum, CONFUSION, "true_LumA,pred_LumB + true_LumB,pred_LumA")
    add("mRNA total errors", total - correct, CONFUSION, "sum - trace")
    add("shuffle accuracy", shuffle.iloc[0]["accuracy"], SHUFFLE, "accuracy")

    for _, r in red.iterrows():  # the four target ranks
        add(f"final_rank | {r['gene']} ({r['group']})", r["final_rank"], REDISCOVERY, "final_rank")
    add("rediscovery cutoff rank", red["cutoff_rank"].iloc[0], REDISCOVERY, "cutoff_rank")
    add("gene universe size", red["n_genes"].iloc[0], REDISCOVERY, "n_genes")

    out = RESULTS / "slide_numbers.csv"  # output path
    df = pd.DataFrame(rows)  # one row per number
    df["display"] = ["" if pd.isna(v) else (f"{int(v)}" if float(v).is_integer() else f"{v:.3f}")
                     for v in df["value"]]  # rounded text for slides (blank if no value); full value kept in `value`
    df.to_csv(out, index=False)  # write
    print("wrote", out, f"({len(df)} numbers)")
    return out


# ------------------------------------------------------------------ stage 2: top classifier genes
def selection_frequency(coef, classes):
    """Selection frequency per gene for a group, same rule as src/rank_targets.attribution_table.

    freq = folds with a nonzero weight in the class / 5; meanabs = sum |weight| / 5.
    For LumA+LumB, the class with the larger freq is used (ties: larger meanabs).
    """
    best = None  # best class so far, per gene
    for c in classes:  # each class of the group
        sub = coef[(coef["class"] == c) & (coef["weight"] != 0)]  # nonzero weights for this class
        t = sub.groupby("gene").agg(n_folds=("fold", "nunique"), sumabs=("weight", lambda w: w.abs().sum()))  # per gene
        t = pd.DataFrame({"freq": t["n_folds"] / N_FOLDS, "meanabs": t["sumabs"] / N_FOLDS, "cls": c})  # frequency and mean |weight|
        if best is None:  # first class
            best = t
            continue
        best, t = best.align(t)  # same gene index for both (genes missing from one class get NaN)
        best[["freq", "meanabs"]] = best[["freq", "meanabs"]].fillna(0.0)  # absent = never selected
        t[["freq", "meanabs"]] = t[["freq", "meanabs"]].fillna(0.0)
        better = (t["freq"] > best["freq"]) | ((t["freq"] == best["freq"]) & (t["meanabs"] > best["meanabs"]))  # same tie rule as rank_targets.py
        best = best.where(~better, t)  # keep the better class per gene
    return best


def top_classifier_genes():
    coef = load_csv(COEFS)  # fold, gene, class, weight
    need_columns(coef, ["fold", "gene", "class", "weight"], COEFS)
    assert coef["gene"].str.startswith("mRNA__").all(), "expected the mRNA__ prefix on every gene"
    coef["gene"] = coef["gene"].str.removeprefix("mRNA__")  # match the gene names in target_ranks_*.csv
    assert set(coef["fold"]) == set(range(N_FOLDS)), "coefficients do not cover the 5 outer folds"

    groups = {"basal": ["Basal"], "luminal": ["LumA", "LumB"], "her2": ["Her2"]}  # same groups as rank_targets.py
    rank_cols = [f"rank_{s}" for s in SIGNALS]  # six per-signal ranks
    out = []  # tables per group
    for g, classes in groups.items():
        ranks = load_csv(TARGET_RANKS[g])  # full ranking for this group
        need_columns(ranks, ["gene", "attribution", "attribution_meanabs", "attribution_class", *rank_cols, "final_rank"], TARGET_RANKS[g])
        ranks = ranks.set_index("gene")  # join on gene name
        assert ranks.index.is_unique, f"{TARGET_RANKS[g]} has a repeated gene"
        sf = selection_frequency(coef, classes)  # computed from coefficients.csv
        # Sort by frequency, then mean |weight|, then gene name (so the order is deterministic).
        sf = sf.loc[sorted(sf.index, key=lambda gene: (-sf.at[gene, "freq"], -sf.at[gene, "meanabs"], gene))]
        top = sf.head(20).copy()  # top 20
        assert top.index.isin(ranks.index).all(), "a top gene is missing from the target ranks"
        # Cross-check: the frequency computed here must equal the attribution signal used in the ranking.
        assert np.allclose(top["freq"], ranks.loc[top.index, "attribution"]), f"{g}: selection frequency differs from target_ranks"
        assert np.allclose(top["meanabs"], ranks.loc[top.index, "attribution_meanabs"]), f"{g}: mean |weight| differs from target_ranks"
        t = pd.DataFrame({"group": g, "rank_in_group": range(1, len(top) + 1), "gene": top.index,
                          "selection_freq": top["freq"].values, "mean_abs_weight": top["meanabs"].values,
                          "class_used": top["cls"].values})  # descriptive columns
        t = t.join(ranks.loc[top.index, rank_cols + ["final_rank"]].reset_index(drop=True))  # six signal ranks and the final rank
        out.append(t)
    df = pd.concat(out, ignore_index=True)  # one table for all groups
    df["evidence"] = "descriptive/pilot"  # label every row
    path = RESULTS / "top_classifier_genes.csv"
    df.to_csv(path, index=False)
    print("wrote", path, f"({len(df)} rows)")
    return df, path


def fig_classifier_genes(df):
    t = df[df["group"] == "basal"].head(10)  # top 10 Basal genes
    cols = ["gene", "selection_freq"] + [f"rank_{s}" for s in SIGNALS] + ["final_rank"]  # columns shown
    header = ["Gene", "Sel. freq"] + SIGNALS + ["Final rank"]  # readable header
    cells = [[r["gene"], f"{r['selection_freq']:.1f}"] + [f"{r[c]:g}" for c in cols[2:]] for _, r in t.iterrows()]  # text cells
    fig, ax = plt.subplots(figsize=(22, 7))  # wide table
    ax.axis("off")  # no axes for a table
    tbl = ax.table(cellText=cells, colLabels=header, loc="center", cellLoc="center")  # matplotlib table
    tbl.auto_set_font_size(False)  # keep our size
    tbl.set_fontsize(17)
    tbl.scale(1, 2.4)  # taller rows
    for (i, j), cell in tbl.get_celld().items():  # style cells
        cell.set_edgecolor("#dddddd")  # light borders
        if i == 0:  # header row
            cell.set_text_props(fontweight="bold")
            cell.set_facecolor("#e8f1fc")  # pale tint of the mRNA blue
    ax.set_title("Top 10 Basal genes by selection frequency in the mRNA classifier, descriptive / pilot", pad=20)
    caption(fig, "Selection frequency = share of 5 outer folds with a nonzero Basal weight (ties: larger mean |weight|). "
                 "Ranks out of 18,206 genes from results/target_ranks_basal.csv; 1 = best. Source: results/top_classifier_genes.csv. Descriptive, pilot.")
    return save(fig, "fig_classifier_genes.png")


# ------------------------------------------------------------------ main
def main():
    parser = argparse.ArgumentParser(description=__doc__)  # command-line options
    parser.add_argument("--stage", choices=["1", "2", "all"], default="all")  # which stage to run
    stage = parser.parse_args().stage
    made = []  # paths written, for the summary
    if stage in ("1", "all"):
        print("\n=== Stage 1: figures 1-4 and slide_numbers.csv")
        made.append(fig_data())
        made.append(fig_training())
        scores, shuffle, cm = performance_tables()
        made.append(fig_performance(scores, shuffle, cm))
        red, single = target_tables()
        path, _ = fig_targets(red, single)
        made.append(path)
        made.append(slide_numbers(scores, shuffle, cm, red))
    if stage in ("2", "all"):
        print("\n=== Stage 2: top_classifier_genes.csv")
        df, path = top_classifier_genes()
        made.append(path)
        made.append(fig_classifier_genes(df))
    print("\nWritten:", *made, sep="\n  ")


if __name__ == "__main__":  # run only when called as a script
    main()
