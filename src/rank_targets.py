"""Workstream 4: masked target ranking and rediscovery (PLAN Phase 9). Evidence: pilot.

Follows results/rediscovery_rule.md exactly (items 1 to 14). Item numbers in the
comments below refer to that file. Nothing here was tuned after seeing a rank.

Run from the repo root:   python -m src.rank_targets            (all stages)
                          python -m src.rank_targets --upto 3   (stop after stage 3)

Stages: 1 load, 2 attribution, 3 expression contrast, 4 DepMap, 5 Open Targets
(driver, druggability, safety), 6 aggregation, 7 rediscovery test cases.

Written by Claude Code at the student's explicit request (exception to tutor mode).
"""
import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd

RULE_FILE = Path("results/rediscovery_rule.md")
MRNA_FILE = Path("data/processed/mRNA_original.parquet")
LABEL_FILE = Path("data/processed/labels.csv")
COEF_FILE = Path("results/mrna_cv/coefficients.csv")
DEPMAP_DIR = Path("data/raw/depmap")
OT_DIR = Path("data/raw/opentargets/26.09")
OUT_DIR = Path("results")

N_FOLDS = 5
CLASS_NAMES = {0: "LumA", 1: "Her2", 2: "LumB", 3: "Normal", 4: "Basal"}
# Subtype groups (rule section 2). Values are the label numbers in each group.
GROUPS = {"basal": [4], "luminal": [0, 2], "her2": [1]}
# Test cases (rule section 2): gene -> group.
CASES = [("PARP1", "basal"), ("CDK4", "luminal"), ("CDK6", "luminal"), ("ERBB2", "her2")]
TOP_FRACTION = 0.05  # rule section 1: top 5%

# The six signals (rule section 3) and their direction (item 2).
# higher_is_better=True means the largest value gets rank 1.
SIGNALS = {
    "attribution": True,    # highest selection frequency (item 3; ranked with a tie-break, see rank_attribution)
    "contrast": True,       # highest Welch t, group vs rest (items 2, 7)
    "depmap": False,        # most negative mean gene effect (items 2, 8)
    "driver": True,         # highest evidence score (items 2, 13)
    "druggability": True,   # more tractability categories True after masking (items 2, 10)
    "safety": False,        # fewer distinct safety events (items 2, 14)
}

# Rule section 5: the only Open Targets folders this script may read.
ALLOWED_OT = {"target", "target_tractability", "target_safety_event",
              "evidence_cancer_gene_census", "evidence_intogen"}
# Rule section 5: tractability categories removed for ALL genes.
CLINICAL_CATEGORIES = {"Approved Drug", "Advanced Clinical", "Phase 1 Clinical"}

# Rule section 6 and item 1: DepMap breast subtypes to keep.
DEPMAP_KEEP = {"Breast Invasive Ductal Carcinoma", "Breast Invasive Lobular Carcinoma",
               "Invasive Breast Carcinoma", "Breast Mixed Ductal and Lobular Carcinoma",
               "Breast Invasive Carcinoma, NOS"}
DEPMAP_N_LINES = 63        # item 1: 63 breast lines kept
DEPMAP_MIN_LINES = 30      # item 12


# ---------------------------------------------------------------- ranking helpers
def rank_signal(values, higher_is_better):
    """Rank one signal: 1 = best, ties get the average rank (rule section 1).

    NaN means "missing / cannot be looked up": those genes get the median of the
    ranks of the genes that have a value (rule 4, items 5, 11, 12).
    """
    present = values.dropna()
    r = present.rank(ascending=not higher_is_better, method="average")
    out = pd.Series(r.median(), index=values.index, dtype=float)
    out.loc[r.index] = r
    return out


def rank_lexicographic(df, cols):
    """Rank rows by several columns, all 'higher is better', in priority order.

    Row with the largest cols[0] gets rank 1; ties on cols[0] are broken by
    cols[1], and so on; rows equal on every column share the average rank.
    """
    order = df.sort_values(cols, ascending=False, kind="mergesort")
    position = pd.Series(np.arange(1, len(order) + 1, dtype=float), index=order.index)
    keys = [order[c] for c in cols]
    return position.groupby(keys).transform("mean").reindex(df.index)


# ---------------------------------------------------------------- stage 1: load
def load_expression_and_groups():
    X = pd.read_parquet(MRNA_FILE)                       # patients x genes, index = patient_id
    labels = pd.read_csv(LABEL_FILE, index_col="patient_id")["Label"].astype(int)
    assert X.index.is_unique and X.columns.is_unique
    assert X.index.equals(labels.index), "mRNA and labels must share the same patient IDs in the same order"
    assert X.shape[1] == 18206, X.shape                  # rule section 1: the gene universe
    assert X.isna().sum().sum() == 0
    return X, labels


# ---------------------------------------------------------------- stage 2: attribution
def attribution_table(coef, genes, classes):
    """Selection frequency for one group (items 3, 4).

    coef: rows of results/mrna_cv/coefficients.csv (fold, gene, class, weight),
          gene names WITHOUT the 'mRNA__' prefix; only nonzero weights are listed.
    classes: class names of the group, e.g. ["LumA", "LumB"].
    Returns one row per gene in `genes`: freq (0 to 1), meanabs (mean |weight|
    over the 5 folds, zeros included), cls (the class the numbers come from).
    A gene absent from coef, or with weight 0, gets freq 0 and meanabs 0 (item 4).
    """
    per_class = []
    for c in classes:
        sub = coef[(coef["class"] == c) & (coef["weight"] != 0)]
        g = sub.groupby("gene").agg(n_folds=("fold", "nunique"), sumabs=("weight", lambda w: w.abs().sum()))
        t = pd.DataFrame(index=pd.Index(genes, name="gene"))
        t["freq"] = (g["n_folds"] / N_FOLDS).reindex(t.index).fillna(0.0)
        t["meanabs"] = (g["sumabs"] / N_FOLDS).reindex(t.index).fillna(0.0)
        t["cls"] = c
        per_class.append(t)
    # Item 3, LumA plus LumB: take the larger of the two classes' frequencies.
    # If both frequencies are equal, the class with the larger mean |weight| is used
    # for the tie-break value (the rule does not say which class's weight to use).
    best = per_class[0]
    for t in per_class[1:]:
        better = (t["freq"] > best["freq"]) | ((t["freq"] == best["freq"]) & (t["meanabs"] > best["meanabs"]))
        best = best.where(~better, t)
    return best


def rank_attribution(att):
    """Item 3: rank by frequency, ties broken by mean |weight|, then average rank."""
    return rank_lexicographic(att, ["freq", "meanabs"])


def load_coefficients(genes):
    coef = pd.read_csv(COEF_FILE)
    print("coefficients.csv columns:", list(coef.columns), "| rows:", len(coef))
    assert list(coef.columns) == ["fold", "gene", "class", "weight"]
    assert coef["gene"].str.startswith("mRNA__").all()
    coef["gene"] = coef["gene"].str.removeprefix("mRNA__")
    assert coef["gene"].isin(genes).all(), "every coefficient gene must be in the gene universe"
    assert set(coef["fold"]) == set(range(N_FOLDS))
    assert not coef.duplicated(["fold", "gene", "class"]).any()
    print("folds:", sorted(coef["fold"].unique()), "| classes:", coef["class"].value_counts().to_dict(),
          "| zero weights listed:", int((coef["weight"] == 0).sum()))
    return coef


# ---------------------------------------------------------------- stage 3: expression contrast
def welch_t(X, mask):
    """Welch t-statistic per gene, group (mask True) vs all other patients (item 7).

    Positive t = higher mean expression in the group. Returns a Series indexed by gene.
    """
    from scipy.stats import ttest_ind
    a = X.loc[mask].to_numpy()
    b = X.loc[~mask].to_numpy()
    t, _ = ttest_ind(a, b, axis=0, equal_var=False)   # equal_var=False -> Welch
    return pd.Series(t, index=X.columns, name="contrast")


# ---------------------------------------------------------------- stage 4: DepMap
def depmap_symbol(header):
    """Item 5: DepMap symbol = header text before ' (' (e.g. 'A1BG (1)' -> 'A1BG')."""
    return header.split(" (")[0]


def depmap_mean(effect, genes, min_lines=DEPMAP_MIN_LINES):
    """Items 8, 12: mean gene effect over the kept lines, per gene of the universe.

    effect: kept lines x DepMap genes (headers already stripped to symbols).
    A gene with fewer than min_lines non-missing lines, or with no exact symbol
    match (item 5), is NaN, i.e. missing -> median rank later.
    """
    n_ok = effect.notna().sum(axis=0)
    mean = effect.mean(axis=0, skipna=True).where(n_ok >= min_lines)
    return mean.reindex(genes)   # exact match only; unmatched symbols become NaN


def load_depmap_effect():
    model = pd.read_csv(DEPMAP_DIR / "Model.csv", usecols=["ModelID", "OncotreeLineage", "OncotreeSubtype"])
    assert model["ModelID"].is_unique
    effect = pd.read_csv(DEPMAP_DIR / "CRISPRGeneEffect.csv", index_col=0)
    assert effect.index.is_unique
    breast = model[(model["OncotreeLineage"] == "Breast") & model["OncotreeSubtype"].isin(DEPMAP_KEEP)]
    kept = breast[breast["ModelID"].isin(effect.index)]       # join on ModelID
    print("kept lines by subtype:", kept["OncotreeSubtype"].value_counts().to_dict())
    assert len(kept) == DEPMAP_N_LINES, len(kept)
    effect = effect.loc[kept["ModelID"]]
    effect.columns = [depmap_symbol(c) for c in effect.columns]
    assert effect.columns.is_unique
    return effect


# ---------------------------------------------------------------- stage 5: Open Targets
def read_ot(name, columns=None):
    """Read one Open Targets folder. Refuses every folder not allowed by rule section 5."""
    if name not in ALLOWED_OT:
        raise ValueError(f"Open Targets folder '{name}' is not allowed by the rediscovery rule")
    return pd.read_parquet(OT_DIR / name, columns=columns)


def approved_disease_ids(rule_file=RULE_FILE):
    """Item 6: the 52 approved breast disease ids, read from the frozen rule file.

    They are the backticked ids listed under 'Approved list, final', up to the
    line about ERBB2's driver evidence.
    """
    text = rule_file.read_text()
    block = text.split("Approved list, final")[1].split("ERBB2's driver evidence")[0]
    ids = re.findall(r"^\s+- `([A-Za-z]+_\d+)`", block, flags=re.MULTILINE)
    assert len(ids) == 52 and len(set(ids)) == 52, len(ids)
    return ids


def symbol_to_ids(target, genes):
    """Exact symbol match of universe genes to target.approvedSymbol (items 5, 11).

    Returns a long table (gene, targetId). A gene can map to several ids when a
    symbol is shared; genes with no match are absent (= cannot be looked up).
    """
    m = target[target["approvedSymbol"].isin(genes)][["approvedSymbol", "id"]]
    return m.rename(columns={"approvedSymbol": "gene", "id": "targetId"})


def per_gene(link, per_target, genes, how, fill):
    """Carry a per-targetId value over to universe genes.

    link: (gene, targetId) table. per_target: Series indexed by targetId.
    how: how to combine several ids of one gene ('max').
    fill: value for a matched gene with no row (item 9 / item 10: a real value).
    Genes with no match in target stay NaN (item 11: median rank later).
    """
    v = link.assign(value=link["targetId"].map(per_target).fillna(fill))
    out = v.groupby("gene")["value"].agg(how)
    return out.reindex(genes)


def driver_score(evidence, link, genes, disease_ids):
    """Item 13: max `score` over both evidence tables and over the 52 ids; no row -> 0."""
    ev = evidence[evidence["diseaseId"].isin(disease_ids)]
    per_target = ev.groupby("targetId")["score"].max()
    return per_gene(link, per_target, genes, "max", 0.0)


def druggability_count(tract, link, genes):
    """Items 2, 10 and rule section 5: number of (modality, category) pairs True after
    removing the three clinical-precedence categories for ALL genes; no row -> 0."""
    t = tract[~tract["category"].isin(CLINICAL_CATEGORIES)]
    t = t[t["value"].eq(True)]   # keep True only (False and missing are not counted)
    per_target = t.drop_duplicates(["targetId", "modality", "category"]).groupby("targetId").size()
    return per_gene(link, per_target, genes, "max", 0.0)


def safety_count(safety, link, genes):
    """Item 14: number of distinct eventId values per gene; no row -> 0 (item 9).

    pandas nunique ignores NaN eventIds. For a gene with several ids, the
    distinct eventIds of all its ids are pooled before counting.
    """
    s = link.merge(safety[["targetId", "eventId"]], on="targetId", how="left")
    out = s.groupby("gene")["eventId"].nunique()   # matched genes with no row -> 0
    return out.astype(float).reindex(genes)


# ---------------------------------------------------------------- stage 6: aggregation
def aggregate(values, att=None):
    """Rule section 4: per-signal ranks, equal-weight mean, final rank.

    values: DataFrame indexed by gene with one column per signal in SIGNALS
            (NaN = missing / cannot be looked up). Any other column is ignored:
            only the names in SIGNALS are ever ranked.
    att: optional attribution table (freq, meanabs) for the item 3 tie-break; when
         given, the attribution rank comes from it instead of values['attribution'].
    Returns a DataFrame: rank_<signal> for each signal, mean_rank, final_rank.
    """
    ranks = pd.DataFrame(index=values.index)
    for s, higher in SIGNALS.items():
        if s == "attribution" and att is not None:
            ranks[f"rank_{s}"] = rank_attribution(att.loc[values.index])
        else:
            ranks[f"rank_{s}"] = rank_signal(values[s], higher)
    ranks["mean_rank"] = ranks[[f"rank_{s}" for s in SIGNALS]].mean(axis=1)
    ranks["final_rank"] = ranks["mean_rank"].rank(ascending=True, method="average")
    return ranks


# ---------------------------------------------------------------- main
def main(upto):
    print("=== Stage 1: load")
    X, labels = load_expression_and_groups()
    genes = X.columns
    print("mRNA matrix (patients x genes):", X.shape)
    print("label counts:", {CLASS_NAMES[k]: int(v) for k, v in labels.value_counts().sort_index().items()})
    in_group = {g: labels.isin(lab) for g, lab in GROUPS.items()}
    for g, mask in in_group.items():
        print(f"group {g:8s} labels {GROUPS[g]}: {int(mask.sum())} in group, {int((~mask).sum())} rest")
    if upto < 2:
        return

    print("\n=== Stage 2: attribution")
    coef = load_coefficients(genes)
    att = {}
    for g, lab in GROUPS.items():
        att[g] = attribution_table(coef, genes, [CLASS_NAMES[k] for k in lab])
        f = att[g]["freq"]
        print(f"{g:8s} freq counts:", f.value_counts().sort_index(ascending=False).to_dict())
    if upto < 3:
        return

    print("\n=== Stage 3: expression contrast (Welch t, group vs rest)")
    contrast = {}
    for g, mask in in_group.items():
        contrast[g] = welch_t(X, mask)
        t = contrast[g]
        print(f"{g:8s} t: NaN {int(t.isna().sum())}, min {t.min():.2f}, median {t.median():.2f}, max {t.max():.2f}")
    if upto < 4:
        return

    print("\n=== Stage 4: DepMap (mean gene effect over kept breast lines)")
    effect = load_depmap_effect()
    print("effect matrix (lines x DepMap genes):", effect.shape,
          "| missing values:", int(effect.isna().sum().sum()))
    n_ok = effect.notna().sum(axis=0)
    print("DepMap genes with < 30 non-missing lines:", int((n_ok < DEPMAP_MIN_LINES).sum()))
    depmap = depmap_mean(effect, genes)
    print(f"universe genes with an exact symbol match: {int(genes.isin(effect.columns).sum())}; "
          f"with a usable mean: {int(depmap.notna().sum())}; missing (median rank): {int(depmap.isna().sum())}")
    if upto < 5:
        return

    print("\n=== Stage 5: Open Targets (driver, druggability, safety)")
    disease_ids = approved_disease_ids()
    print("approved breast disease ids parsed from the rule file:", len(disease_ids))
    target = read_ot("target", columns=["id", "approvedSymbol"])
    link = symbol_to_ids(target, genes)
    n_ids = link.groupby("gene").size()
    print(f"universe genes matched in target.approvedSymbol: {link['gene'].nunique()} "
          f"(unmatched, median rank for driver/druggability/safety: {len(genes) - link['gene'].nunique()}); "
          f"genes matching more than one targetId: {int((n_ids > 1).sum())}")
    cgc = read_ot("evidence_cancer_gene_census", columns=["targetId", "diseaseId", "score"])
    intogen = read_ot("evidence_intogen", columns=["targetId", "diseaseId", "score"])
    print("evidence score column used: 'score' in both tables; rows:", len(cgc), "CGC,", len(intogen), "IntOGen")
    evidence = pd.concat([cgc, intogen], ignore_index=True)
    print("evidence rows on the 52 ids:", int(evidence["diseaseId"].isin(disease_ids).sum()))
    driver = driver_score(evidence, link, genes, disease_ids)
    tract = read_ot("target_tractability")
    druggability = druggability_count(tract, link, genes)
    kept_cats = tract[~tract["category"].isin(CLINICAL_CATEGORIES)].groupby(["modality", "category"]).ngroups
    print("tractability (modality, category) pairs kept after masking:", kept_cats)
    safety_tbl = read_ot("target_safety_event", columns=["targetId", "eventId"])
    print("safety rows:", len(safety_tbl), "| rows with NaN eventId:", int(safety_tbl["eventId"].isna().sum()))
    safety = safety_count(safety_tbl, link, genes)
    for name, v in [("driver", driver), ("druggability", druggability), ("safety", safety)]:
        print(f"{name:12s} NaN {int(v.isna().sum())}, zero {int((v == 0).sum())}, >0 {int((v > 0).sum())}, "
              f"max {v.max():.3g}")
    if upto < 6:
        return

    print("\n=== Stage 6: aggregation (equal-weight mean of the six ranks)")
    tables = {}
    for g in GROUPS:
        v = pd.DataFrame({
            "attribution": att[g]["freq"],
            "attribution_meanabs": att[g]["meanabs"],
            "attribution_class": att[g]["cls"],
            "contrast": contrast[g],
            "depmap": depmap,
            "driver": driver,
            "druggability": druggability,
            "safety": safety,
        })
        v.index.name = "gene"
        r = aggregate(v, att=att[g])
        tab = v.join(r)
        tab["evidence"] = "pilot"
        tab = tab.sort_values("final_rank")
        tables[g] = tab
        assert len(tab) == len(genes) and tab.index.is_unique
        assert tab[[c for c in tab.columns if c.startswith("rank_")]].notna().all().all()
        out = OUT_DIR / f"target_ranks_{g}.csv"
        tab.to_csv(out)
        print(f"{g:8s} wrote {out} ({len(tab)} genes); top 10: {list(tab.index[:10])}")
    missing = {s: int(tables['basal'][s].isna().sum()) for s in SIGNALS}
    print("genes with a missing value (median rank), per signal:", missing)
    if upto < 7:
        return

    print("\n=== Stage 7: masked rediscovery test cases")
    n = len(genes)
    cutoff = int(np.floor(TOP_FRACTION * n))   # rule section 1: rank 1 to 910 of 18,206
    assert cutoff == 910, cutoff
    rows = []
    for gene, g in CASES:
        row = {"gene": gene, "group": g, "n_genes": n, "cutoff_rank": cutoff}
        rec = tables[g].loc[gene]
        for s in SIGNALS:
            row[f"value_{s}"] = rec[s]
            row[f"rank_{s}"] = rec[f"rank_{s}"]
        row["mean_rank"] = rec["mean_rank"]
        row["final_rank"] = rec["final_rank"]
        row["pass"] = bool(rec["final_rank"] <= cutoff)
        row["informative"] = gene != "ERBB2"     # ERBB2 is a sanity check only
        row["evidence"] = "pilot"
        rows.append(row)
    res = pd.DataFrame(rows)
    res.to_csv(OUT_DIR / "rediscovery_results.csv", index=False)
    with pd.option_context("display.width", 200, "display.max_columns", 50):
        print(res[["gene", "group"] + [f"rank_{s}" for s in SIGNALS] + ["mean_rank", "final_rank", "pass"]]
              .to_string(index=False))
        print(res[["gene"] + [f"value_{s}" for s in SIGNALS]].to_string(index=False))
    print("wrote", OUT_DIR / "rediscovery_results.csv")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--upto", type=int, default=7, help="last stage to run (1 to 7)")
    main(ap.parse_args().upto)
