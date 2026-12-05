"""Phase 9 download inspection. Prints only; no analysis, nothing saved.
Run from the repo root:  .venv/bin/python scripts/inspect_downloads.py
"""
import re

import pandas as pd

OT = "data/raw/opentargets/26.09"
DEP = "data/raw/depmap"
GENES = ["PARP1", "CDK4", "CDK6", "ERBB2"]

pd.set_option("display.width", 220)
pd.set_option("display.max_columns", 50)
pd.set_option("display.max_colwidth", 60)

# ---- a. every Open Targets folder: shape and columns
ot = {}
for name in ["target", "target_tractability", "target_safety_event",
             "disease", "evidence_cancer_gene_census", "evidence_intogen"]:
    ot[name] = pd.read_parquet(f"{OT}/{name}")
    print(f"\n== {name}: shape {ot[name].shape}")
    print(list(ot[name].columns))

# ---- b. tractability: category-like columns, then the four genes
tr, tg = ot["target_tractability"], ot["target"]
print("\n== target_tractability: distinct values of low-cardinality columns")
for col in tr.columns:
    n = tr[col].nunique()
    print(f"-- {col}: {n} distinct")
    if n <= 40:
        print(tr[col].value_counts(dropna=False).to_string())

print("\n== gene symbol -> Ensembl ID, looked up in target.approvedSymbol (returned id column: target.id)")
ids = tg.loc[tg["approvedSymbol"].isin(GENES), ["approvedSymbol", "id"]]
print(ids.to_string(index=False))
for sym in GENES:
    hits = ids[ids["approvedSymbol"] == sym]
    print(f"{sym}: {len(hits)} match(es)")
    for ens in hits["id"]:
        rows = tr[tr["targetId"] == ens]
        print(f"-- {sym} {ens}: {len(rows)} tractability rows, {int(rows['value'].sum())} True")
        print(rows.to_string(index=False))

# ---- c. DepMap
print("\n== DepMap")
eff = pd.read_csv(f"{DEP}/ScreenGeneEffect.csv", index_col=0)
print("ScreenGeneEffect.csv shape (rows x genes):", eff.shape)
print("first 5 column headers:", list(eff.columns[:5]))
print("first 5 row index values:", list(eff.index[:5]))
model = pd.read_csv(f"{DEP}/Model.csv")
print("Model.csv shape:", model.shape)
assert model["ModelID"].is_unique, "ModelID not unique in Model.csv"
assert eff.index.is_unique, "row index not unique in ScreenGeneEffect.csv"
print("\nOncotreeLineage value_counts:")
print(model["OncotreeLineage"].value_counts(dropna=False).to_string())
breast = model[model["OncotreeLineage"] == "Breast"]
shared = breast["ModelID"].isin(eff.index)
print(f"\nBreast models in Model.csv: {len(breast)}; also in ScreenGeneEffect index: {int(shared.sum())}")
print("\nOncotreeSubtype value_counts, Breast models:")
print(breast["OncotreeSubtype"].value_counts(dropna=False).to_string())

# ---- d. my mRNA matrix vs DepMap symbols
mr = pd.read_parquet("data/processed/mRNA_original.parquet")
print("\n== mRNA_original.parquet shape:", mr.shape)
print("first 5 column names:", list(mr.columns[:5]))
dep_symbols = {re.sub(r"\s*\(.*\)$", "", c) for c in eff.columns}
print("DepMap distinct symbols after stripping ' (ID)':", len(dep_symbols))
print("a few DepMap symbols:", sorted(dep_symbols)[:5])
mrna_cols = list(mr.columns)
not_in = [c for c in mrna_cols if c not in dep_symbols]
print(f"mRNA columns NOT in DepMap symbol set: {len(not_in)} of {len(mrna_cols)} "
      f"(match rate {1 - len(not_in) / len(mrna_cols):.4f})")
print("first 15 unmatched:", not_in[:15])
# diagnostic only: the mRNA headers use dots where official symbols use hyphens (A1BG.AS1 vs A1BG-AS1)
not_in2 = [c for c in mrna_cols if c.replace(".", "-") not in dep_symbols and c not in dep_symbols]
print(f"diagnostic, also trying '.' -> '-': unmatched {len(not_in2)} of {len(mrna_cols)} "
      f"(match rate {1 - len(not_in2) / len(mrna_cols):.4f})")
print("first 15 still unmatched:", not_in2[:15])
print("\nModel.csv columns:", list(model.columns))
print("row-index values in ScreenGeneEffect that start with 'ACH-':", int(eff.index.str.startswith("ACH-").sum()))
