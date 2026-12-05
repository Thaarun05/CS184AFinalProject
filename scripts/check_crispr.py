"""Structure checks for data/raw/depmap/CRISPRGeneEffect.csv. Prints only; no gene-effect value is printed or computed."""
import re
import pandas as pd

DEP = "data/raw/depmap"
eff = pd.read_csv(f"{DEP}/CRISPRGeneEffect.csv", index_col=0)
print("shape (models x genes):", eff.shape)
print("first 5 headers:", list(eff.columns[:5]))
print("last 5 headers:", list(eff.columns[-5:]))
assert eff.index.is_unique, "duplicate row index"
print("row index unique: True")
print("share of index values starting with 'ACH-':", round(eff.index.str.startswith("ACH-").mean(), 4))

model = pd.read_csv(f"{DEP}/Model.csv")
assert model["ModelID"].is_unique
breast = model[model["OncotreeLineage"] == "Breast"]
inb = breast[breast["ModelID"].isin(eff.index)]
print(f"Breast models in Model.csv: {len(breast)}; in CRISPRGeneEffect index: {len(inb)}")
print("OncotreeSubtype of those Breast models in the file:")
print(inb["OncotreeSubtype"].value_counts(dropna=False).to_string())

symbols = [re.sub(r"\s*\(.*\)$", "", c) for c in eff.columns]
print("gene columns:", len(symbols), "| distinct symbols:", len(set(symbols)),
      "| any symbol repeats:", len(symbols) != len(set(symbols)))
sset = set(symbols)
mr = pd.read_parquet("data/processed/mRNA_original.parquet")
mcols = list(mr.columns)
hit = sum(c in sset for c in mcols)
print(f"mRNA columns with an exact DepMap symbol match: {hit} of {len(mcols)} (match rate {hit/len(mcols):.4f})")
for g in ["PARP1", "CDK4", "CDK6", "ERBB2"]:
    print(f"{g}: in mRNA columns {g in set(mcols)}; in DepMap symbols {g in sset}")

d = pd.read_parquet("data/raw/opentargets/26.09/disease")
nm = d["name"].str.lower()
sel = d[nm.str.contains("breast") & nm.str.contains("cancer|carcinoma|neoplasm")][["id", "name"]].sort_values("name")
print(f"\nOpen Targets disease names with 'breast' and cancer/carcinoma/neoplasm: {len(sel)}")
print(sel.to_string(index=False))
