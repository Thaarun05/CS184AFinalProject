import pandas as pd
from pathlib import Path
from src.metabric_clean import load_raw, clean


TCGA_PATH = "data/processed/mRNA_original.parquet"
COEF_PATH = "results/mrna_cv/coefficients.csv"
METABRIC_PATH = "data/raw/METABRIC/brca_metabric/data_mrna_illumina_microarray.txt"
CORE_CUTOFF = 236

OUT = Path("results/metabric")
OUT.mkdir(parents=True, exist_ok=True)

tcga = pd.read_parquet(TCGA_PATH) 
tcga_genes = tcga.columns.str.removeprefix("mRNA__")
assert len(tcga_genes) == 18206
assert tcga_genes.is_unique
# print(tcga_genes)

coef = pd.read_csv(COEF_PATH)
# print(coef)
coef["gene"] = coef["gene"].str.removeprefix("mRNA__")
nonzero = coef[coef["weight"] != 0] # keep only nonzero weights
folds_per_gene = nonzero.groupby("gene")["fold"].nunique()
core_genes = folds_per_gene[folds_per_gene == 5].index # keep genes with all 5 folds and take their names
# print(core_genes)
assert len(core_genes) == 262
assert core_genes.isin(tcga_genes).all()

log = {}
metabric = clean(load_raw(METABRIC_PATH), log)

in_metabric = tcga_genes.isin(metabric.index)
shared_genes = tcga_genes[in_metabric]
core_in_metabric = core_genes.isin(metabric.index)
n_core_shared = core_in_metabric.sum()
missing_core = core_genes[~core_in_metabric]

print(log)
print("core shared:", n_core_shared, "of", len(core_genes))
print("total shared:", len(shared_genes), "of", len(tcga_genes))
print("missing core genes:", list(missing_core))
print("GO" if n_core_shared >= CORE_CUTOFF else "NO-GO")

pd.Series(shared_genes, name="gene").to_csv(OUT / "shared_genes.csv", index=False)

summary = pd.Series({
    **log,
    "core_genes": len(core_genes),
    "core_shared": int(n_core_shared),
    "core_cutoff": CORE_CUTOFF,
    "tcga_genes": len(tcga_genes),
    "shared_genes": len(shared_genes),
    "decision": "GO" if n_core_shared >= CORE_CUTOFF else "NO-GO",
    "missing_core_genes": ";".join(missing_core),
}, name="value")
summary.to_csv(OUT / "overlap_summary.csv", index_label="item")

"""
Gene with most weight per class
(60, 14) ['basal', 'luminal', 'her2'] {'basal': 20, 'her2': 20, 'luminal': 20}
  group  rank_in_group      gene  selection_freq  mean_abs_weight
  basal              1     MKRN3             1.0         0.106934
luminal              8    KIF1BP             1.0         0.148597
luminal             13 RAB6C.AS1             1.0         0.142783
luminal             17      SDPR             1.0         0.126081
   her2              8    MIR568             1.0         0.069717
"""