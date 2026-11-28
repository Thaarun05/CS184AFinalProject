import pandas as pd

cdr = pd.read_excel("data/raw/clinical/TCGA-CDR-SupplementalTableS1.xlsx",
                  sheet_name="TCGA-CDR",
                  header=0)
# print(x.sheet_names)
# print(cdr.shape)
# print(cdr.columns.tolist())

brca_rec = cdr[cdr["type"] == "BRCA"]
# print(brca_rec.shape)
ids = brca_rec["bcr_patient_barcode"]
# print(ids.is_unique, ids.isna().sum())
# print(ids.str.len().value_counts())

brca_rec = brca_rec.set_index("bcr_patient_barcode")
end_cols = [c for c in brca_rec.columns if c.startswith(("PFI", "DFI"))]
# print(end_cols)
# print(brca_rec[end_cols].dtypes)

cohort = pd.read_csv("data/processed/cohort.csv", index_col="patient_id", dtype=str)
shared = cohort.index.intersection(brca_rec.index)
# print(len(shared))


sub = brca_rec.loc[shared]

# for endpoint in ["PFI", "DFI"]:
#     print(endpoint, sub[endpoint].value_counts(dropna=False).to_dict())
#     print(sub[f"{endpoint}.time"].describe().round(0))


# bad_time = sub["PFI.time"].isna() | (sub["PFI.time"] <= 0)
# print(sub.loc[bad_time, ["PFI", "PFI.time", "DFI", "DFI.time"]])


keep = sub["PFI.time"].notna() & (sub["PFI.time"] > 0) & sub["PFI"].notna()
rec = sub.loc[keep, ["PFI", "PFI.time", "DFI", "DFI.time"]]
rec.index.name = "patient_id"
assert rec.index.is_unique and rec.index.isin(cohort.index).all()
assert len(rec) == 669 and rec["PFI"].sum() == 91
rec.to_csv("data/interim/recurrence.csv")
