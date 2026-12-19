import pandas as pd

# MAX_MISSING = 99  # 5% of 1,980 patients; a gene with exactly 99 missing stays
MIN_SD = 1e-8  # genes with a smaller SD cannot be z-scored



def load_raw(path, n_patients=1980, id_pattern=r"MB-\d{4}"):
    raw = pd.read_csv(path, sep="\t", index_col="Hugo_Symbol").drop(columns="Entrez_Gene_Id")
    assert len(raw.columns) == n_patients
    assert raw.columns.is_unique
    assert raw.columns.str.fullmatch(id_pattern).all()
    return raw

def max_missing(n_patients):
    return n_patients * 5 // 100  # 5% of the patients

def clean(raw, log=None):
    log = {} if log is None else log
    log["raw"] = len(raw)
    df = raw.copy()
    df.index = df.index.str.strip()
    # df = df[df.index != ""]
    df = df[df.index.notna() & (df.index != "")]
    log["after_blank_symbols"] = len(df)
    n_missing = df.isna().sum(axis=1)
    # df = df[n_missing <= MAX_MISSING]
    df = df[n_missing <= max_missing(raw.shape[1])]
    log["after_missingness_cut"] = len(df)
    df = df.apply(lambda row: row.fillna(row.median()), axis=1)
    df = df.groupby(level=0).mean()
    log["after_averaging_duplicates"] = len(df)
    sd = df.std(axis=1, ddof=1)
    df = df[sd >= MIN_SD]
    log["after_sd_filter"] = len(df)
    return df


def zscore(df):
    mean = df.mean(axis=1)
    sd = df.std(axis=1, ddof=1)
    return df.sub(mean, axis=0).div(sd, axis=0)


def align(df, shared_genes, feature_names):
    missing = [g for g in shared_genes if g not in df.index]
    assert not missing, f"{len(missing)} shared genes absent, first: {missing[:3]}"
    X = df.loc[shared_genes].T
    X.columns = ["mRNA__" + g for g in shared_genes]
    X.index.name = "patient_id"
    assert list(X.columns) == list(feature_names)
    return X