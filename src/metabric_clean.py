import pandas as pd

MAX_MISSING = 99  # 5% of 1,980 patients; a gene with exactly 99 missing stays
MIN_SD = 1e-8  # genes with a smaller SD cannot be z-scored


def load_raw(path):
    raw = pd.read_csv(path, sep="\t", index_col="Hugo_Symbol").drop(columns="Entrez_Gene_Id")
    assert len(raw.columns) == 1980
    assert raw.columns.is_unique
    assert raw.columns.str.fullmatch(r"MB-\d{4}").all()
    return raw

def clean(raw, log=None):
    log = {} if log is None else log
    log["raw"] = len(raw)
    df = raw.copy()
    df.index = df.index.str.strip()
    df = df[df.index != ""]
    log["after_blank_symbols"] = len(df)
    n_missing = df.isna().sum(axis=1)
    df = df[n_missing <= MAX_MISSING]
    log["after_missingness_cut"] = len(df)
    df = df.apply(lambda row: row.fillna(row.median()), axis=1)
    df = df.groupby(level=0).mean()
    log["after_averaging_duplicates"] = len(df)
    sd = df.std(axis=1, ddof=1)
    df = df[sd >= MIN_SD]
    log["after_sd_filter"] = len(df)
    return df

