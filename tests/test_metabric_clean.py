from src.metabric_clean import max_missing, clean
import numpy as np
import pandas as pd


def test_max_missing():
    assert max_missing(1980) == 99

def test_clean_drops_nan_and_blanks():
    raw = pd.DataFrame({
        "p1": [1.0, 2.0, 3.0, 4.0],
        "p2": [2.0, 3.0, 5.0, 8.0],
        "p3": [3.0, 5.0, 4.0, 1.0]},
        index=["GENE_A", np.nan, " ", "GENE_B"]
    )

    log = {}
    out = clean(raw, log)
    assert log["raw"] == 4
    assert log["after_blank_symbols"] == 2
    assert list(out.index) == ["GENE_A", "GENE_B"]

