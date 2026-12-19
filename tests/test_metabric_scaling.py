from pathlib import Path
import numpy as np
import pandas as pd
import pytest
from src.metabric_clean import zscore

ROOT = Path(__file__).resolve().parents[1]
MRNA = ROOT / "data/processed/mRNA_original.parquet"

@pytest.mark.skipif(not MRNA.exists(), reason="data/processed/mRNA_original.parquet is missing; the raw and processed data are not committed")
def test_zscore_undoes_scale_and_offset():
    original = pd.read_parquet(MRNA).T
    rng = np.random.default_rng(42)
    scale = pd.Series(rng.uniform(0.1, 3.0, len(original)), index=original.index)
    offset = pd.Series(rng.uniform(4, 14, len(original)), index=original.index)
    distorted = original.mul(scale, axis=0).add(offset, axis=0)
    assert np.allclose(distorted.mean(axis=1), offset)
    assert np.allclose(distorted.std(axis=1, ddof=1), scale)
    restored = zscore(distorted)
    assert restored.index.equals(original.index)
    assert restored.columns.equals(original.columns)
    max_diff = (restored - original).abs().max().max()
    print(max_diff)
    assert max_diff <= 1e-6
