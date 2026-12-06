"""Tests for src/rank_targets.py on toy tables (no real data is read)."""
import numpy as np
import pandas as pd
import pytest

from src.rank_targets import (
    SIGNALS, aggregate, attribution_table, depmap_mean, druggability_count,
    rank_attribution, rank_signal, read_ot, safety_count,
)

GENES = pd.Index(["HELD", "G1", "G2", "G3"], name="gene")


def toy_values():
    """Four genes, six signals. HELD is mediocre on every allowed signal."""
    return pd.DataFrame({
        "attribution": [0.0, 1.0, 0.6, 0.2],     # higher better
        "contrast": [0.5, 3.0, 2.0, 1.0],        # higher better
        "depmap": [-0.1, -1.0, -0.5, -0.3],      # lower better
        "driver": [0.0, 1.0, 0.5, 0.25],         # higher better
        "druggability": [1.0, 5.0, 4.0, 3.0],    # higher better
        "safety": [3.0, 0.0, 1.0, 2.0],          # lower better
    }, index=GENES)


# ---------------------------------------------------------------- masking
def test_ranker_ignores_drug_link_column():
    clean = toy_values()
    leaky = clean.copy()
    # A drug-link column that would put the held-out gene first if it were used.
    leaky["clinical_target"] = [100.0, 0.0, 0.0, 0.0]
    leaky["drug_mechanism_of_action"] = [1.0, 0.0, 0.0, 0.0]
    r_clean = aggregate(clean)
    r_leaky = aggregate(leaky)
    pd.testing.assert_frame_equal(r_clean, r_leaky)
    assert r_leaky.loc["HELD", "final_rank"] == 4.0          # last, not first
    assert not any("clinical_target" in c or "drug_mechanism" in c for c in r_leaky.columns)


def test_clinical_tractability_removed_for_all_genes():
    # HELD's only True categories are the clinical-precedence ones -> 0 after masking.
    tract = pd.DataFrame({
        "targetId": ["E_HELD"] * 3 + ["E_G1"] * 2,
        "modality": ["SM", "SM", "AB", "SM", "SM"],
        "category": ["Approved Drug", "Advanced Clinical", "Phase 1 Clinical",
                     "Approved Drug", "High-Quality Pocket"],
        "value": [True, True, True, True, True],
    })
    link = pd.DataFrame({"gene": ["HELD", "G1"], "targetId": ["E_HELD", "E_G1"]})
    d = druggability_count(tract, link, pd.Index(["HELD", "G1"]))
    assert d["HELD"] == 0          # clinical categories never count
    assert d["G1"] == 1            # only the structural category counts


def test_read_ot_refuses_drug_and_clinical_folders():
    for banned in ["clinical_target", "drug_molecule", "drug_mechanism_of_action",
                   "evidence_clinical_precedence", "target_prioritisation", "target_essentiality"]:
        with pytest.raises(ValueError):
            read_ot(banned)


# ---------------------------------------------------------------- absent genes
def test_gene_absent_from_coefficients_ties_at_bottom():
    # Item 4: absent from coefficients.csv and weight zero both mean frequency 0,
    # tied at the bottom with the average rank.
    coef = pd.DataFrame({
        "fold": [0, 1, 2, 0],
        "gene": ["G1", "G1", "G1", "G2"],
        "class": ["Basal", "Basal", "Basal", "Basal"],
        "weight": [0.5, -0.4, 0.3, 0.1],
    })
    att = attribution_table(coef, GENES, ["Basal"])
    assert att.loc["G1", "freq"] == pytest.approx(0.6)
    assert att.loc["HELD", "freq"] == 0 and att.loc["G3", "freq"] == 0
    r = rank_attribution(att)
    assert r["G1"] == 1 and r["G2"] == 2
    assert r["HELD"] == r["G3"] == 3.5          # average of ranks 3 and 4


def test_luminal_takes_larger_class_frequency():
    coef = pd.DataFrame({
        "fold": [0, 1, 0],
        "gene": ["G1", "G1", "G1"],
        "class": ["LumA", "LumA", "LumB"],
        "weight": [0.5, 0.5, 0.9],
    })
    att = attribution_table(coef, GENES, ["LumA", "LumB"])
    assert att.loc["G1", "freq"] == pytest.approx(0.4) and att.loc["G1", "cls"] == "LumA"


def test_gene_absent_from_depmap_gets_median_rank():
    # Items 5, 12: no exact symbol match -> missing -> median rank of the present genes.
    effect = pd.DataFrame(np.tile([-1.0, -0.5, -0.2], (40, 1)), columns=["G1", "G2", "G3"])
    dep = depmap_mean(effect, GENES)
    assert np.isnan(dep["HELD"])
    r = rank_signal(dep, higher_is_better=False)
    assert list(r[["G1", "G2", "G3"]]) == [1.0, 2.0, 3.0]
    assert r["HELD"] == 2.0                    # median of 1, 2, 3


def test_depmap_too_few_lines_is_missing():
    effect = pd.DataFrame({"G1": [-1.0] * 29 + [np.nan] * 34, "G2": [-0.5] * 63})
    dep = depmap_mean(effect, pd.Index(["G1", "G2"]))
    assert np.isnan(dep["G1"]) and dep["G2"] == -0.5


def test_safety_no_row_is_zero_but_unmatched_is_missing():
    # Item 9: matched in target, no safety row -> 0 events (best tie).
    # Item 11: no match in target -> missing -> median rank.
    link = pd.DataFrame({"gene": ["G1", "G2", "G3"], "targetId": ["E1", "E2", "E3"]})
    safety = pd.DataFrame({"targetId": ["E1", "E1", "E2"], "eventId": ["a", "b", "a"]})
    s = safety_count(safety, link, GENES)
    assert s["G1"] == 2 and s["G2"] == 1 and s["G3"] == 0
    assert np.isnan(s["HELD"])
    r = rank_signal(s, higher_is_better=False)
    assert r["G3"] == 1 and r["HELD"] == 2.0


def test_signal_list_is_the_six_in_the_rule():
    assert list(SIGNALS) == ["attribution", "contrast", "depmap", "driver", "druggability", "safety"]
