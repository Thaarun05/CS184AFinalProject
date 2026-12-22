# Post-hoc AUC diagnostic on METABRIC

**Written:** 2026-12-21, before any AUC was computed. HEAD at writing: `3f2a201` (plus docs commit `82a6628`). The question and the decisions are the student's; the file was written by Claude Code at the student's request. `docs/external_rule.md` is frozen (its section 0: nothing changes once predictions exist) and is not edited by this file.

## 1. Question

The model's argmax calls failed to transfer to METABRIC (macro-F1 0.64, "does not transfer well"). Did its **probability ranking** transfer anyway? In other words, for each class, does the model still give higher probability to patients of that class than to patients of the other classes, even when the top-probability call is wrong?

## 2. Status of this analysis

- **Post-hoc and descriptive.** It was thought of after the METABRIC score was known, and it re-reads the METABRIC labels (`CLAUDIN_SUBTYPE`) after scoring. It is not part of the frozen test and not a second chance at it.
- **The headline stays: externally tested on METABRIC, macro-F1 0.64, does not transfer well.** Whatever the AUCs show, the band, the 0.64 and the wording in `results/metabric/score_summary.csv` do not change. The output file says this in a column.
- **No refit, no threshold or intercept tuning, no recalibration on METABRIC labels, no change to any existing file in `results/metabric/`.** The only new files are `results/metabric/posthoc_auc.csv` and `src/posthoc_auc.py`.
- Evidence label for every number from this analysis: **post-hoc, descriptive**. Not "validated", not a new test.

## 3. Inputs

| Cohort | Probabilities | Labels | Patients |
|---|---|---|---|
| METABRIC | `results/metabric/predictions.csv`, columns `p_LumA, p_Her2, p_LumB, p_Normal, p_Basal` | `CLAUDIN_SUBTYPE`, joined on patient ID, mapped with section 1 of the frozen rule | the 1,756 patients script 2 scored (claudin-low and NC dropped); the set must equal script 2's |
| TCGA baseline | `results/metabric/tcga_shared_cv/oof_predictions.csv` (shared-gene nested CV, out-of-fold) | its `y_true` column | all 671 |

- The score used is the **probability column, never `y_pred`**.
- Column order is asserted against the integers LumA 0, Her2 1, LumB 2, Normal 3, Basal 4.
- The TCGA baseline is the shared-gene run, the same gene set as the model applied to METABRIC, so the two cohorts differ in cohort and platform and not in genes.

## 4. Metric

- For each class k: **one-vs-rest AUC**, with patients of class k as positives, all other patients as negatives, and score = the model's probability for class k. Computed with the same code on both cohorts.
- **Macro AUC** = unweighted mean of the five per-class AUCs.
- **Difference** = METABRIC minus TCGA, per class and macro, as a point value beside both intervals. Not tested.
- AUC depends only on the order of the scores within one column. It is unchanged by any monotone shift of that column, so it does not depend on class mix or on where the decision boundary sits. That is why it can separate "the boundary moved" from "the signal died". It also means AUC says nothing about whether the probabilities are calibrated.

## 5. Confidence intervals

2,000 bootstrap resamples of patients with replacement, seed 42, 2.5th to 97.5th percentile, as in section 7 of the frozen rule. A resample is skipped only if some class has no positive or no negative in it (not expected; a skip count is saved). The TCGA pooled out-of-fold intervals ignore fold-to-fold variation, as in Phase 5.3.

## 6. Checks before any number is trusted

1. Probability column order matches the section 1 integers.
2. One class's AUC recomputed from the Mann-Whitney rank formula equals scikit-learn's to 1e-9.
3. Shuffled labels give AUC near 0.5 (seed 42).
4. The 1,756 METABRIC patients are exactly script 2's scored set.

If any check fails, no AUC is reported until the code is fixed.

## 7. What each outcome would and would not let me claim

Judgment readings, fixed now and not tuned afterwards. **The comparison is relative: each class's METABRIC AUC is judged against that class's own TCGA AUC.** The absolute level is reported beside it but never decides a reading. Reason: a class can have a modest AUC even in TCGA (Normal has 31 patients and TCGA recall about 0.52), and an absolute bar above that baseline would call a class that transferred perfectly a failure.

Rules, applied per class in this order:
1. **TCGA floor.** If the TCGA AUC for the class (point estimate) is below 0.80, the class is **ambiguous whatever METABRIC shows**, because there was little ranking to lose.
2. **Ranking survived:** METABRIC point AUC is no more than 0.05 below the TCGA point AUC (`AUC_METABRIC >= AUC_TCGA - 0.05`; a higher value also counts).
3. **Signal died ("clearly lower"):** the **upper end of the METABRIC 95% interval is more than 0.05 below the TCGA point estimate** (`high_METABRIC < AUC_TCGA - 0.05`).
4. **Ambiguous:** everything else, including a METABRIC point estimate more than 0.05 below TCGA whose interval upper end is not.

Recall from `score_summary.csv` is read beside the AUC, since "the boundary moved" needs low recall: if the ranking survived and recall is also close to TCGA, nothing was lost for that class.

| Per class | Rule that fires | Recall | Would allow saying | Would not allow saying |
|---|---|---|---|---|
| Ranking survived | 2 (and TCGA AUC at least 0.80) | low | for this class the ordering carries over and the loss is mostly where the argmax boundary sits (a shift of intercepts or scaling is consistent with this) | that the cause is a shift; that a re-thresholded model would reach any particular F1; that the model works in METABRIC |
| Signal died | 3 (and TCGA AUC at least 0.80) | low | for this class the model's probabilities no longer separate it from the others in this cohort | why (platform, scaling, label calling, cohort mix), which this test cannot split |
| Ambiguous | 1, or 4 | any | that the diagnostic does not settle it | either of the two readings above |

Across all outcomes:
- A high AUC does **not** make the 0.64 headline wrong, and it does not change the band.
- A high AUC is **not** evidence for any fix. Choosing a new threshold, intercept or scaling from METABRIC labels is tuning on a test set; any such change is a new method and needs another cohort (SCAN-B).
- METABRIC's PAM50 calls come from expression, so some circularity remains.
- The analysis cannot separate platform, scaling, label calling and cohort mix, as in section 7 of the frozen rule.

## 8. Outputs

`results/metabric/posthoc_auc.csv`: per class and macro, for METABRIC and TCGA: AUC, low, high, n positives, n negatives, plus the difference. Columns `headline_unchanged` and `evidence_label` carry the sentences in section 2. Script refuses to overwrite an existing output file.

## Addenda

**2026-12-21 (after the AUCs were computed; the rule itself was committed as `a6b9b14` before any AUC existed).** This addendum only narrows what rule 3 is allowed to claim. It changes no criterion, no threshold (0.05, 0.80) and no reading assigned to any class.
- Rule 3 ("clearly lower") permits one claim: **the ranking is clearly worse than in TCGA, by the margin given** (the TCGA point estimate minus 0.05, compared with the upper end of the METABRIC interval).
- It does **not** permit saying that the probabilities stop separating the class. Her2 (METABRIC AUC 0.911) and Normal (0.848) are far from chance.
- The label "signal died" in the section 7 table is not used in any write-up; the wording is the permitted claim above, with the numbers.
