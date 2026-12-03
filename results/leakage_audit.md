# Leakage audit

Last updated 2026-12-03. Evidence label for every model result in this project: pilot (one cohort, no outside validation).

## Data used
- Features: MLOmics GS-BRCA **Original** matrices only (mRNA, miRNA, Methy, CNV), 671 patients, saved as patient-indexed parquet files. Top and Aligned subsets are never used.
- Labels: PAM50 from `BRCA_label_num.csv`. Targets from clinical and receptor tables are listed in `docs/target_registry.md`.

## Known limits of the data (cannot be undone)
- The Original matrices are z-score normalized across all patients upstream (per the MLOmics README). Test patients therefore influenced the scale of the features. Results are labeled pilot.
- The matrices contain no missing values at all, which suggests imputation was also done upstream (not confirmed; check the README). The imputer in the pipeline will do nothing on these matrices.
- The Top subsets are ANOVA-selected using the class labels, so any number from them would be optimistic. They are not used.
- PAM50 is defined from RNA, so RNA-to-PAM50 is close to circular. An RNA-only result is reported beside every multimodal result. This is not leakage (no test patient influences training), but the score shows that mRNA can reproduce an mRNA-derived label. It has not yet been checked whether the PAM50 genes are among the 18,206 mRNA columns; an optional check (a gene list written down before any score, those columns dropped) would be design-stage.
- Training-fold gene variances in the mRNA matrix are all near 1 (fold 0: mean 0.99, middle half 0.97 to 1.01, range 0.65 to 1.21), consistent with per-gene z-scoring upstream.

## Label alignment
- `BRCA_label_num.csv` has no patient IDs. Labels were attached by position, using the sample order of the mRNA columns (the README says all files share sample order). This is the one deliberate exception to the rule of joining by ID.
- Alignment was verified against the receptor table, which is independent of the MLOmics files: LumA and LumB are 97 to 98% ER-positive among patients with a call, Basal is 88% ER-negative, and Her2 is 71% HER2-positive (Basal 6%, LumA 12%, LumB 23%). Normal is mixed, as expected for that class.
- The four matrices list patients in the same order (checked) and have no duplicate patient IDs.

## Inputs allowed and banned, by head
| Head | Allowed inputs | Banned inputs |
|---|---|---|
| PAM50 | omics, image, mutations | ER, PR, HER2, receptor subtype, stage |
| ER, PR, HER2 | omics, image, mutations | the other receptors, PAM50 labels |
| Histology | omics, image, mutations | none beyond the label itself |
| Node, metastasis | omics, image, age | stage, pT, pN, pM |
| Recurrence (PFI, DFI) | age, stage, a few omics summaries, WS1 out-of-fold outputs | treatment fields; every TCGA-CDR field used to derive the endpoints (`new_tumor_event_*`, `death_days_to`, `last_contact_days_to`, `vital_status`, `tumor_status`, `cause_of_death`, `treatment_outcome_first_course`, `margin_status`, `residual_tumor`, OS/DSS/DFI/PFI and their `.time` columns) |
`load_xy` builds X from omics files only, so cohort columns cannot enter X by accident; `tests/test_data.py` checks this.

## Splits
- Unit of splitting: patient. Each row is one patient (12-character TCGA ID), so a patient cannot appear in both train and test.
- Outer: 5-fold stratified on PAM50, `shuffle=True`, seed 42; assignments saved in `results/folds.csv` and reused for every target.
- Test-fold class counts (LumA, Her2, LumB, Normal, Basal): fold 0: 71/8/27/6/23; fold 1: 71/8/27/6/22; fold 2: 71/8/26/7/22; fold 3: 70/9/26/6/23; fold 4: 70/9/26/6/23.
- Inner (tuning): 3-fold. Normal has about 25 training patients per outer fold, so a 5-fold inner split would leave about 5 per inner test fold; 3-fold leaves about 8.
- `tests/test_splits.py` checks that train and test IDs are disjoint and cover all 671 for every fold.

## What is fit on what
- Scaling, feature screening, hyperparameter tuning, calibration and abstention thresholds are fit on training rows only, inside a Pipeline within nested cross-validation.
- Stacking: the second-level model is trained on out-of-fold probabilities from the outer-training patients only, then applied to the outer-test patients.
- Temperature scaling and the abstain threshold use inner out-of-fold probabilities from the outer-training patients, never predictions on rows the model was fit on, and never the test fold.
- Early stopping (if XGBoost is used) watches an inner validation fold, never the outer test fold.
- Any model chosen to be explained (coefficient stability or SHAP) is named before looking at outer scores.
- All modalities appear in the results table; none is dropped after seeing test scores.

## mRNA elastic-net settings (written 2026-12-01, before any outer-test score)
- Script: `src/nested_mrna.py`. Pipeline: median impute, standard scale, `SelectKBest(f_classif, k=2000)`, elastic-net logistic regression (`saga`, `max_iter=5000`, seed 42). Every step is refit on the training rows of each inner and outer fit.
- Change from PLAN 5.2: the screen is an ANOVA F-test instead of a variance screen. Training-fold gene variances are all near 1 (middle half 0.97 to 1.01, fold 0 training rows), so variance would not separate genes. The F-test uses labels, which is why it sits inside the Pipeline. It scores genes one at a time and can drop genes that matter only in combination.
- Why a screen at all: speed. `k=2000` was fixed without looking at any score. The full-gene model was not compared.
- Grid: C in {0.01, 0.1, 1.0}, l1_ratio in {0.2, 0.8}; inner 3-fold stratified, seed 42; selected on inner macro-F1.

### What was run and what it showed (2026-12-01)
- Structure: for each outer fold, `GridSearchCV` received only the outer-training rows, tried 6 settings x 3 inner splits, refit the best setting on all of those rows, and predicted the outer-test rows once. The test rows were never passed to `fit`. Fold assignments were joined to patients by ID, with asserts.
- Before any outer-test score: `k=2000`, the grid and `max_iter=5000` were fixed from timing, gene variances and a training-loss plot only. A 5-epoch dry run into a scratch folder checked the code; its scores were not read. Nothing was changed after the outer scores were seen.
- Chosen settings differ by outer fold: l1_ratio 0.2 in all five; C 1.0 in folds 0, 2, 3 and C 0.1 in folds 1, 4. Mean inner macro-F1 by setting (C, l1_ratio): (0.01, 0.2) 0.572; (0.01, 0.8) 0.289; (0.1, 0.2) 0.783; (0.1, 0.8) 0.720; (1.0, 0.2) 0.782; (1.0, 0.8) 0.771. These are tuning scores, not results.
- Result (pilot): pooled out-of-fold macro-F1 0.819, bootstrap 95% CI 0.770 to 0.860; majority baseline 0.138. Files: `results/modality_scores.csv`, `results/mrna_cv/`.
- Limits: the best l1_ratio and (in 3 of 5 folds) the best C are at the grid edge; the bootstrap resamples pooled predictions and ignores fold-to-fold variation (per-fold macro-F1 0.72 to 0.90), so intervals run narrow; all five final fits converged but inner-fit convergence was not checked; the ANOVA screen scores genes one at a time.
- Saved but not used for any choice: out-of-fold probabilities, nonzero weights per fold, the inner tuning log, the confusion matrix. Inner out-of-fold probabilities were not saved, so calibration and abstention (Phase 7) need a rerun of the inner fits.

## Receptors and cohort flags
- HER2 call: IHC first, FISH only when IHC is not Positive or Negative. Both assays are usable for 182 patients and disagree for 15 (12 IHC Positive and FISH Negative; 3 IHC Negative and FISH Positive); the IHC call is used for them. Equivocal, indeterminate and not-evaluated results are missing, not negative.
- 25 patients are flagged (12 male, 13 neoadjuvant). No one is removed. Results are reported with and without the flagged patients.

## Checks still to run
- One label-shuffle run on the small mRNA pipeline, one seed; result saved in `results/` and not used to retune (not run yet).
- The same protocol and an audit entry for miRNA, methylation and CNV, with the settings fixed before any score (miRNA needs `k` at most 345).
- Fusion, calibration and abstention checked against the rules above when they are built.