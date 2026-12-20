# Leakage audit

Last updated 2026-12-05. Evidence label for every model result in this project: pilot (one cohort, no outside validation).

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
- Label shuffle, miRNA, Methy and CNV: done (results below).
- Fusion, calibration and abstention checked against the rules above when they are built.
## Other modalities, inner out-of-fold probabilities and shuffle check (written 2026-12-03, before any score)
Scripts: `src/nested_cv.py`, `src/inner_oof.py`, `src/shuffle_check.py`, launched by `scripts/run_overnight.sh`. Logs in `results/logs/`.
- miRNA, Methy, CNV: exactly the mRNA protocol (median impute, standard scale, `SelectKBest(f_classif, k)`, elastic-net logistic regression with `saga`, `max_iter=5000`, seed 42; grid C in {0.01, 0.1, 1.0} x l1_ratio in {0.2, 0.8}; inner 3-fold stratified, seed 42; macro-F1; the same outer folds from `results/folds.csv`). `k = min(2000, number of features)`: Methy and CNV use 2000; miRNA has 345 features, so k=345 and the screen keeps every feature (a no-op). Nothing was tuned per modality. Outputs in `results/mirna_cv/`, `results/methy_cv/`, `results/cnv_cv/` and one row each in `results/modality_scores.csv`.
- Inner out-of-fold probabilities (for Phase 6 fusion and Phase 7 calibration), every modality: for each outer fold, the setting that fold's search chose (read from `fold_params.csv`) is refit on 2 of the 3 inner parts of the outer-training patients and predicts the third, using the same `StratifiedKFold(3, shuffle=True, random_state=42)` split as the tuning run. Outer-test patients are never used. Each outer-training patient gets one probability vector per outer fold. Inner-fit convergence is recorded. Output: `inner_oof_proba.csv` and `inner_fits.csv` in each modality's folder; the existing mRNA files are not modified.
- Shuffle check (Phase 5.4): the PAM50 label values are permuted once across patients (`np.random.default_rng(42).permutation`), patient IDs and outer folds unchanged. The mRNA pipeline is fit at one fixed setting (k=2000, C=0.1, l1_ratio=0.2, `max_iter=5000`), with no grid. This setting was picked after seeing the real mRNA run (l1_ratio 0.2 was chosen in all five mRNA folds, but C 0.1 in only two; C 1.0 was chosen in three), so this run is a leakage test, not a tuned result. Pooled out-of-fold macro-F1 against the shuffled labels should be near chance and far below 0.819. Whatever it shows, nothing is retuned. Output: `results/shuffle_check.csv`, `results/shuffle_check_folds.csv`.
- Code was checked with 5-epoch dry runs into a scratch folder; their scores were not read, and `results/modality_scores.csv` was checked to be unchanged by them.

### Overnight results (run 2026-12-03 03:06 to 03:44; recorded 2026-12-05; all 8 steps exit 0; every number is pilot, from `results/`)
- Shuffle check: pooled out-of-fold macro-F1 against the shuffled labels 0.165 (95% CI 0.145 to 0.186), accuracy 0.374, per-fold macro-F1 0.146 to 0.177, all five fits converged. 36.4% of patients kept their true label by chance. Her2 and Normal recall were 0, and the model leaned on LumA (recall 0.63). This is near chance and far below the real 0.819, so this check found no sign that test labels reach the fit. It cannot show the absence of every leak (for example a leak that needs real signal). The fixed setting was chosen after seeing the real run, so this is a leakage test only.
- Other modalities, same protocol (macro-F1 with bootstrap 95% CI; Normal recall): miRNA (k=345, screen keeps all) 0.721 (0.669 to 0.768), Normal 0.42; Methy 0.715 (0.664 to 0.759), Normal 0.35; CNV 0.528 (0.486 to 0.570), Normal 0.03 (1 of 31). mRNA 0.819 (0.770 to 0.860) stays the best single modality. No modality was dropped. Chosen settings: l1_ratio 0.2 in 14 of 20 outer folds across the four modalities (all of mRNA and miRNA, 3 of 5 for Methy, 1 of 5 for CNV); CNV and Methy chose 0.8 in the rest, and C sits at a grid edge in many folds. The grid was not changed. The bootstrap intervals ignore fold-to-fold variation, so they run narrow.
- Convergence: all 20 outer refits (5 per modality) stopped before `max_iter=5000` (mRNA 2,661 to 3,077 epochs; miRNA 383 to 1,382; Methy 2,168 to 3,880; CNV 1,822 to 3,679). Inner out-of-fold fits (15 per modality): mRNA, miRNA and Methy 15 of 15 converged; CNV 14 of 15 (one hit 5000). `nested_CNV.log` also has 4 ConvergenceWarnings from tuning fits, so some CNV settings in the grid search did not fully converge; the CNV result is the least reliable.
- Inner out-of-fold probabilities saved for all four modalities (`*/inner_oof_proba.csv`: 2,684 rows each, 536 or 537 patients per outer fold) with `inner_fits.csv`. They feed Phase 6 and Phase 7. The key is (patient_id, fold), since each patient is in four outer-training sets.
- Fusion naming caveat: PLAN 6.2 asked for the best single modality to be named before scores were seen. That was not done, so fusion will be reported beside every single modality, with mRNA named as the comparison afterwards, not in advance.
- Circularity reminder: mRNA predicts a label defined from mRNA. This is not leakage, and it is why the RNA-only line is kept separate.

## Phase 9: target ranking (Workstream 4), written 2026-12-06 after the run; the rule itself was written first
The frozen rule is `results/rediscovery_rule.md`, written before any ranking code, with its open questions resolved on 2026-12-05 and 2026-12-06, both before any DepMap score was inspected. Code: `src/rank_targets.py`, tested by `tests/test_rank_targets.py`. This head predicts no Y; it ranks genes, so the leakage question is whether the answer leaks into the ranking rather than whether test rows leak into a fit.
- Attribution comes from the five outer folds' refit mRNA models (`results/mrna_cv/coefficients.csv`), fit on outer-training rows only under the nested-CV rules above. Nothing in the ranking refits a model or touches a test fold.
- Masking: in `target_tractability`, the "Approved Drug", "Advanced Clinical" and "Phase 1 Clinical" categories are removed for every gene, not only for PARP1, CDK4, CDK6 and ERBB2. Druggability therefore means structural and ligand tractability only. The removal was specified in the rule before the run, not after a disappointing rank.
- Aggregation is an equal-weight mean of the six signal ranks, with a missing signal taking the median rank. No weight was changed after seeing a rank, and nothing was tuned against the known answers.
- Result (one run only, pilot): pass is the top 5% of 18,206 genes, rank 910 or better. PARP1 787 (Basal), CDK4 795 and CDK6 233 (Luminal), ERBB2 3 (Her2). All four pass.
- Honest limits, from `results/single_signal_ranks.csv`: druggability alone also passes all four, so the six-signal result is not clearly better than that one signal; attribution alone finds only ERBB2; CDK4 and CDK6 pass through signals that do not depend on the group; safety is barely informative; selection frequency ignores the sign of a coefficient; and there are only four test genes, so the pass rate carries almost no weight. ERBB2 in the Her2 group is close to circular and is a sanity check, not evidence.

## Phase 11: METABRIC external test (written 2026-12-17, before any METABRIC expression value was read)
The full protocol is `docs/external_rule.md`, committed as `15c0207`. This section records only what is fit on what. At the time of writing, no METABRIC expression file has been opened.
- METABRIC is test-only. No model, screen, grid, threshold or band is chosen using it, and the bands and the go/no-go cutoff were fixed in the rule before any overlap was counted.
- **One named exception.** Each METABRIC gene is z-scored within METABRIC: its own mean and SD (`ddof=1`) across all 1,980 patients. The exception also covers the fill medians, the 5% missingness cutoff and the no-variation filter, because those read METABRIC expression values too. No label is used by any of them.
- Why the exception is needed: the pipeline's `StandardScaler` is fitted on TCGA and applies TCGA's means and SDs at predict time. It never rescales METABRIC to itself, so raw log2 intensities would enter a model trained on z-scores and the predictions would be meaningless. `ddof=1` matches how the MLOmics matrices were scaled.
- Why all 1,980 and not the 1,756 scored: choosing the 1,756 uses the labels, so computing means and SDs on that subset would let labels reach the scaling.
- Cost of the exception, recorded here as a limit rather than a defect: the method needs a whole cohort and cannot score a single new patient, and it assumes a similar mix of patients in both cohorts. LumA is 53% of TCGA and 40% of the METABRIC patients scored.
- Shared genes: the model is retrained on genes present in both cohorts, and the TCGA nested CV is rerun on that same gene set under the protocol above. Without that rerun a drop could not be split between losing genes and the new cohort. A low shared-gene score is reported and is not a reason to stop or change anything.
- Two-script split: `src/metabric_predict.py` never opens a METABRIC clinical file and its predictions are committed before `src/metabric_score.py` joins the labels. Only four mechanical checks are allowed between the two, and counting predicted classes is not one of them, because the true class counts are already known.
- Two tests must pass before METABRIC is predicted: scaling invariance (a random positive multiplier and offset per gene must be removed by the z-score function) and a full TCGA plumbing check against fold 0's saved predictions. Both run on TCGA only, where the answer is known.
- Claim limit: a pass would validate only this shared-gene mRNA model reproducing PAM50 calls in another cohort. METABRIC's labels are also defined from expression, so the circularity noted above remains, and 0.819 stays pilot.
- **Step 1 as run (2026-12-18).** `src/metabric_clean.py` read METABRIC expression values for the first time. It uses expression only; no label and no METABRIC clinical file was opened, and only counts and gene names were printed. The named exception was used as written: the per-gene median fill touched 16 cells in 11 genes; the missingness cutoff (more than 99 of 1,980) and the no-variation filter (SD below 1e-8, `ddof=1`) removed no genes; averaging duplicate symbols removed 218 rows (20,603 to 20,385). The z-score itself had not been written or run at that point (see the 2026-12-19 note below). Gene overlap, by exact matching: 239 of 262 core genes (go at 236) and 15,455 of 18,206 in total. 641 TCGA symbols contain a dot, likely a hyphen converted when the matrix was built (for example `RAB6C.AS1`); not checked against HGNC. The three dotted core genes are all unmatched. Five of the 60 top-ranked classifier genes are not shared (`MKRN3`, `KIF1BP`, `RAB6C.AS1`, `SDPR`, `MIR568`), so the shared-gene model differs from the 0.819 model, and the shared-gene TCGA rerun is what measures that cost.
- **Z-score and tests (2026-12-19).** `zscore` in `src/metabric_clean.py` uses expression values only (no label) and is fitted on all patients of the cohort being scored, as section 3 of the rule names. The scaling test and the plumbing check ran on TCGA only; no METABRIC value was involved in them. The edits to `load_raw` and `clean` (parameters for the number and pattern of patient IDs, NaN symbols dropped with blank ones, the missingness cutoff computed as 5% of the patient count) left the step 1 outputs byte-identical.
- **Final model (2026-12-19, commit `1210725`).** Fit on TCGA only: all 671 patients (the 25 flagged included), 15,455 shared genes. The imputer, scaler, ANOVA screen and tuning all sit inside one `GridSearchCV` pipeline (inner 3-fold, seed 42), so nothing was fitted outside the training rows. No METABRIC expression value, label or clinical file was read for this step; the feature-name check ran `align()` on a made-up frame. The final model was not scored on any data. Its inner macro-F1 (0.792) is a tuning score, not a result, and the shared-gene CV score (0.789) stands in for the model (rule section 6). The known small leak remains: the TCGA matrices were z-scored across all 671 patients before any split. Pilot until scored on METABRIC.
- **Predictions (2026-12-20, commit `8d4270b`).** `src/metabric_predict.py` read the METABRIC expression file only, with the model checked against its committed hash. No label, clinical file or predicted-class count was looked at before commit. The per-gene z-score on all 1,980 patients is the one named exception in rule section 3.
