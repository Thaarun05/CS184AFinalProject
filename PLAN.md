# PLAN.md: CS 184A final, Workstreams 1, 2 and 4

Read AGENTS.md and PROJECT_CONTEXT.md first. Tutor mode: explain, review, give small snippets. Thaarun writes every script.

## Opening prompt (paste into a new Ask-mode chat, one chat per task)
"Read @AGENTS.md and @PROJECT_CONTEXT.md and @PLAN.md. We are on Phase N, task N.N. Do not write the script. Tell me what to print first and what to report back, then walk me through the first snippet line by line. I will write the code and paste it back for review."

## Timing
Status as of 2026-11-27: Phases 1 to 3 are done. The presentation was 2026-12-07 (moved from 2026-12-08). Target: everything finished by Dec 2 to Dec 4, with Dec 5 to 7 as buffer and rehearsal.
Status as of 2026-12-05: Phases 1 to 4 are done; Phase 5 is done for 5.1 to 5.5 and 5.7 (shuffle check and all four modalities; the overnight results are recorded in the leakage audit); 5.6 and 5.8 are not done; the inner out-of-fold probabilities for Phases 6 and 7 are saved. Phases 6 to 10 have not started. The project is behind the day plan below (Phase 5 was due Nov 29). Next steps and the suggested cuts are in PROJECT_CONTEXT.MD.
Schedule change (2026-12-03): the presentation is 2026-12-07, and programming ends Friday 2026-12-04. Overnight Dec 2-3: shuffle check, inner out-of-fold probabilities for all modalities, miRNA/Methy/CNV nested CV. Thursday Dec 3: node status (8b), fusion (6), calibration (7). Friday Dec 4: target ranking (9), then `src/report.py` and figures (10). The day plan below is kept for history.
Tags: MUST / SHOULD / STRETCH. Cut order if behind: STRETCH, then radiology (Phase 8c, audit only), then ablations, then Workstream 2 recurrence, then slide imaging. Never cut: the leakage audit, the RNA-only line, the masked rediscovery.

## Scope update (2026-11-27)
Workstreams 1, 2 and 4 from the full-vision roadmap, all in silico. Each Y gets its own head (a separate model) on shared inputs, evaluated on the same outer folds, through one `run_target(X, y)` function. Workstream 4 predicts no Y; it ranks genes per subtype group.

Target registry (write it as `docs/target_registry.md` before modeling; counts are for all 1,097 patients, so the 671 cohort will have fewer):
| WS | Y | Label source | Type | Evidence |
|---|---|---|---|---|
| 1 | PAM50 subtype | MLOmics labels | 5 classes: 353 / 132 / 113 / 42 / 31 | pilot |
| 1 | ER, PR, HER2 status | `receptors.csv` | binary, 3 heads; partly circular | pilot |
| 1 | Receptor subtype | `receptors.csv` | HR+/HER2- 606, TNBC 161, HER2+ 184 | pilot |
| 1 | Histology | Biotab `histological_type` | IDC 784 / ILC 203 / other 110 | pilot |
| 2 | Lymph node status | Biotab `ajcc_nodes_pathologic_pn` | N0 about 516 vs N+ about 561 | pilot |
| 2 | Distant metastasis at diagnosis | Biotab `ajcc_metastasis_pathologic_pm` | 22 positives | pilot with interval, or design |
| 2 | Progression-free interval (PFI, primary); DFI secondary | TCGA-CDR table, `data/interim/recurrence.csv` | time-to-event; in the cohort PFI 669 patients / 91 events, DFI 583 / 54 | pilot (DFI with low-events flag) |
| 4 | none (a ranking) | subtype groups from WS1; known drug targets as the test | ranking | pilot |
Include a Y only if its smallest group has about 30 patients; otherwise report it with an interval as pilot, or as design. Stage is skipped as a separate Y (it is derived from the node and metastasis calls). The Stage 0 gate (tumor vs normal, tissue of origin, out-of-distribution) is design; see STRETCH.

Allowed and banned inputs per head (copy into `results/leakage_audit.md`):
| Head | Allowed inputs | Banned inputs |
|---|---|---|
| PAM50 | omics, image, mutations | ER, PR, HER2, receptor subtype, stage |
| ER, PR, HER2 | omics, image, mutations | the other receptors, PAM50 labels |
| Histology | omics, image, mutations | none beyond the label itself |
| Node, metastasis | omics, image, age | stage, pT, pN, pM |
| Recurrence | age, stage, a few omics summaries, WS1 out-of-fold outputs | treatment fields; every CDR field used to derive the endpoints (`new_tumor_event_*`, `death_days_to`, `last_contact_days_to`, `vital_status`, `tumor_status`, `cause_of_death`, `margin_status`, OS/DSS/DFI/PFI columns) |
Evaluate every head on the same outer folds, so a WS1 prediction for a held-out patient came from a model that never saw that patient and can feed WS2 without leaking.

## Ground truth about the files (verified in the repo, not guessed)
- `src/load_clinical.py` loads `data/raw/clinical/clinical.tsv` into MySQL database `brca_project`, table `clinical_raw`. It uses `if_exists="replace"`, so do not re-run it while working on the collapse.
- `clinical.tsv` has repeated rows per patient. Print `DESCRIBE clinical_raw` before writing any query, and confirm `cases_submitter_id` survived the 5% column filter.
- `follow_up.tsv` is out of scope for this class-project pass.
- `data/raw/clinical/GS-Subtype labels.xlsx` (with a space) only maps class numbers to names: 0 LumA, 1 Her2, 2 LumB, 3 Normal, 4 Basal. The per-patient labels are in the MLOmics file `BRCA_label_num.csv` (column `Label`, no patient IDs). Verified counts: LumA 353, LumB 132, Basal 113, Her2 42, Normal 31 (671 total).
- `nationwidechildrens.org_clinical_patient_brca.txt` is the receptor source. It is tab-separated with a header plus two metadata rows; read it with `sep="\t"`, `dtype=str`, and `skiprows=[1, 2]`. Use `bcr_patient_barcode` as the 12-character patient key. It was downloaded from the GDC API (Clinical Supplement, BCR Biotab, file id `8162d394-8b64-4da2-9f5b-d164c54b9608`).
- MLOmics: put the download in the existing `data/raw/MLOmics/` (do not create a second folder). Its README says: rows are features and columns are patients; values are z-score normalized; **Top** means ANOVA-selected (mRNA 5000, miRNA 200, methylation 5000, CNV 5000); **Original** sizes for GS-BRCA are mRNA 18206, miRNA 345, methylation 19049, CNV 19533. Verified: the Original matrices have 671 samples each (mRNA 18,206, CNV 19,533, Methy 19,049, miRNA 345 features), no duplicate patient IDs, the same patient order in all four modalities, and zero missing values. Sample headers map to patient IDs by changing dots to hyphens and keeping the first 12 characters.
- Clinical IDs are hyphenated (for example TCGA-E2-A1IU). Print omics IDs and their lengths before slicing to 12 characters.

## Evidence rules for this project
- **Top files are ANOVA-selected, so selection used the labels. Never use them as the model input.** Model on **Original**. If Top is ever loaded, save it under a different name and label any number from it design only.
- The matrices are already z-scored across all patients. That is a small leak you cannot undo without raw counts. Record it in the audit and label every model result **pilot**.
- The matrices contain no missing values at all, which suggests imputation was also done upstream (check the README). Record this in the audit too; the imputation step in the Pipeline will do nothing on these matrices.
- Nothing is **validated** unless it is tested on an outside cohort.
- Split by 12-character patient ID, never by clinical_raw row.

## Phase 1: Patient key and clinical descriptors (Nov 22) [MUST]
Files: `src/collapse_clinical.py`, `data/interim/clinical_patient.csv`, `tests/test_clinical_patient.py`.

1.1 [done] `DESCRIBE clinical_raw`: 65 columns, `cases_submitter_id` present.
1.2 [done] 5,546 rows, 1,098 distinct patients, 0 null IDs; rows per patient range from 1 to 40.
1.3 [done] Within-patient variation: `treatments_*` varies for most patients, and `diagnoses_*` varies for up to 182 patients (several have more than one diagnosis: prior primary, metastasis, or a second cancer in another organ). `cases_*` and `demographic_*` never vary. So `diagnoses_*` and `treatments_*` are left out on purpose. Keep this summary in `docs/data_notes.md`; `data/` is local-only and not committed.
1.4 Build `clinical_patient`:
    - Select `cases_case_id`, `cases_submitter_id`, `cases_disease_type`, `cases_primary_site`, `demographic_age_at_index`, `demographic_sex_at_birth`, `demographic_vital_status`.
    - Run `drop_duplicates()` (not `MAX`, because `MAX` hides disagreements between a patient's rows).
    - Rename `cases_submitter_id` to `patient_id`.
    - Do not include any `diagnoses_` or `treatments_` column.
1.5 Save `data/interim/clinical_patient.csv` from the script. Optional: also write it to MySQL as `clinical_patient`.
Asserts and test: exactly 1,098 rows; `patient_id` is unique; `TCGA-BH-A0B2` is present; no column starts with `diagnoses_` or `treatments_`; the patient-ID set equals the set of non-null `cases_submitter_id` values in `clinical_raw`.
If the uniqueness assert fails: print the duplicated IDs with `duplicated("patient_id", keep=False)` and report them. It means a descriptive field disagrees within a patient.
Use: the patient key for ID-based alignment later, plus a few cohort descriptors. Not a source of model features.

## Phase 2: Receptor audit (Nov 22) [MUST]
Files: `src/inspect_receptor_csv.py`, `data/interim/receptors.csv`, `tests/test_receptors.py`.
Before writing any data artifact: `data/` must be in `.gitignore`.

2.1 [done] Read `data/raw/clinical/nationwidechildrens.org_clinical_patient_brca.txt` with `sep="\t"`, `dtype=str`, and `skiprows=[1, 2]`. `bcr_patient_barcode` has 1,097 unique, non-null, 12-character IDs.
2.2 [done] Derive ER and PR from explicit IHC `Positive`/`Negative` calls; all other values are missing. For HER2, retain an IHC `Positive`/`Negative` call; otherwise use a FISH `Positive`/`Negative` call; otherwise leave it missing. Record `HER2_source` as `IHC` or `FISH`. Final missing counts: ER 51, PR 54, HER2 140. HER2 sources: 728 IHC, 229 FISH. Both assays are usable for 182 patients and they disagree for 15 (12 IHC Positive / FISH Negative, 3 IHC Negative / FISH Positive); the IHC call is used for those. They are the only patients the IHC-first rule affects (FISH-first would change HER2-positive from 194 to 185). Record this in `docs/data_notes.md`.
2.3 [done] Derive `exclude_flag` without dropping rows: `male` for `gender == "MALE"` (12 patients), `neoadjuvant` for `history_neoadjuvant_treatment == "Yes"` (13 patients). The groups do not overlap; 1,072 values are missing. Save exactly `patient_id`, `ER`, `PR`, `HER2`, `HER2_source`, `exclude_flag` to `data/interim/receptors.csv`.
2.4 [done] Compare the patient-ID sets with `Index.intersection`, not row order: 1,097 IDs are shared; `TCGA-BH-A0B2` is clinical-only; no receptor ID is unmatched.
2.5 [done] Keep all rows in `receptors.csv` and `clinical_patient`. Apply `exclude_flag` only when constructing the Phase 3 modeling cohort, and report results with and without the 25 flagged patients. Receptors and flags are never model inputs.
Test: add checks that `receptors.csv` has one row per patient ID, every ID has length 12, and ER, PR, and HER2 are absent from the model feature list.
Use: this CSV is the only receptor source for this project; `follow_up.tsv` is out of scope. Receptors describe the cohort and cross-check labels. They are never model inputs.

## Phase 3: Omics and labels (Nov 23-27) [MUST] [done]
Files: `src/build_processed.py`, `src/data.py`, `tests/test_data.py`. Outputs in `data/processed/` (local only): `{mRNA,miRNA,Methy,CNV}_original.parquet`, `labels.csv`, `cohort.csv`.
3.1 [done] MLOmics GS-BRCA is in `data/raw/MLOmics/Main_Dataset/Classification_datasets/GS-BRCA/` with `Original`, `Top` and `Aligned` subfolders. Original matrices are features x samples, 671 samples each, no duplicate patient IDs, same patient order across modalities, zero missing values. Top and Aligned are not used for modeling.
3.2 [done] The xlsx only maps class numbers to names. Per-patient labels come from `BRCA_label_num.csv`. Counts: LumA 353, LumB 132, Basal 113, Her2 42, Normal 31.
3.3 [done] Labels are attached by position, using the sample order of the mRNA columns (the README says all files share sample order). This is the one deliberate exception to the ID-join rule. The alignment was verified against receptors: LumA and LumB are 97-98% ER-positive among patients with a call, Basal is 88% ER-negative, and Her2 is 71% HER2-positive (Basal 6%, LumA 12%, LumB 23%). Normal is mixed, as expected for that class.
3.4 [done] Matrices are saved as patients x features parquet files indexed by 12-character patient ID, with `labels.csv` and a unified `cohort.csv` (labels, clinical descriptors, receptors, `exclude_flag`; 671 rows). `load_xy(modalities, drop_flagged=False)` in `src/data.py` builds X from omics only and can optionally drop flagged patients.
3.5 A second expression download from GDC is not needed because Original is complete.
Test: `tests/test_data.py` checks 671 rows, only mRNA-prefixed columns for `load_xy(["mRNA"])`, and class counts 353 / 42 / 132 / 31 / 113 for labels 0 to 4.

## Phase 4: Leakage audit and splits (Nov 27-28) [MUST] [done]
Files: `results/leakage_audit.md`, `src/splits.py`, `tests/test_splits.py`.
4.1 Write the audit: what is fit on what; selection, imputation and scaling live inside the Pipeline; split key is patient ID; receptors out of X; Top is ANOVA-selected; matrices are pre-z-scored.
4.2 Outer 5-fold stratified split with seeds (start with one repeat). Print the smallest class count in every outer test fold and every inner test fold. If an inner fold would hold fewer than 5 of a class, lower `n_splits` and record why.
Test: train and test IDs are disjoint and cover the full index for every fold; a toy case with a repeated ID is rejected.
Status 2026-11-28: done. `outer_folds(y, n_splits=5, seed=42)` in `src/splits.py` returns patient IDs per fold and asserts the index is unique; `results/folds.csv` holds the fold assignment for all 671 patients and every target reuses it; `results/leakage_audit.md` is written; `tests/test_splits.py` passes. Test-fold class counts (LumA, Her2, LumB, Normal, Basal) are about 70/8-9/26-27/6-7/22-23. Two small gaps, optional: a toy test that a repeated ID is rejected (currently only an assert inside `outer_folds`), and printing inner-fold class counts to confirm the 3-fold choice (so far justified by arithmetic only).

## Phase 5: Per-modality models (Nov 27-29) [MUST for RNA elastic-net; SHOULD for others] [partly done: mRNA]
Files: `src/modality_models.py` (majority baseline and one timed fit), `src/nested_mrna.py` (nested CV for mRNA), `src/plot_convergence.py`, `results/modality_scores.csv` (macro-F1, bootstrap low and high, per-class recall, seed), `results/mrna_cv/`, `results/mrna_timing*.csv`, `results/mrna_convergence.*`.
5.1 [done 2026-11-29] Majority baseline. Any "handful of features" baseline uses a gene list written down before any score, never genes chosen by looking at the labels.
5.2 [done 2026-12-01 for mRNA; the screen changed, see the status below] RNA elastic-net logistic regression as a Pipeline (impute, scale, model), `solver="saga"`, explicit `max_iter`, tiny inner grid over C and l1_ratio. Time one fit first. If it is too slow, add a variance screen inside the Pipeline, fit on training rows only.
5.3 [done 2026-12-01 for mRNA] Report OOF macro-F1 with a bootstrap 95% CI, per-class recall, confusion matrix. Bootstrap by resampling the pooled outer-test predictions (do not refit the search). State the limitation: this ignores fold-to-fold variation, so intervals run slightly narrow.
5.4 [done 2026-12-03: macro-F1 0.165, CI 0.145 to 0.186, near chance, pilot] One label-shuffle check: shuffle only y, one seed, the small RNA pipeline, write the score to `results/`, do not retune afterwards.
5.5 [done 2026-12-03: miRNA 0.721, Methy 0.715, CNV 0.528; `src/nested_cv.py`] SHOULD: the same protocol for miRNA, methylation, CNV (Original). Do not drop any modality from the table after seeing scores.
5.6 SHOULD: XGBoost on RNA only. Early stopping watches an inner validation fold, never the outer test fold.
5.7 The RNA-only result is always its own line, with the sentence that PAM50 is defined from RNA, so this comparison is partly circular.
5.8 Write `run_target(X, y)` once, then run every Y in the registry through it with the same outer folds. Each Y uses only its allowed inputs and only patients with a usable label (for example drop NX and MX). Save one results table with a row per target and modality.
Test: on a toy train and test frame, imputed values and scaler mean match the training rows only.
Status 2026-12-03 (mRNA only; every number below is pilot and comes from files in `results/`):
- 5.1 done. Majority baseline: macro-F1 0.1379, LumA recall 1 and all other recalls 0 (row `majority` in `modality_scores.csv`).
- 5.2 done, with changes from the plan. One fit on all 18,206 genes (C 0.1, l1_ratio 0.5, 1,000 epochs) took about 194 s and did not converge (`mrna_timing.csv`). After z-scoring, training-fold gene variances are all near 1 (middle half 0.97 to 1.01), so a variance screen cannot separate genes; the screen is `SelectKBest(f_classif, k=2000)` inside the Pipeline instead (fixed before any outer score, recorded in the audit). The `k=2000` fit at 1,000 epochs still did not converge, and the loss plot (`mrna_convergence.png`) was still falling, so `max_iter=5000`. The first row of `mrna_timing_2.csv` (344 s) is contaminated by a runaway background process; the rerun took 24 s. Pipeline: impute, scale, screen, model. Grid: C in {0.01, 0.1, 1.0} x l1_ratio in {0.2, 0.8}; inner 3-fold, seed 42; scoring macro-F1. scikit-learn 1.9.1 deprecates `penalty`, so elastic net is set with `l1_ratio` strictly between 0 and 1.
- 5.3 done. `src/nested_mrna.py` ran 5 outer folds x (6 settings x 3 inner fits + 1 refit) = 95 fits in about 16 minutes. Pooled out-of-fold macro-F1 0.819 (bootstrap 95% CI 0.770 to 0.860, 2,000 resamples, seed 42), accuracy 0.863. Recall: Basal 0.97, LumA 0.91, Her2 0.81 (CI 0.68 to 0.92), LumB 0.73, Normal 0.58 (CI 0.39 to 0.76). LumA and LumB confusion makes up 62 of the 92 errors. Per outer test fold macro-F1 ranges from 0.72 to 0.90. Chosen settings differ by fold (l1_ratio 0.2 in all five; C 1.0 in folds 0, 2, 3 and 0.1 in folds 1, 4); all five final fits converged (2,661 to 3,077 epochs). Convergence of the inner fits was not checked.
- 5.7: the mRNA result is the RNA-only line. PAM50 is defined from mRNA expression, so it is partly circular; it is not leakage. Whether the PAM50 genes are among the 18,206 columns has not been printed.
- Limits: the best l1_ratio and (in 3 of 5 folds) the best C sit at a grid edge; the grid was not changed after seeing outer scores. The bootstrap interval ignores fold-to-fold variation.
- Not saved: inner out-of-fold probabilities (needed for Phase 7; a small rerun is required). Saved: out-of-fold probabilities per patient, per-fold chosen settings, the inner tuning log, nonzero weights and the confusion matrix, all in `results/mrna_cv/`.
- Overnight batch (2026-12-03, all exit 0): 5.4 and 5.5 done, plus inner out-of-fold probabilities for all four modalities (`results/*_cv/inner_oof_proba.csv`). Scores, convergence and caveats are in `results/leakage_audit.md`. CNV is the weakest (Normal recall 0.03; one inner fit and four tuning fits hit `max_iter`).
- To do: 5.6 XGBoost (cut candidate); 5.8 `run_target`.
- `src/nested_mrna.py` was written by Claude Code at the student's explicit request (an exception to tutor mode) and commented line by line; the student should be able to explain it.

## Phase 6: Fusion (Nov 30) [MUST if two or more modalities finished; otherwise design]
Files: `src/stack.py`, `results/fusion_scores.csv`.
6.1 For each outer fold, build out-of-fold probabilities from the outer-training patients only (`cross_val_predict(..., method="predict_proba")` inside that fold). Fit the stacker (a small logistic regression) on those, then predict the outer-test patients.
6.2 Report fusion, RNA-only, and the best single modality, with the single modality named before scores are seen. Keep a negative result in the CSV.
Test: stacker training IDs and outer-test IDs have an empty intersection.

## Phase 7: Calibration and abstention (Nov 30 - Dec 2) [MUST on the RNA OOF]
Files: `src/calibrate.py`, `results/calibration.csv`, `results/risk_coverage.csv`.
7.1 Fit one temperature per outer fold on inner out-of-fold probabilities from the outer-training patients. Report ECE before and after and a reliability plot. Note 2026-12-03: `src/nested_mrna.py` did not save inner out-of-fold probabilities, so this needs a rerun of the inner fits at each fold's chosen setting (`results/mrna_cv/inner_search.csv` has scores only).
7.2 Choose the abstain threshold on inner out-of-fold probabilities only, never on predictions for rows the model was fit on, and never on the test fold. Report accuracy and macro-F1 at 90% and 80% coverage, with the classes still predicted (Her2 and Normal can vanish).
7.3 SHOULD: coefficient stability (selection frequency across outer folds) for the RNA elastic-net. Name this model before looking at scores (named in the audit on 2026-12-01: mRNA, `k=2000` ANOVA screen, elastic net; the nonzero weights of each outer fold's final fit are in `results/mrna_cv/coefficients.csv`). It feeds Workstream 4's attribution signal; if skipped, attribution is design.
Test: the threshold function refuses to accept test-fold probabilities.

## Background downloads (start Nov 27, while coding other phases)
Report file names and sizes before using any of them.
- [done 2026-11-28] TCGA-CDR table (recurrence labels): `GET https://api.gdc.cancer.gov/data/1b5f413e-a8d1-4d10-92eb-7c4ae739ed81` (listed on the GDC publication page as `TCGA-CDR-SupplementalTableS1.xlsx`). Saved in `data/raw/clinical/` (2.9 MB).
- Slide embeddings from Google's IDC pathology embeddings (Path Foundation): see Phase 8. [Dec 1]
- GDC TCGA-BRCA somatic mutations (open-access): a modality for WS1, driver evidence for WS4, and the BRCA1/BRCA2-mutant group for PARP1. If not reachable in time, use the Basal group as the stated fallback and say so on the slide. [Nov 30]
- DepMap: CRISPR gene effect and model annotations. [Dec 2]
- Open Targets: target-disease associations and tractability. [Dec 2]
- ChEMBL: drug-target links. [Dec 2]
Any signal whose file is not on disk is labeled design and omitted from the rank sum.

## Phase 8: Imaging via precomputed slide embeddings (Dec 1) [SHOULD]
Uses Google's precomputed pathology embeddings for the Imaging Data Commons: Path Foundation, 384 numbers per 224x224 patch, stored at `gs://healthai-us/encoded-data/idc/pathology` by IDC UUID, readable anonymously, CC BY 4.0. No GPU and no slide downloads. Everything below is unverified until printed.
8.1 With an anonymous Google Cloud Storage client, list a few paths under that location, open one `metadata.json`, and print the shape of one `slide_embedding.npy`. Report all three.
8.2 Confirm that TCGA-BRCA diagnostic slides are covered, and find how an IDC UUID maps to a 12-character TCGA patient ID (the `metadata.json`, or IDC's public BigQuery metadata). Print before deciding. Use diagnostic slides; average per patient when a patient has several.
8.3 Check the Path Foundation model card for whether its self-supervised training data included TCGA slides (no labels). State the answer as a limitation.
8.4 Fetch only the embeddings for patients in the omics cohort and save a patient-indexed `data/processed/image_pathfound.parquet`.
8.5 Compare omics only, image only, fused, on the intersection of patients only, with the same protocol. Label **pilot**.
Test: every image-feature ID is in the omics index; the three comparisons use the same ID set.
If TCGA-BRCA is not covered or cannot be mapped to patients, mark imaging design and move on.

## Phase 8c: Radiology (mammography, MRI, ultrasound) (Dec 1-2) [SHOULD for the audit; head is pilot or design]
Added 2026-11-28 at Thaarun's request: the vision includes all multimodal data, and radiology was previously cut without a data check. Nothing below is verified until printed.
8c.1 Audit before modeling. For each modality (mammography, breast MRI, ultrasound), write down which public collection exists, how many patients, whether images link to a patient ID, and whether that patient is also in the 671-patient omics cohort. Start with TCIA (the TCGA-BRCA collection and its radiology; check the count and the modality list) and the Duke Breast Cancer MRI collection (TCIA, DOI 10.7937/TCIA.e3sv-re93). Report counts and access terms. Do not download images until sizes are printed.
8c.2 What the Duke collection is, from its public page (read 2026-11-28): 922 women, pre-operative DCE-MRI, ER/PR/HER2, molecular subtype, grade, stage, recurrence outcomes and follow-up times; its only genomic field is the Oncotype score, so there are no omics and it cannot be fused with MLOmics. It is a separate imaging-only cohort.
8c.3 Decision rule, written before any score. (a) If radiology exists for a useful number of the 671 omics patients (about 30 in the smallest group), run omics only, MRI only and fused on that intersection with the same protocol; pilot. (b) If not, run an MRI-only head on the Duke cohort for ER/PR/HER2 and subtype, with its own patient-level CV and folds (a separate result, not fused), pilot. (c) If neither is feasible by Dec 2, radiology is design and the slides name the data it would need.
8c.4 Mammography and ultrasound: audit only; mark design unless the audit finds patient-linked images with labels and the time to process them.
8c.5 Leakage: image features are fit and tuned inside the folds like any modality; Duke annotations and any clinical fields that restate the label are banned inputs for that head; per-patient averaging when a patient has several series.
8c.6 Label every radiology claim pilot or design; none is validated.
Test: radiology-feature IDs are a subset of the cohort used for that comparison; every comparison uses the same ID set.

## Phase 8b: Workstream 2, spread and recurrence (Dec 2) [MUST for node status; SHOULD for recurrence]
8b.1 Node status from `ajcc_nodes_pathologic_pn`: N0 group (N0, N0 (i-), N0 (i+), N0 (mol+)) vs N+ (N1*, N2*, N3*); drop NX. Write the mapping in `docs/` before running. Inputs: omics, image, age. Banned: stage, pT, pN, pM.
8b.2 Distant metastasis from `ajcc_metastasis_pathologic_pm`: M1 vs M0; drop MX. Report with an interval as pilot; if fewer than about 10 positives remain in the cohort, mark design.
8b.3 [done 2026-11-28] Recurrence labels. `src/cdr.py` reads sheet `TCGA-CDR` (pan-cancer, 11,160 rows), keeps `type == "BRCA"` (1,097 rows; `bcr_patient_barcode` unique, 12 characters), joins to the cohort by ID (all 671 present) and saves `data/interim/recurrence.csv` (`PFI`, `PFI.time`, `DFI`, `DFI.time`; times in days). Two censored patients dropped: TCGA-OL-A66H (no time) and TCGA-PL-A8LV (time 0). Final: PFI 669 patients / 91 events (primary; recommended by the CDR notes sheet); DFI 583 / 54 (secondary, low-events flag; BRCA DFI comes from `margin_status` only). Median recorded PFI time 776 days, 75th percentile 1,608. Details in `docs/data_notes.md`.
8b.4 Baseline Cox (lifelines or scikit-survival) on age and stage. Then add WS1 out-of-fold outputs and a few omics or image summaries, at most about 10 candidate features (91 PFI events supports roughly 9 at 10 events per variable). Report C-index with a bootstrap CI and time-dependent AUC at 3 years (1,095 days); report 5 years (1,826 days) only if enough patients remain at risk (print the count first). State censoring and flag a low event count. The outer folds are stratified on PAM50, not on PFI events: print events per outer test fold before fitting. Call the endpoint "progression-free interval (PFI)" on slides, not "recurrence".
8b.5 Treatment fields are never inputs.
Test: survival labels are aligned to patient IDs; no stage or TNM column is in the node head's X.

## Phase 9: Workstream 4, target ranking (Dec 2-3) [MUST]
9.1 Before any ranking code, write `results/rediscovery_rule.md`: a held-out known target ranks in the top 5% of the gene universe; PARP1 and CDK4/CDK6 are the informative cases; ERBB2 in the Her2 group is a sanity check (close to circular); no weight changes after seeing ranks.
9.2 Define the gene universe from the printed RNA index, and the subtype groups from the confirmed class names.
9.3 Compute the signals you have files for: stable attribution (from 7.3), DepMap dependency in breast lines, driver evidence, tumor-vs-subtype expression (t-test; FDR only if statsmodels imports, otherwise report raw p-values and say so), druggability, normal-tissue safety.
9.4 Equal-weight rank aggregation (mean of ranks of the signals computed). No tuning against the known answers.
9.5 Masked rediscovery: remove drug-link fields for PARP1, CDK4, CDK6 and ERBB2 and any feature derived from them before ranking, not after a disappointing rank. Report the rank of each.
9.6 If expression contrast is the only signal available, say plainly that the result is the differential-expression baseline, not the six-signal method.
9.7 SHOULD: baselines (differential expression alone, DepMap alone, Open Targets with drug evidence removed) and one-signal-at-a-time ablation.
9.8 STRETCH: hide each target on a pre-written list of known breast targets in turn.
Test: a toy table where a drug-link column would put the held-out gene first, and the masked ranker ignores that column.

## Phase 10: Patient report, figures and slides (build as you go; finish Dec 4) [MUST]
10.0 `src/report.py` takes a patient ID and returns a research-use-only report built from that patient's out-of-fold predictions (so the patient was not in training): `diagnosis` (PAM50 probabilities, call and abstain flag; ER, PR, HER2; histology), `spread` (node-positive probability; recurrence risk with an interval and a low-events flag), `targets` (the patient's predicted subtype group and its top-ranked genes with the per-signal breakdown), and `evidence` (pilot, design or validated for each part).
10.1 `src/make_figures.py` reads CSVs in `results/` only and raises if one is missing. No number is typed from memory.
10.2 Slides: problem, data, leakage controls, results with CIs, negative results, calibration and abstention, target ranking, validated vs pilot vs design, next steps.
10.3 Update the proposal (student ID and UCI email are still placeholders), the README run steps, and the Progress log in PROJECT_CONTEXT.md.
Slide claims: RNA elastic-net is pilot; any Top-file number is not a result; imaging is pilot or design; ranking is pilot for computed signals and design for the rest; nothing is validated.

## Phase 11: External test on METABRIC (added 2026-12-17, after the course) [MUST]
The frozen protocol is `docs/external_rule.md`, committed as `15c0207` before any METABRIC expression value was read. That file is the authority for this phase; this section only places it in the plan. Everything here is test-only: nothing is fitted, tuned or selected on METABRIC apart from the one named scaling exception in section 3 of the rule.
Files: `docs/external_rule.md`, `src/metabric_clean.py`, `src/metabric_overlap.py`, `src/metabric_predict.py`, `src/metabric_score.py`, `results/metabric/`.
Data (verified 2026-12-16, local only, not committed): `data/raw/METABRIC/brca_metabric/`, files dated May 2025, from `https://datahub.assets.cbioportal.org/brca_metabric.tar.gz`. Expression is `data_mrna_illumina_microarray.txt` (689 MB, raw log2 Illumina HT-12 v3, 1,980 samples). Labels are the `CLAUDIN_SUBTYPE` patient attribute over all 1,980: LumA 700, LumB 475, Her2 224, Basal 209, Normal 148, claudin-low 218, NC 6; the five-class subset is 1,756. Patient and sample IDs are both `MB-0000`. There is no miRNA, so that model cannot be tested here.
11.1 Clean the matrix in the fixed order (missing values, duplicates, no-variation genes, then z-score) and count the gene overlap. Go if at least 236 of the 262 core genes are shared; report total overlap for information only.
Status 2026-12-18: 11.1 done, GO. Core genes shared 239 of 262 (cutoff 236), total 15,455 of 18,206, exact matching only. 641 TCGA symbols contain a dot, likely a hyphen converted when the matrix was built (for example `RAB6C.AS1`); not checked against HGNC. The three dotted core genes are among the unmatched. Numbers are in `results/metabric/overlap_summary.csv`; the shared list is `results/metabric/shared_genes.csv`. `zscore` written 2026-12-19 (see 11.3).
11.2 Rerun the nested CV on TCGA restricted to shared genes, saving its predictions, scores and fold 0 pipeline, without touching `results/mrna_cv/`. Not optional: without it a drop cannot be split between losing genes and the new cohort.
Status 2026-12-19: 11.2 done (`src/nested_mrna_shared.py`, outputs in `results/metabric/tcga_shared_cv/`). Macro-F1 0.789 (0.740 to 0.832) against 0.819 (0.770 to 0.860); difference -0.029, a point value, not tested. Pilot.
11.3 Scaling-invariance test, then the full TCGA plumbing check. Both must pass before METABRIC is predicted (rule order: step 4 before step 5).
Status 2026-12-19: 11.3 done. `tests/test_metabric_scaling.py` (max difference 2.8e-14, limit 1e-6) and `tests/test_metabric_plumbing.py` (135 of 135 fold 0 classes exact, max probability difference 3.2e-15) pass on TCGA. `load_raw` takes `n_patients` and `id_pattern`, `clean` drops NaN symbols, and `max_missing`, `zscore` and `align` were added. `overlap_summary.csv` and `shared_genes.csv` are byte-identical after the edits. 11.4 to 11.6 not started.
11.4 Refit the final model on all 671 with the same inner grid, save it, and commit its hash before any prediction.
Status 2026-12-19: 11.4 done (commit `1210725`). `src/metabric_final_model.py` refit on all 671 TCGA patients, shared genes only. Parameter comparison with the fold 0 pipeline: only C and l1_ratio differ. Winner C 0.1, l1_ratio 0.2 (grid edge, used as the rule says); inner macro-F1 0.792 (tuning score, not a result); `n_iter_` 2,218 of 5,000. SHA-256 `edf4a0b3…dfce3ab` in `results/metabric/final_model.sha256` and `final_model.json`. No evaluation; the shared-gene CV score (0.789) stands in for this model (rule section 6). 11.5 and 11.6 not started.
11.5 `src/metabric_predict.py` writes predictions for all 1,980 patients and never opens a METABRIC clinical file; commit them; then `src/metabric_score.py` joins labels and scores.
Status 2026-12-20: 11.5 script 1 done (commit `8d4270b`). Predictions for 1,980 patients committed before any label or clinical file was opened. Not scored. `src/metabric_score.py` not started.
11.6 Report macro-F1 with a 2,000-resample bootstrap CI, macro-recall, per-class recall with CIs, the confusion matrix and the majority baseline (about 0.114), plus two differences: METABRIC against the shared-gene CV, and the shared-gene CV against 0.819.
Bands, fixed in advance: 0.77 and above transfers, 0.65 to 0.77 transfers with loss, below 0.65 does not transfer well. The unrounded point estimate picks the band, and the word "validated" never appears without the score and band beside it.
Test: predictions and labels join on patient ID with all 1,980 matching; script 1 never reads a clinical file.
Status 2026-12-20: 11.6 done (`src/metabric_score.py`; outputs `results/metabric/score_summary.csv`, `score_confusion_matrix.csv`, `claudin_low_predicted_counts.csv`). Externally tested on METABRIC, macro-F1 0.64 (0.612 to 0.664), does not transfer well (the unrounded 0.6379 is below the 0.65 line; the interval straddles it and does not move the band). Majority baseline 0.114; macro-recall 0.604 (0.582 to 0.628). Per-class recall: LumA 0.969, Basal 0.770, Her2 0.567, LumB 0.566, Normal 0.149 (intervals in `score_summary.csv`). METABRIC minus shared-gene TCGA CV: -0.152; shared-gene CV minus 0.819: -0.029 (point values). The claudin-low prediction held (Basal 88 of 218). Not a bug, so no rerun (rule section 8). The 0.819 stays pilot. Phase 11 is finished; a follow-up that changes the method needs another cohort (SCAN-B).
Post-hoc (2026-12-21, not part of the frozen test): AUC diagnostic on the METABRIC probabilities, `docs/posthoc_auc_rule.md` and `src/posthoc_auc.py`; macro AUC 0.917 against 0.968 in TCGA (point difference -0.050). By the rule, Her2 (margin 0.0045) and Normal (margin 0.0231) rank clearly worse than in TCGA; LumA, LumB and Basal do not. Descriptive only; the band and the 0.64 are unchanged. A fix that uses these results is a new method and needs SCAN-B.

## STRETCH (only after every MUST is done)
- (Promoted to Phase 11 on 2026-12-17.) External check of the RNA model on METABRIC, test only. This is the only route to a claim that is not pilot.
- Extra repeats of the outer CV, XGBoost on other modalities.
- Refactor the CV code (added 2026-12-19; not for this session, and only after the METABRIC test is scored): move it into importable functions in `src/cv.py` (`build_pipeline`, `run_nested_cv`, `score`) with a `__main__` wrapper. Before trusting it, prove it reproduces `results/mrna_cv/oof_predictions.csv` exactly. This becomes Stage 2's `run_target` and the base for MCP tools and the web app.
- Stage 0 gate: tumor vs normal needs unselected GDC expression for normal samples (sample type 11; roughly a hundred, check the count). Tissue-of-origin and out-of-distribution checks need other cancer types. Design unless everything else is done.

## Day plan
- Nov 22-27: Phases 1-3 done
- Nov 27-28: Phase 4 done (splits, folds.csv, leakage audit)
- Nov 28: download the TCGA-CDR file; inspect the IDC embeddings; write `docs/target_registry.md`; start Phase 5: majority baseline, time one RNA fit, PAM50 nested CV on RNA; write `run_target`
- Nov 29: Phase 5: the other Y values through `run_target`; the other omics modalities
- Nov 30: Phase 6 fusion; download GDC mutations; start Phase 7
- Dec 1: Phase 8 imaging (link embeddings to patients, compare omics, image, fused); start the Phase 8c radiology audit
- Dec 2: finish Phase 7; Phase 8b Workstream 2; write the rediscovery rule file; download DepMap, ChEMBL, Open Targets
- Dec 3: Phase 9 ranking with what is on disk
- Dec 4: Phase 10 report, figures, slides, proposal placeholders
- Dec 5-6: buffer and rehearsal. Dec 7: presentation (moved from Dec 8)

## Three risks and the cut for each
1. Nested CV on Original RNA is too slow or unstable for the small classes: cut XGBoost and extra modalities, keep one outer 5-fold, small inner grid, RNA elastic-net, majority baseline, CI, per-class recall. Fusion and imaging become design.
2. IDC embeddings do not cover TCGA-BRCA or cannot be mapped to patient IDs: mark imaging design and spend the time on Phase 8b and Phase 9.
3. A target database or the mutation file is missing on Nov 29: do not block. Write the top-5% rule anyway, rank with what is on disk, label the rest design, and cut 9.7 and 9.8 first.
4. Too few recurrence events: report the C-index with its interval and a low-events flag, or mark recurrence design and keep node status as the spread result.
