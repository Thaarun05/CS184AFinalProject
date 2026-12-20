# PROJECT_CONTEXT.md

Read this first in every new chat. It holds the decisions made so far. Update the "Progress log" at the end of each session.

## Who and what
Thaarun, UCI CSE '28, bioinformatics minor. CS 184A (AI in Bio) final project. Presentation is 2026-12-07 (moved from Dec 8, noted 2026-12-03); all programming must be finished by Friday 2026-12-04. He will keep working on this research after the course and wants it to be publication-level (AACR, EACR, ML4H) and eventually a full-stack web app.

**He wants to write the code himself and understand every line.** See AGENTS.md for how to behave.

## Long-term vision (context only)
At a checkup: take a patient's multi-omics and imaging, decide whether it is breast cancer and what kind, whether it spread, whether it may develop later, then find targets, propose molecules, simulate response, and write a cited report. Everything is research use only.

## Scope of the class project
PLAN.md is the authority for scope and schedule: Workstreams 1, 2 and 4, with a registry of several Y values (see PLAN.md, Scope update). The notes below are the original Workstream 1 and 4 details. Workstream 2 (node status, distant metastasis, recurrence) and imaging via precomputed slide embeddings were added on 2026-11-27.

**Workstream 1: subtype diagnosis (thin version).** Predict the 5 PAM50 subtypes from multi-omics, with calibrated probabilities and an option to abstain.
- Labels: 0 LumA, 1 Her2, 2 LumB, 3 Normal, 4 Basal (from GS-Subtype_labels.xlsx; the old notebook comment was wrong).
- Notebook class counts 353, 42, 132, 31, 113 (assumed in class-index order; confirm with value_counts).
- Models: elastic-net logistic regression and XGBoost per modality, then stacked late fusion. No neural network in the first pass.
- Evaluation: nested repeated stratified CV, macro-F1 with bootstrap CIs, per-class recall, calibration (temperature scaling), risk-coverage curve.
- Imaging pilot: precomputed Path Foundation slide embeddings from Google's Imaging Data Commons (PLAN.md Phase 8, unverified until printed); compare omics only, image only, fused on the same patients.
- Always report an RNA-only result beside multi-omics (subtype is defined from RNA, so RNA-to-subtype is close to circular).

**Workstream 4: target ranking.** Rank genes per subtype by six signals combined by rank aggregation: stable model attribution, DepMap dependency, driver evidence, tumor-vs-subtype expression, druggability, normal-tissue safety.
- Test: masked rediscovery. Hide the known drug links for PARP1 (BRCA1/2-mutant tumors; mutations from GDC, basal-like as fallback), CDK4/6 (luminal) and ERBB2 (Her2 group). Success threshold written before the run: top 5% of genes.
- ERBB2 in the Her2 group is close to circular; treat it as a sanity check. PARP1 and CDK4/6 are the informative cases.
- Baselines: differential expression alone, DepMap alone, Open Targets with drug evidence removed.
- Ablate each signal. Report negative results.
- Optional: a pre-written list of known breast targets, hiding each in turn.

**Cut (later work):** future risk (Workstream 3), new molecule design, simulation, web app, radiology heads beyond the audit (MRI, mammography, ultrasound; the data audit is PLAN.md Phase 8c, added 2026-11-28). The Stage 0 gate (tumor vs normal, tissue of origin, out-of-distribution) is design unless time allows.

## Data
| Source | Use | Note |
|---|---|---|
| MLOmics GS-BRCA (HF `AIBIC/MLOmics`) | Diagnosis baseline | 671 TCGA patients; mRNA, methylation, CNV 5,000 features each in "Top" files, miRNA 366. "Top" files may be label-selected. File names/orientation/IDs not yet confirmed. |
| GDC TCGA-BRCA clinical TSVs | Receptors, stage, M status | 1,098 patients. clinical.tsv has 5,546 rows (patients repeat). Missing marker is `'--`. family_history (empty) and exposure (1 patient) are useless. |
| nationwidechildrens.org clinical patient table | Receptor descriptors | `nationwidechildrens.org_clinical_patient_brca.txt`; 1,097 patients; baseline IHC receptor calls plus HER2 FISH fallback |
| GS-Subtype_labels.xlsx | Class mapping | |
| GDC slides | Imaging pilot | 1,062 diagnostic-slide cases; subset only; needs a GPU |
| TCIA radiology (TCGA-BRCA; Duke Breast MRI, DOI 10.7937/TCIA.e3sv-re93) | Radiology audit (PLAN.md Phase 8c) | Duke: 922 women, pre-op DCE-MRI, receptors, subtype, recurrence, no omics (public page, unverified by print). TCGA-BRCA radiology count not yet checked. |
| TCGA-CDR (`TCGA-CDR-SupplementalTableS1.xlsx`, sheet `TCGA-CDR`) | Recurrence labels (WS2) | Pan-cancer, 11,160 rows; BRCA 1,097. Saved as `data/interim/recurrence.csv`: PFI 669 patients / 91 events (primary), DFI 583 / 54 (secondary). Times in days. See `docs/data_notes.md`. |
| DepMap, ChEMBL, Open Targets | Workstream 4 | not yet downloaded |
| METABRIC (cBioPortal), HTAN, AURORA (TCIA) | Later / outside check | AURORA: 55 patients, images + clinical CC BY 4.0, molecular on dbGaP/GEO |

Wide omics matrices stay in pandas (MySQL InnoDB allows at most 1,017 columns per table). MySQL holds only clinical, receptor and label tables.

## Environment
- Repo: github.com/Thaarun05/CS184AFinalProject, macOS, `.venv`, MySQL in DBeaver, database `brca_project`.
- Password only via the `MYSQL_PWD` environment variable, never in code.
- Compute: Google Cloud $300 credit (upgrade to paid for GPU, budget alert at $50), AWS about $117 credit, Databricks Free Edition (CPU only), about 600 GB local disk. Slides: run extraction on a cloud GPU, delete slides after saving features.
- Tools: Cursor and Codex allowances ran out for the month (2026-11-28); coding continues in Claude Code (Max plan), which reads `CLAUDE.md`. Tutor mode still applies (AGENTS.md).
- Software: Python 3.14 in `.venv`; scikit-learn 1.9.1 (the `penalty` argument of `LogisticRegression` is deprecated; use `l1_ratio`), pandas 3.1.2, matplotlib 3.11.2. 10 CPU cores, 16 GB RAM; long runs use `caffeinate -i` and `n_jobs=8`.
- Venues: AACR late-breaking due 2027-01-06 (eligibility unchecked); EACR 2027 abstracts due 2027-03-02; ML4H 2026 deadline passed, watch the 2027 call.

## Rules that hold everywhere
1. Never fit anything (scaling, imputation, feature selection, tuning) on rows later used for testing; use sklearn Pipeline inside nested CV.
2. Never feed ER/PR/HER2 into the subtype model.
3. Outside cohorts are test-only.
4. Join on patient IDs (12-character TCGA ID), never row order; assert alignment.
5. Raw data is read-only; every cleaned file comes from a script.
6. Record seeds; numbers in slides come from files in `results/`.
7. Label results validated / pilot / design.

## Progress log
- 2026-11-21: `src/load_clinical.py` tidies clinical.tsv: reads with `na_values=["'--"]`, keeps columns more than 5% filled (202 to 65; dropped ones were negligible), renames dots to underscores. Next: add the `to_sql` load into `brca_project.clinical_raw`, find which columns cause repeated rows (groupby/nunique), then collapse to one row per patient in SQL.
- 2026-11-21: MySQL connection works; `clinical_raw` loaded into brca_project. Next: PLAN.md Phase 1.
- 2026-11-24: Phase 1 complete. `clinical_patient.csv` has 1,098 unique 12-character patient IDs and only stable descriptive fields; diagnosis and treatment fields are intentionally excluded.
- 2026-11-25: Phase 2 receptor audit complete. `receptors.csv` has 1,097 unique IDs; ER/PR use explicit IHC calls, HER2 uses IHC with FISH fallback, and all rows are retained with 25 documented flags for later sensitivity analysis.
- 2026-11-27: Phase 3 complete. Original MLOmics matrices (671 patients; mRNA 18,206, miRNA 345, Methy 19,049, CNV 19,533 features, zero missing) saved as parquet in `data/processed/`; labels from `BRCA_label_num.csv` attached by position and verified against ER/HER2; `cohort.csv` and `load_xy()` in `src/data.py` with a passing test. Scope widened to Workstreams 1, 2 and 4; presentation date Dec 8.
- 2026-11-28: Phase 4 complete. `src/splits.py` (`outer_folds`: 5-fold, stratified on PAM50, seed 42, returns patient IDs) with `tests/test_splits.py` passing; fold assignments saved in `results/folds.csv` (671 unique patients, 134 to 135 per fold; Normal has 6 to 7 per test fold); `results/leakage_audit.md` written (allowed and banned inputs per head, nested-CV rules, inner folds 3-fold); `CLAUDE.md` added so Claude Code loads AGENTS.md, this file and PLAN.md.
- 2026-11-28: 8b.3 done. `src/cdr.py` builds `data/interim/recurrence.csv` from the TCGA-CDR sheet (669 of 671 cohort patients; dropped TCGA-OL-A66H for a missing time and TCGA-PL-A8LV for a time of 0, both censored). PFI is primary (91 events; the CDR notes recommend PFI); DFI is secondary (583 patients, 54 events; BRCA DFI derived from margin_status only). Times are in days; follow-up is short (median recorded PFI time 776 days), so 5-year AUC is doubtful. Details in `docs/data_notes.md`.
- 2026-11-29: Phase 5.1 done. `src/modality_models.py` scores a majority baseline on the saved outer folds (macro-F1 0.1379; predicts LumA for everyone) and writes the `majority` row of `results/modality_scores.csv`. First timed mRNA elastic-net fit (all 18,206 genes, 1,000 epochs): about 194 s, not converged (`results/mrna_timing.csv`).
- 2026-12-01: Phase 5.2 and 5.3 done for mRNA. Gene variances are all near 1 after z-scoring, so the screen is an ANOVA `SelectKBest(k=2000)` inside the Pipeline instead of a variance screen (recorded in `results/leakage_audit.md`). A loss plot (`src/plot_convergence.py`) showed 1,000 epochs was too few, so `max_iter=5000`. `src/nested_mrna.py` (written by Claude Code at the student's request, commented line by line) ran 95 fits in about 16 minutes: macro-F1 0.819 (95% CI 0.770 to 0.860), accuracy 0.863, Normal recall 0.58 the weakest, LumA/LumB confusion 62 of the 92 errors. Outputs: `results/modality_scores.csv`, `results/mrna_cv/`. Pilot; partly circular because PAM50 is defined from mRNA. Details in PLAN.md Phase 5 status.
- 2026-12-01: Lesson: a stray OpenCode helper using about 700% CPU made one timing 14 times slower (344 s vs 24 s). It was stopped. Check Activity Monitor before timing runs, plug in, and use `caffeinate -i` for long runs.
- 2026-12-03: PLAN.md, this file, `results/leakage_audit.md` and `docs/data_notes.md` updated; mRNA work committed as `06aa74f`.
- 2026-12-03 (3 am): overnight batch launched by `scripts/run_overnight.sh` (written by Claude Code at the student's request): shuffle check (5.4), inner out-of-fold probabilities for every modality (for fusion and calibration), and nested CV for miRNA (k=345), Methy and CNV (5.5). New scripts `src/nested_cv.py` (shared helpers), `src/inner_oof.py`, `src/shuffle_check.py`. Settings written in the audit before any score; all steps dry-run first. Logs and exit codes in `results/logs/` (`status.txt`). Results not yet read.
- 2026-12-05: overnight results read and recorded in the audit (all 8 steps exit 0, finished 03:44 on Dec 3). Shuffle check macro-F1 0.165 (CI 0.145 to 0.186), near chance. miRNA 0.721, Methy 0.715, CNV 0.528 (Normal recall 0.03); mRNA 0.819 is still the best. Inner out-of-fold probabilities saved for all four modalities. Pilot. Fusion will be reported beside every single modality because the best one was not named in advance. Next: Phase 6 fusion.
- 2026-12-06: Phase 9 complete. `results/rediscovery_rule.md` was written before any ranking code, with its open questions resolved on 2026-12-05 and 2026-12-06, both before any DepMap score was inspected. `src/rank_targets.py` (with `tests/test_rank_targets.py`) ranks all 18,206 genes per group (Basal; LumA plus LumB; Her2) on six signals; a missing signal takes the median rank and the final rank is the mean of the six. Masked rediscovery, pass is the top 5% (rank 910 or better): PARP1 787 (Basal), CDK4 795 and CDK6 233 (Luminal), ERBB2 3 (Her2, a circular sanity check). All four pass. Limits, from `results/single_signal_ranks.csv`: druggability alone also passes all four, attribution alone finds only ERBB2, CDK4 and CDK6 pass through group-independent signals, safety is barely informative, and there are only four test genes. Pilot. Outputs: `results/rediscovery_results.csv`, `results/single_signal_ranks.csv`, `results/target_ranks_{basal,luminal,her2}.csv`, `results/top_classifier_genes.csv`.
- 2026-12-07: presented (3 minutes, Group 49); graded 100 on the project and the presentation. The deck was built by `build_deck.py` (python-pptx) from `results/slide_numbers.csv` (49 numbers) and `results/figures/`; `src/make_figures.py` reads `results/` only and raises if a file is missing. Nine main slides plus backups covering model details, the pipeline architecture, per-fold settings and the six signals.
- 2026-12-10: NeurIPS-format write-up finished (`CS184A_Final_Report.pdf`, with LaTeX source and 22 verified references). Every claim in it is labelled pilot, because no outside cohort had been tested. The deck and the paper are not tracked in this repo; committing their sources is still to do.
- 2026-12-16: `docs/external_rule.md` written: the rule for testing the mRNA PAM50 model on METABRIC, set before any METABRIC expression value was read. Written in full by Claude Code at the student's explicit request (an exception to tutor mode, as with `src/nested_mrna.py`); the decisions are the student's and the student should be able to explain each section. Reviewed and revised 2026-12-17, then committed. Next: clean the METABRIC matrix and count the gene overlap (go if at least 236 of the 262 core genes are shared).
- 2026-12-18: Phase 11 step 1 done (committed `8bf803c`). `src/metabric_clean.py` (`load_raw`, `clean`) and `src/metabric_overlap.py` apply the rule's section 2 order to METABRIC: 20,603 gene rows by 1,980 patients; the blank-symbol and missingness steps removed nothing (16 missing cells in 11 genes, at most 3 per gene); averaging duplicate symbols removed 218 rows (20,603 to 20,385); the SD filter removed nothing. Authorship: written by the student in tutor mode, each line explained by Claude Code before the student typed it; Claude Code suggested the first lines of `load_raw` and supplied the code for the rest of `clean()` and for `metabric_overlap.py` when the student asked. Exact matching: core genes shared 239 of 262 (cutoff 236, so GO, margin 3), total 15,455 of 18,206; the alias map was not used. Missing core genes include 5 of the 60 top-weighted genes (`MKRN3`, Basal rank 1; `KIF1BP`, `RAB6C.AS1`, `SDPR`, Luminal; `MIR568`, Her2). Limit found: 641 TCGA symbols contain a dot, likely a hyphen converted when the matrix was built (for example `RAB6C.AS1`); not checked against HGNC. The three dotted core genes are all among the unmatched; this is the rule's named cost of exact matching and was not patched. Outputs: `results/metabric/shared_genes.csv` (15,455 genes, TCGA column order) and `overlap_summary.csv`. No METABRIC clinical file opened; no model fitted; `zscore` not written yet. Next: Phase 11.2, the TCGA nested CV on the shared genes.
- 2026-12-19: Phase 11 step 3 done (committed `d37a2ba`, `fbd549c`). `src/nested_mrna_shared.py` reruns the nested CV on the 15,455 shared genes; `results/metabric/tcga_shared_cv_diff.txt` is the evidence that the protocol is the same as `nested_mrna.py`. Macro-F1 0.789 (0.740 to 0.832) against 0.819 (0.770 to 0.860); the difference is -0.029, a point value from the unrounded scores, not tested. Patients correct per class, original to shared: LumA 320 to 318, LumB 97 to 97, Basal 110 to 110, Her2 34 to 31, Normal 18 to 16. Per rule section 4 nothing changed. Pilot. Fold 0 pipeline and its SHA-256 saved.
- 2026-12-19: Phase 11 step 4 done. `src/metabric_clean.py` gained `max_missing`, `zscore` and `align`; `load_raw` takes `n_patients` and `id_pattern` (defaults are the METABRIC values), and `clean` also drops NaN symbols. A rerun of `metabric_overlap.py` left `overlap_summary.csv` and `shared_genes.csv` byte-identical. Tests, all on TCGA: scaling (max difference 2.8e-14; with `ddof=0` it failed at 0.011), plumbing (135 of 135 classes exact, max probability difference 3.2e-15), cleaning (2 tests). The scaling and plumbing tests skip when `data/processed/mRNA_original.parquet` is missing, because the data is not committed. No METABRIC label or clinical file opened, no model fitted. Authorship: the student typed the `load_raw`, `max_missing` and `clean` edits, the cleaning tests, `zscore`, the scaling test and `align`, each explained first by Claude Code; Claude Code wrote `tests/test_metabric_plumbing.py` at the student's request, an exception to tutor mode, and added the skip markers. Next: step 5, the final model refit.
- 2026-12-19: Phase 11 step 5 done (committed `1210725`, rule step 5). `src/metabric_final_model.py` refits the final model on all 671 TCGA patients (the 25 flagged included), 15,455 shared genes in `shared_genes.csv` order, with the rule's pipeline and grid. Before fitting, `get_params()` was compared with the fold 0 pipeline: only `model__C` and `model__l1_ratio` differ, as the grid sets them (`results/metabric/final_model_param_diff.txt`). Winner C 0.1, l1_ratio 0.2 (l1_ratio is at the lower grid edge; used anyway, as the rule says; no tie, the runner-up C 1.0 / l1_ratio 0.2 was 0.0035 behind). Inner macro-F1 0.792 is a tuning score, not a result. `n_iter_` 2,218 of 5,000, so the refit converged (convergence of the 18 inner fits was not checked). Nonzero weights per class among the 2,000 screened genes: LumA 284, Her2 86, LumB 247, Normal 127, Basal 129. SHA-256 `edf4a0b30a019fe2fe66502e2829aebf575928fe5bf9782b3c6d36243dfce3ab` in `results/metabric/final_model.sha256` and `final_model.json`. The `feature_names_in_` assert ran `align()` on a made-up frame of zeros; no METABRIC data was read and the final model was not scored on any data (the shared-gene CV score, 0.789, stands in for it). Pilot. Authorship: the student typed the script, each part explained first by Claude Code; Claude Code supplied the JSON-writing snippet at the student's request. Next: step 6, script 1 (`src/metabric_predict.py`), with a TCGA-only dry run first.
- 2026-12-20: Phase 11 step 6 done (commit `8d4270b`, rule step 6). `src/metabric_predict.py` checks the SHA-256 of `final_model.joblib` against `final_model.sha256` before loading, then runs `load_raw`, `clean`, `zscore` and `align` and writes `results/metabric/predictions.csv` for all 1,980 METABRIC patients (patient ID, `y_pred`, five probabilities). It refuses to overwrite an existing output file and has no code that opens a clinical file. Before the real run, a TCGA-only dry run (671 patients disguised in the METABRIC layout, shuffled, random scale and offset per gene) matched the final model applied directly to the original matrix: max probability difference 8.3e-16, classes identical. The only post-run checks were the four mechanical ones in rule section 9 (1,980 rows, IDs match the file header, no missing values, probabilities sum to 1 and the class is the highest probability), all asserted inside the script, plus `wc -l` (1,981). Predicted classes were not counted or plotted, and no individual prediction was looked at. Authorship: the student typed the hash check and `build_input`; Claude Code wrote `predict()`, its checks and the `__main__` block at the student's request, an exception to tutor mode. Pilot until scored. Next: step 7, `src/metabric_score.py`.

## Next steps
The course is over (presented 2026-12-07, graded 100). Work continues toward publication and, later, the web app. Venues: AACR late-breaking 2027-01-06 (eligibility unchecked), EACR 2027-03-02, ML4H 2027.

**Current task: the METABRIC external test.** The rule is `docs/external_rule.md`, committed 2026-12-17 before any METABRIC expression value was read. This is the only route to a claim that is not pilot. In order:
1. [done 2026-12-18: GO, 239 of 262] Clean the METABRIC matrix and count the gene overlap. Go if at least 236 of the 262 core genes are shared.
2. [done 2026-12-19: macro-F1 0.789 (0.740 to 0.832)] Rerun the TCGA nested CV restricted to shared genes, so a drop can be split between losing genes and the new cohort.
3. [done 2026-12-19: both pass] Run both tests, scaling invariance first and then the full TCGA plumbing check. METABRIC is not predicted until both pass.
4. [done 2026-12-19: C 0.1, l1_ratio 0.2, SHA-256 `edf4a0b3…dfce3ab`, commit `1210725`] Refit the final model on all 671 TCGA patients with the same inner grid, save it, and commit its hash.
5. [predictions done 2026-12-20, commit `8d4270b`; scoring not started] Predict into `results/metabric/predictions.csv` and commit, then score in a separate run.

After that, in rough order of value:
6. Phase 6 fusion and Phase 7 calibration and abstention. Inner out-of-fold probabilities for all four modalities are already saved.
7. Phase 8b node status, then the PFI Cox model (669 patients, 91 events, at most about 10 features).
8. The model-first target pipeline: keep coefficient signs, map methylation probes and CNV features back to genes, grow the test set beyond four known targets with a matched null, and stop druggability dominating the rank sum.
9. Imaging (IDC Path Foundation embeddings), SCAN-B as a second outside cohort, then the patient report and the web app.

Still open from the course: the Phase 9 downloads exist on the Mac only and are not committed; `docs/target_registry.md` cohort counts; optional `src/cdr.py` cleanups; whether the PAM50 genes are among the 18,206 mRNA columns; the proposal's placeholder student ID and email; and the deck and paper sources are not in the repo.

## Longer docs (private Claude Docs, for reference only)
- Proposal (class template): https://claude.ai/artifact/MrBBmWLuxyGP9e721pGWk6
- Full-vision roadmap: https://claude.ai/artifact/LqAyAwf3RBxkrhmWu1Wuhv
- Workstream 1 build guide: https://claude.ai/artifact/24m1mzMJf2oUcry481N6AT
