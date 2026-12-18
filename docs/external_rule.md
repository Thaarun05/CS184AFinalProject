# External test rule: mRNA PAM50 model on METABRIC

Each section records the choice, the reason and the cost. "Shared genes" means the genes left after section 4.

## 0. Header

**Written:** 2026-12-16, before any METABRIC expression value was read and before any METABRIC score existed. The decisions are the student's. The file was written by Claude Code at the student's explicit request.

**Question.** Does the mRNA elastic-net model, trained only on 671 TCGA patients, reproduce PAM50 calls in a different cohort measured on a different platform?

**Already known when this was written**
- METABRIC file names, patient counts and class counts (section 1).
- The TCGA result: pooled out-of-fold macro-F1 0.819 (95% CI 0.770 to 0.860), from `results/modality_scores.csv`. Evidence label: pilot.
- The TCGA mRNA matrix has 18,206 unique gene symbols and is already z-scored per gene across all 671 patients with `ddof=1`.

**Not known:** METABRIC expression values, the gene overlap, and any METABRIC prediction or score.

**Order of operations.** No step starts before the one above it is finished.
1. Commit this file.
2. Clean the METABRIC expression matrix (section 2) and count the gene overlap (sections 4 and 5). Go or stop.
3. Rerun the TCGA nested CV on shared genes (section 4).
4. Run the scaling test and then the plumbing check on TCGA (section 9).
5. Fit the final model and commit its hash (section 6).
6. Script 1: scale METABRIC, predict, save. Commit the predictions.
7. Script 2: join labels and score.

**Changes to this file.** Before step 6, a change is allowed only as a dated addendum at the bottom that gives the reason, for example if the file layout is not what was expected. Once METABRIC predictions exist, nothing in this file changes.

## 1. Classes

**Choice**
- Label: `CLAUDIN_SUBTYPE`, a patient-level attribute in `data_clinical_patient.txt`.

| Label string | Integer | Expected patients |
|---|---|---|
| LumA | 0 | 700 |
| Her2 | 1 | 224 |
| LumB | 2 | 475 |
| Normal | 3 | 148 |
| Basal | 4 | 209 |
| claudin-low | not scored | 218 |
| NC | not scored | 6 |

- The scoring script asserts these strings and counts among the 1,980 patients with expression: 1,980 in total and 1,756 scored. Any other string or count stops the script.
- All 1,980 patients get a prediction. claudin-low and NC are dropped only in the scoring script.
- No other patient is excluded for any reason.

**Reason.** The model knows five classes, so it can only be scored on patients who have one of those five labels.

**Cost.** Labels are used to remove 224 patients (11%). Real patients do not arrive with that filter, so this test is easier than real use. The TCGA training set had no matching removal.

**Claudin-low check (description only, no score).** Prediction recorded now: among the 218 claudin-low patients, Basal will be the largest single predicted group, and well above the roughly 44 per class expected from random scatter. Claudin-low is not an intrinsic subtype of its own; it appears across the intrinsic subtypes. So the check is that the pipeline behaves sensibly, not that a majority lands in Basal. The count per predicted class is reported whether or not this holds. It does not affect the bands in section 8.

## 2. Expression file

**Choice**
- Used: `data/raw/METABRIC/brca_metabric/data_mrna_illumina_microarray.txt` (raw log2 intensity, Illumina HT-12 v3, 1,980 samples).
- Rejected: `data_mrna_illumina_microarray_zscores_ref_diploid_samples.txt`.
- The raw file is read-only. Patient IDs (format MB-0000) must be unique and number 1,980.

Cleaning, in this order:
1. Drop rows with a blank gene symbol. Strip spaces around symbols.
2. Drop any row with more than 5% of its 1,980 values missing.
3. Fill each remaining missing value with that row's median across the 1,980 patients.
4. If the alias map is in use (section 4), rename symbols.
5. Average rows that share a gene symbol.
6. Drop genes that do not vary (SD below 1e-8).
7. Z-score (section 3).

A gene with no row left after these steps counts as absent.

**Reason.** The rejected file is z-scored against diploid samples only, while the TCGA matrix was z-scored across all its patients. The two scales do not mean the same thing. Missing values are filled before averaging, because averaging around a gap would shift that patient's value toward whichever row was not missing.

**Cost.** Averaging can blur a good measurement with a poor one for the same gene. Median filling makes a gene look slightly less variable than it is.

## 3. Scaling

**Choice.** Z-score each gene within METABRIC: subtract the gene's mean and divide by its SD (`ddof=1`), both computed across all 1,980 patients.

**This is the one named exception to "never fit anything on METABRIC".** It covers per-gene means and SDs, plus the fill medians, missingness cutoff and no-variation filter from section 2. All of these use expression values only. No label is used, and the means and SDs are not computed on the 1,756, because choosing those patients uses labels.

**Reason.** The model expects values centred on 0 with SD 1. The pipeline's `StandardScaler` applies TCGA's means and SDs at predict time and does not rescale METABRIC to itself, so raw log2 values would give meaningless predictions. `ddof=1` matches how the TCGA matrix was scaled.

**Cost**
- Scaling needs a whole cohort, so this method cannot score a single new patient. That conflicts with the long-term vision. Within-sample ranks are the likely fix, and would need a new model.
- It assumes the two cohorts have a similar mix of patients. They do not fully: LumA is 53% of TCGA and 40% of the METABRIC patients scored.

## 4. Shared genes

**Choice**
- A gene is shared if its METABRIC symbol, after cleaning, exactly matches one of the 18,206 TCGA symbols (case-sensitive, with the `mRNA__` prefix removed).
- The alias map is used only if exact matching fails section 5. If exact matching passes, the alias map is not used, even if it would add genes.
- The model is trained on shared genes only, in the TCGA column order. The shared list is saved and committed.

**Alias map, if needed**
- Source: the HGNC complete set from genenames.org. The download date and the file's SHA-256 are written in an addendum before it is used.
- TCGA symbols are never changed. Only METABRIC symbols that matched nothing are renamed.
- A METABRIC symbol is renamed only if it and an unmatched TCGA symbol lead to the same single HGNC gene through approved, previous or alias symbols. If either leads to more than one gene, it is left unmatched.
- If several METABRIC rows map to one gene, they are averaged, as in section 2.

**TCGA rerun on shared genes**
- The same protocol as `src/nested_mrna.py` (same pipeline, grid, seed and outer folds from `results/folds.csv`), with only shared genes as input.
- It saves its predictions, its scores and the fitted fold 0 pipeline. It does not overwrite anything in `results/mrna_cv/`.
- **If this score is low, the test continues and the score is reported.** It is not a reason to stop or to change anything.

**Reason.** Without the rerun, a drop on METABRIC could come from having fewer genes or from the new cohort, and the two could not be told apart.

**Cost.** The model tested is not exactly the one behind 0.819. Exact matching loses genes that were renamed (for example `KNTC2`, now `NDC80`).

## 5. Go or no-go

**Choice.** Go if at least **236 of the 262 core genes** are shared. This is 90% of 262 (235.8), rounded up.

**The 262 core genes:** genes with a nonzero weight for at least one subtype in every one of the five outer folds, in `results/mrna_cv/coefficients.csv` (SHA-256 `7dc512e50cd0d9679407bf29f2edc7a78e732634706716867366bc5d07d3c4b1`).

**If it fails**
1. Apply the alias map once, as in section 4, and count again against the same 236.
2. If it passes, continue with the genes matched either way.
3. If it fails again, stop. No prediction is made. The result reported is "not tested: gene overlap too low", with both counts.

Overlap with all 18,206 genes is also reported, for information only.

**Reason.** The core genes are the ones the model relies on consistently. An older microarray was never going to cover a modern RNA-seq gene list cleanly, so total overlap is a poor test of whether the model can run.

**Cost.** The 90% cutoff is a judgment, not a derived number. It treats all 262 genes as equally important, and some carry much larger weights than others.

## 6. Final model

**Choice**
- Training data: all 671 TCGA patients, shared genes only. The 25 flagged patients (male or neoadjuvant) are included, as in the original run.
- Pipeline: median impute, `StandardScaler`, `SelectKBest(f_classif, k=2000)`, `LogisticRegression` (`saga`, `max_iter=5000`, `random_state=42`).
- Grid: C in {0.01, 0.1, 1.0} x l1_ratio in {0.2, 0.8}.
- Selection: `GridSearchCV` with `StratifiedKFold(3, shuffle=True, random_state=42)`, scored on macro-F1, refit on all 671. On an exact tie, scikit-learn's first-listed setting wins.
- The winner is used even if it sits at a grid edge.
- If the final fit reaches 5,000 iterations without converging, that is reported and nothing is changed.
- Versions: Python 3.14.4, scikit-learn 1.9.1, pandas 3.1.2, numpy 2.5.5, scipy 1.18.1, joblib 1.6.0.
- The fitted pipeline is saved as `results/metabric/final_model.joblib`. Its SHA-256, chosen settings and iteration count are committed before script 1 runs. Script 1 checks the hash before predicting.

**Reason.** Nested CV chose C = 1.0 in three folds and 0.1 in two, so there is no single "frozen" model to reuse. Rerunning the search is the procedure that the nested CV score estimates.

**Cost.** The chosen setting may differ from some of the five folds. The final model itself has no internal score; the shared-gene nested CV score stands in for it.

## 7. Reporting

**Choice.** All of the following are reported, whatever they show, on the 1,756 scored patients:
- **Main number:** macro-F1 over all five classes. A class that is never predicted scores 0 and still counts.
- Macro-recall, and recall and precision per class.
- 95% intervals for macro-F1, macro-recall and per-class recall: 2,000 bootstrap resamples of patients, seed 42, 2.5th to 97.5th percentile.
- The 5 x 5 confusion matrix.
- Majority baseline (LumA for everyone): macro-F1 about 0.114, recomputed by the script.
- The claudin-low counts from section 1, kept apart from every score.

Two differences, each given as a point value beside both intervals:
1. METABRIC minus shared-gene TCGA CV: the change on moving to the new cohort.
2. Shared-gene TCGA CV minus 0.819: the change from having fewer genes.

Outputs go to `results/metabric/`. Any number shown elsewhere is read from those files.

**Reason.** F1 shifts with class mix even when the model behaves the same. Recall is much less affected, so the two together are easier to read.

**Cost.** The intervals cover which patients were sampled. They do not cover platform, scaling or training choices, so they are too narrow as a statement of total uncertainty. Difference 1 still mixes cohort, platform, scaling and how the labels were called, and this test cannot separate them.

## 8. Bands and reruns

**Choice.** The unrounded macro-F1 point estimate picks the band. The interval is shown beside it but does not move it.

| Macro-F1 on METABRIC | Wording |
|---|---|
| 0.77 or higher | externally tested on METABRIC, macro-F1 X, transfers |
| 0.65 to below 0.77 | externally tested on METABRIC, macro-F1 X, transfers with loss |
| Below 0.65 | externally tested on METABRIC, macro-F1 X, does not transfer well |

- The bands do not move, whatever the shared-gene TCGA score turns out to be.
- X is the measured macro-F1.
- The external test is what makes the claim "validated" under AGENTS.md, and the band describes the outcome, so the two are always reported together.
- The word "validated" never appears on its own, at any score. Wherever it is used, the macro-F1 and the band wording are beside it, for example "externally tested on METABRIC, macro-F1 0.71, transfers with loss".

**Reruns**
- A rerun is allowed only for a bug. **A bug means the code does something this file does not say.** The report must name the line of this file that the code broke.
- A bad score, an empty class or a surprising confusion matrix is not a bug.
- After a bug fix, both the old and new numbers are reported.
- Any change of method after scoring is a new method. METABRIC is no longer a clean test for it, and it would need another cohort, such as SCAN-B.

**What the result covers.** Only this shared-gene mRNA model reproducing PAM50 calls in METABRIC. It does not cover fusion, the other omics models, target ranking or any clinical use. METABRIC's labels also come from expression, so the circularity remains. The 0.819 stays pilot.

**Reason.** 0.77 is the bottom of the TCGA interval (0.770). Choosing bands after seeing a score would be a form of tuning. In AGENTS.md, "validated" means tested on an outside cohort, which is the kind of evidence and not the quality of the result. A reader skimming would take the bare word to mean the model worked.

**Cost.** 0.65 is a judgment. A score just either side of a line gets different wording even though the difference may be noise.

## 9. Two-script split

**Choice**
- **Script 1, `src/metabric_predict.py`:** reads the expression file, the shared-gene list and the final model. It writes `results/metabric/predictions.csv` with the patient ID, predicted class and five probabilities for all 1,980 patients. It never opens any METABRIC clinical file.
- **Script 2, `src/metabric_score.py`:** reads the predictions and labels, joins them on patient ID, asserts that all 1,980 match, and writes the scores. It never changes a prediction.
- The predictions are committed before script 2 runs.

**The only checks allowed between the two scripts**
1. 1,980 rows.
2. Patient IDs are unique and match the expression file's IDs.
3. No missing values.
4. Each row's five probabilities sum to 1 (within 1e-6), and the predicted class is the one with the highest probability.

**Not allowed between them:** counting or plotting predicted classes, or looking at individual predictions. The true class counts are already known, so predicted counts would give away part of the result.

**Scaling test, before METABRIC is predicted (TCGA only)**
- Take the full TCGA mRNA matrix. Multiply every gene by a random positive number and add a random offset (seed 42).
- Run the z-score function that script 1 uses on it.
- Pass: the original matrix comes back, every value within 1e-6.
- This tests the assumption the platform bridge rests on: z-scoring removes each gene's own scale and offset. If the plumbing check below fails, it also separates a scaling fault from an alignment fault.

**Plumbing check, before METABRIC is predicted (TCGA only)**
- Write all 671 TCGA patients, shared genes only, to a temporary file in the METABRIC layout, with rows and columns shuffled and each gene multiplied by a random positive number and shifted by a random offset (seed 42).
- Run the same loading, cleaning, scaling and alignment code on it, then predict with the saved fold 0 pipeline from section 4.
- Pass: for fold 0's 135 test patients, predicted classes match that run's saved predictions exactly, and probabilities match within 1e-6.
- If either test fails, fix the code and repeat. METABRIC is not predicted until both pass.

**Reason.** Splitting the work makes peeking awkward instead of relying on discipline. The plumbing check finds ID, gene-order and scaling mistakes where the right answer is known. It uses the shared-gene run because the original run saved no fitted model and used all 18,206 genes.

**Cost.** A collapsed prediction, such as everyone called LumA, is not noticed until scoring. That is accepted.

## Addenda

None.
