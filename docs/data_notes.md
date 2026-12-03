## Clinical data:

- Dropped 137 columns that were under 5% filled, and none were needed
  - `treatments.course_number`**:** 4.8%. It only numbers treatment courses, which you don’t need.
  - `diagnoses.days_to_last_follow_up`**,** `diagnoses.progression_or_recurrence`**,** `diagnoses.last_known_disease_status`**:** about 0.04% each, so roughly 2 rows out of 5,546. Follow-up and recurrence data are in your `follow_up.tsv`, which is where I’d get them anyway.
  - `diagnoses.figo_stage`**,** `tumor_grade`**,** `year_of_birth`**:** about 2 to 4 rows each. Too sparse to use, and your stage comes from the AJCC columns you kept.


## Phase 3.2: 
- "label alignment verified against receptors (ER, HER2)"


## Phase 8b.3: Recurrence labels (TCGA-CDR), 2026-11-28
- Source: `data/raw/clinical/TCGA-CDR-SupplementalTableS1.xlsx` (2.9 MB, GDC file id `1b5f413e-a8d1-4d10-92eb-7c4ae739ed81`), sheet `TCGA-CDR`. Script: `src/cdr.py`. Output: `data/interim/recurrence.csv` (columns `PFI`, `PFI.time`, `DFI`, `DFI.time`, indexed by `patient_id`).
- The sheet is pan-cancer: 11,160 rows. Column 0 (`Unnamed: 0`) is a saved row index, not data. Filter on `type == "BRCA"`.
- BRCA: 1,097 rows. `bcr_patient_barcode` is unique, non-null and always 12 characters, so it is the join key. All 671 cohort patients are present.
- Endpoint columns are numeric (float64): `PFI`, `PFI.time`, `DFI`, `DFI.time`. Event 1 = event, 0 = censored. Times are in days (CDR notes sheet).
- Raw counts in the 671 cohort: PFI 91 events / 580 censored, no missing labels; `PFI.time` missing for 1 patient. DFI 54 events / 530 censored / 87 undefined; `DFI.time` missing for 1 labeled patient.
- Dropped 2 patients, both censored, so no events were lost:
  - `TCGA-OL-A66H`: no `PFI.time` and no `DFI.time`.
  - `TCGA-PL-A8LV`: censored at day 0 (never at risk, so it adds nothing to a Cox model or the C-index). Its DFI was already undefined.
- Final labels: PFI 669 patients, 91 events (578 censored). DFI 583 patients, 54 events (529 censored); DFI stays NaN for 86 patients where it is undefined, and is not filled with 0.
- Follow-up (`PFI.time`, before dropping): median 776 days (about 2.1 years), 25th percentile 468, 75th percentile 1,608 (about 4.4 years), max 8,008. This is the median of recorded times, not a reverse Kaplan-Meier median follow-up, so do not quote it as "median follow-up".
- Choice: PFI is the primary endpoint and DFI is secondary with a low-events flag. Reasons:
  - The CDR notes sheet recommends PFI (and OS) as relatively accurate and prefers PFI because follow-up is short. Details are in Table 3 of the CDR paper (Liu et al., Cell 2018); check the BRCA row there before quoting it on a slide.
  - The notes say BRCA had neither `treatment_outcome_first_course` nor `residual_tumor`, so BRCA's DFI disease-free status comes from `margin_status` only.
  - DFI has 54 events (about 11 per outer test fold) against PFI's 91 (about 18).
- Definition caveat: a PFI event includes progression, local recurrence, distant metastasis, a new primary tumor at any site, or death with cancer. Call it "progression-free interval (PFI)" on slides, not "recurrence".
- Banned inputs for the recurrence head: everything used to derive the endpoints (`new_tumor_event_*`, `death_days_to`, `last_contact_days_to`, `vital_status`, `tumor_status`, `cause_of_death`, `treatment_outcome_first_course`, `margin_status`, `residual_tumor`, and OS/DSS/DFI/PFI columns), plus treatment fields.

## Phase 5: mRNA matrix and timing notes, 2026-11-29 to 2026-12-01
- Gene variances (fold 0 training rows, 536 patients, all 18,206 mRNA genes): mean 0.9925, SD 0.036, min 0.646, 25% 0.973, median 0.994, 75% 1.014, max 1.212. So each gene was already z-scored upstream, and a variance screen would not separate genes. This is why the screen is an ANOVA F-test (`SelectKBest(f_classif, k=2000)`) inside the Pipeline. Printed by `src/modality_models.py` (the lines are now commented out).
- Timing of one elastic-net fit (fold 0 training rows, C 0.1, l1_ratio 0.5, 1,000 epochs, seed 42; files `results/mrna_timing.csv`, `results/mrna_timing_2.csv`):
  - all 18,206 genes: 193.8 s, did not converge, 1,724 genes with a nonzero weight;
  - `k=2000`: 344.1 s on a busy machine (an OpenCode helper process was using about 700% CPU), then 24.4 s when rerun; both did not converge, 323 genes with a nonzero weight.
- Training objective at `k=2000`, fold 0 (`results/mrna_convergence.csv`): 22.75 after 50 epochs, 19.57 after 500, 19.15 after 1,000, still falling slowly; nonzero genes 1,045, 380, 323. This is why `max_iter` was raised to 5,000.
- The nested CV final fits converged in 2,661 to 3,077 epochs with 635 to 1,282 nonzero genes per outer fold (`results/mrna_cv/fold_params.csv`).
- Stray file: `results.modality_scores.csv, index=False` in the repo root (from a misplaced quote in a `to_csv` call) is not a result and should be deleted.
