# CS184AFinalProject

Multi-omics breast cancer modelling on TCGA-BRCA. UCI CS 184A (AI in Biology) final project, continued past the course toward publication.

Read `AGENTS.md`, `PROJECT_CONTEXT.MD` and `PLAN.md` before working here. `PLAN.md` is the authority for scope; `PROJECT_CONTEXT.MD` holds the decisions and the progress log.

## What it does

Predicts the five PAM50 subtypes for 671 TCGA patients from each omics type separately (mRNA, miRNA, methylation, CNV), under nested cross-validation with a written leakage audit, then ranks candidate drug targets per subtype group by combining six independent signals.

Headline results, all from files in `results/`.

TCGA-BRCA, nested cross-validation, **pilot**:

| Modality | Macro-F1 | 95% CI |
|---|---|---|
| mRNA | 0.819 | 0.770 to 0.860 |
| miRNA | 0.721 | 0.669 to 0.768 |
| Methylation | 0.715 | 0.664 to 0.759 |
| CNV | 0.528 | 0.486 to 0.570 |
| Majority baseline | 0.138 | |
| Shuffled labels | 0.165 | 0.145 to 0.186 |

The mRNA result is partly circular, because PAM50 is defined from mRNA expression. That line is always reported on its own.

### External test: METABRIC

**Externally tested on METABRIC, macro-F1 0.64, does not transfer well.**

Macro-F1 0.6379 (95% CI 0.612 to 0.664) over the 1,756 five-class patients, against a majority baseline of 0.114; macro-recall 0.604 (0.582 to 0.628). Per-class recall: LumA 0.969, Basal 0.770, Her2 0.567, LumB 0.566, Normal 0.149.

Two differences, each a point value and not a test: METABRIC minus the shared-gene TCGA CV is -0.152, and the shared-gene TCGA CV (0.789, 0.740 to 0.832, on the 15,455 genes the two cohorts share) minus the original 0.819 run is -0.029. Losing genes cost little; the change of cohort cost a lot.

The failure mode is over-prediction of LumA. 1,053 of 1,756 patients were called LumA when 700 are, so LumA precision fell to 0.644, and 203 of 475 LumB and 117 of 148 Normal patients landed there. TCGA is 53% LumA against 40% of the scored METABRIC patients, and the protocol z-scores each gene within its own cohort, so each cohort's own mix sets the centre every gene is measured against. The difference still mixes cohort, platform, scaling and how PAM50 was called; this test cannot separate them.

The protocol is `docs/external_rule.md`, committed (`15c0207`) before any METABRIC expression value was read, never amended and with no addenda. The bands were fixed in advance (0.77 and above transfers, 0.65 to below 0.77 transfers with loss, below 0.65 does not transfer well) and the unrounded point estimate picks the band, so the interval straddling 0.65 does not move it. Numbers are in `results/metabric/score_summary.csv` and the confusion matrix in `score_confusion_matrix.csv`.

Masked rediscovery of known targets passes for all four test genes: PARP1 787, CDK4 795, CDK6 233, ERBB2 3, against a top-5% cutoff of 910. `results/rediscovery_rule.md` was written before the ranking code and `results/single_signal_ranks.csv` records the limits.

## Rules this repo runs on

1. Nothing is fitted on rows later used for testing. Scaling, imputation, feature selection and tuning live inside a `Pipeline` within nested CV.
2. ER, PR and HER2 are never inputs to the subtype model.
3. Outside cohorts are test-only.
4. Joins are on 12-character TCGA patient IDs, never row order.
5. `data/raw` is read-only; every cleaned file comes from a script.
6. Every random step takes a seed. Numbers in slides and papers come from files in `results/`, never from memory.
7. Every claim is labelled validated, pilot or design.

`results/leakage_audit.md` records what is fitted on what, for every phase.

## Setup

Python 3.14.4 in `.venv` (scikit-learn 1.9.1, pandas 3.1.2, numpy 2.5.5, scipy 1.18.1, joblib 1.6.0, matplotlib 3.11.2). The versions the external test ran under are recorded in `results/metabric/final_model.json`. MySQL via DBeaver, database `brca_project`, holding clinical, receptor and label tables only; the wide omics matrices stay in pandas.

The MySQL password comes from the `MYSQL_PWD` environment variable and is never written in code.

Nothing under `data/` is committed. The raw inputs (MLOmics GS-BRCA, GDC clinical TSVs, TCGA-CDR, DepMap, Open Targets, METABRIC) have to be downloaded separately; `docs/data_notes.md` records what each one is and where it came from.

## Run order

Run every script from the repo root as a module, so `src.data` resolves:

```
python -m src.load_clinical        # clinical.tsv  -> MySQL brca_project.clinical_raw
python -m src.collapse_clinical    # -> data/interim/clinical_patient.csv  (1,098 patients)
python -m src.inspect_receptor_csv # -> data/interim/receptors.csv         (1,097 patients)
python -m src.build_processed      # MLOmics Original -> data/processed/*.parquet, labels.csv, cohort.csv
python -m src.splits               # -> results/folds.csv                  (5 folds, seed 42)
python -m src.modality_models      # majority baseline and one timed fit
python -m src.nested_mrna          # nested CV for mRNA -> results/mrna_cv/, modality_scores.csv
python -m src.nested_cv miRNA      # same protocol for the other modalities; repeat for Methy and CNV
python -m src.inner_oof mRNA       # inner out-of-fold probabilities; repeat for miRNA, Methy, CNV
python -m src.shuffle_check        # label-shuffle leakage check
python -m src.cdr                  # TCGA-CDR -> data/interim/recurrence.csv (PFI, DFI)
python -m src.rank_targets         # Workstream 4 ranking and masked rediscovery
python -m src.make_figures         # figures and slide numbers, from results/ only
pytest                             # all tests in tests/
```

External test on METABRIC, in this order. `docs/external_rule.md` is the authority; no step starts before the one above it has finished.

```
python -m src.metabric_overlap     # clean METABRIC, count overlap -> results/metabric/overlap_summary.csv, shared_genes.csv
python -m src.nested_mrna_shared   # TCGA nested CV on the shared genes -> results/metabric/tcga_shared_cv/
pytest tests/test_metabric_scaling.py tests/test_metabric_plumbing.py   # both must pass before anything is predicted
python -m src.metabric_final_model # final fit on all 671 -> results/metabric/final_model.joblib, .json, .sha256
python -m src.metabric_predict --expr data/raw/METABRIC/brca_metabric/data_mrna_illumina_microarray.txt \
                               --out results/metabric/predictions.csv
python -m src.metabric_score       # joins CLAUDIN_SUBTYPE and scores -> results/metabric/score_summary.csv
```

`src/metabric_clean.py` is a library (`load_raw`, `clean`, `zscore`, `align`), imported by the scripts and the tests; it is not run on its own. The predict and score steps are deliberately separate runs, and the predictions are committed before the scoring script is written or run. Both refuse to overwrite an existing output file.

`src/nested_mrna.py` takes about 16 minutes on 10 cores. Use `caffeinate -i` for long runs and check nothing else is competing for CPU first.

## Where things stand

The METABRIC external test is complete (2026-12-20, commit `3f2a201`): macro-F1 0.64, does not transfer well. The TCGA results above stay pilot.

Not built yet: fusion (inner out-of-fold probabilities are already saved for all four modalities), calibration and abstention, node status, distant metastasis, the PFI Cox model, imaging, SCAN-B as a second outside cohort, the patient report and the web app. `PLAN.md` holds the phases and `PROJECT_CONTEXT.MD` the progress log and what comes next.

Any change of method after scoring is a new method, and METABRIC stops being a clean test for it (`docs/external_rule.md` section 8). Balanced class weights and within-sample ranks in place of cohort z-scoring are the obvious candidates, and both need a second outside cohort.
