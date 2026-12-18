# CS184AFinalProject

Multi-omics breast cancer modelling on TCGA-BRCA. UCI CS 184A (AI in Biology) final project, continued past the course toward publication.

Read `AGENTS.md`, `PROJECT_CONTEXT.MD` and `PLAN.md` before working here. `PLAN.md` is the authority for scope; `PROJECT_CONTEXT.MD` holds the decisions and the progress log.

## What it does

Predicts the five PAM50 subtypes for 671 TCGA patients from each omics type separately (mRNA, miRNA, methylation, CNV), under nested cross-validation with a written leakage audit, then ranks candidate drug targets per subtype group by combining six independent signals.

Headline results, all **pilot** (no outside cohort tested yet), all from files in `results/`:

| Modality | Macro-F1 | 95% CI |
|---|---|---|
| mRNA | 0.819 | 0.770 to 0.860 |
| miRNA | 0.721 | 0.669 to 0.768 |
| Methylation | 0.715 | 0.664 to 0.759 |
| CNV | 0.528 | 0.486 to 0.570 |
| Majority baseline | 0.138 | |
| Shuffled labels | 0.165 | 0.145 to 0.186 |

The mRNA result is partly circular, because PAM50 is defined from mRNA expression. That line is always reported on its own.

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

Python 3.14 in `.venv` (scikit-learn 1.9.1, pandas 3.1.1, matplotlib 3.11.2). MySQL via DBeaver, database `brca_project`, holding clinical, receptor and label tables only; the wide omics matrices stay in pandas.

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
pytest                             # tests/test_data.py, test_splits.py, test_rank_targets.py
```

`src/nested_mrna.py` takes about 16 minutes on 10 cores. Use `caffeinate -i` for long runs and check nothing else is competing for CPU first.

## In progress

The METABRIC external test, the only route to a claim that is not pilot. The protocol is frozen in `docs/external_rule.md`, written and committed before any METABRIC expression value was read. `PLAN.md` Phase 11 and the Next steps in `PROJECT_CONTEXT.MD` have the order of work.
