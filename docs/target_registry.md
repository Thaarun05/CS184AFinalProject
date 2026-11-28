# Target registry

Written 2026-11-28, before any model is run. Every target goes through `run_target(X, y)` on the same outer folds (`results/folds.csv`). Allowed and banned inputs per head are in `results/leakage_audit.md`.

Counts marked "all patients" cover the 1,097 BCR patients and are not yet printed for the 671-patient cohort; print the cohort counts before modeling each target. Counts marked "cohort" are verified on the 671 patients.

| WS | Target | Label source | Type | Counts | Evidence |
|---|---|---|---|---|---|
| 1 | PAM50 subtype | MLOmics `BRCA_label_num.csv` (`data/processed/cohort.csv`, column `Label`) | 5 classes: 0 LumA, 1 Her2, 2 LumB, 3 Normal, 4 Basal | cohort: 353 / 42 / 132 / 31 / 113 | pilot |
| 1 | ER, PR, HER2 status | `data/interim/receptors.csv` | binary, 3 heads; partly circular | all patients: missing ER 51, PR 54, HER2 140 | pilot |
| 1 | Receptor subtype | `data/interim/receptors.csv` | 3 classes: HR+/HER2-, TNBC, HER2+ | all patients: 606 / 161 / 184 | pilot |
| 1 | Histology | Biotab `histological_type` | 3 classes: IDC / ILC / other | all patients: 784 / 203 / 110 | pilot |
| 2 | Lymph node status | Biotab `ajcc_nodes_pathologic_pn` | binary: N0 group vs N+; NX dropped | all patients: about 516 / 561 | pilot |
| 2 | Distant metastasis at diagnosis | Biotab `ajcc_metastasis_pathologic_pm` | binary: M1 vs M0; MX dropped | all patients: 22 positives | pilot with interval; design if fewer than about 10 positives in the cohort |
| 2 | Progression-free interval (PFI), primary | TCGA-CDR, `data/interim/recurrence.csv` | time-to-event, days | cohort: 669 patients, 91 events | pilot |
| 2 | Disease-free interval (DFI), secondary | TCGA-CDR, `data/interim/recurrence.csv` | time-to-event, days | cohort: 583 patients, 54 events | pilot, low-events flag |
| 4 | none (a ranking of genes per subtype group) | subtype groups from WS1; known drug targets as the test | ranking | n/a | pilot |

## Rules
- Include a target only if its smallest group has about 30 patients; otherwise report it with an interval as pilot, or as design.
- Stage is not a separate target (it is derived from the node and metastasis calls).
- Each target uses only patients with a usable label (drop NX, MX, missing receptor calls, missing PFI/DFI).
- Node-status mapping (8b.1): N0 group = N0, N0 (i-), N0 (i+), N0 (mol+); N+ = N1*, N2*, N3*.
- PFI and DFI notes: two cohort patients dropped (TCGA-OL-A66H, missing time; TCGA-PL-A8LV, time 0). BRCA DFI is derived from `margin_status` only. A PFI event includes new primary tumors and death with cancer, so it is not "recurrence" in the strict sense. Details in `docs/data_notes.md`.
- Nothing here is validated; all results are pilot or design until tested on an outside cohort.
