# Rediscovery rule (Workstream 4, masked rediscovery)

Written 2026-12-05, before any ranking code was run and before any DepMap dependency score was inspected.

These are the student's decisions. Nothing below changes after any rank of a known target has been seen. Anything missing is listed under "Open questions".

## 1. Gene universe and success
- Gene universe: the 18,206 mRNA columns of `data/processed/mRNA_original.parquet`.
- Success: a held-out known target ranks in the top 5%, i.e. rank 1 to 910 of 18,206. Rank 1 = best candidate. Ties get the average rank.

## 2. Test cases
- PARP1 in the Basal group. This is the fallback: GDC mutations are not downloaded, so the BRCA1/2-mutant group is design.
- CDK4 and CDK6, each reported separately, in the combined LumA plus LumB group.
- ERBB2 in the Her2 group, as a sanity check only (close to circular, because PAM50 is defined from RNA).
- PARP1 and CDK4/6 are the informative cases.

## 3. Signals
1. Attribution: `results/mrna_cv/coefficients.csv`.
2. Expression contrast of the group vs the rest: t-test on the mRNA matrix.
3. DepMap dependency.
4. Driver evidence: Open Targets `evidence_cancer_gene_census` and `evidence_intogen`.
5. Druggability: `target_tractability`.
6. Normal-tissue safety: `target_safety_event`.
A signal with no file on disk is design and is left out of the rank sum.

## 4. Aggregation
- Equal weights; the score is the mean of the per-signal ranks.
- A gene missing one signal gets the median rank for that signal.
- No tuning of any weight, threshold or filter after seeing any rank of a known target.

## 5. Masking
- For the rediscovery run, drug-link evidence is never loaded for any gene.
- Never used: `clinical_target`, `clinical_report`, `clinical_indication`, `drug_mechanism_of_action`, `drug_molecule`, `drug_warning`, `pharmacogenomics`, `evidence_clinical_precedence`, `evidence_cancer_biomarkers`, the `association_overall_*` folders, `target_prioritisation`, `target_essentiality`.
- In `target_tractability`, the categories "Approved Drug", "Advanced Clinical" and "Phase 1 Clinical" are removed for ALL genes, not only the four test genes, so druggability means structural and ligand tractability only.
- Also remove from every signal any feature derived from drug links.

## 6. DepMap cell lines
- `Model.csv` `OncotreeLineage == "Breast"`.
- Keep invasive carcinoma models: invasive ductal carcinoma, invasive lobular carcinoma, "Invasive Breast Carcinoma".
- Drop DCIS and immortalized breast models.
- Use the pooled set for every subtype group. A per-subtype split is design unless `ModelSubtypeFeatures` is clean enough to use, to be decided by the student later and written down before looking at any score.

## 7. Reporting
- Report the rank of every test gene in every run, including failures.
- Baselines (differential expression alone, DepMap alone) and ablations are SHOULD and may be cut.
- If only expression contrast and attribution exist, say plainly that the result is the differential-expression baseline, not the six-signal method.

## 8. Evidence label
- Pilot for every computed signal, design for the rest; nothing is validated.

## Open questions (not decided; to be answered by the student before the first ranking run)
- DepMap breast models whose `OncotreeSubtype` is in neither the keep list nor the drop list (seen in `Model.csv`: "Breast Mixed Ductal and Lobular Carcinoma" 4, "Breast Invasive Carcinoma, NOS" 5, "Breast Invasive Cancer, NOS" 2, "Breast Neoplasm, NOS" 4): keep or drop?
- The DepMap file for the dependency signal is not on disk: `ScreenGeneEffect.csv` does not join to `Model.csv`, and the model-level `CRISPRGeneEffect.csv` is not downloaded. Until it is, the DepMap signal is design and left out of the rank sum (rule 3). **Superseded 2026-12-05: CRISPRGeneEffect.csv is on disk, see data_notes.md.**
- Direction of each signal (which end ranks as the best candidate): for example, higher expression in the group, more negative gene effect, fewer safety events. Not stated.
- Attribution: which quantity from `coefficients.csv` is ranked (absolute weight, signed weight for the group's class, or selection frequency across the five outer folds), and how the two classes of the LumA plus LumB group are combined.
- Genes absent from `coefficients.csv` (not among the k=2000 screened genes in any fold): they get the median rank by rule 4, but whether "absent" differs from "weight zero" is not stated.
- How gene symbols map between the mRNA columns and the other files: the mRNA headers use dots where official symbols use hyphens (`A1BG.AS1`), and 3,240 of 18,206 do not match DepMap symbols (82.2% match). Open Targets is joined through `target.approvedSymbol`; the unmatched fraction there has not been measured.
- Which Open Targets disease ID(s) count as breast cancer for the driver-evidence signal.
- Whether the "rest" in the expression contrast is all other patients or only those in other subtypes, and whether Normal-like patients are in the "rest".

## Resolved open questions, written 2026-12-05 before any ranking code or any DepMap score was inspected
1. Breast cell lines: keep Mixed Ductal and Lobular and Invasive Carcinoma NOS; drop Invasive Cancer NOS and Neoplasm NOS; the earlier keep and drop lists stand.
   - 63 breast lines kept, pooled; 4 dropped (DCIS 2, Invasive Cancer NOS 1, Neoplasm NOS 1); 'Mixed Ductal and Lobular' has no matching lines in CRISPRGeneEffect.csv.
2. Direction (best candidate = rank 1): DepMap = most negative gene effect; expression contrast = highest Welch t-statistic, group vs rest; attribution = highest selection frequency; driver = highest evidence score; druggability = more tractability categories True after the masking; safety = fewer safety events.
3. Attribution: selection frequency across the 5 outer folds (nonzero weight in `results/mrna_cv/coefficients.csv` for the group's class; for LumA plus LumB take the larger of the two classes' frequencies); ties broken by mean absolute weight, then average rank.
4. A gene absent from `coefficients.csv` (dropped by the k=2000 screen in every fold) and a gene with a zero weight both have frequency 0 and tie at the bottom with average rank. Recorded as a limit; the screen is not changed.
5. Symbol mapping: exact symbol match only; DepMap symbol = header text before " ("; a gene with no DepMap match gets the median rank for that signal; no alias fixing.
6. Breast disease ids: the ids printed in step 2 (the list the student approves); a gene's driver score = the maximum evidence score across those ids. **Pending the student's approval of the printed list.** **Superseded 2026-12-05: approved, see the final list below.**
   - Approved list, final (2026-12-05): 52 ids = the earlier 58 minus MONDO_0004658, MONDO_0005023, MONDO_0006184, MONDO_0006270 (in situ, consistent with dropping DCIS cell lines), MONDO_0021046 (fibroepithelial, not a carcinoma) and MONDO_0005628 (male breast carcinoma; the target population is female breast carcinoma). The 58-id list was built from the 71 matched ids minus the five `OBA_` ids, EFO_0005603, EFO_0009649, MONDO_0011450, MONDO_0012933, MONDO_0003582, MONDO_0100488, MONDO_0021528 and MONDO_0000620.
   - `EFO_0009443` BRCAX breast cancer
   - `MONDO_0006244` HER2 positive breast carcinoma
   - `MONDO_0000618` Her2-receptor negative breast cancer
   - `HP_0006625` Multifocal breast carcinoma
   - `EFO_1002010` TP53 Positive Breast Carcinoma
   - `MONDO_0004229` acantholytic variant squamous cell breast carcinoma
   - `MONDO_0003624` acinic cell breast carcinoma
   - `MONDO_0003185` adenoid cystic breast carcinoma
   - `MONDO_0003548` adenosquamous breast carcinoma
   - `MONDO_0004984` basal-like breast carcinoma
   - `EFO_0022984` bilateral breast cancer
   - `MONDO_0003982` bilateral breast carcinoma
   - `MONDO_0004988` breast adenocarcinoma
   - `MONDO_0003934` breast apocrine carcinoma
   - `MONDO_0007254` breast cancer
   - `MONDO_0004989` breast carcinoma
   - `MONDO_0006116` breast carcinoma by gene expression profile
   - `MONDO_0005590` breast ductal adenocarcinoma
   - `MONDO_0003959` breast large cell neuroendocrine carcinoma
   - `MONDO_0000552` breast lobular carcinoma
   - `MONDO_0002705` breast mucinous cystadenocarcinoma
   - `MONDO_0021100` breast neoplasm
   - `MONDO_0002485` breast neuroendocrine neoplasm
   - `MONDO_0003532` breast papillary carcinoma
   - `MONDO_0045059` cribriform carcinoma of breast
   - `MONDO_0006513` estrogen-receptor negative breast cancer
   - `MONDO_0006512` estrogen-receptor positive breast cancer
   - `MONDO_0004379` female breast carcinoma
   - `MONDO_0016419` hereditary breast carcinoma
   - `MONDO_0006804` inflammatory breast carcinoma
   - `MONDO_0002488` intraductal breast neoplasm
   - `MONDO_0045060` intraductal cribriform breast adenocarcinoma
   - `MONDO_0002061` intraductal papillary breast neoplasm
   - `MONDO_0006256` invasive breast carcinoma
   - `MONDO_0004953` invasive ductal breast carcinoma
   - `MONDO_0005051` invasive lobular breast carcinoma
   - `MONDO_0003936` invasive tubular breast carcinoma
   - `MONDO_0021116` luminal A breast carcinoma
   - `MONDO_0021115` luminal B breast carcinoma
   - `MONDO_0005063` medullary breast carcinoma
   - `MONDO_0006043` metaplastic breast carcinoma
   - `MONDO_0006306` mixed lobular and ductal breast carcinoma
   - `MONDO_0003087` mucoepidermoid breast carcinoma
   - `MONDO_0006324` normal breast-like subtype of breast carcinoma
   - `MONDO_0006050` pleomorphic breast carcinoma
   - `MONDO_0000616` progesterone-receptor negative breast cancer
   - `EFO_0009782` progesterone-receptor positive breast cancer
   - `MONDO_0003635` sebaceous breast carcinoma
   - `MONDO_0002671` signet ring cell breast carcinoma
   - `MONDO_0004231` spindle cell variant squamous cell breast carcinoma
   - `MONDO_0006056` squamous cell breast carcinoma
   - `MONDO_0005494` triple-negative breast carcinoma
   - ERBB2's driver evidence under the HER2-positive and subtype ids is expected to be strong by definition, so ERBB2 stays a sanity check only.
7. "Rest" in the expression contrast = all other patients in the 671 cohort not in the group (one-vs-rest, Welch t-test).

## Resolved open questions, second round, written 2026-12-06 before any ranking code or any DepMap score was inspected
8. DepMap, one number per gene: the mean gene effect across the 63 kept breast lines. Most negative mean = rank 1 (item 2 stands).
9. Missing rows for driver evidence and safety: a gene with no row has no known driver evidence, or no known safety event. That is a real value, not missing data, so it is not given the median rank.
   - Driver evidence: no row = evidence score 0, which ties at the bottom with the other zero-score genes (average rank).
   - Safety: no row = 0 safety events, which ties at the best end with the other zero-event genes (average rank).
   - Item 5 and rule 4 (median rank for a gene missing a signal) still apply to a gene that cannot be looked up at all, for example a symbol with no match in the file (the DepMap symbol mapping, and the same for `target.approvedSymbol`).

### Open questions after the second round (not decided)
**Superseded 2026-12-06: all five are answered by items 10 to 14 below.**
- Druggability: a gene that is in `target` but has no `target_tractability` rows (the tractability table covers 18,869 of the 78,733 targets). Treat it as zero categories True (the same logic as items 9), or as the median rank?
- A gene whose symbol has no match in `target.approvedSymbol`: median rank for driver, druggability and safety (item 5), or the "no row = real value" rule of item 9?
- DepMap mean: if a gene has missing values (NaN) in some of the 63 lines, average over the lines that have a value (and with what minimum count), or give the gene the median rank?
- Driver evidence score: which column is the evidence score in each of the two evidence tables, and how scores from `evidence_cancer_gene_census` and `evidence_intogen` combine for one gene (the maximum across both tables is assumed by item 6 for the ids but not stated across tables).
- Safety events: a count of rows in `target_safety_event` per gene, or a count of distinct events (`eventId`)?

## Resolved 2026-12-06, before any ranking code or any DepMap score was inspected
10. A gene with no row in `target_tractability` has 0 True categories (ties at the bottom, average rank).
11. A gene with no match in `target.approvedSymbol` is "cannot be looked up": it gets the median rank for the driver, druggability and safety signals. Item 9's "no row = real value" applies only to genes that matched in `target`.
12. DepMap: mean over non-missing lines per gene; at least 30 of the 63 lines must be non-missing, otherwise the gene counts as missing (median rank).
13. Driver score: print the evidence-score column of `evidence_cancer_gene_census` and `evidence_intogen` first and do not assume names; a gene's driver score = the maximum over both tables and over the 52 approved ids.
14. Safety count = number of distinct `eventId` values per gene.

## Implementation notes, written 2026-12-06 AFTER the first and only run; these are not decisions
These record how `src/rank_targets.py` handled points the rule did not cover, and one data gap. None of them was chosen or changed after seeing a rank. No rule, threshold or filter above was changed.
- Evidence score column: `score` in both `evidence_cancer_gene_census` and `evidence_intogen` (both on a 0.25 to 1 scale). In `evidence_intogen`, `resourceScore` is a p-value-like quantity (min about 6e-71), not used.
- Symbols with several Open Targets ids: 170 universe genes match more than one `targetId` through `target.approvedSymbol` (mostly pseudogenes and X/Y pseudoautosomal genes). Driver = maximum over the ids; druggability = maximum True-category count over the ids; safety = distinct `eventId` values pooled over the ids. None of PARP1, CDK4, CDK6, ERBB2 is among them.
- Median rank for missing values: genes with a value are ranked among themselves (1 to n_present, ties averaged); missing genes get the median of those ranks. So signals with missing genes have a shorter rank range (for example DepMap about 1 to 14,698) than signals present for all 18,206 genes, which gives them slightly less weight in the mean.
- LumA plus LumB attribution tie-break: when the two classes' selection frequencies are equal, the class with the larger mean absolute weight supplies the tie-break value.
- eventId gap: 2,176 of the 4,387 rows in `target_safety_event` have no `eventId`. Counting distinct `eventId` (item 14) therefore undercounts events: 686 of the 954 genes with safety rows count as 0 events (CDK6 is one; its only row has no `eventId`). The rule was not changed.
- No rerun; the first run is the only result reported.

Correction 2026-12-06: results/signal_ablation.csv was renamed results/single_signal_ranks.csv. It is single-signal ranks, not an ablation, because a real ablation would remove a signal and recompute the mean rank, which would need a new run. Signals with missing genes rank fewer genes, so the 910 cutoff is scaled to about 804 for druggability (910 x 16,080 / 18,206); all four druggability ranks (15, 286, 586.5, 586.5) still pass. No rerun; the first run is the only result reported.
