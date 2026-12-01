# Inputs for Tables S4–S10 and Figure S6

Step 12 combines archived analysis results with the full gene and pathway TPM matrices from step 04. The TSV files are tab-delimited exports of data sheets in the authors’ archived revision workbooks. They preserve the original column names and text precision. Each table directory is named for its manuscript label and each TSV is named for its worksheet. The submission package is required only for the independent comparison command.

| Manuscript output | Source of the records |
|---|---|
| Table S4 | Sequencing-run records (step 31), assembly statistics (step 30), and per-library mapping evidence. The three TSVs also match the corresponding source TSVs in the revision archive. |
| Table S5 | The archived classifier predictions (step 32) and the comparison of classifier and catalogue settings. |
| Table S6 | Reference-associated sequence inventory and evidence for the recalculated hallmark, host, iPHoP, and candidate-AMG measurements. The hallmark_by_library sheet summarizes complete-assembly and viral-contig marker counts from step 30. The two original TSVs in S6/upstream are also available under data/30-lysogeny-markers in the laboratory archive. |
| Table S7 | Per-sequence coverage, presence thresholds, shared sequences and Venn partitions (step 31). |
| Table S8 | Candidate annotations and original functional assignments (step 31), archived pathway ranks, and the full gene matrix from step 04. Step 12 recalculates the gene ranks for all five sample sets, library abundance distributions, and the number of positive libraries per pathway. |
| Table S9 | Catalogue comparisons and genomic features (step 33). The submission workbook exports only descriptive rows and columns from `gc_by_sample` and `codon_usage`. The exploratory test records, including `S9/feature_tests.tsv`, remain in the input archive. The five primary GWVC species matches in `species_spotcheck` come from the independent 962-query comparison (`revision_data_check_2026-11-15/out/gwvc_besthit_962.csv`, rows with `species_level_MIUViG = yes`). Step 12 checks the query and target identifiers against the primary species matches in `hits_per_votu`. The archived per-sequence features sheet contains the study sequences included in the manuscript supplement. |
| Table S10 | iPHoP confidence summaries (step 31) and the literature baseline compiled for the revision. |
| Figure S6 | Step 04 pathway and gene matrices. Panels a and b use the three aquifer samples. Step 12 checks the pathway ranks and top-20 gene membership against Table S8. |

The lab revision scripts use analysis numbers 30–33. These refer to the upstream analyses that produced the archived results. Rebuilding the Excel workbooks here starts at those results. The per-sheet source filenames are listed in the original [workbook plan](https://wiki.denglab.xyz/project/p0057-swedishgroundwater/analyses/manuscript/review-report/revision-r1/build-supplementary.py).

Each table directory includes a plain-text `workbook.json` with its README text and expected data columns. Step 12 writes these sheets with default Excel formatting. The authors add the Notes sheet and format the submission copy separately. The checker compares worksheet order and cell values and types for the README and data sheets.

For a rebuild from the laboratory TSV outputs, set `P0057_REVISION_ANALYSES` to the absolute path of the lab's `analyses/` directory before rendering step 12. The [source file map](source-files.tsv) lists every required record file relative to that directory. This option reads those files directly and fails if one is missing. The per-sequence feature table selects rows for this study from the larger lab export. The updated gene ranks always come from step 04.
