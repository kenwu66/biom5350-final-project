# Human GSE116250 repeated feature ID audit

## Current workflow status

This document audits repeated IDs in the supplied raw matrix and the audit itself did not transform that source. The active workflow subsequently applied Script 02's documented rule: exclude all rows carrying any repeated Ensembl Gene ID before expression filtering. The derived input is data/processed/GSE116250_rpkm_unique_gene_ids.txt.gz; the excluded IDs are listed in results/tables/GSE116250_excluded_duplicate_gene_ids.txt. The current expression-filter summary records 57,665 human features entering the filter and 21,910 retained. The source-row observations and provenance limits below remain an audit of the original GEO matrix.

## Scope and method

Inspected `data/raw/GSE116250_rpkm.txt.gz` as supplied. The matrix contains 57,974 feature rows and 64 sample columns (64 samples). For each repeated first-column `Gene` identifier, compared the complete expression vector across all sample columns exactly as stored. No filtering, transformation, differential expression analysis, row removal, or row combination was performed. Matrix line numbers below count the header as line 1.

## Findings

- 119 distinct Ensembl IDs occur more than once (the 119 repeated identifiers requested). These groups account for 125 extra rows beyond one row per identifier. The matrix has 57,849 distinct `Gene` IDs overall.
- 5 IDs have duplicate rows with exactly identical RPKM values across all 64 samples; 114 IDs have differing row profiles.
- Every repeated ID has one consistent `Common_name` symbol across its repeated rows. All repeated groups also occur in consecutive matrix rows.
- Multiplicity: 114 IDs occur twice, 4 occur three times, and 1 occurs four times.
- Within the five identical pairs, the IDs are ENSG00000233002 (AC005324.6), ENSG00000253496 (RP11-13N12.1), ENSG00000254562 (RP11-64I17.1), ENSG00000260141 (RP11-19N8.4), and ENSG00000267779 (CTC-360P9.3).
- The four triplicate groups and one quadruplicate group have distinct profiles in every row: ENSG00000162105 (SHANK2), ENSG00000189229 (AC069277.2), ENSG00000215529 (EFCAB8), ENSG00000224078 (SNHG14), and ENSG00000148357 (HMCN2), respectively.

## What the records establish

The first column is named `Gene`, contains Ensembl gene-style identifiers, and the second column contains `Common_name`. Repeated rows therefore carry the same gene identifier and display symbol; they are not distinguishable as different genes by the provided identifiers. For 114 IDs, the row values differ, so those rows are not exact copied duplicates. Five pairs are exact copies at the stored precision.

GEO processing notes say the RPKM values were derived with Cufflinks and the Ensembl GRCh37.82 GTF, describe the supplementary matrix as RPKM “for each gene and sample,” and state that the final GTF contained 57,974 annotations after mitochondrial genes were removed. The provided matrix has no transcript ID, transcript name, feature-coordinate, or annotation-row field that would identify the repeated rows as separate transcripts. GEO’s note does not explain the repeated gene IDs.

Thus, it is **not possible to establish from these files alone** whether the 114 differing profiles are transcript-level quantifications, multiple annotation records/models carrying the same gene ID, or another processing/export issue. The pattern is compatible with multiple quantified records keyed to one gene ID, but calling them different transcripts or assigning a specific annotation error would go beyond the supplied evidence. The exact-copy pairs could be redundant records, but their origin is also undocumented.

## Historical handling options before DE and ortholog mapping (superseded)

1. **Keep the source matrix immutable and trace the provenance first (recommended next step).** Check the original supplementary file/paper processing details and, if available, the exact GTF or Cufflinks output to see whether there are transcript identifiers or repeated gene records. Maintain a unique source-row key while retaining the original Ensembl ID and row values.
2. **If the repeated rows are confirmed to be transcript-level estimates, construct one gene-level value per sample using a method appropriate to the source quantification.** Do not automatically sum RPKM values: RPKM is length-normalized, and summing transcript RPKMs is not generally equivalent to gene-level RPKM. Prefer source gene-level output or consistent re-quantification from counts/reads when available.
3. **If they are exact redundant records, retain one copy only after confirming provenance**, and document which source row was retained. The five exact pairs are candidates for this check, not an automatic deletion instruction.
4. **If unresolved, avoid treating repeated rows as independent genes in the primary DEG/ortholog table.** A one-to-one ortholog join on a duplicated Ensembl ID can multiply rows, while testing duplicate rows separately can yield multiple tests for the same gene. A conservative fallback is to flag unresolved IDs and exclude those IDs from gene-level cross-species comparison, reporting the exclusions; whether they also need exclusion from the primary human DEG analysis should be decided before modeling.

The preceding options record the decision point at the time of this audit. They are superseded for the current approved workflow: Script 02 excludes every row carrying a repeated Ensembl Gene ID, and current expression filtering and limma results are available in the active results tables. The audit still does not establish the biological origin of the repeated source rows.

## Full repeated-ID summary table

| Ensembl Gene ID | Common name | Occurrences | Expression values across rows | Distinct 64-sample profiles | Matrix line numbers |
|---|---|---:|---|---:|---|
| ENSG00000054654 | SYNE2 | 2 | different across rows | 2 | 742;743 |
| ENSG00000062038 | CDH3 | 2 | different across rows | 2 | 849;850 |
| ENSG00000068650 | ATP11A | 2 | different across rows | 2 | 1060;1061 |
| ENSG00000069018 | TRPC7 | 2 | different across rows | 2 | 1079;1080 |
| ENSG00000075884 | ARHGAP15 | 2 | different across rows | 2 | 1345;1346 |
| ENSG00000078043 | PIAS2 | 2 | different across rows | 2 | 1425;1426 |
| ENSG00000100865 | CINP | 2 | different across rows | 2 | 2420;2421 |
| ENSG00000101558 | VAPA | 2 | different across rows | 2 | 2577;2578 |
| ENSG00000107745 | MICU1 | 2 | different across rows | 2 | 3477;3478 |
| ENSG00000112837 | TBX18 | 2 | different across rows | 2 | 4157;4158 |
| ENSG00000115896 | PLCL1 | 2 | different across rows | 2 | 4541;4542 |
| ENSG00000125388 | GRK4 | 2 | different across rows | 2 | 5695;5696 |
| ENSG00000131558 | EXOC4 | 2 | different across rows | 2 | 6529;6530 |
| ENSG00000131848 | ZSCAN5A | 2 | different across rows | 2 | 6569;6570 |
| ENSG00000133030 | MPRIP | 2 | different across rows | 2 | 6768;6769 |
| ENSG00000136960 | ENPP2 | 2 | different across rows | 2 | 7463;7464 |
| ENSG00000138039 | LHCGR | 2 | different across rows | 2 | 7667;7668 |
| ENSG00000140543 | DET1 | 2 | different across rows | 2 | 8071;8072 |
| ENSG00000140545 | MFGE8 | 2 | different across rows | 2 | 8073;8074 |
| ENSG00000140992 | PDPK1 | 2 | different across rows | 2 | 8132;8133 |
| ENSG00000143198 | MGST3 | 2 | different across rows | 2 | 8428;8429 |
| ENSG00000145451 | GLRA3 | 2 | different across rows | 2 | 8797;8798 |
| ENSG00000148357 | HMCN2 | 4 | different across rows | 4 | 9181;9182;9183;9184 |
| ENSG00000149256 | TENM4 | 2 | different across rows | 2 | 9285;9286 |
| ENSG00000150867 | PIP4K2A | 2 | different across rows | 2 | 9444;9445 |
| ENSG00000151748 | SAV1 | 2 | different across rows | 2 | 9560;9561 |
| ENSG00000152270 | PDE3B | 2 | different across rows | 2 | 9628;9629 |
| ENSG00000153113 | CAST | 2 | different across rows | 2 | 9735;9736 |
| ENSG00000158623 | COPG2 | 2 | different across rows | 2 | 10370;10371 |
| ENSG00000159307 | SCUBE1 | 2 | different across rows | 2 | 10462;10463 |
| ENSG00000159403 | C1R | 2 | different across rows | 2 | 10479;10480 |
| ENSG00000159733 | ZFYVE28 | 2 | different across rows | 2 | 10515;10516 |
| ENSG00000162105 | SHANK2 | 3 | different across rows | 3 | 10824;10825;10826 |
| ENSG00000164023 | SGMS2 | 2 | different across rows | 2 | 11351;11352 |
| ENSG00000166111 | SVOP | 2 | different across rows | 2 | 11911;11912 |
| ENSG00000166548 | TK2 | 2 | different across rows | 2 | 12043;12044 |
| ENSG00000166734 | CASC4 | 2 | different across rows | 2 | 12076;12077 |
| ENSG00000166862 | CACNG2 | 2 | different across rows | 2 | 12117;12118 |
| ENSG00000167081 | PBX3 | 2 | different across rows | 2 | 12173;12174 |
| ENSG00000168259 | DNAJC7 | 2 | different across rows | 2 | 12480;12481 |
| ENSG00000168434 | COG7 | 2 | different across rows | 2 | 12529;12530 |
| ENSG00000168447 | SCNN1B | 2 | different across rows | 2 | 12533;12534 |
| ENSG00000170044 | ZPLD1 | 2 | different across rows | 2 | 12908;12909 |
| ENSG00000170089 | RP11-423H2.1 | 2 | different across rows | 2 | 12916;12917 |
| ENSG00000171004 | HS6ST2 | 2 | different across rows | 2 | 13140;13141 |
| ENSG00000171914 | TLN2 | 2 | different across rows | 2 | 13366;13367 |
| ENSG00000172890 | NADSYN1 | 2 | different across rows | 2 | 13596;13597 |
| ENSG00000173273 | TNKS | 2 | different across rows | 2 | 13682;13683 |
| ENSG00000173638 | SLC19A1 | 2 | different across rows | 2 | 13755;13756 |
| ENSG00000175806 | MSRA | 2 | different across rows | 2 | 14171;14172 |
| ENSG00000176124 | DLEU1 | 2 | different across rows | 2 | 14232;14233 |
| ENSG00000176390 | CRLF3 | 2 | different across rows | 2 | 14296;14297 |
| ENSG00000179362 | HMGN2P46 | 2 | different across rows | 2 | 14910;14911 |
| ENSG00000182732 | RGS6 | 2 | different across rows | 2 | 15586;15587 |
| ENSG00000183715 | OPCML | 2 | different across rows | 2 | 15850;15851 |
| ENSG00000184232 | OAF | 2 | different across rows | 2 | 15984;15985 |
| ENSG00000185630 | PBX1 | 2 | different across rows | 2 | 16346;16347 |
| ENSG00000186818 | LILRB4 | 2 | different across rows | 2 | 16666;16667 |
| ENSG00000188191 | PRKAR1B | 2 | different across rows | 2 | 17001;17002 |
| ENSG00000189229 | AC069277.2 | 3 | different across rows | 3 | 17281;17282;17283 |
| ENSG00000196083 | IL1RAP | 2 | different across rows | 2 | 17343;17344 |
| ENSG00000196326 | AKR1CL1 | 2 | different across rows | 2 | 17434;17435 |
| ENSG00000197099 | RP11-573D15.8 | 2 | different across rows | 2 | 17715;17716 |
| ENSG00000197497 | ZNF665 | 2 | different across rows | 2 | 17852;17853 |
| ENSG00000197852 | FAM212B | 2 | different across rows | 2 | 17976;17977 |
| ENSG00000197961 | ZNF121 | 2 | different across rows | 2 | 18022;18023 |
| ENSG00000198125 | MB | 2 | different across rows | 2 | 18084;18085 |
| ENSG00000205592 | MUC19 | 2 | different across rows | 2 | 20899;20900 |
| ENSG00000215182 | MUC5AC | 2 | different across rows | 2 | 23978;23979 |
| ENSG00000215529 | EFCAB8 | 3 | different across rows | 3 | 24116;24117;24118 |
| ENSG00000216863 | LY86-AS1 | 2 | different across rows | 2 | 24425;24426 |
| ENSG00000219410 | RP4-761J14.8 | 2 | different across rows | 2 | 24738;24739 |
| ENSG00000224078 | SNHG14 | 3 | different across rows | 3 | 26792;26793;26794 |
| ENSG00000225657 | RP5-843L14.1 | 2 | different across rows | 2 | 27928;27929 |
| ENSG00000226321 | AC104809.3 | 2 | different across rows | 2 | 28408;28409 |
| ENSG00000227165 | WDR11-AS1 | 2 | different across rows | 2 | 29038;29039 |
| ENSG00000228252 | COL6A4P2 | 2 | different across rows | 2 | 29807;29808 |
| ENSG00000229373 | LINC00452 | 2 | different across rows | 2 | 30585;30586 |
| ENSG00000230417 | LINC00856 | 2 | different across rows | 2 | 31358;31359 |
| ENSG00000230561 | CTC-228N24.1 | 2 | different across rows | 2 | 31465;31466 |
| ENSG00000232119 | MCTS1 | 2 | different across rows | 2 | 32588;32589 |
| ENSG00000233002 | AC005324.6 | 2 | identical across all 64 samples | 1 | 33236;33237 |
| ENSG00000234232 | RP11-353N4.5 | 2 | different across rows | 2 | 34138;34139 |
| ENSG00000234899 | SOX9-AS1 | 2 | different across rows | 2 | 34617;34618 |
| ENSG00000235398 | LINC00623 | 2 | different across rows | 2 | 34980;34981 |
| ENSG00000235590 | GNAS-AS1 | 2 | different across rows | 2 | 35120;35121 |
| ENSG00000237813 | AC002066.1 | 2 | different across rows | 2 | 36737;36738 |
| ENSG00000237943 | PRKCQ-AS1 | 2 | different across rows | 2 | 36831;36832 |
| ENSG00000240761 | AC098831.4 | 2 | different across rows | 2 | 38557;38558 |
| ENSG00000244607 | CCDC13 | 2 | different across rows | 2 | 40273;40274 |
| ENSG00000245322 | RP11-15B17.1 | 2 | different across rows | 2 | 40378;40379 |
| ENSG00000249751 | ECSCR | 2 | different across rows | 2 | 41657;41658 |
| ENSG00000249835 | VCAN-AS1 | 2 | different across rows | 2 | 41709;41710 |
| ENSG00000250328 | CTC-210G5.1 | 2 | different across rows | 2 | 42047;42048 |
| ENSG00000251364 | CTD-2516F10.2 | 2 | different across rows | 2 | 42767;42768 |
| ENSG00000251574 | RP11-6N13.1 | 2 | different across rows | 2 | 42923;42924 |
| ENSG00000253111 | RP11-136O12.2 | 2 | different across rows | 2 | 44326;44327 |
| ENSG00000253496 | RP11-13N12.1 | 2 | identical across all 64 samples | 1 | 44664;44665 |
| ENSG00000254562 | RP11-64I17.1 | 2 | identical across all 64 samples | 1 | 45594;45595 |
| ENSG00000255458 | RP11-539G18.2 | 2 | different across rows | 2 | 46421;46422 |
| ENSG00000255468 | RP11-867G23.8 | 2 | different across rows | 2 | 46432;46433 |
| ENSG00000258654 | RP11-509A17.3 | 2 | different across rows | 2 | 48217;48218 |
| ENSG00000258760 | CTD-2509G16.5 | 2 | different across rows | 2 | 48316;48317 |
| ENSG00000259049 | RP11-589M4.1 | 2 | different across rows | 2 | 48584;48585 |
| ENSG00000259146 | RP1-261D10.2 | 2 | different across rows | 2 | 48676;48677 |
| ENSG00000259673 | IQCH-AS1 | 2 | different across rows | 2 | 49152;49153 |
| ENSG00000260141 | RP11-19N8.4 | 2 | identical across all 64 samples | 1 | 49525;49526 |
| ENSG00000260264 | AC004125.3 | 2 | different across rows | 2 | 49613;49614 |
| ENSG00000260517 | RP11-426C22.5 | 2 | different across rows | 2 | 49800;49801 |
| ENSG00000260528 | FAM157C | 2 | different across rows | 2 | 49811;49812 |
| ENSG00000261064 | RP11-1000B6.3 | 2 | different across rows | 2 | 50221;50222 |
| ENSG00000264660 | RP11-381P6.1 | 2 | different across rows | 2 | 52218;52219 |
| ENSG00000267175 | RP11-879F14.1 | 2 | different across rows | 2 | 54174;54175 |
| ENSG00000267198 | RP11-798G7.6 | 2 | different across rows | 2 | 54196;54197 |
| ENSG00000267383 | CTC-260E6.6 | 2 | different across rows | 2 | 54362;54363 |
| ENSG00000267633 | CTB-5E10.3 | 2 | different across rows | 2 | 54578;54579 |
| ENSG00000267779 | CTC-360P9.3 | 2 | identical across all 64 samples | 1 | 54713;54714 |
| ENSG00000272027 | RP11-529E15.1 | 2 | different across rows | 2 | 57042;57043 |
| ENSG00000272782 | RP4-607J23.2 | 2 | different across rows | 2 | 57527;57528 |
