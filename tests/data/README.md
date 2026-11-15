# Test fixtures

Synthetic data written by `make_fixtures.py`; no patient data. Coordinates are on GRCh38
contigs, genes are invented. `tmb_callable.bed` = four 250 kb intervals (1.000 Mb).

| id | variant | rule exercised (default settings) |
|---|---|---|
| v01 | chr1:1000100 C>T missense (second, intronic transcript not PICKed) | counted |
| v02 | chr1:1000200 weak_evidence, COSMIC 15 | FILTER; kept in clinical view by COSMIC rescue |
| v03 | chr1:1500000 | outside territory |
| v04 | DP 60 | DP<100 |
| v05 | DP 70, 4 alt reads | DP<100; alt reads<5 |
| v06 | VAF 0.04 | VAF<0.05 |
| v07 | gnomAD 4.1 exome AF 0.02 | population AF |
| v08 | gnomAD 2e-5, Regeneron ME Indian AF 0.003 | population AF (Indian group) |
| v09 | gnomAD 1e-5, VAF 0.50 | germline-like VAF in population DB |
| v10 | synonymous | counted (excluded with tmb_count_synonymous=0) |
| v11 | intronic | non-coding |
| v12 | splice donor | non-coding for TMB |
| v13 | CTT>C frameshift | counted (indel) |
| v14 | MMQ 60,35 | low-mappability hint |
| v15 | stop gained, COSMIC 120, ClinVar Pathogenic | counted (excluded with tmb_cosmic_exclude=50) |
| v16 | T>A,G; AS_FilterStatus SITE\|strand_bias | A counted, G allele-level FILTER |
| v17 | A>AGGC in-frame insertion | counted |
| v18 | AT>GC | counted (MNV) |
| v19 | clustered_events, VAF 0.06 | Low-VAF clustered hint |
| v20, v21 | clustered_events, VAF 0.12 / 0.13, 30 bp apart | Concordant-VAF cluster hints |
| v22 | chr1:1250000 CA>C, anchor inside, deleted base on the interval edge | counted (indel edge rule) |

Default result: 8 counted (4 SNV, 1 MNV, 3 indel) / 1.0 Mb = 8.0 mut/Mb (Low).
