# tmb-msi-toolkit

[![ci](https://github.com/bioinfosourabh/tmb-msi-toolkit/actions/workflows/ci.yml/badge.svg)](https://github.com/bioinfosourabh/tmb-msi-toolkit/actions/workflows/ci.yml)

This toolkit reports tumour mutational burden (TMB) and microsatellite instability (MSI) status for
targeted-panel tumour sequencing processed with GATK Mutect2. It is the TMB/MSI part of a
tumour-only somatic panel pipeline, packaged on its own. Every allele carries all the reasons it was
or was not counted, so each TMB value can be audited.

It provides:

- **TMB**: mutations per callable megabase. The callable territory is the panel coding sequence,
  restricted to bases with read depth ≥ `tmb_min_dp` in the sample itself. The tumour-only
  germline rules use gnomAD 4.1 (including group-max and South Asian frequencies) and the Regeneron
  Million Exome data (including the Indian group).
- **MSI**: MSIsensor-pro against a panel-specific baseline built from normals, or MSIsensor2
  tumour-only models. A minimum number of evaluable sites is required.
- **Clinical review view**: a variant list that drops technical artefacts but keeps germline and
  PON-flagged calls, with ClinVar/COSMIC rescue.
- **One configuration file** (`KEY=VALUE`) shared by the Python CLI and the shell steps.

> Research use only. This is not a validated clinical device, and its output must not be used for
> patient management.

## Contents

- [Workflow](#workflow)
- [TMB method](#tmb-method)
- [MSI method](#msi-method)
- [Installation](#installation)
- [Quick start](#quick-start)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Configuration](#configuration)
- [Testing](#testing)
- [Limitations](#limitations)
- [References](#references)
- [Citation and author](#citation-and-author)

## Workflow

```
tumour BAM ──► bin/tmb_callable_territory.sh ──► SAMPLE.tmb_callable.bed     (mosdepth --fast-mode, bedtools)
           ──► bin/run_msi.sh ─────────────────► SAMPLE.msi.tsv               (msisensor-pro / msisensor2)
annotated Mutect2 VCF (VEP and/or ANNOVAR)
           ──► tmb-msi report ─────────────────► TMB, funnel, per-allele audit, clinical view, summary
many samples ► tmb-msi batch-summary ──────────► TMB_MSI_summary.tsv
```

## TMB method

```
TMB = counted alleles / callable territory (Mb)
```

**Callable territory.** The panel ∩ CDS BED (`tmb_base_bed`) is restricted to bases with read depth
≥ `tmb_min_dp` (default 100) in this sample. Depth is measured with
`mosdepth --fast-mode --quantize 0:<min_dp>:`, with the configured MAPQ and flag filters. Fast mode
counts both mates of an overlapping read pair, which is how Mutect2 counts FORMAT DP and AD. Without
it, libraries with inserts shorter than twice the read length show about half the depth in the
territory that the variant calls report. The same threshold therefore governs both the denominator
and each variant (`bin/tmb_callable_territory.sh`, or `tmb-msi territory` from an existing
mosdepth output).

**Counting rules.** Every allele is assessed after splitting multi-allelic records. An allele is
counted only if it passes all of the rules below; every rule it fails is recorded in
`TMB_Exclusion_Reason`.

| rule | definition | default |
|---|---|---|
| filter | allele-level Mutect2 filter is `PASS`; `AS_FilterStatus` takes precedence over the site FILTER | – |
| territory | first changed base inside the callable territory; for indels, the anchor base also qualifies | – |
| coding | VEP consequence (or ANNOVAR ExonicFunc) is missense, nonsense, frameshift, in-frame, start/stop lost, protein-altering or coding-sequence; synonymous counted when `tmb_count_synonymous=1` (FoundationOne-style, Chalmers et al., 2017). Splice-site-only variants are not counted | synonymous counted |
| VAF | AD_alt / (AD_ref + AD_alt) ≥ `tmb_min_vaf` | 0.05 |
| depth | FORMAT DP (or AD sum) ≥ `tmb_min_dp` | 100 |
| alt reads | AD_alt ≥ `tmb_min_alt` | 5 |
| population | maximum population AF ≥ `tmb_max_pop_af`; **or** present in a population database with a germline-like VAF (0.35–0.65 or ≥ 0.85) | 0.001 |
| artefact | low-mappability hint: median MAPQ of the alt reads (Mutect2 MMQ) < `min_alt_mmq` (paralog / pseudogene reads) | 50 |
| COSMIC | COSMIC sample count ≥ `tmb_cosmic_exclude`, to keep recurrent drivers out of the background rate | off (e.g. 50) |

*Population AF* is the maximum over all of these columns that are present:

- gnomAD 4.1 exome, genome and joint frequencies, each with group-max and South Asian values;
- Regeneron Million Exome, overall, Indian and South Asian;
- an optional cohort table (`--pop-table`).

Tumour-only calling leaves germline variants in the VCF, and variants that are rare in gnomAD can
still be common in the patient's population. That is why population-specific frequencies are used,
and why a variant seen in a population database at a heterozygous- or homozygous-like VAF is not
counted.

**Status.** The status is `High` when TMB ≥ `tmb_high_cutoff` (default 10 mut/Mb) and `Low`
otherwise. A note is added when the callable territory is under 0.5 Mb. The 10 mut/Mb value comes
from the FDA tissue-agnostic approval of pembrolizumab, which was based on FoundationOne CDx
(Marabelle et al., 2020). TMB depends on the panel, coverage, calling and filters, so values are not
comparable across assays without harmonisation (Merino et al., 2020). A cut-off has to be calibrated
for each panel, for example with reference material of known TMB.

**Artefact hints** are reported for every call:

| hint | rule | effect |
|---|---|---|
| Low mappability | alt-read median MAPQ < `min_alt_mmq` | excluded from TMB and from the clinical view |
| Low-VAF clustered event | Mutect2 `clustered_events` with VAF < `clustered_min_vaf` | excluded from the clinical view |
| Concordant-VAF cluster | `clustered_events`/`haplotype` call with VAF < `concordant_max_vaf` and another call within 50 bp whose VAF differs by ≤ `concordant_delta` (one artefactual read family rather than independent events) | excluded from the clinical view |

Hints supplied upstream in an `Artefact_Hint` column are kept. Two upstream hints also exclude a
call from TMB: inverted-repeat insertions, and calls from the same read family as one. This release
does not detect them itself.

**Clinical view** (`*.filtered.tsv`). This view drops:

- Mutect2 artefact filters (`artefact_filters`) and artefact hints;
- ClinVar benign calls;
- non-coding and synonymous calls;
- common variants (gnomAD 4.1 exome AF > 5% or genome AF > 10%);
- hypervariable gene families (`exclude_genes`: HLA, KIR, MUC, OR);
- calls below `report_min_vaf` / `report_min_alt`.

ClinVar pathogenic or oncogenic calls, and calls with a COSMIC sample count ≥ `hotspot_rescue`, are
kept regardless. Germline and panel-of-normals calls are not removed, because without a matched
normal they cannot be excluded with certainty.

## MSI method

```
MSI score (%) = 100 × unstable sites / evaluable sites
```

| tool | when | default cut-off |
|---|---|---|
| MSIsensor-pro `pro` | a panel baseline is configured (`msi_baseline`), built from 10–20 normals of the same panel with `bin/build_msi_baseline.sh` (`scan` the reference, keep sites inside the panel, `baseline`) | 10% |
| MSIsensor2 `msi` | no baseline; uses the pre-trained hg38 tumour-only models | 20% (MSIsensor2 documentation) |

The status is `MSI-H` when score ≥ cut-off and `MSS` otherwise. With fewer than `msi_min_sites`
evaluable sites (default 50), the status is `Indeterminate (sites<50)`. Targeted panels can contain
few microsatellites, so check the site count before interpreting the status. Both cut-offs must be
calibrated on samples of known MSI status (PCR or immunohistochemistry) for each panel.

## Installation

```bash
git clone https://github.com/bioinfosourabh/tmb-msi-toolkit.git
cd tmb-msi-toolkit
pip install -e .            # Python >= 3.9, pandas; add ".[test]" for pytest
```

The shell steps also need `mosdepth`, `bedtools`, and `msisensor-pro` or `msisensor2`.

## Quick start

`examples/data/` holds a **synthetic** example made by `examples/make_synthetic_example.py`. It
contains a ~1.2 Mb callable territory, a Mutect2-style tumour-only VCF annotated in VEP `CSQ` format
(83 alleles), and an MSIsensor-pro summary. No patient data are included.

```bash
tmb-msi report \
    --vcf examples/data/SYN_TUMOUR_01.vep.vcf \
    --tmb-bed examples/data/panel_cds.callable.bed \
    --msi-raw examples/data/SYN_TUMOUR_01.msisensor_pro.txt --msi-tool msisensor-pro \
    --config config/tmb_msi.conf.example \
    --out-prefix examples/output/SYN_TUMOUR_01
```

Console output (actual run, abridged):

```
[1/5] Annotation table …
  [i] examples/data/SYN_TUMOUR_01.vep.vcf: 83 alleles, tumour sample SYN_TUMOUR_01, annotation: VEP
[2/5] Effective filter, VAF, population AF, origin hint, COSMIC count, artefact hints …
  [i] artefact hints: {'Low mappability': 4}
[3/5] TMB …
  [i] TMB: 23.31 mut/Mb (High) | counted 28 (SNV 26, MNV 0, indel 2) | callable 1.2012 Mb
[4/5] MSI …
  [i] MSI: msisensor-pro score 3.15% -> MSS
[5/5] Clinical view, summary, outputs …
  [i] clinical view: kept 41/83 | artefact-dropped 14 | rescued (ClinVar/COSMIC) 2
```

Filter funnel (`examples/output/SYN_TUMOUR_01.tmb_funnel.tsv`). `removed` counts the alleles whose
first failed rule is that step. `failing_rule` counts every allele that fails the rule, whatever
else it fails:

```
step        description                                          removed  failing_rule  remaining
input       alleles in table                                     0        0             83
filter      FILTER not PASS                                      14       14            69
territory   outside callable territory                           10       10            59
coding      non-coding / synonymous not counted                  4        10            55
vaf         VAF below minimum                                    5        5             50
dp          depth below minimum                                  4        4             46
alt         alt reads below minimum                              0        0             46
population  population AF / germline-like VAF in population DB   14       14            32
artefact    artefact hint (low mappability, inverted repeat)     4        4             28
cosmic      COSMIC sample count at or above exclusion threshold  0        0             28
```

The same data under other settings (actual runs):

| settings | counted | TMB (mut/Mb) |
|---|---|---|
| defaults (synonymous counted, no COSMIC exclusion) | 28 | 23.31 |
| `--set tmb_cosmic_exclude=50` | 26 | 21.64 |
| `--set tmb_cosmic_exclude=50 --set tmb_count_synonymous=0` | 21 | 17.48 |

**Batch summary**, one row per sample:

```bash
tmb-msi batch-summary examples/output/SYN_TUMOUR_01 --out examples/output/TMB_MSI_summary.tsv
```

```
sample          TMB_mut_per_Mb  TMB_status  TMB_variants  TMB_callable_Mb  MSI_tool       MSI_sites  MSI_unstable  MSI_score_pct  MSI_cutoff_pct  MSI_status
SYN_TUMOUR_01   23.31           High        28            1.2012           msisensor-pro  286        9             3.15           10              MSS
```

**Shell steps on real data:**

```bash
bin/tmb_callable_territory.sh SAMPLE SAMPLE.bam out/ my.conf       # -> out/SAMPLE.tmb_callable.bed
bin/run_msi.sh SAMPLE SAMPLE.bam out/ my.conf                       # -> out/SAMPLE.msi.tsv
tmb-msi report --vcf SAMPLE.vep.vcf.gz --tmb-bed out/SAMPLE.tmb_callable.bed \
    --msi-tsv out/SAMPLE.msi.tsv --config my.conf --out-prefix out/SAMPLE
bin/build_msi_baseline.sh normals.tsv msi_baseline/ panel.bed ref.fasta   # once per panel
```

## Inputs

**VCF** (plain or gzip/BGZF). Mutect2 output annotated with VEP (`CSQ`, any field order) and/or
ANNOVAR (`table_annovar.pl -vcfinput`, `Func/ExonicFunc.refGeneWithVer`). The fields used are:

- FORMAT `AD`, `DP`;
- INFO `AS_FilterStatus` (`|` between alleles) and `MMQ`;
- the population AF columns listed above, as INFO fields or VEP `CSQ` fields;
- a COSMIC count field (`COSMIC_SAMPLE_COUNT`, or any `COSMIC*SAMPLE_COUNT` column);
- ClinVar `CLNSIG` / `CLIN_SIG` and `ONC`.

The tumour column comes from `--tumor-sample`, else `##tumor_sample`, else the only sample.
Alternatively, `--table` takes a per-allele TSV with the same column names.

**Callable territory BED**: from `bin/tmb_callable_territory.sh` or `tmb-msi territory`.

**Cohort population table** (optional, `--pop-table`): tab-separated `chrom pos ref alt af`, matched
on the exact allele (normalise with `bcftools norm` first).

**MSI**: the MSIsensor summary file (`--msi-raw` with `--msi-tool`), or the `.msi.tsv` written by
`tmb-msi msi` / `bin/run_msi.sh` (`--msi-tsv`).

## Outputs

For `--out-prefix P`:

| file | content |
|---|---|
| `P.tmb.tsv` | one row: TMB, status, counted SNV/MNV/indel, callable Mb, rules used |
| `P.tmb_variants.tsv` | every allele: filter, depths, VAF, population AF, COSMIC count, artefact hint, origin hint, `TMB_Counted`, `TMB_Exclusion_Reason` |
| `P.tmb_funnel.tsv` | filter funnel (above) |
| `P.filtered.tsv` | clinical review view |
| `P.summary.tsv` | field/value summary (TMB, MSI, filter and origin-hint counts) |
| `P.msi.tsv` | sample, tool, total_sites, unstable_sites, score_pct, cutoff_pct, status |
| `P.json` | all of the above plus the settings used |

## Configuration

All settings are in `config/tmb_msi.conf.example`, using the variable names of the pipeline. The
CLI reads the file (`--config`), the shell scripts source it, and `--set KEY=VALUE` overrides single
values.

| key | default | meaning |
|---|---|---|
| `tmb_min_vaf` / `tmb_min_dp` / `tmb_min_alt` | 0.05 / 100 / 5 | read support; `tmb_min_dp` also defines the territory |
| `tmb_max_pop_af` | 0.001 | maximum population AF |
| `tmb_germline_vaf_low` / `_high` / `_hom` | 0.35 / 0.65 / 0.85 | germline-like VAF bands for variants present in a population database |
| `tmb_count_synonymous` | 1 | count synonymous variants |
| `tmb_cosmic_exclude` | 0 | exclude COSMIC sample count ≥ N (0 = off) |
| `tmb_high_cutoff` | 10 | TMB-High cut-off (mut/Mb) |
| `min_alt_mmq` | 50 | low-mappability hint |
| `clustered_min_vaf`, `concordant_max_vaf`, `concordant_delta` | 0.10, 0.30, 0.03 | cluster hints |
| `artefact_filters`, `hotspot_rescue`, `exclude_genes`, `report_min_vaf`, `report_min_alt` | see file | clinical view |
| `msi_baseline` / `msi_models` / `msi_bed` | – | MSIsensor-pro baseline, or MSIsensor2 models and region BED |
| `msi_cutoff` | empty (10 / 20) | MSI-H cut-off (%) |
| `msi_min_sites` | 50 | minimum evaluable sites |
| `tmb_base_bed`, `cov_mapq`, `cov_flag` | – / 20 / 1796 | territory construction |

## Testing

```bash
pip install -e ".[test]"
pytest -v            # 61 tests
```

The fixtures (`tests/data/`, written by `make_fixtures.py`) are synthetic. Each variant is designed
to exercise one rule, and the same calls are provided as a VEP-annotated VCF (plain and gzip) and an
ANNOVAR-annotated VCF. The tests check:

- every exclusion reason and the funnel;
- the synonymous and COSMIC switches, depth thresholds and germline VAF bands;
- the cohort population table and the indel territory-edge rule;
- allele-specific filters and the artefact hints;
- MSI classification for both tools, including the minimum-sites rule;
- configuration parsing, the clinical view, territory construction and batch summaries;
- `bin/run_msi.sh`, run with stand-in MSIsensor tools.

CI runs `shellcheck`, pytest and the bundled example.

## Limitations

- Research use only; not a validated clinical device.
- The rules were developed on tumour-only panel data. They have not been validated against
  reference material of known TMB or against an orthogonal MSI assay. Cut-offs must be calibrated
  per panel.
- Without a matched normal, private germline variants that are absent from population databases are
  still counted. Values near the cut-off should be interpreted with caution.
- Small territories make TMB imprecise (Poisson error; a note is added below 0.5 Mb).
- Detection of inverted-repeat insertion artefacts is not included in this release. Such hints are
  honoured only if they are supplied upstream.
- The `msisensor2 msi -e` region option used by `bin/run_msi.sh` is not listed in the MSIsensor2
  README. Check `msisensor2 msi -h` and leave `msi_bed` empty if your build does not support it.
- The example and test data are synthetic.

## References

1. Chalmers ZR, Connelly CF, Fabrizio D, et al. Analysis of 100,000 human cancer genomes reveals the landscape of tumor mutational burden. *Genome Med.* 2017;9:34. doi:[10.1186/s13073-017-0424-2](https://doi.org/10.1186/s13073-017-0424-2)
2. Marabelle A, Fakih M, Lopez J, et al. Association of tumour mutational burden with outcomes in patients with advanced solid tumours treated with pembrolizumab: prospective biomarker analysis of the multicohort, open-label, phase 2 KEYNOTE-158 study. *Lancet Oncol.* 2020;21:1353-1365. doi:[10.1016/S1470-2045(20)30445-9](https://doi.org/10.1016/S1470-2045(20)30445-9)
3. Merino DM, McShane LM, Fabrizio D, et al. Establishing guidelines to harmonize tumor mutational burden (TMB): in silico assessment of variation in TMB quantification across diagnostic platforms. *J Immunother Cancer.* 2020;8:e000147. doi:[10.1136/jitc-2019-000147](https://doi.org/10.1136/jitc-2019-000147)
4. Benjamin D, Sato T, Cibulskis K, et al. Calling somatic SNVs and indels with Mutect2. *bioRxiv.* 2019. doi:[10.1101/861054](https://doi.org/10.1101/861054)
5. Pedersen BS, Quinlan AR. Mosdepth: quick coverage calculation for genomes and exomes. *Bioinformatics.* 2018;34:867-868. doi:[10.1093/bioinformatics/btx699](https://doi.org/10.1093/bioinformatics/btx699)
6. Jia P, Yang X, Guo L, et al. MSIsensor-pro: fast, accurate, and matched-normal-sample-free detection of microsatellite instability. *Genomics Proteomics Bioinformatics.* 2020;18:65-71. doi:[10.1016/j.gpb.2020.02.001](https://doi.org/10.1016/j.gpb.2020.02.001)
7. Niu B, Ye K, Zhang Q, et al. MSIsensor: microsatellite instability detection using paired tumor-normal sequence data. *Bioinformatics.* 2014;30:1015-1016. doi:[10.1093/bioinformatics/btt755](https://doi.org/10.1093/bioinformatics/btt755)
8. MSIsensor2, tumour-only MSI scoring. https://github.com/niu-lab/msisensor2
9. McLaren W, Gil L, Hunt SE, et al. The Ensembl Variant Effect Predictor. *Genome Biol.* 2016;17:122. doi:[10.1186/s13059-016-0974-4](https://doi.org/10.1186/s13059-016-0974-4)
10. Wang K, Li M, Hakonarson H. ANNOVAR: functional annotation of genetic variants from high-throughput sequencing data. *Nucleic Acids Res.* 2010;38:e164. doi:[10.1093/nar/gkq603](https://doi.org/10.1093/nar/gkq603)
11. gnomAD v4.1. https://gnomad.broadinstitute.org
12. Sun KY, Bai X, Chen S, et al. A deep catalogue of protein-coding variation in 983,578 individuals. *Nature.* 2024;631:583-592. doi:[10.1038/s41586-024-07556-0](https://doi.org/10.1038/s41586-024-07556-0)

## Citation and author

If you use this toolkit, please cite the tools that produced its inputs and this repository (see
[`CITATION.cff`](CITATION.cff)).

Author: Sourabh Kumar · bioinfosourabh@gmail.com · https://bioinfosourabh.netlify.app · ORCID https://orcid.org/0009-0009-5840-9830

License: MIT (see [`LICENSE`](LICENSE)).
