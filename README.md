# eggd_pyTMB (DNAnexus Platform App)

## What does this app do?
Calculates Tumour Mutational Burden (TMB) from an annotated VCF using [pyTMB](https://github.com/bioinfo-pf-curie/TMB).

TMB is defined over one transcript per gene: the MANE Select transcript, given by the controlled TMB BED (`bed`).

The app first checks that the BED, BAM, and GTF inputs use a consistent chromosome naming convention (all `chr`-prefixed or all without prefix), failing early if they disagree. It then:

1. merges the TMB BED into non-overlapping regions;
2. uses mosdepth to compute a sample-specific, coverage-based effective genome size over those regions (intersected with protein-coding GTF exons, subject to the `min_coverage` and `min_mapquality` thresholds);
3. restricts the VCF to the same regions (`bcftools view -R`, keeping records whose REF span overlaps a region);
4. splits the VEP CSQ annotation into INFO tags with `bcftools +split-vep -d`, one record per CSQ entry, keeping only entries for the TMB BED transcripts (column 4). Each variant is classified on its MANE Select transcript, and variants with no entry for a TMB BED transcript are dropped (the count is in the job log). `-s worst` is not used, so consequence terms keep VEP's case and match the annotation YAML exactly;
5. a variant that VEP also annotated on a neighbouring MANE Select gene (e.g. STAT3, within 5 kb of a STAT5A exon) gets a second record for that gene as upstream/downstream_gene_variant, which pyTMB's non-coding filter removes. It is not counted, but it is included in the filtering statistics, so these can be a few records higher than the number of variants. A variant coding in two TMB BED transcripts would be counted twice; this cannot happen with a TMB BED in which no two genes' exons overlap;
6. runs pyTMB using the supplied VAF, population allele frequency, depth and alt-depth filters, the caller config selected via `vcf_yaml` and the consequence lists in `annotation_yaml`, to produce a TMB score, its 95% confidence interval, and filtering statistics.

### Changes in v2.0.0
- `bed` is now the MANE Select TMB BED (with transcript IDs in column 4), used for the effective genome size, the variant restriction and transcript selection. Previously variants were not restricted to the BED and each was classified on its worst consequence across all annotated transcripts (`split-vep -s worst`), which also lowercased consequence terms so UTR variants were counted as coding.
- New required input `annotation_yaml`, replacing the `vep.yml` previously bundled in the app. The annotation YAML is now a separately controlled and signed-off reference file.
- Breaking changes to inputs and to the TMB definition, hence a major version.

If either the effective-genome-size computation or pyTMB itself exits with a non-zero status, the job fails. Given that both commands complete successfully, the app instead writes a fallback TMB report populated with `NA` values if the computed effective genome size is not a valid positive integer, or if pyTMB produces an empty report.

## What are the typical use cases for this app?
This app may be executed as a standalone app to calculate TMB for a tumour sample as part of a somatic variant calling workflow, where a VEP-annotated VCF and the corresponding BAM are already available.

## What are the inputs?
**Packages (DNAnexus assets)**

- `bedtools` (v2.30.0)
- `htslib` (v1.22)
- `mosdepth` (v0.3.3)
- `pyTMB` (v1.6.0)

**Inputs (required)**:

- `vcf`: VEP-annotated VCF file (`.vcf`, `.vcf.gz`, `.bcf`, `.bcf.gz`). Its CSQ must include the `Feature` (transcript) and `Consequence` subfields, and must annotate the TMB BED's transcripts using the same versioned RefSeq accessions.
- `bam`: BAM file used to compute the sample-specific, coverage-based effective genome size.
- `bam_bai`: BAM index file (`.bam.bai` / `.bai`) required by `mosdepth` for coverage computation.
- `bed`: Controlled TMB BED: coding exons ±5 bp of one MANE Select transcript per gene, with columns chrom, start, end, transcript (e.g. NM_000546.6; 0-based, no header). Extra columns are ignored, but column 4 must be a versioned transcript ID, so the symbols BED layout (gene in column 4) is rejected. This is a separately controlled and signed-off reference file; use the version specified in the assay configuration.
- `annotation_yaml`: pyTMB annotation (dbConfig) YAML with the VEP consequence lists used by the coding, non-coding, synonymous and splicing filters, and the population-frequency fields. Use the controlled copy matching the VEP configuration of the input VCF.
- `gtf`: Genome annotation GTF file (`.gtf` / `.gtf.gz`).
- `vcf_yaml` (`string`): VCF YAML configuration, selecting the variant-config file used by pyTMB. Options are: `tso500` or `tnhaplotyper2`. Default: `tnhaplotyper2`.

**Other inputs (optional)**:

`vaf` (`float`): Minimum variant allele frequency. Variants with VAF below this threshold are excluded. Default: `0.05`.

`maf` (`float`): Maximum population allele frequency. Variants with population MAF above this threshold are excluded as germline. Default: `0.0001`.

`min_depth` (`int`): Minimum total read depth. Variants with total depth below this threshold are excluded. Default: `50`.

`min_alt_depth` (`int`): Minimum alt allele depth. Variants with fewer than this many alt reads are excluded. Default: `2`.

`min_coverage` (`int`): Minimum coverage per region of the BED file, used when computing the effective genome size. Default: `50`.

`min_mapquality` (`int`): Minimum mapping quality threshold; reads below this value are ignored when computing the effective genome size. Default: `50`.

## What are the outputs?

This app outputs a single plain-text TMB report (`<SAMPLE>_TMB.txt`) produced by `pyTMB`, containing the TMB score, its 95% confidence interval, and filtering statistics. `<SAMPLE>` is derived from the input VCF filename (the portion before the first underscore).

If pyEffGenomeSize or pyTMB exits with a non-zero status, the job fails rather than producing a report. Given that both commands complete successfully, the report is instead populated with `NA` values for the score, confidence interval, and filtering statistics if the computed effective genome size is invalid, or if pyTMB's output is empty.

## How to run this app from command line?
**Example**:
```
dx run eggd_pyTMB \
  -ivcf="sample.vep_annotated.vcf.gz" \
  -ibam="sample.bam" \
  -ibam_bai="sample.bam.bai" \
  -ibed="tmb_mane_select_5bp.bed" \
  -iannotation_yaml="vep.yml" \
  -igtf="annotation.gtf" \
  -ivcf_yaml="tnhaplotyper2" \
  -ivaf=0.05 \
  -imaf=0.0001 \
  -imin_depth=50 \
  -imin_alt_depth=2 \
  -imin_coverage=50 \
  -imin_mapquality=50
```

The above will do the following:
- verify that the BED, BAM, and GTF files use a consistent chromosome naming convention
- compute a coverage-based effective genome size from `sample.bam` over the regions in `tmb_mane_select_5bp.bed`, using the `min_coverage` and `min_mapquality` thresholds
- restrict the annotated VCF to the same regions and classify each variant on its MANE Select transcript
- filter (using the `tnhaplotyper2` variant config and the consequence lists in `vep.yml`) to non-synonymous, non-splice coding variants with VAF ≥ 0.05, population AF < 0.0001, total depth ≥ 50 and alt depth ≥ 2
- calculate the TMB score and 95% CI over the resulting variant set

This is the source code for an app that runs on the DNAnexus Platform.
For more information about how to run or modify it, see https://documentation.dnanexus.com/.
