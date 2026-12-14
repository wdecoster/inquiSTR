# Output File Formats

inquiSTR produces tab-separated text files. The two primary formats are the **individual call file** (one sample, produced by `inquiSTR call`) and the **combined call file** (multiple samples, produced by `inquiSTR combine` or `inquiSTR batch`).

## Individual call file (`.inq`)

Each file starts with metadata comment lines, followed by a column header and the data rows.

### Metadata header

```
# file_type=individual_call
# version=<inquiSTR version>
# command=call
# sample=<sample name>
# minlen=<minimum STR length threshold>
# support=<minimum read support threshold>
# unphased=<true|false>
# haploid=<comma-separated chromosome names, or None>
# catalog=<preset name or catalog file name>
# catalog_sha256=<SHA-256 of the decompressed catalog>
# genome_sha256=<SHA-256 of the chromosome length map>
```

The last three identify *what* was genotyped, by content rather than by name. `catalog_sha256`
is taken over the decompressed catalog, so a recompressed copy of the same file still matches
and the value can be checked by hand with `zcat catalog.bed.gz | sha256sum`. `genome_sha256` is
taken over the sorted chromosome length map from the BAM header, which distinguishes reference
builds without needing the FASTA. Files produced before inquiSTR recorded provenance carry none
of the three.

### Columns

```
chromosome  begin  end  info  <sample>_H1  <sample>_H2
```

| Column | Description |
|--------|-------------|
| `chromosome` | Chromosome name |
| `begin` | 0-based start coordinate (from the input BED file) |
| `end` | 0-based end coordinate (from the input BED file) |
| `info` | Fourth column of the input BED file, or `.` if absent |
| `<sample>_H1` | STR length change relative to reference for haplotype 1 (bp) |
| `<sample>_H2` | STR length change relative to reference for haplotype 2 (bp) |

The allele length values (`H1`, `H2`) are the median length difference from the reference genome in base pairs, computed from all supporting reads assigned to that haplotype. Positive values indicate expansion, negative values indicate contraction. A value of `NaN` means insufficient reads met the support threshold. For loci on a chromosome given to `--haploid`, `H1` carries the single allele (or `NaN` when it could not be called) and `H2` is always `HAPLOID`: that haplotype does not exist, which is different from a haplotype that could not be called. Downstream commands treat `HAPLOID` as an allele that does not exist:

- `filter --call-rate` and `outlier --min-call-rate` leave it out of the call rate, and `outlier --report-dropout` does not report it as a dropout.
- `pca` leaves out every locus where any sample is `HAPLOID`: in a mixed-sex cohort, sex-chromosome loci separate samples by sex rather than by ancestry or batch.
- `assoc` uses `H1` alone for that sample.
- `query` prints it as `HAPLOID`; `plot` and `histogram` leave it out.
- `convert` writes it for haploid genotypes (a single `GT` allele) in TRGT and LongTR VCFs.
- `relate` needs two alleles per sample, so it skips the sample at haploid loci.

## Combined call file

The combined file merges results from multiple individual call files.

### Metadata header

```
# file_type=combined_call
# version=<inquiSTR version>
# command=combine
# catalog=<preset name or catalog file name>
# catalog_sha256=<SHA-256 of the decompressed catalog>
# genome_sha256=<SHA-256 of the chromosome length map>
```

`combine` refuses to merge inputs whose `catalog_sha256` or `genome_sha256` disagree — doing so
would align rows that do not describe the same loci — and carries the agreed values forward.
Inputs lacking the fields are warned about rather than rejected.

### Columns

```
chromosome  begin  end  info  <sample1>_H1  <sample1>_H2  <sample2>_H1  <sample2>_H2  ...
```

The first four columns are the same as in the individual call file. Each subsequent pair of columns (`_H1`, `_H2`) contains the allele lengths for one sample. Column order matches the order in which samples were provided to `inquiSTR combine`. `HAPLOID` values are carried over unchanged, so a combined file can mix male samples called with `--haploid chrX,chrY` (`H2` is `HAPLOID` on those chromosomes) with female samples called without it.

## VCF output (`call --vcf`)

`inquiSTR call --vcf` writes a single-sample VCF to stdout instead of the TSV. Each locus is one `<STR>` record with `INFO` fields `END`, `SVTYPE=STR` and `SVLEN` (the largest length change), and these `FORMAT` fields:

| Field | Description |
|-------|-------------|
| `GT` | Genotype: `1\|1` (both alleles equal), `1\|2` (alleles differ), `1/.` or `./1` (one allele called), `./.` (no call); `1` or `.` at loci on a `--haploid` chromosome |
| `RB` | Allele lengths relative to the reference (bp); the `H1` and `H2` values, rounded |
| `FRB` | Full allele lengths (bp): `RB` plus the reference interval length |
| `SUPPORT` | Reads assigned to each haplotype |
| `DP` | Reads counted at the locus: MAPQ above 10, secondary alignments excluded, a split read once |

`RB`, `FRB` and `SUPPORT` always have two values; at a haploid locus the second is `.` (or `0` for `SUPPORT`), for example `GT:RB:FRB:SUPPORT:DP` = `1:104,.:166,.:10,0:10`.

## Association results (`association`)

One row per tested variant, tab-separated, with a header line. For a binary outcome:

| Column | Description |
|--------|-------------|
| `VariantID` | `chromosome:begin-end` (STR) or the kmer |
| `OR` | Odds ratio per unit of the variant (per bp for STR lengths) |
| `OR_L95`, `OR_U95` | 95% interval of the odds ratio: Wald, or the profile penalised-likelihood interval for Firth fits (can be `inf` on an open side, `NaN` if a bound could not be found) |
| `OR_stdErr` | Standard error of log(OR) |
| `Pvalue` | Wald test, or the penalised likelihood-ratio test for Firth fits |
| `N`, `AvgSize` | Samples tested and their mean value |
| `<level>_N`, `<level>_AvgSize`, `<level>_MaxSize` | The same per outcome group, in `--binary-order` |
| `Pvalue_bonf` | Bonferroni-corrected p-value over all tested variants |
| `Firth` | `yes` if logistic regression did not converge (separation) and the variant was refitted with Firth's penalised regression |

For a continuous outcome: `VariantID`, `Beta`, `Beta_L95`, `Beta_U95`, `Beta_stdErr`, `Pvalue`, `N`, `AvgSize`, `MinSize`, `MaxSize`, `Pvalue_bonf` (linear regression, t test).

## Recurrent loci (`recurrent`)

One row per locus and group in which at least `--min-carriers` group members carry an outlier
allele, sorted by `enrichment_p`. The metadata header records the inputs, the cohort size and
the scan's carrier cap.

| Column | Description |
|--------|-------------|
| `chromosome`, `begin`, `end`, `motif` | The locus |
| `group`, `group_size` | The group and its number of samples in the groups file |
| `carriers_group`, `carriers_total` | Carriers in the group, and at the locus in all groups |
| `carriers_other` | Carriers in other groups as `group:n;...`, or `.` |
| `enrichment_p` | One-sided hypergeometric tail: probability of at least this many group carriers among the locus's carriers. For ranking candidates, not a corrected test |
| `median_length`, `median_score` | Median allele length (absolute bp, as in the outlier calls) and score (repeat units) of the group's carriers |
| `capped` | `true` when the scan reported as many alleles as `--max-exceedance` allows, so further carriers may exist |
| `samples` | The group's carriers |
