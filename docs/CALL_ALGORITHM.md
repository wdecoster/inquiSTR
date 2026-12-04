# inquiSTR call — Algorithm

This document describes how `inquiSTR call` genotypes tandem repeat (STR/TR) loci from a BAM or CRAM file.

## Overview

For each target locus, inquiSTR measures the net insertion/deletion length across the locus by inspecting CIGAR strings of overlapping reads, then computes a per-haplotype median to produce the final genotype call.

## Step 1: Target batching

STR target intervals (from `--region`, `--region-file`, or `--preset`) are grouped into *batches*. Targets on the same chromosome within `--batch-size` kilobases of each other are placed in the same batch. Batching reduces the number of indexed BAM fetches and is the primary lever for I/O performance tuning.

Each batch is padded by 10 bp on both ends to ensure reads that overlap locus boundaries are captured.

## Step 2: Read filtering

For each batch, all reads overlapping the batch region are retrieved from the BAM/CRAM file. Reads with MAPQ ≤ 10 are discarded immediately, and so are secondary alignments (alternative placements of a read counted elsewhere). A split read whose primary alignment has MAPQ ≤ 10 is dropped with all its pieces (see below).

A read split over several alignments (primary and supplementary) is counted once per locus. At a long expansion, one alignment often ends in a soft clip that holds the expansion while another aligns a short piece of the repeat as if it were reference length; counted separately, those pieces would form a spurious near-reference allele. A read counts at a locus only if its primary alignment overlaps it, so a supplementary piece of a read aligned elsewhere is not counted as a read of its own. When several alignments of one read overlap a locus, the one with the largest length change is kept (a spanning one on a tie), and it takes over a haplotype tag from the others if it has none. Split reads are recognised from the alignment positions in their `SA` tags, not their names, which inquiSTR does not decode from CRAM files.

## Step 3: CIGAR-based length measurement

For each read–locus pair, inquiSTR walks the CIGAR string and sums the lengths of INDEL/soft-clip events that:

1. fall within the locus interval (± 10 bp padding, unless `--noextend` is set), and
2. are at least `--minlen` long (inclusive; default 2 bp). Use `--minlen 1` to also count 1 bp indels: this recovers 1 bp alleles on PacBio HiFi, but adds noise and lowers exact-match accuracy on ONT.

The signed sum is the *call value* for that read at that locus:

- Insertions (`I`) and soft-clips (`S`) add to the value (expansions relative to reference).
- Deletions (`D`) subtract from the value (contractions relative to reference).

Calls are labelled as **spanning** (no soft-clip contribution) or **clipped** (soft-clip contributed). Spanning calls are preferred because they represent reads that fully cross the locus; clipped calls are used as a fallback.

ONT accidental 2D reads are identified via the `SA` supplementary-alignment tag and their soft-clip signal is excluded to avoid double-counting.

## Step 4: Haplotype assignment

### Phased mode (default)

Reads are separated by the `HP` auxiliary tag (`HP=1` → haplotype 1, `HP=2` → haplotype 2). Reads without an `HP` tag are set aside as unphased.

On the first batch, inquiSTR scans up to 10 000 reads to confirm that HP tags are present; if none are found it warns that the data appear unphased and recommends `--unphased`.

If both `HP=1` and `HP=2` have at least `--support` reads, each haplotype is genotyped independently from its tagged reads. If either has fewer (which includes only one phase having reads), or none of the reads at the locus is tagged (e.g. in runs of homozygosity or gaps between phase blocks, where the phaser has no heterozygous variants to work with), all reads are pooled and split by rank order as in unphased mode.

`HP` values are only comparable within one phase set (the `PS` tag): `HP=1` in one phase block need not be the same haplotype as `HP=1` in the next. When the HP-tagged reads at a locus carry more than one `PS` value, which happens near phase block boundaries, the tags are ignored and all reads are pooled and split by rank order as above. Reads without a `PS` tag do not trigger this, so data phased without phase sets are handled as before.

### Unphased mode (`--unphased`)

All reads are sorted by call value and split at the midpoint into a lower half (H1) and an upper half (H2). With `--imbalance <FRACTION>`, the split point is adjusted so that the top `FRACTION` of reads (by call length) are assigned to H2 and the remainder to H1. For example, `--imbalance 0.2` puts the longest 20% of calls into H2 and the shortest 80% into H1. This is useful for target capture data where allele coverage may be unequal.

## Step 5: Summary statistic per haplotype

The genotype value for each haplotype is the **median** call value across its assigned reads, computed as follows:

1. If the number of reads is below `--support` (default 3), return `NaN`.
2. If enough spanning reads are available (≥ `--support`), use only spanning reads.
3. If `--require-spanning` is set and spanning reads are insufficient, return `NaN`.
4. Otherwise, supplement spanning reads with the largest soft-clip calls until `--support` is reached.
5. Return the median of the selected values.

The output values are in base pairs relative to the reference. A value of `0` means no net length change; positive values are expansions; negative values are contractions; `NaN` means the locus could not be called (insufficient support). With `--haploid`, loci on the listed chromosomes pool all reads into one allele (`H1`) and write `HAPLOID` for `H2`.

## Step 6: Output

Results are sorted by chromosomal position and written to stdout. See [Output File Formats](OUTPUT_FORMATS.md) for the column specification.

With `--vcf`, the TSV intermediate is converted to a VCF file instead (see [docs/FILE_TYPE_METADATA.md](FILE_TYPE_METADATA.md) for metadata details). Its FORMAT fields are `GT`, `RB` (length relative to reference per allele), `FRB` (full allele length), `SUPPORT` (reads assigned to each haplotype) and `DP` (reads counted at the locus: MAPQ above 10, secondary alignments excluded, a split read once). An uncallable allele is written as `.` (a no-call is `./.`); loci with too few reads overall have `SUPPORT=0,0` but still report their `DP`.
