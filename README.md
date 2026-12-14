# inquiSTR

[![CI](https://github.com/wdecoster/inquiSTR/actions/workflows/test.yml/badge.svg)](https://github.com/wdecoster/inquiSTR/actions/workflows/test.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

A toolkit for lightning-fast Tandem Repeat (TR) length genotyping and downstream analysis from long-read sequencing data. inquiSTR (/ɪnˈkwɪzɪtər/, pronounced like "inquisitor") works with Oxford Nanopore Technologies and PacBio BAM/CRAM files and supports both phased and unphased data. While being fast, it does not compromise on accuracy and shows high concordance with truth callsets and other STR genotypers (see also our publication). Additional subcommands are provided for combining results across samples for cohort studies with statistical association testing, outlier detection, relatedness assssment and visualization. inquiSTR provides seamless access to remote files via HTTP/HTTPS/FTP/S3 URLs and efficiently leverages multi-core systems through parallelized code.

InquiSTR call performs length genotyping without sequence-level resolution, and is as such suitable as a fast first-pass large-scale genotyper, for selection of repeats of interest, with follow-up analysis also possible with other genotypers.

## Quick Start

```bash
# 1. Genotype a single sample using the adotto catalog
inquiSTR call sample.bam --preset adotto --output sample.inq

# 2. Combine results for cohort analysis
inquiSTR combine *.inq --output combined.tsv
```

For detailed options, presets and additional commands, see the full documentation below.

## Table of Contents

- [Quick Start](#quick-start)
- [Installation](#-installation)
- [Usage](#usage)
  - [inquiSTR call - STR Genotyping](#inquistr-call---str-genotyping)
  - [inquiSTR combine - Multi-sample Analysis](#inquistr-combine---multi-sample-analysis)
  - [inquiSTR batch - Batch Sample Processing](#inquistr-batch---batch-sample-processing)
  - [inquiSTR convert - VCF to inquiSTR Format](#inquistr-convert---vcf-to-inquistr-format)
  - [inquiSTR filter - Filter STR Data](#inquistr-filter---filter-str-data)
  - [inquiSTR query - Genotype Lookup](#inquistr-query---genotype-lookup)
  - [inquiSTR varindex - Locus Variability Index](#inquistr-varindex---locus-variability-index)
  - [inquiSTR outlier - Outlier Detection](#inquistr-outlier---outlier-detection)
  - [inquiSTR prioritize - Rank Candidates per Sample](#inquistr-prioritize---rank-candidates-per-sample)
  - [inquiSTR recurrent - Loci Shared by a Group](#inquistr-recurrent---loci-shared-by-a-group)
  - [inquiSTR annotate - External Population Annotation](#inquistr-annotate---external-population-annotation)
  - [inquiSTR histogram - Data Visualization](#inquistr-histogram---data-visualization)
  - [inquiSTR plot - Group Comparison Plots](#inquistr-plot---group-comparison-plots)
  - [inquiSTR unmapped - Kmer Frequency Analysis](#inquistr-unmapped---kmer-frequency-analysis)
  - [inquiSTR benchmark - Validate STR Calls](#inquistr-benchmark---validate-str-calls)
  - [inquiSTR pca - Principal Component Analysis](#inquistr-pca---principal-component-analysis)
  - [inquiSTR association - Statistical Association Testing](#inquistr-association---statistical-association-testing)
  - [inquiSTR optimize-call - Parameter Optimization](#inquistr-optimize-call---parameter-optimization)
  - [Experimental: inquiSTR relate - Compute Sample Relatedness](#experimental-inquistr-relate---compute-sample-relatedness)
- [Output File Formats](docs/OUTPUT_FORMATS.md)
- [Call Algorithm](docs/CALL_ALGORITHM.md)
- [Contributing](#-contributing)

## 📦 Installation

### Pre-built Binaries (Recommended)

Pre-built binaries for Linux and macOS can be downloaded from the [releases page](https://github.com/wdecoster/inquiSTR/releases). Make sure the binary is in your $PATH or use the full path to execute.

```bash
# Linux (musl - static binary)  
curl -L https://github.com/wdecoster/inquiSTR/releases/latest/download/inquiSTR-linux-musl -o inquiSTR
chmod +x inquiSTR

# Linux (glibc)
curl -L https://github.com/wdecoster/inquiSTR/releases/latest/download/inquiSTR-linux -o inquiSTR
chmod +x inquiSTR

# macOS
curl -L https://github.com/wdecoster/inquiSTR/releases/latest/download/inquiSTR-macos -o inquiSTR
chmod +x inquiSTR
```

### From Source

Building from source requires a C/C++ toolchain and common compression/network libraries used by HTSlib. Installation instructions are provided for Ubuntu/Debian, these provide standard headers for clang/bindgen (fixes errors like "stddef.h not found") and libraries used by BAM/CRAM support. The binary will be in target/release/inquiSTR after building.

```bash
sudo apt-get update
sudo apt-get install -y build-essential pkg-config clang libclang-dev \
  zlib1g-dev libbz2-dev liblzma-dev libcurl4-openssl-dev \
  libdeflate-dev libzstd-dev libssl-dev
git clone https://github.com/wdecoster/inquiSTR.git
cd inquiSTR  
cargo build --release
```

To build a binary that does not depend on your system glibc (useful for older servers or containers), you can build with MUSL. The binary will be in target/x86_64-unknown-linux-musl/release/inquiSTR after building.

```bash
rustup target add x86_64-unknown-linux-musl
sudo apt-get install -y musl-tools
OPENSSL_STATIC=1 LIBZ_SYS_STATIC=1 BZIP2_STATIC=1 ZSTD_STATIC=1 LZMA_API_STATIC=1 CURL_STATIC=1 \
  cargo build --release --target x86_64-unknown-linux-musl
```

## Usage

The inquiSTR tool has several subcommands, as detailed below. All commands write to stdout.

```text
Usage: inquiSTR <COMMAND>

Commands:
  call         Call lengths
  combine      Combine STR calls or kmer frequencies from multiple samples to a TSV
  batch        Process multiple samples in batch and combine results
  convert      Convert VCF files to inquiSTR format
  filter       Filter inquiSTR output by various criteria
  outlier      Find outliers from combined STR or kmer data
  query        Lookup genotypes and display
  histogram    Generate histograms for specific repeats
  plot         Show a histogram with multiple groups for a specific repeat
  pca          Perform Principal Component Analysis on combined STR data
  relate       Compute relatedness between samples
  association  Perform statistical association testing for STRs
  optimize-call Optimize batch_size and thread count for your system and dataset
  unmapped     Count kmer frequencies in unmapped reads
  benchmark    Benchmark inquiSTR calls against truth VCF, BED, or another inquiSTR call file
  help         Print this message or the help of the given subcommand(s)

Options:
  -h, --help     Print help
  -V, --version  Print version
```

### `inquiSTR call` - STR Genotyping

Variants are genotyped with `inquiSTR call`, which will determine the length of each haplotype of each STR locus.

```text
Usage: inquiSTR call [OPTIONS] <BAM>

Arguments:
  <BAM>  bam file to call STRs in

Options:
  -r, --region <REGION>            region string to genotype expansion in
  -R, --region-file <REGION_FILE>  Bed file with region(s) to genotype expansion(s) in
      --preset <PRESET>            Use a predefined TR catalog: pathogenic, adotto, trexplorer, or codis
  -m, --minlen <MINLEN>            minimal length of insertion/deletion operation, inclusive [default: 2]
  -s, --support <SUPPORT>          minimal number of supporting reads (phased: tagged reads per haplotype) [default: 3]
  -t, --threads <THREADS>          Number of parallel threads to use [default: 1]
  -u, --unphased                   If reads have to be considered unphased
      --require-spanning           Only report genotypes supported by spanning reads; loci covered only by soft-clipped reads are reported as missing
      --noextend                   Disable the 10bp padding added around each target interval; use when targets are already padded
      --sample-name <SAMPLE_NAME>  sample name to use in output
      --reference <REFERENCE>      reference fasta for cram decoding
      --max-locus <MAX_LOCUS>      maximum locus size to consider (intervals larger than this will be filtered out)
      --batch-size <BATCH_SIZE>    Batch size in KB for grouping nearby STR targets [default: 50]
      --vcf                        Output VCF format to stdout instead of TSV
      --imbalance <IMBALANCE>      Fraction of reads to be assigned to the longer allele for --unphased genotyping (e.g. 0.2), between 0 and 1 exclusive, for example for target capture data with imbalanced allele coverage
      --haploid <HAPLOID>          Comma-separated list of haploid chromosomes (e.g. chrX,chrY for a male sample); loci on these chromosomes are genotyped as single-allele, with H2 written as HAPLOID
  -h, --help                       Print help
```

When using CRAM files, provide the matching reference with `--reference genome.fa` and preferably have a FASTA index (`genome.fa.fai`) in the same directory. inquiSTR can more efficiently read contig names and lengths from the `genome.fa.fai` rather than opening the CRAM early. A fai index can be created with `samtools faidx genome.fa`

**Performance Note:**

If you are not sure what `--threads` and `--batch-size` values are optimal for your system you can use [`inquiSTR optimize-call`](#inquistr-optimize-call---parameter-optimization) to empirically determine the best configuration through automated benchmarking. inquiSTR typically scales well up to **4-6 threads** for single-sample processing. Beyond this, performance plateaus due to I/O bottlenecks (BAM reading and decompression). Using more than 6 threads per sample will most often not significantly improve speed.

**Examples:**

```bash
# Single region genotyping
inquiSTR call sample.bam -r chr1:1000-1100

# Multiple regions from BED file
inquiSTR call sample.bam -R regions.bed

# Use the predefined adotto TR catalog (automatically downloads and caches, see below)
inquiSTR call sample.bam --preset adotto
```

#### Imbalanced allele support

When using `--unphased`, inquiSTR splits sorted read calls in half to assign them to two pseudo-haplotypes. In target capture data, one allele may have substantially more coverage than the other. Use `--imbalance` to specify the fraction of reads to assign to the longer allele. For example, `--imbalance 0.2` assigns the top 20% longest calls to one haplotype and takes the median, and the bottom 80% to the other. The value must be between 0 and 1 (exclusive).

#### Haploid chromosomes

For male samples, sex chromosomes (chrX, chrY) are haploid and should not be split into two haplotypes. Use `--haploid chrX,chrY` to treat loci on these chromosomes as single-allele: all reads are pooled regardless of HP tags, a single median is computed for H1, and H2 is reported as `HAPLOID` (the haplotype does not exist, unlike `NaN`, which is a failed call). This avoids artificial splitting of a single haplotype into two alleles. With `--vcf`, these loci get a haploid genotype (`GT` `1`, or `.` for a no-call). Downstream commands treat `HAPLOID` as an allele that does not exist rather than a failed call (see [docs/OUTPUT_FORMATS.md](docs/OUTPUT_FORMATS.md)); for example, `filter --call-rate` does not count it as missing. For female samples, do not use `--haploid` since both X chromosomes are diploid. `batch --haploid` applies to every sample in the manifest, so for a mixed-sex cohort run males and females as separate batches and merge them with `inquiSTR combine`. The PAR (pseudoautosomal region) is not treated specially.

The default output is a tab-separated file with one row per locus. See [Output File Formats](docs/OUTPUT_FORMATS.md) for a full description of the columns and metadata header. For a description of the genotyping algorithm, see [Call Algorithm](docs/CALL_ALGORITHM.md).

#### Predefined TR Catalogs

The `--preset` option provides quick access to well-known TR catalogs without manually downloading BED files. All preset catalogs are currently for the **GRCh38/hg38** reference genome. Catalogs are automatically downloaded on first use and cached locally for 7 days in `~/.cache/inquistr/`. If a download fails but a cached version exists (even if expired), inquiSTR will use the cached version with a warning. Adding new preset catalogs is straightforward - please open an issue here on GitHub or see the [developer documentation](src/repeats.rs) for details on extending the `TRPreset` enum.

Available presets:

- **pathogenic**: STRchive pathogenic disease-associated STRs - curated database of STRs linked to human diseases (**75 loci**). See also [Hiatt et al., 2025](https://genomemedicine.biomedcentral.com/articles/10.1186/s13073-025-01454-4). Note that inquiSTR does not investigate motif composition of expansions, a feature that is relevant for some of these loci, and pathogenic lengths may require follow up by a sequence-level genotyper such as [STRdust](https://github.com/wdecoster/STRdust) or [TRGT](https://github.com/PacificBiosciences/trgt).
- **adotto**: Adotto TR regions catalog v1.2.1 - comprehensive TR regions from the Adotto project and benchmark (**1,784,804 loci**). See also [English et al., 2025](https://www.nature.com/articles/s41587-024-02225-z).
- **trexplorer**: Broad Institute TR Explorer catalog - genome-wide TR catalog covering 1-1000bp motifs (**4,863,041 loci**). See also [Weisburd et al., 2025](https://www.biorxiv.org/content/10.1101/2024.10.04.615514v2).
- **codis**: CODIS forensic STR markers from the USAT catalog - standard forensic STR markers used for human identification (**20 loci**). See also [Wang et al., 2024](https://link.springer.com/article/10.1186/s12859-022-05021-1).

#### Using presets without internet access

Compute nodes on HPC clusters often have no outbound network. Presets still work there, in one of two ways:

1. **Skip the preset** and pass the regions directly with `--region-file targets.bed`. This is the simplest option for most users - the BED file can be a preset catalog you downloaded earlier, or your own list of loci.
2. **Prime the cache** from a machine that does have access, such as a login node. Download the catalog and save it in `~/.cache/inquistr/` (on macOS, `~/Library/Caches/inquistr/`) under the filename listed below; `--preset` then finds it locally. Note that the filename to save under is not always the last part of the URL, so use `-o` as in the example rather than saving the link directly. If a download does fail, the error message prints the exact path inquiSTR looked in.

```bash
# On a machine with internet access:
mkdir -p ~/.cache/inquistr
curl -L -o ~/.cache/inquistr/STRchive-disease-loci.hg38.TRGT.bed \
  https://raw.githubusercontent.com/dashnowlab/STRchive/refs/heads/main/data/catalogs/STRchive-disease-loci.hg38.longTR.bed
```

| Preset | Filename in `~/.cache/inquistr/` (link = download URL) |
| --- | --- |
| `pathogenic` | [`STRchive-disease-loci.hg38.TRGT.bed`](https://raw.githubusercontent.com/dashnowlab/STRchive/refs/heads/main/data/catalogs/STRchive-disease-loci.hg38.longTR.bed) |
| `adotto` | [`adotto_TRregions_v1.2.1.bed.gz`](https://zenodo.org/records/13987414/files/adotto_TRregions_v1.2.1.bed.gz) |
| `trexplorer` | [`repeat_catalog_v1.hg38.1_to_1000bp_motifs.bed.gz`](https://github.com/broadinstitute/tandem-repeat-catalog/releases/download/v1.0/repeat_catalog_v1.hg38.1_to_1000bp_motifs.bed.gz) |
| `codis` | [`USAT-CODIS-STRRegionsV5.bed`](https://raw.githubusercontent.com/XuewenWangUGA/USAT/refs/heads/main/settings/STRRegionsV5xwlinuxBest.bed) |

A cached catalog older than 7 days triggers a refresh attempt on the next run. Without network access that attempt gives up within about 15 seconds when the connection is refused, or after at most three minutes if the network silently drops traffic, and inquiSTR then continues with the cached copy after printing a warning. To avoid that delay, keep the copied file's timestamp current: `cp -p`, `scp -p` and `rsync -a` all preserve the original mtime, so a freshly copied catalog can arrive already stale - `touch` it afterwards.

### `inquiSTR combine` - Multi-sample Analysis

> **Provenance checking.** `inquiSTR call` records the catalog and reference genome it used as
> SHA-256 content digests, and `combine` refuses to merge files whose digests disagree — merging
> them would line up rows that do not describe the same loci. Files produced before inquiSTR
> recorded provenance carry no digests and are warned about rather than rejected. The digests
> are memoised on disk, so computing them costs microseconds after the first run for a given
> catalog. See [docs/OUTPUT_FORMATS.md](docs/OUTPUT_FORMATS.md) for the header fields.

Combine data from multiple samples with `inquiSTR combine`. This command supports either STR call files (from [`inquiSTR call`](#inquistr-call---str-genotyping)) or kmer frequency files (from [`inquiSTR unmapped`](#inquistr-unmapped---kmer-frequency-analysis)), automatically detecting the input format. You can also add new samples to an existing combined file by providing both the combined file and new individual files. This enables efficient cohort expansion without reprocessing all samples. While the input files are validated, the goal is to use inquiSTR combine with files generated for the same loci or motifs.

```text
Usage: inquiSTR combine [OPTIONS] <CALLS>...

Arguments:
  <CALLS>...  files from inquiSTR call or inquiSTR unmapped

Options:
  -t, --threads <THREADS>  Number of threads to use for parallel processing [default: 1]
  -h, --help               Print help
```

**Examples:**

```bash
# Combine STR calls from multiple samples
inquiSTR combine sample1.inq sample2.inq sample3.inq > str_combined.tsv

# Add new samples to an existing combined file (incremental cohort building)
inquiSTR combine str_combined.tsv sample4.inq sample5.inq > expanded_cohort.tsv

# Merge multiple combined files together
inquiSTR combine cohort1_combined.tsv cohort2_combined.tsv > merged_cohorts.tsv
```

### `inquiSTR batch` - Batch Sample Processing

Process multiple samples in batch and automatically combine the results, eliminating the need to manually run [`inquiSTR call`](#inquistr-call---str-genotyping) (or [`inquiSTR unmapped`](#inquistr-unmapped---kmer-frequency-analysis)) followed by [`inquiSTR combine`](#inquistr-combine---multi-sample-analysis). STR genotyping mode is the default, using the same options as [`inquiSTR call`](#inquistr-call---str-genotyping). InquiSTR unmapped mode can be activated with the `--unmapped` flag, using the same options as [`inquiSTR unmapped`](#inquistr-unmapped---kmer-frequency-analysis). Temporary individual sample files are stored in the directory specified with `--tmpdir`, specified by the `$TMPDIR` environmental variable, or the current directory and are cleaned up unless `--save-individual` is specified.

```text
Usage: inquiSTR batch [OPTIONS] --output <OUTPUT> <MANIFEST>

Arguments:
  <MANIFEST>  TSV manifest file with bam_path (required) and sample_name (optional) columns

Common Options (both modes):
  -o, --output <OUTPUT>                  Output file for combined results
  -t, --threads <THREADS>                Number of parallel threads to use (per sample) [default: 1]
      --reference <REFERENCE>            Reference fasta for CRAM decoding (applies to all samples)
      --save-individual <DIR>            Save individual sample files to this directory (optional)
      --tmpdir <TMPDIR>                  Temporary directory for intermediate files
      --resume                           Skip already processed samples by checking the output file
      --dry-run                          Validate manifest and preview processing without running

Mode Selection:
      --unmapped                         Process unmapped reads instead of genotyping STRs

Unmapped Kmer Mode Options (only with --unmapped):
  -k, --klength <KLENGTH>                Maximum kmer length to count [default: 6]
      --target-kmer <TARGET_KMER>        Target kmer to quantify (optional, supports shorthand notation)
      --combine-revcomp                  Combine kmers with reverse complements

STR Genotyping Mode Options (default mode, without --unmapped):
  -r, --region <REGION>                  Region string to genotype expansion in
  -R, --region-file <REGION_FILE>        Bed file with region(s) to genotype expansion(s) in
      --preset <PRESET>                  Use a predefined TR catalog (pathogenic, adotto, trexplorer, or codis)
  -m, --minlen <MINLEN>                  Minimal length of insertion/deletion operation, inclusive [default: 2]
  -s, --support <SUPPORT>                Minimal number of supporting reads (phased: tagged reads per haplotype) [default: 3]
  -u, --unphased                         If reads have to be considered unphased
      --require-spanning                 Only report genotypes supported by spanning reads; loci covered only by soft-clipped reads are reported as missing
      --noextend                         Disable the 10bp padding added around each target interval; use when targets are already padded
      --max-locus <MAX_LOCUS>            Maximum locus size to consider
      --batch-size <BATCH_SIZE>          Batch size in KB for grouping nearby STR targets [default: 50]
      --imbalance <IMBALANCE>            Fraction of reads assigned to the longer allele for --unphased genotyping (e.g. 0.2)
      --haploid <HAPLOID>                Comma-separated list of haploid chromosomes (e.g. chrX,chrY for a male sample); loci on these chromosomes are genotyped as single-allele, with H2 written as HAPLOID

  -h, --help                             Print help
```

The manifest file is a tab-separated values (TSV) file with a header row. The bam_path is required, can be a local path or remote URL, and sample_name is optional (if omitted, it will be extracted from the BAM filename).

```tsv
bam_path    sample_name
/path/to/sample1.bam    Patient01
/path/to/sample2.bam    Patient02
/path/to/sample3.cram    Control01
```

**Examples:**

```bash
# Basic batch processing with pathogenic STRs
inquiSTR batch samples.tsv --preset pathogenic --output cohort_results.tsv

# Batch processing with custom regions and save individual files
inquiSTR batch samples.tsv -R regions.bed --output combined.tsv --save-individual results/

# Use custom temporary directory
inquiSTR batch samples.tsv --preset adotto --tmpdir /scratch/tmp --output results.tsv

# Basic unmapped kmer analysis across cohort
inquiSTR batch samples.tsv --unmapped --output kmer_combined.tsv
```

**Workflow Features:**

The `--resume` and `--dry-run` flags provide workflow management capabilities:

- `--dry-run`: Validates the manifest file, checks for missing BAM files, and reports what would be processed without actually running analysis.
- `--resume`: Intelligently resumes interrupted batch jobs by checking the output file for already-processed samples:
and can be used to restart a failed workflow or add new samples to an existing cohort incrementally.
- Use both `--dry-run` and `--resume` together to preview which samples would be skipped and which would be processed, without running anything. This combination is useful for planning before resuming an interrupted job.

### `inquiSTR convert` - VCF to inquiSTR Format

Convert VCF files from other STR genotyping tools to inquiSTR's TSV format. This enables use of inquiSTR's downstream analysis tools ([`inquiSTR outlier`](#inquistr-outlier---outlier-detection), [`inquiSTR association`](#inquistr-association---statistical-association-testing), [`inquiSTR pca`](#inquistr-pca---principal-component-analysis), etc.) with data from other callers. Please let me know if the tool does not work for a specific type of VCF, and I will look into it. Allele lengths are calculated as length(ALT) - length(REF), therefore negative values indicate contractions. Missing genotypes (./.) are converted to `NaN`, and haploid genotypes (a single allele, as on male chrX/chrY) get `HAPLOID` as their second allele, as with `inquiSTR call --haploid`.

```text
Usage: inquiSTR convert <VCF>...

Arguments:
  <VCF>...  VCF file(s) to convert (can be compressed). Single sample VCF produces 
            individual_call file, multiple samples or multiple VCFs produce combined_call file

Options:
  -h, --help  Print help
```

**Examples:**

```bash
# Convert a single-sample VCF to inquiSTR format
inquiSTR convert sample1.vcf > sample1.inq

# Convert a multi-sample VCF to combined format
inquiSTR convert cohort.vcf > cohort_combined.tsv

# Combine multiple single-sample VCFs into one file
inquiSTR convert sample1.vcf sample2.vcf sample3.vcf > combined.tsv
```

### `inquiSTR optimize-call` - Parameter Optimization

Empirically determine the optimal `--batch-size` and `--threads` configuration for running [`inquiSTR call`](#inquistr-call---str-genotyping) on your specific system, input file, and repeat catalog. This subcommand provides data-driven recommendations with visualizations. Each test configuration typically completes in 2-5 minutes, and the total optimization time is about ~1-2 hours for comprehensive testing of combinations of parameters. For faster testing, provide a BED file with only one chromosome, rather than random downsampling targets to keep the batching approach comparable to a real dataset.

```text
Usage: inquiSTR optimize-call [OPTIONS] <BAM>

Arguments:
  <BAM>  BAM/CRAM file to optimize parameters for

Options:
  -R, --region-file <REGION_FILE>          Bed file with region(s) to test
      --preset <PRESET>                     Use a predefined TR catalog (pathogenic, adotto, trexplorer, or codis)
      --reference <REFERENCE>               Reference fasta for CRAM decoding
      --min-threads <MIN_THREADS>           Minimum number of threads to test [default: 1]
      --max-threads <MAX_THREADS>           Maximum number of threads to test [default: 16]
      --batch-sizes <BATCH_SIZES>           Batch sizes to test (comma-separated, in KB) [default: 5,10,20,30,50]
      --repeats <REPEATS>                   Number of repetitions per configuration [default: 3]
  -o, --output <OUTPUT>                     Output directory for results and plots [default: optimize_results]
  -h, --help                                Print help
```

**Output Files:**

- `benchmark_results.tsv` - Raw timing data for all test runs
- `aggregated_stats.tsv` - Statistical summaries (mean, std dev, min times)
- `recommendation.txt` - Human-readable recommendation with rationale
- `wall_time_heatmap.svg` - Heatmap showing performance across configurations (open in browser for interactivity)
- `optimization_analysis.svg` - 4-panel analysis (speedup, efficiency, batch size trends)

**Examples:**

```bash
# Basic optimization
inquiSTR optimize-call sample.cram \
    -R regions.bed \
    --reference genome.fa

# Comprehensive test with custom output directory
inquiSTR optimize-call sample.bam \
    --preset adotto \
    --min-threads 1 \
    --max-threads 12 \
    --batch-sizes 5,10,15,20,30,50 \
    --repeats 3 \
    --output my_optimization_results
```

**Example Output:**

```text
===========================================
OPTIMIZATION RESULTS
===========================================

🎯 RECOMMENDED CONFIGURATION:
   --threads 4  --batch-size 10
   Expected runtime: 88.3s
   Confidence: High

   Fastest configuration: 88.3s wall time. Uses 4/12 CPUs.
   More threads showed diminishing returns. Small batch size
   provides fine-grained parallelism.

📊 TOP 5 CONFIGURATIONS:
   Rank  Threads  Batch   Time(s)
   ----  -------  -----   -------
      1        4   10KB      88.3
      2        8   10KB     115.6
      3        4   20KB     161.9
      4        8   20KB     163.0
      5        2   10KB     168.2

✓ Optimization complete!

Recommended command:
  inquiSTR call <input> -R <regions> --threads 4 --batch-size 10

Visualization files saved in: optimize_results
```

### `inquiSTR query` - Genotype Lookup

Querying genotypes from a combined file (from [`inquiSTR combine`](#inquistr-combine---multi-sample-analysis)) can be done with `inquiSTR query`, taking a region string or a file with regions to query. When querying a single locus, output will be sorted by repeat length (longest expansions first).

```text
Usage: inquiSTR query <COMBINED> <REGION>

Arguments:
  <COMBINED>  combined file of calls
  <REGION>    region to query or file with regions to query

Options:
  -h, --help  Print help
```

**Examples:**

```bash
# Query a specific region (single locus - output sorted by length)
inquiSTR query combined.tsv chr1:1000-1200

# Query multiple regions from a BED file (multi-locus table format)
inquiSTR query combined.tsv regions.bed
```

### `inquiSTR filter` - Filter STR Data

Filter inquiSTR output files by various criteria to focus on variants of interest. This command works with output from [`inquiSTR call`](#inquistr-call---str-genotyping) or [`inquiSTR combine`](#inquistr-combine---multi-sample-analysis).

```text
Usage: inquiSTR filter [OPTIONS] <INPUT>

Arguments:
  <INPUT>  Input file from inquiSTR call or inquiSTR combine

Options:
      --minlen <MINLEN>            Minimum allele length (expansion/insertion only, ignores negative values)
      --minchange <MINCHANGE>      Minimum absolute allele length change (uses absolute value)
      --bed <BED>                  BED file to filter by overlap (requires both files to be sorted)
      --call-rate <CALL_RATE>      Minimum call rate (fraction 0.0-1.0) for combined files
      --min-cv <MIN_CV>            Minimum coefficient of variation (only for combined files)
  -s, --samples <SAMPLES>          Sample(s) to keep: can be a single sample name, comma-separated sample names, 
                                   or a file path containing sample names (one per line)
  -d, --drop-samples <DROP_SAMPLES>
                                   Sample(s) to drop: can be a single sample name, comma-separated sample names, 
                                   or a file path containing sample names (one per line)
  -h, --help                       Print help
```

**Examples:**

```bash
# Filter for STR expansions of at least 20 bp
inquiSTR filter combined.tsv --minlen 20 > expansions_20bp.tsv

# Filter for variants with absolute change of at least 10 bp within exons defined in exons.bed
inquiSTR filter combined.tsv --minchange 10 --bed exons.bed > changes_10bp_coding.tsv

# Combine multiple filters, e.g. expansions of at least 15 bp with call rate of at least 90% and coefficient of variation of at least 0.05
inquiSTR filter combined.tsv --minlen 15 --call-rate 0.9 --min-cv 0.05 > filtered.tsv
```

### `inquiSTR varindex` - Locus Variability Index

> **Which tool should you use?** If you have case/control labels or a quantitative phenotype,
> start with [`inquiSTR association`](#inquistr-association---statistical-association-testing).
> The `varindex` / `outlier` / `prioritize` pipeline described here finds rare, high-effect
> expansions where one individual is extreme; common risk alleles carried by many people are
> largely invisible to it, because each carrier masks the others. See
> [docs/PRIORITIZATION.md](docs/PRIORITIZATION.md) for the full comparison and a worked example.

Summarise a combined file into one row per locus: the cohort's allele-length distribution, plus
a variability index. Disease-associated repeats are, as a class, among the most length-variable
loci in the population for their motif size, so the index is a useful prioritisation signal even
when no one in your cohort carries an expansion.

Lengths are reported as absolute base pairs, not relative to the reference, so the table can be
compared directly against published population tables. Loci are ranked within groups of
comparable motif length, since variability scales with motif size; groups too small to rank
meaningfully are merged with their neighbours.

```text
Usage: inquiSTR varindex [OPTIONS] --output <OUTPUT> <COMBINED>

Options:
  -o, --output <OUTPUT>              Output locus statistics file
  -t, --threads <THREADS>            Number of threads to use [default: 1]
      --min-bin-size <MIN_BIN_SIZE>  Minimum loci a motif-length bin must hold before its loci
                                     can be ranked [default: 1000]
      --min-alleles <MIN_ALLELES>    Minimum called alleles a locus needs before it is assigned
                                     an index [default: 10]
      --tmpdir <TMPDIR>              Temporary directory for intermediate files
```

**Example:**

```bash
# A .gz output is compressed; the resulting table is read transparently everywhere
inquiSTR varindex combined.tsv -o cohort.stats.gz --threads 8
```

### `inquiSTR outlier` - Outlier Detection

Test every allele of every sample against a reference distribution at its locus, and report those
extreme enough to be worth ranking. Each sample is compared against the rest of the cohort with
its own alleles removed, so a carrier holding the longest allele at a locus is not measured
against themselves.

Works with STR call data (from [`inquiSTR call`](#inquistr-call---str-genotyping)) and kmer
frequency data (from [`inquiSTR unmapped`](#inquistr-unmapped---kmer-frequency-analysis)),
detecting the format automatically. Kmer input uses the original output format and supports only
the `zscore` and `dbscan` methods.

Output is a scored table: every row carries a score in repeat units, a significance, and
method-specific evidence including how many reference alleles it exceeded and how many there
were. Deciding what counts as a finding is left to
[`inquiSTR prioritize`](#inquistr-prioritize---rank-candidates-per-sample).

```text
Usage: inquiSTR outlier [OPTIONS] <COMBINED>

Options:
      --method <METHOD>          percentile, robustz, zscore or dbscan [default: percentile]
      --zygosity <ZYGOSITY>      both, max or min [default: both]
      --minsize <MINSIZE>        skip loci where no allele reaches this raw bp change; a blunt
                                 pre-filter, prefer --min-units [default: 0]
  -z, --zscore <ZSCORE>          cutoff for the zscore and robustz methods [default: 3]
      --max-exceedance <N>       report an allele when at most this many reference alleles are at
                                 least as long; 0 means longer than everything [default: 0]
      --min-units <MIN_UNITS>    minimum score, in repeat units, to report [default: 0]
      --min-call-rate <RATE>     skip loci called in fewer than this fraction of alleles [default: 0]
      --related <RELATED>        file of related-sample groups, one per line; members are excluded
                                 from each other's reference
      --regions <REGIONS>        restrict the scan to loci overlapping this BED file
      --report-dropout           also emit a row for each uncalled genotype
  -s, --sample <SAMPLE>          sample(s) to consider
  -o, --output <OUTPUT>          output file; stdout when omitted, .gz compresses
  -t, --threads <THREADS>        number of threads [default: 1]
```

**Choosing a method:** `percentile` is the default because it assumes nothing about the shape of
the distribution, which matters for repeat lengths that are often multimodal. `zscore` and
`robustz` divide by a measure of locus spread — the same quantity the variability index rewards —
so they are least sensitive at exactly the high-variability loci prioritisation is meant to
surface.

At most loci more than half the cohort carries the same allele, so the median absolute deviation
is exactly zero and the scale falls back to one repeat unit — the finest difference that means
anything at a tandem repeat. This keeps the cleanest signals visible, but it also makes the
z-based methods report considerably more at the default `-z 3` than `percentile` does,
especially at homopolymers where one repeat unit is a single base. Raise `-z` if the output is
larger than you want.

**Zygosity:** `both` tests each allele and reports the more extreme. Use `min` for biallelic
conditions such as RFC1 or FXN, where the *shorter* allele being long is the signal; `max` would
miss those entirely.

**Shared expansions:** with `--max-exceedance N`, an allele is reported when at most `N`
reference alleles are at least as long, so up to `N + 1` carriers of one expansion can be
reported (with `--zygosity max` or `min`, one allele per sample; under `both` a homozygous carrier
counts twice). If more than `N + 1` carry it, the shorter carriers are not reported, and
carriers tied at that boundary are all left out. The score is measured across the widest drop in
length below the allele, among the `N + 1` longest reference alleles (`score_ref` in the evidence
column): a group of carriers far above everyone else is measured from the bulk rather than from
each other, so `--min-units` keeps them. With `N = 0` the score is the distance to the longest
other allele. On a noisy tail the widest drop can lie further down as `N` grows, so small scores
become optimistic: set `--min-units` well above the noise of a locus and treat it as a coarse
filter.

**Related samples:** siblings sharing an expanded allele suppress each other's significance. Pass
`--related` with one group per line to exclude group members from each other's reference.

**Examples:**

```bash
# Scan a cohort, writing scored calls for ranking
inquiSTR outlier combined.tsv -o calls.tsv.gz --threads 8
```

### `inquiSTR prioritize` - Rank Candidates per Sample

Join outlier calls to locus-level evidence and rank them within each sample. Neither input
answers the question alone: the scan knows which alleles are extreme but not which loci matter,
while the index knows which loci are unstable but nothing about any individual.

Reads only the small derived tables, never the combined call file, so re-ranking at a different
cutoff takes seconds. Reports a filtering funnel showing how many candidates survive each stage —
the quickest way to tell whether your thresholds are doing anything.

```text
Usage: inquiSTR prioritize [OPTIONS] --index <INDEX> <CALLS>

Options:
      --index <INDEX>              locus statistics table from inquiSTR varindex
      --annotation <ANNOTATION>    optional mapping from inquiSTR annotate
      --top-index-pct <PCT>        keep loci in the top percent by variability index [default: 5]
      --top-n <TOP_N>              keep at most this many candidates per sample; 0 keeps all
      --max-fold <MAX_FOLD>        drop alleles longer than this multiple of the locus reference
                                   length; 0 disables [default: 0]
      --min-locus-alleles <N>      require the locus to have at least this many called alleles
      --sample-outlier-factor <F>  flag samples producing more than this multiple of the cohort
                                   median call count [default: 5]
      --funnel <FUNNEL>            write the filtering funnel to this file as well as to stderr
  -o, --output <OUTPUT>            output file; stdout when omitted
```

**On `--max-fold`:** very large multiples of the reference length are usually alignment artifacts
rather than repeats, but genuine pathogenic expansions can be large too, so the filter is off by
default. Inspect your own data before setting it.

**Example:**

```bash
inquiSTR prioritize calls.tsv.gz --index cohort.stats.gz --top-index-pct 5 -o shortlist.tsv
```

### `inquiSTR recurrent` - Loci Shared by a Group

Find loci where several members of one group, such as a disease subtype, carry an outlier allele,
more often than their share of the cohort predicts. Each locus and group gets a one-sided
hypergeometric p-value: given the carriers at the locus, how surprising it is that this many
belong to the group. A noisy locus where many samples are outliers earns nothing. Use it to find
candidates in a cohort too small for association testing; ancestry, batch or contributing site
that differ between groups produce enrichment too, so check the carriers.

Carriers come from `inquiSTR outlier`, which reports at most `--max-exceedance + 1` carriers per
locus: set it above the largest recurrence you want to see, and use `--zygosity max`. Loci at that
cap are flagged in the `capped` column; their p-values undercount, as further carriers were not
reported. The flag can miss carriers tied at the cap or removed by the scan's own `--min-units`,
so leave `--min-units` to this step. Samples not called at a locus count as non-carriers. The groups file should list
exactly the scanned samples. The p-values are for ranking: the rows written are already selected
on their counts, so their number is not a multiple-testing denominator.

```text
Usage: inquiSTR recurrent [OPTIONS] --groups <GROUPS> <CALLS>

Options:
      --groups <GROUPS>             sample and group, tab-separated; every scanned sample listed
      --min-carriers <N>            carriers needed in the group [default: 2]
      --min-units <MIN_UNITS>       count a call only when its score exceeds this [default: 0]
      --background <GROUPS>         comma-separated groups counted but not reported (controls)
  -o, --output <OUTPUT>             output file; stdout when omitted, .gz compresses
```

**Example:**

```bash
inquiSTR outlier combined.tsv.gz --zygosity max --max-exceedance 20 -o calls.tsv.gz
inquiSTR recurrent calls.tsv.gz --groups subtypes.tsv --min-units 5 --background control -o recurrent.tsv
```

### `inquiSTR annotate` - External Population Annotation

Join a published population table to your catalog, producing an auditable mapping file with a
reported match rate. This is a separate step rather than a hidden lookup, so you can see how well
the two sources correspond before any ranking depends on it.

The published index is derived from the longest *pure* segment of each repeat, which inquiSTR
does not measure. Imported values are therefore named for their own axis (`plvi_lps_external`)
and never substituted for a locally computed length-based index. Where several published loci
overlap one of yours, the match is reported as ambiguous and left unvalued rather than resolved
by taking the largest.

```text
Usage: inquiSTR annotate [OPTIONS] --plvi <TABLE> --catalog <CATALOG> --out <OUTPUT>

Options:
      --plvi <TABLE>             published locus statistics table
      --catalog <CATALOG>        BED catalog your calls were made against
  -o, --out <OUTPUT>             output mapping file
      --axis <AXIS>              lps or length - what the imported table measures
      --build <BUILD>            genome build of your catalog [default: GRCh38]
      --min-overlap <OVERLAP>    minimum reciprocal overlap for a non-exact match [default: 0.5]
      --min-match-rate <RATE>    refuse to write a mapping below this match rate [default: 0.5]
      --min-bin-size <SIZE>      minimum loci per motif-length bin when ranking imported values
                                 [default: 1000]
```

**Example:**

```bash
inquiSTR annotate --plvi population_table.txt.gz --catalog catalog.bed --axis lps -o mapping.tsv
```

### `inquiSTR histogram` - Data Visualization

Generate histograms for STR length distributions at specific loci from combined data (from [`inquiSTR combine`](#inquistr-combine---multi-sample-analysis)).

```text
Usage: inquiSTR histogram <COMBINED> <REGION>

Arguments:
  <COMBINED>  combined file of calls
  <REGION>    region to query

Options:
  -h, --help  Print help
```

**Examples:**

```bash
# Generate histogram for specific region
inquiSTR histogram combined.tsv chr4:3074877-3074933
```

### `inquiSTR plot` - Group Comparison Plots  

Show a histogram with multiple groups for a specific repeat (from [`inquiSTR combine`](#inquistr-combine---multi-sample-analysis)), useful for comparing cohorts.

```text
Usage: inquiSTR plot [OPTIONS] --region <REGION> <COMBINED>

Arguments:
  <COMBINED>  combined file of calls

Options:
  -s, --sampleinfo <SAMPLEINFO>  file with sample IDs, phenotypes, and covariates (TSV format)
  -c, --condition <CONDITION>    test column and groups to plot e.g. group:PAT,CON
  -r, --region <REGION>          region to query
      --min <MIN>                Minimum allele length to include in the plot
      --max <MAX>                Maximum allele length to include in the plot
  -o, --output <OUTPUT>          SVG output file name (open in browser for interactivity) [default: groupplot.svg]
  -h, --help                     Print help
```

**Examples:**

```bash
# Plot all samples
inquiSTR plot combined.tsv --region chr1:1000-2000 --output all_samples.svg

# Compare patient vs control groups
inquiSTR plot combined.tsv --region chr1:1000-2000 --sampleinfo metadata.tsv --condition "group:PAT,CON" --output patient_control.svg

# Apply allele length filtering
inquiSTR plot combined.tsv --region chr1:1000-2000 --min 50 --max 500 --output filtered.svg
```

### `inquiSTR unmapped` - Kmer Frequency Analysis

Count kmer frequencies in unmapped reads from BAM/CRAM files. This analysis extracts all unmapped reads and counts occurrences of kmers of all sizes from 2 to a specified maximum length (default: 6). All kmer rotations (e.g., CAG, AGC, GCA) are canonicalized to a consistent form (AGC, the lexicographically first rotation). You can also search for a specific kmer pattern with `--target-kmer`, using shorthand notation: `(CT)4 = CTCTCTCT`, `(CAG)10 = CAGCAGCAGCAGCAGCAGCAGCAGCAGCAG`. Use `--combine-revcomp` to count forward and reverse complement kmers together (e.g., CTCTCT and AGAGAG). The output is a TSV file with a kmer column and a column with normalized kmer frequency counts for the specified sample (normalized by total read count in the entire BAM/CRAM file).

```text
Usage: inquiSTR unmapped [OPTIONS] <BAM>

Arguments:
  <BAM>  BAM/CRAM file to analyze unmapped reads from

Options:
  -k, --klength <KLENGTH>                Maximum kmer length to count (counts all sizes from 2 to klength) [default: 6]
      --sample-name <SAMPLE_NAME>        Sample name to use in output header
      --reference <REFERENCE>            Reference fasta for CRAM decoding
  -t, --threads <THREADS>                Number of parallel threads to use [default: 1]
      --target-kmer <TARGET_KMER>        Target kmer to specifically quantify (optional, can be any length). Supports shorthand notation: (CT)4 = CTCTCTCT
      --combine-revcomp                  Combine kmers with their reverse complements (e.g., CTCTCT and AGAGAG counted together)
  -h, --help                             Print help
```

**Examples:**

```bash
# Basic kmer analysis with default settings (k=6, 1 thread), combining rotations but not reverse complements
inquiSTR unmapped sample.bam > kmers.tsv

# Full catalog with combining the reverse complement, using 8 threads for faster processing
inquiSTR unmapped sample.bam --combine-revcomp --threads 8

# Include longer kmer lengths and a sample name, from cram format
inquiSTR unmapped sample.cram --klength 12 --sample-name MySample --reference genome.fasta > kmers_k12.tsv

# Target specific kmer with shorthand notation and combine with the reverse complement 
inquiSTR unmapped sample.bam --target-kmer "(CT)4" --sample-name MySample --combine-revcomp
```

**Shorthand Notation:**

For repeating sequences, use parentheses with a repeat count. Repeat count must be 1-100, unit must contain only A, C, G, T characters. Examples:

- `(CT)4` → `CTCTCTCT`
- `(AG)3` → `AGAGAG`
- `(CAG)5` → `CAGCAGCAGCAGCAG`
- `(ATCG)2` → `ATCGATCG`

**Example Output (Full Catalog):**

```tsv
kmer    demo_sample
AA      1080.441548
AC      1586.379696
AG      1649.190091
AT      1545.704501
CC      734.356865
CG      765.888925
CT      1648.491418
GG      737.300032
GT      1598.415641
TT      1079.760363
...     ...
```

Note that only canonical forms are shown. Rotations like CA, GA, GC, TA, TC, TG are represented by their canonical forms (AC, AG, CG, AT, CT, GT respectively) and their counts are combined.

### `inquiSTR benchmark` - Validate STR Calls

Benchmark inquiSTR genotyping results (from [`inquiSTR call`](#inquistr-call---str-genotyping)) against truth data. Supported truth formats:

- **VCF** (`.vcf` or `.vcf.gz`): standard variant call format
- **inquiSTR call file** (`.inq`): another file produced by `inquiSTR call` or `inquiSTR convert`, detected via metadata
- **BED**: 9-column adotto-style BED file where the last two columns are haplotype lengths

This command generates correlation statistics and an optional interactive SVG plot (open in browser for interactivity).

```text
Usage: inquiSTR benchmark [OPTIONS] --test <TEST> --truth <TRUTH>

Options:
      --test <TEST>                       inquiSTR call output file (.inq format) to benchmark
      --truth <TRUTH>                     Truth file (VCF, BED, or inquiSTR call file — format auto-detected)
  -m, --mode <MODE>                       Mode for selecting alleles: MAX (default) or MIN [default: MAX]
  -p, --plot <PLOT>                       Output file for correlation plot (SVG)
      --max-plot-length <MAX_PLOT_LENGTH>  Maximum allele length to display on plot [default: 5000]
      --tier1                             Only use Tier1 variants from BED file
  -d, --diff-out <DIFF_OUT>               Output file listing the largest discrepancies
      --max-locus <MAX_LOCUS>             Exclude loci larger than this size (bp) from truth data
      --nonzero                           Exclude zero-zero pairs (loci unchanged in both) from correlation
      --tolerance <TOLERANCE>             Tolerance in bp for counting calls as matching [default: 3]
      --match-overlap                     Match loci by interval overlap instead of an identical start coordinate
      --min-reciprocal-overlap <FRACTION>  Minimum shared fraction of the longer interval with --match-overlap [default: 0.5]
  -h, --help                              Print help
```

By default a call is compared with the truth locus that starts at exactly the same coordinate.
Catalogs and truth sets that describe the same repeats often disagree on where each interval
begins, which silently discards the loci whose boundaries were adjusted. `--match-overlap`
instead pairs each call with the truth locus it shares the most bases with, keeping the pair only
if those bases cover at least `--min-reciprocal-overlap` of the longer of the two intervals, and
awarding each truth locus to a single call so no truth genotype is counted twice.

```bash
# Score calls against a truth set whose intervals were defined independently of the catalog
inquiSTR benchmark --test sample.inq.gz --truth truth.bed.gz --tier1 --match-overlap
```

**Output:**

- Correlation statistics (R², exact match rate, within-tolerance rate) printed to stdout
- A breakdown of how every locus was accounted for: paired, uncalled in either file, or unmatched
- Optional interactive SVG plot (`--plot`; open in browser for interactivity)
- Optional TSV of the largest discrepancies (`--diff-out`)

### `inquiSTR pca` - Principal Component Analysis

Perform Principal Component Analysis (PCA) on combined STR data (from [`inquiSTR combine`](#inquistr-combine---multi-sample-analysis)) to identify population structure and sample relationships. This is particularly useful for large-scale genomic analyses and quality control. The `--aggregation` parameter controls how the two allele lengths (H1/H2) are combined for each sample. You can choose from the max, min or sum of the two alleles. Loci where any sample is `HAPLOID` (sex chromosomes of samples called with `--haploid`) are left out, so that sex does not drive the principal components; without `--haploid`, remove chrX/chrY from the combined file yourself if the cohort mixes sexes.

```text
Usage: inquiSTR pca [OPTIONS] <COMBINED>

Arguments:
  <COMBINED>  Combined file from inquiSTR combine (supports both STR calls and kmer frequencies)

Options:
  -o, --output <OUTPUT>            SVG output file name for interactive PCA plot (open in browser for interactivity) [default: pca_plot.svg]
  -c, --components <COMPONENTS>    Number of principal components to compute and write to --scores (at least 2; PC1 and PC2 are plotted) [default: 10]
  -t, --threads <THREADS>          Number of threads to use for parallel processing [default: 1]
  -a, --aggregation <AGGREGATION>  Method for aggregating H1/H2 allele lengths: max (default), min, or sum (only applies to STR files, ignored for kmer files) [default: max]
      --scores <SCORES>            Output file for PC scores (tab-separated: sample, PC1, PC2, ...) to use as covariates
  -h, --help                       Print help
```

**Examples:**

```bash
# Basic PCA analysis
inquiSTR pca combined.tsv

# Compute 20 principal components (PC1 and PC2 are plotted, all 20 go to the scores file)
# and save PC scores to a file for use as covariates in association testing
inquiSTR pca combined.tsv --components 20 --output pca.svg --scores pc_scores.tsv

# PCA analysis on kmer frequencies from unmapped reads
inquiSTR pca inquiSTR_unmapped.tsv --output kmer_pca.svg
```

**PC Scores Output:**

When using the `--scores` option, PC scores (sample coordinates in PC space) are written to a tab-separated file. These PC scores can be used as covariates in association testing to correct for population structure, or for further analysis in external tools.

```text
sample     PC1         PC2         PC3         ...
sample1    0.123456   -0.234567    0.345678   ...
sample2   -0.456789    0.567890   -0.678901   ...
```

### `inquiSTR association` - Statistical Association Testing

Perform statistical association testing for STRs or kmer frequencies from a combined file (from [`inquiSTR combine`](#inquistr-combine---multi-sample-analysis)). For each variant, a generalized linear model (GLM) is fitted with optional covariates: logistic regression for binary outcomes, linear regression for continuous outcomes. Results include effect sizes, confidence intervals, p-values, and Bonferroni-corrected p-values.

For binary outcomes, a variant where a few samples (nearly) perfectly separate the groups, common for rare expansions, has no maximum-likelihood estimate: the odds ratio runs off to infinity and logistic regression does not converge. Such variants are refitted with Firth's penalised logistic regression, which gives a finite odds ratio; their p-value comes from a penalised likelihood-ratio test and their 95% interval is the profile penalised-likelihood interval (both as in R's `logistf`; a Wald interval is unreliable there). The `Firth` column (`yes`/`no`) marks them, and the run summary reports how many there were. Variants that pass the filters but cannot be fitted at all are counted in a warning rather than dropped silently.

```text
Usage: inquiSTR association [OPTIONS] --input <INPUT> --phenocovar <PHENOCOVAR> --phenotype <PHENOTYPE> --out <OUT> --outcometype <OUTCOMETYPE>

Arguments:
  -i, --input <INPUT>              Combined STR or kmer frequency file from inquiSTR combine
  -p, --phenocovar <PHENOCOVAR>    Phenotype and covariate file with header, first column is individual ID
      --phenotype <PHENOTYPE>      Column name of phenotype in phenocovar file
  -o, --out <OUT>                  Output file name for association results
      --outcometype <OUTCOMETYPE>  Outcome type: binary or continuous

Options:
      --str-mode <STR_MODE>              STR mode: MEAN, MAX, or MIN for H1/H2 combination (not used for kmer data) [default: MAX]
      --covnames <COVNAMES>              Covariate names, comma separated (optional)
      --missing-cutoff <MISSING_CUTOFF>  Call rate cutoff for variants [default: 0.8]
      --minimal-length <MINIMAL_LENGTH>  Minimum maximum STR length across samples for inclusion
  -t, --threads <THREADS>                Number of threads for parallel processing [default: 1]
      --binary-order <BINARY_ORDER>      Binary phenotype order (e.g., Control,Patient) - required for binary outcomes
      --quiet                            Do not print progress messages
      --sort                             Sort results by Bonferroni corrected p-value
  -h, --help                             Print help
```

#### Phenotype File Format

The phenotype file should be a tab-separated file (TSV, though comma-separated files are also supported) with a header row. The first column must contain individual IDs that match those in the combined STR file. One column should be designated as the phenotype (outcome variable), and additional columns can be included for optional covariates such as age, sex, population, etc.

**Example for continuous outcome:**

```tsv
individual_id	height	age	sex
sample1	175.2	25	M
sample2	168.1	30	F
sample3	182.5	28	M
```

**Example for binary outcome:**

```tsv
individual_id	disease_status	age	population
patient1	Case	45	EUR
control1	Control	47	EUR
patient2	Case	52	AFR
```

#### STR Mode Options

- **MEAN**: Average of H1 and H2 allele lengths
- **MAX**: Maximum of H1 and H2 allele lengths
- **MIN**: Minimum of H1 and H2 allele lengths

#### Examples

**Binary case-control analysis:**

```bash
inquiSTR association \
  --input combined_strs.tsv \
  --phenocovar case_control.tsv \
  --phenotype disease_status \
  --out disease_association.tsv \
  --str-mode MEAN \
  --outcometype binary \
  --binary-order Control,Case \
  --covnames age,sex,population \
  --missing-cutoff 0.9 \
  --threads 4
```

**Continuous phenotype analysis:**

```bash
inquiSTR association \
  --input combined_strs.tsv \
  --phenocovar phenotypes.tsv \
  --phenotype height \
  --out height_association.tsv \
  --str-mode MAX \
  --outcometype continuous \
  --covnames age,sex \
  --threads 8
```

### Experimental: `inquiSTR relate` - Compute Sample Relatedness

Experimental method to compute relatedness (kinship coefficient) between all pairs of samples using STR genotype data (from [`inquiSTR combine`](#inquistr-combine---multi-sample-analysis)). This command identifies sample relationships such as duplicates, parent-child, siblings, and more distant relatives by calculating the proportion of shared alleles across all STR loci, enabling users to validate pedigrees or identify cryptic relatedness in a cohort.

```text
Usage: inquiSTR relate [OPTIONS] --output <OUTPUT> <COMBINED>

Arguments:
  <COMBINED>  Combined file of STR calls from inquiSTR combine

Options:
  -o, --output <OUTPUT>    Output file for relatedness matrix
  -t, --threads <THREADS>  Number of threads to use for parallel processing [default: 1]
      --min-spacing <BPS>  Minimum distance between loci (bp) to include in relatedness computation, for LD thinning [default: 100000]. Suffixes k/M allowed (100k, 1M).
      --tolerance <BP>     Tolerance for allele length matching in IBS (bp) [default: 1].
  -h, --help               Print help
```

**Method:**

The kinship coefficient is estimated using a method-of-moments IBS approach with per-pair expected IBS to provide robustness to population structure. For each sample pair, the expected proportion of IBS=0 (E0) is derived from the individual homozygosity rates of the two samples, rather than from cohort-wide allele frequencies. This adapts the baseline to the genetic background of each pair, avoiding inflation when samples come from different populations.

- `--min-spacing` removes closely spaced loci to reduce LD-driven inflation, so kinship is more stable across genome-wide STRs.
- `--tolerance` allows allele values to match within +/- BP (default 1), which mitigates PCR/alignment rounding noise in STR allele calls.

Because STR allele uncertainty is greater than for SNPs, users should treat kinship estimates as approximate and apply additional validation (pedigree data, independent genotype assays) for decision-making.

**Output Format:**

TSV file with columns:

- `sample1`, `sample2`: Sample pair names
- `kinship`: Kinship coefficient (~0 for unrelated, ~0.25 for parent-child), sorted descending
- `n_loci`: Number of informative loci used
- `ibs0`, `ibs1`, `ibs2`: Counts of loci with 0, 1, or 2 shared alleles

**Example:**

```bash
inquiSTR relate combined.tsv --output relatedness.tsv
```

## 🤝 Contributing

Contributions are welcome! Please see [CONTRIBUTING.md](CONTRIBUTING.md) for development setup, code quality guidelines, and instructions on how to contribute.

## Citation

If you use inquiSTR in your research, please cite our [preprint](https://www.biorxiv.org/content/10.64898/2026.06.09.731080v1).
