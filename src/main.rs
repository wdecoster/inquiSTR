//! # inquiSTR
//!
//! A high-performance toolkit for genotyping and analyzing Short Tandem Repeats (STRs)
//! from long-read sequencing data. Optimized for Oxford Nanopore Technologies (ONT) data
//! with support for phased and unphased analysis.
//!
//! ## Features
//!
//! - **Fast STR genotyping** with memory-efficient batch processing
//! - **Phased analysis** using HP tags from phased BAM files  
//! - **Multi-sample analysis** with outlier detection
//! - **Multiple output formats** including TSV and plots
//! - **Quality control** with comprehensive validation
//!
//! ## Performance
//!
//! inquiSTR uses several optimizations for processing millions of STR targets:
//! - Region batching to minimize I/O operations
//! - Memory-efficient read processing
//! - Parallel processing for multi-sample workflows
//! - Optimized data structures for STR call storage

#![allow(clippy::uninlined_format_args)]

use clap::{Args, Parser, Subcommand};
use log::info;
use std::path::PathBuf;

fn parse_spacing(val: &str) -> Result<u32, String> {
    let mut s = val.trim().to_ascii_lowercase();
    let multiplier = if s.ends_with('m') {
        s.pop();
        1_000_000u32
    } else if s.ends_with('k') {
        s.pop();
        1_000u32
    } else {
        1u32
    };
    match s.parse::<u32>() {
        Ok(base) => base
            .checked_mul(multiplier)
            .ok_or_else(|| format!("min-spacing overflow: {}", val)),
        Err(e) => Err(format!("invalid min-spacing '{}': {}", val, e)),
    }
}

fn parse_imbalance(val: &str) -> Result<f64, String> {
    let v: f64 = val
        .parse()
        .map_err(|e| format!("invalid imbalance value '{}': {}", val, e))?;
    if v > 0.0 && v < 1.0 {
        Ok(v)
    } else {
        Err(format!("imbalance must be between 0 and 1 (exclusive), got {}", v))
    }
}

/// inquiSTR version from Cargo.toml
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

/// Common arguments for batch processing
#[derive(Args, Debug)]
struct BatchCommonArgs {
    /// TSV manifest file with bam_path (required) and sample_name (optional) columns
    #[clap(value_parser, required = true)]
    manifest: PathBuf,

    /// Output file for combined results
    #[clap(short, long, value_parser, required = true)]
    output: PathBuf,

    /// Number of parallel threads to use. By default, this parallelizes across samples
    /// (processes N samples with 1 thread each - optimal for CRAM files).
    /// Use --parallel-samples to override this behavior.
    #[clap(short, long, value_parser, default_value_t = 1)]
    threads: usize,

    /// Number of samples to process in parallel (threads will be divided among them).
    /// If not specified, defaults to --threads value (optimal for CRAM: N samples with 1 thread each).
    /// Set explicitly for advanced use cases (e.g., --threads 16 --parallel-samples 4 = 4 threads per sample).
    #[clap(long, value_parser)]
    parallel_samples: Option<usize>,

    /// Reference fasta for CRAM decoding (applies to all samples)
    #[clap(long, value_parser)]
    reference: Option<String>,

    /// Save individual sample files to this directory (optional)
    #[clap(long, value_parser)]
    save_individual: Option<PathBuf>,

    /// Temporary directory for intermediate files (default: $TMPDIR or current directory)
    #[clap(long, value_parser)]
    tmpdir: Option<PathBuf>,

    /// Resume: skip already processed samples by checking the output file
    #[clap(long, value_parser)]
    resume: bool,

    /// Show what would be processed without actually running
    #[clap(long, value_parser)]
    dry_run: bool,

    /// Continue processing even if some samples fail (by default, exits with error if any sample fails)
    #[clap(long, value_parser)]
    keep_going: bool,

    /// Enable performance profiling and recommendations (minimal overhead)
    #[clap(long, value_parser)]
    profile: bool,

    /// Skip file path validation before processing (faster startup, but errors will occur during processing if paths are invalid)
    #[clap(long, value_parser)]
    skip_validation: bool,
}

/// Mode selection for batch processing
#[derive(Args, Debug)]
#[group(id = "mode")]
#[command(next_help_heading = "Mode Selection")]
struct BatchModeArgs {
    /// Process unmapped reads instead of genotyping STRs
    #[clap(long, value_parser)]
    unmapped: bool,
}

/// STR genotyping mode arguments
#[derive(Args, Debug)]
#[group(id = "str_mode")]
#[command(next_help_heading = "STR Genotyping Options")]
struct BatchStrArgs {
    /// Region string to genotype expansion in
    #[clap(short, long, value_parser)]
    region: Option<String>,

    /// Bed file with region(s) to genotype expansion(s) in
    #[clap(short = 'R', long, value_parser)]
    region_file: Option<PathBuf>,

    /// Use a predefined TR catalog (pathogenic, adotto, trexplorer, or codis), downloaded and cached on first use
    #[clap(long, value_parser)]
    preset: Option<repeats::TRPreset>,

    /// Minimal length of insertion/deletion operation, inclusive (default 2; use 1 to count 1 bp
    /// indels, which helps on low-error reads such as PacBio HiFi but adds noise on ONT)
    #[clap(short, long, value_parser, default_value_t = DEFAULT_MINLEN)]
    minlen: u32,

    /// Minimal number of supporting reads (phased: tagged reads per haplotype)
    #[clap(short, long, value_parser, default_value_t = 3)]
    support: usize,

    /// If reads have to be considered unphased
    #[clap(short, long, value_parser)]
    unphased: bool,

    /// Only output genotypes supported by spanning reads; loci where genotyping relies on soft-clipped reads will be reported as missing
    #[clap(long, value_parser)]
    require_spanning: bool,

    /// Disable the 10bp padding added around each target interval; use when targets are already padded
    #[clap(long, value_parser)]
    noextend: bool,

    /// Maximum locus size to consider (intervals larger than this will be filtered out)
    #[clap(long, value_parser)]
    max_locus: Option<u32>,

    /// Batch size in KB for grouping nearby STR targets
    #[clap(long, value_parser, default_value_t = 10)]
    batch_size: u32,

    /// Fraction of reads assigned to the longer allele for --unphased genotyping (e.g. 0.2 assigns the top 20% of calls to one haplotype)
    #[clap(long, value_parser = parse_imbalance)]
    imbalance: Option<f64>,

    /// Comma-separated list of haploid chromosomes (e.g. chrX,chrY for a male sample); loci on these chromosomes are genotyped as single-allele, with H2 written as HAPLOID
    #[clap(long, value_parser)]
    haploid: Option<String>,
}

/// Unmapped kmer mode arguments
#[derive(Args, Debug)]
#[group(id = "unmapped_mode")]
#[command(next_help_heading = "Unmapped Kmer Options")]
struct BatchUnmappedArgs {
    /// Maximum kmer length to count (counts all sizes from 2 to klength)
    #[clap(short = 'k', long, value_parser, default_value_t = 6)]
    klength: usize,

    /// Target kmer to specifically quantify (optional, can be any length)
    #[clap(long, value_parser)]
    target_kmer: Option<String>,

    /// Combine kmers with their reverse complements
    #[clap(long, value_parser, default_value_t = false)]
    combine_revcomp: bool,
}

pub mod annotate;
pub mod assoc;
pub mod bam_pool;
pub mod bam_utils;
pub mod batch_process;
pub mod batching;
pub mod benchmark;
pub mod call;
pub mod combine;
pub mod convert;
pub mod errors;
pub mod filetype;
pub mod filter;
pub mod genotype_batch;
pub mod histo;
pub mod histogram;
pub mod locus_search;
pub mod locus_stats;
pub mod optimize;
pub mod outlier;
pub mod outlier_methods;
pub mod outlier_scan;
pub mod pca;
pub mod plot;
pub mod prioritize;
pub mod provenance;
pub mod query;
pub mod recurrent;
pub mod relate;
pub mod repeats;
pub mod sample_info;
pub mod unmapped;
pub mod utils;
pub mod varindex;
pub mod vcf;

// The arguments end up in the Cli struct
/// Default for `--minlen`. Counting 1 bp indels (`--minlen 1`) recovers 1 bp alleles on PacBio but
/// lowers exact-match accuracy on ONT, so the default stays at 2 for ONT-focused use.
const DEFAULT_MINLEN: u32 = 2;

#[derive(Parser, Debug)]
#[clap(author, version, about="Tool to genotype STRs from long reads", long_about = None)]
struct Cli {
    #[clap(subcommand)]
    command: Commands,
}
// Every subcommand is a variation of the Commands Enum, and has its arguments defined below
#[derive(Debug, Subcommand)]
enum Commands {
    /// Call lengths
    #[clap(arg_required_else_help = true)]
    Call {
        /// bam file to call STRs in
        #[clap()]
        bam: String,

        /// region string to genotype expansion in
        #[clap(short, long, value_parser)]
        region: Option<String>,

        /// Bed file with region(s) to genotype expansion(s) in
        #[clap(short = 'R', long, value_parser)]
        region_file: Option<PathBuf>,

        /// Use a predefined TR catalog (pathogenic, adotto, trexplorer, or codis), downloaded and cached on first use
        #[clap(long, value_parser)]
        preset: Option<repeats::TRPreset>,

        /// minimal length of insertion/deletion operation, inclusive (default 2; use 1 to count 1 bp
        /// indels, which helps on low-error reads such as PacBio HiFi but adds noise on ONT)
        #[clap(short, long, value_parser, default_value_t = DEFAULT_MINLEN)]
        minlen: u32,

        /// minimal number of supporting reads (phased: tagged reads per haplotype)
        #[clap(short, long, value_parser, default_value_t = 3)]
        support: usize,

        /// Number of parallel threads to use
        #[clap(short, long, value_parser, default_value_t = 1)]
        threads: usize,

        /// If reads have to be considered unphased
        #[clap(short, long, value_parser)]
        unphased: bool,

        /// Only output genotypes supported by spanning reads; loci where genotyping relies on soft-clipped reads will be reported as missing
        #[clap(long, value_parser)]
        require_spanning: bool,

        /// Disable the 10bp padding added around each target interval; use when targets are already padded
        #[clap(long, value_parser)]
        noextend: bool,

        /// sample name to use in output
        #[clap(long, value_parser)]
        sample_name: Option<String>,

        /// reference fasta for cram decoding
        #[clap(long, value_parser)]
        reference: Option<String>,

        /// maximum locus size to consider (intervals larger than this will be filtered out)
        #[clap(long, value_parser)]
        max_locus: Option<u32>,

        /// Batch size in KB for grouping nearby STR targets
        #[clap(long, value_parser, default_value_t = 10)]
        batch_size: u32,

        /// Output VCF format to stdout instead of TSV
        #[clap(long, value_parser)]
        vcf: bool,

        /// Fraction of reads assigned to the longer allele for --unphased genotyping (e.g. 0.2 assigns the top 20% of calls to one haplotype)
        #[clap(long, value_parser = parse_imbalance)]
        imbalance: Option<f64>,

        /// Comma-separated list of haploid chromosomes (e.g. chrX,chrY for a male sample); loci on these chromosomes are genotyped as single-allele, with H2 written as HAPLOID
        #[clap(long, value_parser)]
        haploid: Option<String>,
    },
    /// Process multiple samples in batch and combine results
    #[clap(arg_required_else_help = true)]
    Batch {
        #[clap(flatten)]
        common: BatchCommonArgs,

        #[clap(flatten)]
        mode: BatchModeArgs,

        #[clap(flatten)]
        str_args: BatchStrArgs,

        #[clap(flatten)]
        unmapped_args: BatchUnmappedArgs,
    },
    /// Combine STR lengths or kmer frequency files from multiple samples
    Combine {
        /// files from inquiSTR call or inquiSTR unmapped
        // this validator gets applied to each element from the Vec separately
        #[clap(value_parser, required = true)]
        calls: Vec<PathBuf>,

        /// Number of threads to use for parallel processing
        #[clap(short = 't', long, value_parser, default_value_t = 1)]
        threads: usize,
    },
    /// Filter inquiSTR output by various criteria
    #[clap(arg_required_else_help = true)]
    Filter {
        /// Input file from inquiSTR call or inquiSTR combine
        #[clap(value_parser, required = true)]
        input: PathBuf,

        /// Minimum allele length (expansion/insertion only, ignores negative values)
        #[clap(long, value_parser)]
        minlen: Option<u32>,

        /// Minimum absolute allele length change (uses absolute value)
        #[clap(long, value_parser)]
        minchange: Option<u32>,

        /// BED file to filter by overlap (requires both files to be sorted)
        #[clap(long, value_parser)]
        bed: Option<PathBuf>,

        /// Minimum call rate (fraction 0.0-1.0) for combined files
        #[clap(long, value_parser)]
        call_rate: Option<f64>,

        /// Minimum coefficient of variation (only for combined files)
        #[clap(long, value_parser)]
        min_cv: Option<f64>,

        /// Sample(s) to keep: can be a single sample name, comma-separated sample names, or a file path containing sample names (one per line)
        #[clap(short = 's', long, value_parser)]
        samples: Option<String>,

        /// Sample(s) to drop: can be a single sample name, comma-separated sample names, or a file path containing sample names (one per line)
        #[clap(short = 'd', long, value_parser, conflicts_with = "samples")]
        drop_samples: Option<String>,
    },
    /// Find outliers from TSV
    Outlier {
        /// combined file of calls
        #[clap(value_parser, required = true)]
        combined: PathBuf,

        /// Skip loci where no allele reaches this length change relative to the reference.
        /// Applied to raw base pairs before scoring, so it is a blunt pre-filter: leave it at
        /// 0 and use --min-units, which is in repeat units and comparable across loci.
        #[clap(long, value_parser, default_value_t = 0)]
        minsize: u32,

        /// zscore cutoff for the zscore and robustz methods
        #[clap(short, long, value_parser, default_value_t = 3.0)]
        zscore: f64,

        /// method to test for outliers
        #[clap(long, value_enum, value_parser, default_value_t = outlier_methods::Method::Percentile)]
        method: outlier_methods::Method,

        /// which allele to test; `both` tests each and reports the more extreme
        #[clap(long, value_enum, value_parser, default_value_t = outlier_scan::Zygosity::Both)]
        zygosity: outlier_scan::Zygosity,

        /// Report an allele when at most this many reference alleles are at least as long.
        /// Zero means longer than everything in the reference (percentile method only).
        #[clap(long, value_parser, default_value_t = 0)]
        max_exceedance: usize,

        /// Minimum score, in repeat units, for a result to be reported. For the percentile
        /// method the score is measured across the widest drop in length below the allele,
        /// within --max-exceedance + 1 alleles, so carriers of a shared expansion are measured
        /// from the bulk rather than from each other
        #[clap(long, value_parser, default_value_t = 0.0)]
        min_units: f64,

        /// File of related-sample groups, one group per line, tab or comma separated.
        /// Members are excluded from each other's reference distribution.
        #[clap(long, value_parser)]
        related: Option<PathBuf>,

        /// Also emit a row for each uncalled genotype. Produces one row per missing call, so
        /// it is intended for use with a restricted set of loci.
        #[clap(long, value_parser)]
        report_dropout: bool,

        /// Skip loci called in fewer than this fraction of alleles
        #[clap(long, value_parser, default_value_t = 0.0)]
        min_call_rate: f64,

        /// Restrict the scan to loci overlapping this BED file
        #[clap(long, value_parser)]
        regions: Option<PathBuf>,

        /// Output file; writes to stdout when omitted. A .gz suffix compresses the output.
        #[clap(short, long, value_parser)]
        output: Option<PathBuf>,

        /// sample(s) to consider: can be a single sample name, comma-separated sample names, or a file path containing sample names (one per line)
        #[clap(short = 's', long, value_parser)]
        sample: Option<String>,

        /// Number of threads to use for parallel processing
        #[clap(short = 't', long, value_parser, default_value_t = 1)]
        threads: usize,

        /// Output file to write outlier counts per sample (tab-separated: sample\tcount)
        #[clap(short = 'c', long, value_parser)]
        count: Option<PathBuf>,
    },
    /// Lookup genotypes and display
    Query {
        /// combined file of calls
        #[clap(value_parser, required = true)]
        combined: PathBuf,

        /// region to query or file with regions to query
        #[clap(required = true)]
        region: String,
    },
    /// Generate text-based histogram for a specific repeat
    Histogram {
        /// combined file of calls
        #[clap(value_parser, required = true)]
        combined: PathBuf,

        /// region to query
        #[clap(required = true)]
        region: String,
    },
    /// Perform association testing for STRs or kmer frequencies (native Rust implementation)
    #[clap(arg_required_else_help = true)]
    Association {
        /// Combined STR or kmer frequency file from inquiSTR combine command
        #[clap(short, long, value_parser)]
        input: PathBuf,

        /// Phenotype and covariate file with header, first column is individual ID
        #[clap(short, long, value_parser)]
        phenocovar: PathBuf,

        /// Column name of phenotype in phenocovar file
        #[clap(long, value_parser)]
        phenotype: String,

        /// Output file name for association results
        #[clap(short, long, value_parser)]
        out: PathBuf,

        /// STR mode: MEAN, MAX, or MIN for H1/H2 combination (not used for kmer data)
        #[clap(long, value_parser, default_value = "MAX")]
        str_mode: String,

        /// Outcome type: binary or continuous
        #[clap(long, value_parser)]
        outcometype: String,

        /// Covariate names, comma separated (optional)
        #[clap(long, value_parser)]
        covnames: Option<String>,

        /// Call rate cutoff for variants (default 0.80)
        #[clap(long, value_parser, default_value_t = 0.80)]
        missing_cutoff: f64,

        /// Minimum maximum STR length across samples for variant to be included
        #[clap(long, value_parser)]
        minimal_length: Option<f64>,

        /// Number of threads for parallel processing
        #[clap(short, long, value_parser, default_value_t = 1)]
        threads: usize,

        /// Binary phenotype order, comma separated (e.g., Control,Patient) - required for binary outcomes
        #[clap(long, value_parser)]
        binary_order: Option<String>,

        /// Do not print progress messages
        #[clap(long)]
        quiet: bool,

        /// Sort results by Bonferroni corrected p-value (requires loading full results into memory)
        #[clap(long)]
        sort: bool,

        /// Output file for Manhattan plot (SVG format, requires STR data with genomic coordinates)
        #[clap(long, value_parser)]
        plot: Option<PathBuf>,
    },

    /// Show a histogram with multiple groups for a specific repeat
    Plot {
        /// combined file of calls
        #[clap(value_parser, required = true)]
        combined: PathBuf,

        /// file with sample IDs, phenotypes, and covariates (TSV format)
        #[clap(short = 's', long = "sampleinfo", value_parser, requires = "condition")]
        sampleinfo: Option<PathBuf>,

        /// test column and groups to plot e.g. group:PAT,CON with <group> the name of the column containing <PAT> and <CON>
        #[clap(short, long, value_parser, requires = "sampleinfo")]
        condition: Option<String>,

        /// region to query
        #[clap(short, long, value_parser, required = true)]
        region: String,

        /// Minimum allele length to include in the plot
        #[clap(long, value_parser)]
        min: Option<f64>,

        /// Maximum allele length to include in the plot
        #[clap(long, value_parser)]
        max: Option<f64>,

        /// SVG output file name (open in browser for interactivity)
        #[clap(short, long, value_parser, default_value_t=String::from("groupplot.svg"))]
        output: String,
    },
    /// Perform PCA analysis on combined STR or kmer data
    Pca {
        /// Combined file from inquiSTR combine command (supports both STR calls and kmer frequencies)
        #[clap(value_parser, required = true)]
        combined: PathBuf,

        /// SVG output file name for interactive PCA plot (open in browser for interactivity)
        #[clap(short, long, value_parser, default_value_t=String::from("pca_plot.svg"))]
        output: String,

        /// Number of principal components to compute and write to --scores (at least 2; PC1 and PC2 are plotted)
        #[clap(short, long, value_parser, default_value_t = 10)]
        components: usize,

        /// Number of threads to use for parallel processing
        #[clap(short, long, value_parser, default_value_t = 1)]
        threads: usize,

        /// Method for aggregating H1/H2 allele lengths: max (default), min, or sum (only applies to STR files, ignored for kmer files)
        #[clap(short, long, value_parser, default_value_t = pca::AlleleAggregation::Max)]
        aggregation: pca::AlleleAggregation,

        /// Output file for PC scores (tab-separated: sample, PC1, PC2, ...) to use as covariates
        #[clap(long, value_parser)]
        scores: Option<PathBuf>,
    },
    /// Count kmer frequencies in unmapped reads
    #[clap(arg_required_else_help = true)]
    Unmapped {
        /// BAM/CRAM file to analyze unmapped reads from
        #[clap()]
        bam: String,

        /// Maximum kmer length to count (counts all sizes from 2 to klength)
        #[clap(short = 'k', long, value_parser, default_value_t = 6)]
        klength: usize,

        /// Sample name to use in output header
        #[clap(long, value_parser)]
        sample_name: Option<String>,

        /// Reference fasta for CRAM decoding
        #[clap(long, value_parser)]
        reference: Option<String>,

        /// Number of parallel threads to use
        #[clap(short, long, value_parser, default_value_t = 1)]
        threads: usize,

        /// Target kmer to specifically quantify (optional, can be any length). Supports shorthand notation: (CT)4 = CTCTCTCT
        #[clap(long, value_parser)]
        target_kmer: Option<String>,

        /// Combine kmers with their reverse complements (e.g., CTCTCT and AGAGAG counted together)
        #[clap(long, value_parser, default_value_t = false)]
        combine_revcomp: bool,
    },
    /// Benchmark inquiSTR calls against a truth VCF, BED, or another inquiSTR individual call file
    Benchmark {
        /// inquiSTR call output file (.inq format) to benchmark
        #[clap(long, value_parser, required = true)]
        test: PathBuf,

        /// Truth file: auto-detected as VCF (.vcf/.vcf.gz), inquiSTR call file (via metadata),
        /// or adotto-style BED file (9 columns, last 2 being haplotype lengths)
        #[clap(long, value_parser, required = true)]
        truth: PathBuf,

        /// Mode for selecting alleles: MAX (default) or MIN
        #[clap(short, long, value_parser, default_value_t = String::from("MAX"))]
        mode: String,

        /// Output file for correlation plot (optional)
        #[clap(short, long, value_parser)]
        plot: Option<PathBuf>,

        /// Maximum length to display on plot (points beyond this are counted but not shown)
        #[clap(long, value_parser, default_value_t = 5000.0)]
        max_plot_length: f64,

        /// Only use Tier1 variants from BED file (ignores Tier2 variants)
        #[clap(long)]
        tier1: bool,

        /// Create an output file for largest differences between truth and calls
        #[clap(short, long, value_parser)]
        diff_out: Option<PathBuf>,

        /// Maximum locus size in bp to include in benchmark (filters out large intervals from truth data)
        #[clap(long, value_parser)]
        max_locus: Option<u32>,

        /// Exclude zero-zero pairs (unchanged alleles) from correlation and plot
        #[clap(long)]
        nonzero: bool,

        /// Tolerance in bp for considering calls as matching (default: 3)
        #[clap(long, value_parser, default_value_t = 3)]
        tolerance: u32,

        /// Match loci by interval overlap instead of an identical start coordinate. Use this
        /// when the catalog and the truth set describe the same repeats with slightly
        /// different boundaries, which otherwise discards most loci.
        #[clap(long)]
        match_overlap: bool,

        /// With --match-overlap, the minimum shared fraction of the longer of the two
        /// intervals for a pair to be accepted (default: 0.5)
        #[clap(long, value_parser, default_value_t = 0.5)]
        min_reciprocal_overlap: f64,
    },
    /// Compute relatedness between samples
    #[clap(arg_required_else_help = true)]
    Relate {
        /// Combined file of STR calls from inquiSTR combine command
        #[clap(value_parser, required = true)]
        combined: PathBuf,

        /// Output file for relatedness matrix
        #[clap(short, long, value_parser, required = true)]
        output: PathBuf,

        /// Number of threads to use for parallel processing
        #[clap(short, long, value_parser, default_value_t = 1)]
        threads: usize,

        /// Minimum genomic distance (in bp) between loci used for relatedness
        /// (thins highly correlated nearby STRs to reduce LD-driven inflation).
        /// Supports K/M suffixes (e.g. 100k, 5M).
        #[clap(long, value_parser = parse_spacing, default_value_t = 100_000)]
        min_spacing: u32,

        /// Tolerance for allele length matching in IBS (bp). Default: 1.
        #[clap(long, value_parser, default_value_t = 1)]
        tolerance: u32,
    },
    /// Optimize batch_size and thread count for your system and dataset
    #[clap(arg_required_else_help = true)]
    OptimizeCall {
        /// BAM/CRAM file to optimize parameters for
        #[clap(value_parser, required = true)]
        bam: PathBuf,

        /// Bed file with region(s) to test
        #[clap(short = 'R', long, value_parser)]
        region_file: Option<PathBuf>,

        /// Use a predefined TR catalog (pathogenic, adotto, trexplorer, or codis), downloaded and cached on first use
        #[clap(long, value_parser)]
        preset: Option<repeats::TRPreset>,

        /// Reference fasta for CRAM decoding
        #[clap(long, value_parser)]
        reference: Option<String>,

        /// Minimum number of threads to test
        #[clap(long, value_parser, default_value_t = 1)]
        min_threads: usize,

        /// Maximum number of threads to test (default: number of CPUs, capped at 16)
        #[clap(long, value_parser)]
        max_threads: Option<usize>,

        /// Batch sizes to test (comma-separated, in KB)
        #[clap(long, value_parser, value_delimiter = ',', default_values_t = vec![5, 10, 20, 30, 50])]
        batch_sizes: Vec<u32>,

        /// Number of repetitions per configuration (for statistical stability)
        #[clap(long, value_parser, default_value_t = 3)]
        repeats: usize,

        /// Output directory for results and plots
        #[clap(short, long, value_parser, default_value = "optimize_results")]
        output: PathBuf,
    },
    /// Join a published population table to a local catalog, producing an auditable mapping
    #[clap(arg_required_else_help = true)]
    Annotate {
        /// Published locus statistics table (e.g. from the Zenodo release)
        #[clap(long = "plvi", value_parser, required = true)]
        table: PathBuf,

        /// BED catalog the local calls were made against
        #[clap(long, value_parser, required = true)]
        catalog: PathBuf,

        /// Output mapping file
        #[clap(long = "out", short, value_parser, required = true)]
        output: PathBuf,

        /// Which quantity the imported table describes. `lps` is the published PLVI axis;
        /// `length` is the axis inquiSTR measures. They are not interchangeable.
        #[clap(long, value_enum, value_parser)]
        axis: Option<annotate::Axis>,

        /// Genome build of the local catalog
        #[clap(long, value_parser, default_value = "GRCh38")]
        build: String,

        /// Minimum reciprocal overlap for a non-exact match
        #[clap(long, value_parser, default_value_t = 0.5)]
        min_overlap: f64,

        /// Refuse to write a mapping if fewer than this fraction of catalog loci map
        #[clap(long, value_parser, default_value_t = 0.5)]
        min_match_rate: f64,

        /// Minimum loci per motif-length bin when ranking imported values
        #[clap(long, value_parser, default_value_t = 1000)]
        min_bin_size: usize,
    },
    /// Rank outlier calls per sample using locus-level evidence
    #[clap(arg_required_else_help = true)]
    Prioritize {
        /// Outlier calls produced by `inquiSTR outlier`
        #[clap(value_parser, required = true)]
        calls: PathBuf,

        /// Locus statistics table produced by `inquiSTR varindex`
        #[clap(long, value_parser, required = true)]
        index: PathBuf,

        /// Optional external annotation mapping produced by `inquiSTR annotate`
        #[clap(long, value_parser)]
        annotation: Option<PathBuf>,

        /// Output file; writes to stdout when omitted
        #[clap(short, long, value_parser)]
        output: Option<PathBuf>,

        /// Keep loci in the top percent by variability index
        #[clap(long, value_parser, default_value_t = 5.0)]
        top_index_pct: f64,

        /// Keep at most this many candidates per sample; 0 keeps all
        #[clap(long, value_parser, default_value_t = 0)]
        top_n: usize,

        /// Drop alleles longer than this multiple of the locus reference length; 0 disables.
        /// Very large multiples are usually alignment artifacts rather than repeats.
        #[clap(long, value_parser, default_value_t = 0.0)]
        max_fold: f64,

        /// Require the locus to have at least this many called alleles
        #[clap(long, value_parser, default_value_t = 0)]
        min_locus_alleles: usize,

        /// Flag samples producing more than this multiple of the cohort median call count;
        /// 0 disables
        #[clap(long, value_parser, default_value_t = 5.0)]
        sample_outlier_factor: f64,

        /// Write the filtering funnel to this file as well as to stderr
        #[clap(long, value_parser)]
        funnel: Option<PathBuf>,
    },
    /// Rank loci where several members of one group carry an outlier allele
    #[clap(arg_required_else_help = true)]
    Recurrent {
        /// Outlier calls produced by `inquiSTR outlier`. Run the scan with --max-exceedance at
        /// least as high as the number of carriers you want to be able to see, minus one.
        #[clap(value_parser, required = true)]
        calls: PathBuf,

        /// Two tab-separated columns, sample and group, with every scanned sample listed. The
        /// samples in this file are the cohort the enrichment is computed against.
        #[clap(long, value_parser, required = true)]
        groups: PathBuf,

        /// Output file; writes to stdout when omitted. A .gz suffix compresses the output
        #[clap(short, long, value_parser)]
        output: Option<PathBuf>,

        /// Report a locus for a group when at least this many group members are carriers
        #[clap(long, value_parser, default_value_t = 2)]
        min_carriers: usize,

        /// Count a call as a carrier only when its score exceeds this many repeat units
        #[clap(long, value_parser, default_value_t = 0.0)]
        min_units: f64,

        /// Comma-separated groups counted in the cohort but not reported as the group of
        /// interest, such as controls or samples without a label
        #[clap(long, value_parser, value_delimiter = ',')]
        background: Vec<String>,
    },
    /// Summarise a combined file per locus and compute the length-variability index
    #[clap(arg_required_else_help = true)]
    Varindex {
        /// Combined file of calls
        #[clap(value_parser, required = true)]
        combined: PathBuf,

        /// Output locus statistics file
        #[clap(short, long, value_parser, required = true)]
        output: PathBuf,

        /// Number of threads to use
        #[clap(short = 't', long, value_parser, default_value_t = 1)]
        threads: usize,

        /// Minimum number of loci a motif-length bin must hold before loci in it can be ranked.
        /// Adjacent motif lengths are merged until this is met, so that no locus is ranked
        /// against a group too small to be meaningful.
        #[clap(long, value_parser, default_value_t = 1000)]
        min_bin_size: usize,

        /// Minimum number of called alleles a locus needs before it is assigned an index
        #[clap(long, value_parser, default_value_t = 10)]
        min_alleles: usize,

        /// Temporary directory for intermediate files (default: alongside the output)
        #[clap(long, value_parser)]
        tmpdir: Option<PathBuf>,
    },
    /// Convert VCF files to inquiSTR format
    #[clap(arg_required_else_help = true)]
    Convert {
        /// VCF file(s) to convert (can be compressed). Single sample VCF produces individual_call file, multiple samples or multiple VCFs produce combined_call file. The genotyper (TRGT or LongTR) is auto-detected from the VCF header.
        #[clap(value_parser, required = true)]
        vcf: Vec<PathBuf>,
    },
}

fn main() {
    env_logger::init();
    let args = Cli::parse();
    info!("Collected arguments");
    match args.command {
        Commands::Call {
            bam,
            region,
            region_file,
            preset,
            minlen,
            support,
            threads,
            unphased,
            require_spanning,
            noextend,
            sample_name,
            reference,
            max_locus,
            batch_size,
            vcf,
            imbalance,
            haploid,
        } => {
            if let Err(e) = call::genotype_repeats(
                bam,
                repeats::TargetConfig { region, region_file, preset, max_locus },
                call::GenotypeConfig {
                    minlen,
                    support,
                    unphased,
                    require_spanning,
                    no_extend: noextend,
                    imbalance,
                    haploid: haploid.map(|s| s.split(',').map(|c| c.trim().to_string()).collect()),
                },
                call::ProcessingConfig { threads, batch_size_kb: batch_size, output_vcf: vcf },
                sample_name,
                reference,
                true, // show_progress
            ) {
                eprintln!("ERROR: {}", e.message);
                std::process::exit(1);
            }
        }
        Commands::Batch { common, mode, str_args, unmapped_args } => {
            // Smart default: if parallel_samples not specified, set it equal to threads
            // This gives optimal CRAM performance (N samples in parallel, 1 thread each)
            let parallel_samples = common.parallel_samples.unwrap_or(common.threads);

            let batch_config = batch_process::BatchConfig {
                manifest: common.manifest,
                output: common.output,
                save_individual: common.save_individual,
                tmpdir: common.tmpdir,
                resume: common.resume,
                dry_run: common.dry_run,
                keep_going: common.keep_going,
                reference: common.reference,
                parallel_samples,
                profile: common.profile,
                skip_validation: common.skip_validation,
            };

            let batch_mode = if mode.unmapped {
                batch_process::BatchMode::UnmappedKmer {
                    unmapped_config: batch_process::UnmappedConfig {
                        klength: unmapped_args.klength,
                        target_kmer: unmapped_args.target_kmer,
                        combine_revcomp: unmapped_args.combine_revcomp,
                    },
                    processing_config: call::ProcessingConfig {
                        threads: common.threads,
                        batch_size_kb: str_args.batch_size,
                        output_vcf: false,
                    },
                }
            } else {
                batch_process::BatchMode::StrGenotyping {
                    target_config: repeats::TargetConfig {
                        region: str_args.region,
                        region_file: str_args.region_file,
                        preset: str_args.preset,
                        max_locus: str_args.max_locus,
                    },
                    genotype_config: call::GenotypeConfig {
                        minlen: str_args.minlen,
                        support: str_args.support,
                        unphased: str_args.unphased,
                        require_spanning: str_args.require_spanning,
                        no_extend: str_args.noextend,
                        imbalance: str_args.imbalance,
                        haploid: str_args
                            .haploid
                            .map(|s| s.split(',').map(|c| c.trim().to_string()).collect()),
                    },
                    processing_config: call::ProcessingConfig {
                        threads: common.threads,
                        batch_size_kb: str_args.batch_size,
                        output_vcf: false,
                    },
                }
            };

            batch_process::batch_process(batch_config, batch_mode);
        }
        Commands::Combine { calls, threads } => {
            combine::combine(calls, threads);
        }
        Commands::Filter {
            input,
            minlen,
            minchange,
            bed,
            call_rate,
            min_cv,
            samples,
            drop_samples,
        } => {
            filter::filter(input, minlen, minchange, bed, call_rate, min_cv, samples, drop_samples);
        }
        Commands::Outlier {
            combined,
            minsize,
            zscore,
            method,
            zygosity,
            max_exceedance,
            min_units,
            related,
            report_dropout,
            min_call_rate,
            regions,
            output,
            sample,
            threads,
            count,
        } => {
            if !combined.exists() {
                eprintln!("ERROR: Combined file does not exist: {}", combined.display());
                std::process::exit(1);
            }
            if count.is_some() {
                eprintln!(
                    "Warning: --count is no longer produced by outlier; per-sample counts are \
                     part of the prioritize funnel report."
                );
            }
            // Kmer frequency files are a different data shape - one value per sample, no
            // alleles and no motif - and still use the original scan and output format.
            if filetype::is_kmer_file(&combined) {
                let legacy = match method {
                    outlier_methods::Method::Zscore => outlier::Method::Zscore,
                    outlier_methods::Method::Dbscan => outlier::Method::Dbscan,
                    other => {
                        eprintln!(
                            "ERROR: --method {} is not available for kmer frequency files; \
                             use zscore or dbscan.",
                            other.as_str()
                        );
                        std::process::exit(1);
                    }
                };
                eprintln!("Note: kmer frequency input detected; using the original output format.");
                let subset = sample.map(|s| utils::parse_sample_input(&s));
                outlier::outlier(combined, minsize, zscore as f32, legacy, subset, threads, count);
                return;
            }
            let samples = sample.map(|s| utils::parse_sample_input(&s));
            outlier_scan::scan(outlier_scan::ScanConfig {
                combined,
                output,
                method,
                threads,
                zygosity,
                max_exceedance,
                zscore,
                min_units,
                minsize,
                samples,
                related,
                report_dropout,
                min_call_rate,
                regions,
            });
        }
        Commands::Query { combined, region } => {
            query::query(combined, region);
        }
        Commands::Histogram { combined, region } => {
            histogram::histogram(combined, region);
        }
        Commands::Association {
            input,
            phenocovar,
            phenotype,
            out,
            str_mode,
            outcometype,
            covnames,
            missing_cutoff,
            minimal_length,
            threads,
            binary_order,
            quiet,
            sort,
            plot,
        } => {
            assoc::run_association(
                input,
                phenocovar,
                phenotype,
                out,
                str_mode,
                outcometype,
                covnames,
                missing_cutoff,
                minimal_length,
                threads,
                binary_order,
                quiet,
                sort,
                plot,
            );
        }

        Commands::Plot { combined, sampleinfo, condition, region, min, max, output } => {
            plot::plot(combined, sampleinfo, condition, region, min, max, output)
        }
        Commands::Pca { combined, output, components, threads, aggregation, scores } => {
            if !combined.exists() {
                eprintln!("ERROR: Combined file does not exist: {}", combined.display());
                std::process::exit(1);
            }
            pca::pca(combined, output, components, threads, aggregation, scores);
        }
        Commands::Unmapped {
            bam,
            klength,
            sample_name,
            reference,
            threads,
            target_kmer,
            combine_revcomp,
        } => {
            if let Err(e) = unmapped::count_unmapped_kmers(
                bam,
                klength,
                sample_name,
                reference,
                threads,
                target_kmer,
                combine_revcomp,
                true, // show_progress
            ) {
                eprintln!("ERROR: {}", e.message);
                std::process::exit(1);
            }
        }
        Commands::Benchmark {
            test,
            truth,
            mode,
            plot,
            max_plot_length,
            tier1,
            diff_out,
            max_locus,
            nonzero,
            tolerance,
            match_overlap,
            min_reciprocal_overlap,
        } => {
            // Validate tolerance parameter
            if tolerance < 1 {
                eprintln!("Error: Tolerance must be at least 1 bp (got {})", tolerance);
                std::process::exit(1);
            }

            if !(0.0..=1.0).contains(&min_reciprocal_overlap) {
                eprintln!(
                    "Error: --min-reciprocal-overlap must be between 0 and 1 (got {})",
                    min_reciprocal_overlap
                );
                std::process::exit(1);
            }

            benchmark::benchmark(
                test,
                truth,
                mode,
                plot,
                max_plot_length,
                tier1,
                diff_out,
                max_locus,
                nonzero,
                tolerance,
                match_overlap,
                min_reciprocal_overlap,
            );
        }
        Commands::Relate { combined, output, threads, min_spacing, tolerance } => {
            relate::compute_relatedness(combined, output, threads, min_spacing, tolerance);
        }
        Commands::OptimizeCall {
            bam,
            region_file,
            preset,
            reference,
            min_threads,
            max_threads,
            batch_sizes,
            repeats,
            output,
        } => {
            // Determine max_threads if not specified, capped at 16
            let max_threads = max_threads.unwrap_or_else(|| {
                std::thread::available_parallelism()
                    .map(|n| n.get())
                    .unwrap_or(1)
                    .min(16)
            });

            // Validate inputs
            if !bam.exists() {
                eprintln!("ERROR: BAM/CRAM file does not exist: {}", bam.display());
                std::process::exit(1);
            }

            if region_file.is_none() && preset.is_none() {
                eprintln!("ERROR: Must specify either --region-file or --preset");
                std::process::exit(1);
            }

            eprintln!("Starting optimization benchmark...\n");

            match optimize::optimize_parameters(
                bam,
                repeats::TargetConfig { region: None, region_file, preset, max_locus: None },
                reference,
                min_threads,
                max_threads,
                batch_sizes,
                repeats,
                &output,
            ) {
                Ok(recommendation) => {
                    eprintln!("\n✓ Optimization complete!");
                    eprintln!("\nRecommended command:");
                    eprintln!(
                        "  inquiSTR call <input> -R <regions> --threads {} --batch-size {}",
                        recommendation.threads, recommendation.batch_size
                    );
                    eprintln!("\nVisualization files saved in: {}", output.display());
                }
                Err(e) => {
                    eprintln!("ERROR: Optimization failed: {}", e);
                    std::process::exit(1);
                }
            }
        }
        Commands::Annotate {
            table,
            catalog,
            output,
            axis,
            build,
            min_overlap,
            min_match_rate,
            min_bin_size,
        } => {
            annotate::annotate(annotate::AnnotateConfig {
                table,
                catalog,
                output,
                axis,
                build,
                min_overlap,
                min_match_rate,
                min_bin_size,
            });
        }
        Commands::Prioritize {
            calls,
            index,
            annotation,
            output,
            top_index_pct,
            top_n,
            max_fold,
            min_locus_alleles,
            sample_outlier_factor,
            funnel,
        } => {
            prioritize::prioritize(prioritize::PrioritizeConfig {
                calls,
                index,
                annotation,
                output,
                top_index_pct,
                top_n,
                max_fold,
                min_locus_alleles,
                sample_outlier_factor,
                funnel,
            });
        }
        Commands::Recurrent { calls, groups, output, min_carriers, min_units, background } => {
            recurrent::recurrent(recurrent::RecurrentConfig {
                calls,
                groups,
                output,
                min_carriers,
                min_units,
                background,
            });
        }
        Commands::Varindex { combined, output, threads, min_bin_size, min_alleles, tmpdir } => {
            varindex::varindex(varindex::VarIndexConfig {
                combined,
                output,
                threads,
                min_bin_size,
                min_alleles,
                tmpdir,
            });
        }
        Commands::Convert { vcf } => {
            if let Err(e) = convert::convert_vcf(vcf) {
                eprintln!("ERROR: {}", e.message);
                std::process::exit(1);
            }
        }
    }
}

#[cfg(test)]
#[ctor::ctor(unsafe)]
fn init() {
    env_logger::init();
}

#[test]
fn minlen_defaults_to_two_for_call_and_batch() {
    use clap::CommandFactory;
    let cmd = Cli::command();
    for name in ["call", "batch"] {
        let sub = cmd.find_subcommand(name).unwrap();
        let minlen = sub
            .get_arguments()
            .find(|a| a.get_id() == "minlen")
            .unwrap();
        let default = minlen.get_default_values().first().unwrap();
        assert_eq!(default.to_str().unwrap(), "2", "--minlen default for {name}");
    }
}

#[test]
fn verify_app() {
    use clap::CommandFactory;
    Cli::command().debug_assert()
}
