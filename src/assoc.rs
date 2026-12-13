use rayon::prelude::*;
use std::io::{BufRead, BufWriter, Write};
use std::path::PathBuf;

/// Run native Rust association testing for STR or kmer frequency data.
#[allow(clippy::too_many_arguments)]
pub fn run_association(
    input: PathBuf,
    phenocovar: PathBuf,
    phenotype: String,
    out: PathBuf,
    str_mode: String,
    outcometype: String,
    covnames: Option<String>,
    missing_cutoff: f64,
    minimal_length: Option<f64>,
    threads: usize,
    binary_order: Option<String>,
    quiet: bool,
    sort: bool,
    plot: Option<PathBuf>,
) {
    // Validate arguments
    if !input.exists() {
        eprintln!("ERROR: Input file does not exist: {}", input.display());
        std::process::exit(1);
    }
    if !phenocovar.exists() {
        eprintln!("ERROR: Phenotype file does not exist: {}", phenocovar.display());
        std::process::exit(1);
    }
    if !(0.0..=1.0).contains(&missing_cutoff) {
        eprintln!("ERROR: missing_cutoff must be between 0 and 1");
        std::process::exit(1);
    }
    if outcometype != "binary" && outcometype != "continuous" {
        eprintln!("ERROR: outcometype must be 'binary' or 'continuous'");
        std::process::exit(1);
    }
    if outcometype == "binary" && binary_order.is_none() {
        eprintln!("ERROR: --binary-order is required for binary outcomes");
        std::process::exit(1);
    }

    // Detect input type
    let input_type = detect_input_type(&input);

    if input_type == InputType::Str && !["MEAN", "MAX", "MIN"].contains(&str_mode.as_str()) {
        eprintln!("ERROR: --str-mode must be MEAN, MAX, or MIN for STR data");
        std::process::exit(1);
    }

    // Parse binary levels
    let binary_levels: Option<Vec<String>> = binary_order.as_ref().map(|bo| {
        bo.split(',')
            .map(|s| s.trim().to_string())
            .filter(|s| !s.is_empty())
            .collect()
    });

    // Prepare phenotype data
    let pheno =
        prepare_phenotype_data(&phenocovar, &phenotype, &covnames, binary_levels.as_deref(), quiet);

    if !quiet {
        eprintln!("Loaded {} samples with phenotype data", pheno.sample_ids.len());
    }

    // Parse header and extract sample names
    let file = crate::utils::reader(&input.to_string_lossy());
    let mut lines = file.lines();
    let header_line = crate::utils::skip_metadata_lines(&mut lines, &input.to_string_lossy());
    let (sample_names, input_type_confirmed) = parse_header(&header_line, &input_type);

    if !quiet {
        eprintln!("Found {} samples in input file", sample_names.len());
        eprintln!("Input type: {}", input_type_confirmed);
    }

    // Build sample index mapping: input column position -> pheno row index
    let sample_mapping: Vec<Option<usize>> = sample_names
        .iter()
        .map(|name| pheno.sample_ids.iter().position(|s| s == name))
        .collect();

    // Count overlapping samples
    let overlap_count = sample_mapping.iter().filter(|m| m.is_some()).count();
    if overlap_count == 0 {
        eprintln!("ERROR: No overlapping samples between input file and phenotype file.");
        if sample_names.len() <= 10 {
            eprintln!("  Sample IDs in input file: {:?}", sample_names);
        } else {
            eprintln!("  First 10 sample IDs in input file: {:?}", &sample_names[..10]);
            eprintln!("  ({} total)", sample_names.len());
        }
        if pheno.sample_ids.len() <= 10 {
            eprintln!("  Sample IDs in phenotype file: {:?}", pheno.sample_ids);
        } else {
            eprintln!("  First 10 sample IDs in phenotype file: {:?}", &pheno.sample_ids[..10]);
            eprintln!("  ({} total)", pheno.sample_ids.len());
        }
        std::process::exit(1);
    }
    if !quiet {
        eprintln!("{} samples overlap between input and phenotype files", overlap_count);
    }

    // Pre-compute total phenotyped count (constant across variants)
    let total_phenotyped = overlap_count;

    // Read all variant lines
    let variant_lines: Vec<String> = lines.map_while(Result::ok).collect();
    let total_variants = variant_lines.len();

    if !quiet {
        eprintln!("Processing {} variants...", total_variants);
    }

    // Set up thread pool
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .expect("Failed to build thread pool");

    // Process variants in parallel
    let results: Vec<VariantOutcome> = pool.install(|| {
        variant_lines
            .par_iter()
            .map(|line| {
                process_variant_line(
                    line,
                    &sample_names,
                    &sample_mapping,
                    &pheno,
                    &str_mode,
                    &outcometype,
                    missing_cutoff,
                    minimal_length,
                    &input_type_confirmed,
                    total_phenotyped,
                )
            })
            .collect()
    });

    // Collect tested variants; count those whose model could not be fitted
    let mut valid_results: Vec<VariantResult> = Vec::new();
    let mut fit_failed = 0usize;
    for outcome in results {
        match outcome {
            VariantOutcome::Tested(r) => valid_results.push(*r),
            VariantOutcome::Filtered => {}
            VariantOutcome::FitFailed => fit_failed += 1,
        }
    }
    let variants_written = valid_results.len();
    let firth_count = valid_results.iter().filter(|r| r.firth).count();

    if !quiet {
        let pass_rate = if total_variants > 0 {
            (variants_written as f64 / total_variants as f64 * 100.0) as u32
        } else {
            0
        };
        eprintln!(
            "Processed {} variants, {} passed filters ({}% pass rate)",
            total_variants, variants_written, pass_rate
        );
        if outcometype == "binary" {
            eprintln!(
                "{} variants showed separation and were tested with Firth's penalised regression (Firth column)",
                firth_count
            );
        }
    }
    if fit_failed > 0 {
        // Not hidden in the pass rate: these passed the filters but could not be tested
        eprintln!(
            "Warning: {} variants passed the filters but the model could not be fitted; they are not in the output",
            fit_failed
        );
    }

    // Add Bonferroni correction
    let n_tests = variants_written;
    for r in &mut valid_results {
        r.pvalue_bonf = Some((r.pvalue * n_tests as f64).min(1.0));
    }

    // Sort if requested
    if sort {
        valid_results.sort_by(|a, b| {
            a.pvalue
                .partial_cmp(&b.pvalue)
                .unwrap_or(std::cmp::Ordering::Equal)
        });
    }

    // Write output
    write_results(&out, &valid_results, &outcometype, binary_levels.as_deref(), quiet);

    if !quiet {
        let bonf_sig = valid_results
            .iter()
            .filter(|r| r.pvalue_bonf.unwrap_or(1.0) < 0.05)
            .count();
        eprintln!("Bonferroni significant (p < 0.05): {}", bonf_sig);
        eprintln!("Results written to: {}", out.display());
    }

    // Generate Manhattan plot if requested
    if let Some(plot_path) = plot {
        write_manhattan_plot(&valid_results, &plot_path, quiet);
    }
}

// ---------------------------------------------------------------------------
// Input type detection
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq, Eq)]
enum InputType {
    Str,
    Kmer,
}

impl std::fmt::Display for InputType {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            InputType::Str => write!(f, "STR"),
            InputType::Kmer => write!(f, "kmer"),
        }
    }
}

fn detect_input_type(path: &std::path::Path) -> InputType {
    let file = crate::utils::reader(&path.to_string_lossy());
    for line_result in file.lines() {
        let line = line_result.expect("Error reading input file");
        if line.starts_with('#') {
            if line.contains("file_type=kmer") || line.contains("file_type = kmer") {
                return InputType::Kmer;
            }
            if line.contains("file_type=call") || line.contains("file_type = call") {
                return InputType::Str;
            }
            continue;
        }
        // First non-metadata line is the header
        let first_field = line.split('\t').next().unwrap_or("");
        return match first_field {
            "kmer" => InputType::Kmer,
            "chromosome" => InputType::Str,
            _ => {
                eprintln!(
                    "ERROR: Unrecognized file format. Expected 'kmer' or 'chromosome' as first column, got: {}",
                    first_field
                );
                std::process::exit(1);
            }
        };
    }
    eprintln!("ERROR: Empty input file");
    std::process::exit(1);
}

// ---------------------------------------------------------------------------
// Header parsing
// ---------------------------------------------------------------------------

fn parse_header(header_line: &str, _expected_type: &InputType) -> (Vec<String>, InputType) {
    let fields: Vec<&str> = header_line.trim().split('\t').collect();

    match fields.first().copied() {
        Some("kmer") => {
            let sample_names: Vec<String> = fields[1..].iter().map(|s| s.to_string()).collect();
            (sample_names, InputType::Kmer)
        }
        Some("chromosome") => {
            if fields.len() < 5 {
                eprintln!("ERROR: STR file must have at least 5 columns");
                std::process::exit(1);
            }
            if fields[1] != "begin" || fields[2] != "end" {
                eprintln!("ERROR: Expected 'begin' and 'end' as columns 2 and 3");
                std::process::exit(1);
            }
            let sample_cols = &fields[4..];
            if !sample_cols.len().is_multiple_of(2) {
                eprintln!("ERROR: Must have even number of sample columns (H1/H2 pairs)");
                std::process::exit(1);
            }
            let n_samples = sample_cols.len() / 2;
            let mut sample_names = Vec::with_capacity(n_samples);
            for i in 0..n_samples {
                let h1_col = sample_cols[i * 2];
                let h2_col = sample_cols[i * 2 + 1];
                if !h1_col.ends_with("_H1") || !h2_col.ends_with("_H2") {
                    eprintln!(
                        "ERROR: Expected _H1/_H2 suffixed columns, got: {} / {}",
                        h1_col, h2_col
                    );
                    std::process::exit(1);
                }
                let name_h1 = h1_col.strip_suffix("_H1").unwrap();
                let name_h2 = h2_col.strip_suffix("_H2").unwrap();
                if name_h1 != name_h2 {
                    eprintln!("ERROR: H1/H2 pair mismatch: {} vs {}", name_h1, name_h2);
                    std::process::exit(1);
                }
                sample_names.push(name_h1.to_string());
            }
            (sample_names, InputType::Str)
        }
        _ => {
            eprintln!(
                "ERROR: Expected 'kmer' or 'chromosome' as first column, got: {}",
                fields.first().unwrap_or(&"<empty>")
            );
            std::process::exit(1);
        }
    }
}

// ---------------------------------------------------------------------------
// Phenotype data
// ---------------------------------------------------------------------------

struct PhenotypeData {
    /// Sample IDs in order
    sample_ids: Vec<String>,
    /// Phenotype values (0/1 for binary, continuous for continuous)
    phenotype_values: Vec<f64>,
    /// Covariate matrix: rows = samples, cols = expanded covariates
    /// Categorical covariates are dummy-encoded (N-1 columns per N levels)
    covariate_matrix: Vec<Vec<f64>>,
    /// Expanded covariate column names (e.g. "sex_M", "pop_EUR", "pop_AFR")
    covariate_names: Vec<String>,
    /// For binary: the two level names
    binary_levels: Option<Vec<String>>,
}

fn prepare_phenotype_data(
    phenocovar: &std::path::Path,
    phenotype_col: &str,
    covnames: &Option<String>,
    binary_levels: Option<&[String]>,
    quiet: bool,
) -> PhenotypeData {
    let file = crate::utils::reader(&phenocovar.to_string_lossy());
    let mut lines_iter = file.lines();

    // Read header
    let header = lines_iter
        .next()
        .expect("Phenotype file is empty")
        .expect("Error reading phenotype file");
    let header_fields: Vec<String> = header
        .trim()
        .split('\t')
        .map(|s| s.trim().to_string())
        .collect();

    if header_fields.len() < 2 {
        eprintln!("ERROR: Phenotype file must have at least 2 columns (sample ID + phenotype)");
        std::process::exit(1);
    }

    let _sample_id_col_name = &header_fields[0];
    let pheno_col_idx = header_fields
        .iter()
        .position(|h| h == phenotype_col)
        .unwrap_or_else(|| {
            eprintln!(
                "ERROR: Phenotype column '{}' not found in phenotype file. Available columns: {}",
                phenotype_col,
                header_fields.join(", ")
            );
            std::process::exit(1);
        });

    // Parse covariate names
    let cov_names: Vec<String> = covnames
        .as_ref()
        .map(|c| {
            c.split(',')
                .map(|s| s.trim().to_string())
                .filter(|s| !s.is_empty())
                .collect()
        })
        .unwrap_or_default();

    let cov_indices: Vec<usize> = cov_names
        .iter()
        .map(|name| {
            header_fields.iter().position(|h| h == name).unwrap_or_else(|| {
                eprintln!(
                    "ERROR: Covariate column '{}' not found in phenotype file. Available columns: {}",
                    name,
                    header_fields.join(", ")
                );
                std::process::exit(1);
            })
        })
        .collect();

    let mut sample_ids = Vec::new();
    let mut pheno_values = Vec::new();
    let mut raw_covariates: Vec<Vec<String>> = Vec::new(); // rows of raw string values

    for (line_num, line_result) in lines_iter.enumerate() {
        let line = line_result.expect("Error reading phenotype file");
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        let fields: Vec<&str> = trimmed.split('\t').collect();
        if fields.len() <= pheno_col_idx {
            eprintln!(
                "ERROR: Line {} in phenotype file has {} columns, but phenotype column '{}' is at index {}",
                line_num + 2,
                fields.len(),
                phenotype_col,
                pheno_col_idx + 1
            );
            std::process::exit(1);
        }

        let sample_id = fields[0].trim().to_string();
        let pheno_str = fields[pheno_col_idx].trim();

        // Skip samples with missing phenotype (NA/NaN/empty) — this is expected
        if pheno_str.is_empty()
            || pheno_str.eq_ignore_ascii_case("na")
            || pheno_str.eq_ignore_ascii_case("nan")
        {
            continue;
        }

        // For binary: filter to only samples in binary_levels, encode as 0/1
        if let Some(levels) = binary_levels {
            if !levels.iter().any(|l| l == pheno_str) {
                eprintln!(
                    "ERROR: Sample '{}' has phenotype value '{}' which is not in --binary-order '{}'. \
                     All non-missing phenotype values must match one of the specified binary levels.",
                    sample_id,
                    pheno_str,
                    levels.join(",")
                );
                std::process::exit(1);
            }
            let pheno_val = if pheno_str == levels[0] { 0.0 } else { 1.0 };
            pheno_values.push(pheno_val);
        } else {
            // Continuous phenotype
            let pheno_val: f64 = match pheno_str.parse() {
                Ok(v) => v,
                Err(_) => {
                    eprintln!(
                        "ERROR: Sample '{}' has non-numeric phenotype value '{}' for continuous outcome",
                        sample_id, pheno_str
                    );
                    std::process::exit(1);
                }
            };
            pheno_values.push(pheno_val);
        }

        // Collect raw covariate strings
        let mut cov_row = Vec::with_capacity(cov_indices.len());
        for (cov_i, &ci) in cov_indices.iter().enumerate() {
            if ci >= fields.len() {
                eprintln!(
                    "ERROR: Sample '{}' is missing covariate column '{}' (line has {} columns, need column {})",
                    sample_id,
                    cov_names[cov_i],
                    fields.len(),
                    ci + 1
                );
                std::process::exit(1);
            }
            let val_str = fields[ci].trim();
            if val_str.is_empty()
                || val_str.eq_ignore_ascii_case("na")
                || val_str.eq_ignore_ascii_case("nan")
            {
                eprintln!(
                    "ERROR: Sample '{}' has missing value for covariate '{}'",
                    sample_id, cov_names[cov_i]
                );
                std::process::exit(1);
            }
            cov_row.push(val_str.to_string());
        }

        sample_ids.push(sample_id);
        raw_covariates.push(cov_row);
    }

    if sample_ids.is_empty() {
        // Re-read the file to collect all sample IDs (first column) for diagnostics
        let diag_file = crate::utils::reader(&phenocovar.to_string_lossy());
        let mut diag_lines = diag_file.lines();
        diag_lines.next(); // skip header
        let all_ids: Vec<String> = diag_lines
            .map_while(Result::ok)
            .filter_map(|l| l.split('\t').next().map(|s| s.trim().to_string()))
            .filter(|s| !s.is_empty())
            .collect();
        eprintln!("ERROR: No valid samples found in phenotype file after filtering.");
        eprintln!("  Possible causes:");
        eprintln!("    - All phenotype values are missing (NA/NaN/empty)");
        eprintln!("    - The phenotype file may not be tab-separated");
        if all_ids.len() <= 10 {
            eprintln!("  Sample IDs in phenotype file: {:?}", all_ids);
        } else {
            eprintln!("  First 10 sample IDs in phenotype file: {:?}", &all_ids[..10]);
            eprintln!("  ({} total)", all_ids.len());
        }
        std::process::exit(1);
    }

    // Validate binary groups
    if let Some(levels) = binary_levels {
        let n_group0 = pheno_values.iter().filter(|&&v| v == 0.0).count();
        let n_group1 = pheno_values.iter().filter(|&&v| v == 1.0).count();
        if n_group0 < 2 || n_group1 < 2 {
            eprintln!(
                "ERROR: Insufficient samples in binary groups. {} has {} samples, {} has {} samples. Need at least 2 per group.",
                levels[0], n_group0, levels[1], n_group1
            );
            std::process::exit(1);
        }
        if !quiet {
            eprintln!(
                "Sample counts per group: {} = {}, {} = {}",
                levels[0], n_group0, levels[1], n_group1
            );
        }
    }

    // Encode covariates: numeric covariates stay as-is, categorical get dummy-encoded
    let (cov_matrix, expanded_cov_names) = encode_covariates(&raw_covariates, &cov_names, quiet);

    PhenotypeData {
        sample_ids,
        phenotype_values: pheno_values,
        covariate_matrix: cov_matrix,
        covariate_names: expanded_cov_names,
        binary_levels: binary_levels.map(|l| l.to_vec()),
    }
}

/// Encode covariates into a numeric matrix.
/// Numeric covariates are kept as-is. Categorical covariates (non-numeric) are
/// dummy-encoded using N-1 indicator columns (the first level is the reference).
fn encode_covariates(
    raw: &[Vec<String>],
    cov_names: &[String],
    quiet: bool,
) -> (Vec<Vec<f64>>, Vec<String>) {
    if cov_names.is_empty() || raw.is_empty() {
        return (vec![Vec::new(); raw.len()], Vec::new());
    }

    let n_cov = cov_names.len();
    let n_samples = raw.len();

    // Determine which covariates are numeric vs categorical
    let is_numeric: Vec<bool> = (0..n_cov)
        .map(|j| raw.iter().all(|row| row[j].parse::<f64>().is_ok()))
        .collect();

    // For categorical covariates, collect sorted unique levels
    let cat_levels: Vec<Option<Vec<String>>> = (0..n_cov)
        .map(|j| {
            if is_numeric[j] {
                None
            } else {
                let mut levels: Vec<String> = raw.iter().map(|row| row[j].clone()).collect();
                levels.sort();
                levels.dedup();
                Some(levels)
            }
        })
        .collect();

    // Build expanded column names
    let mut expanded_names = Vec::new();
    for j in 0..n_cov {
        if is_numeric[j] {
            expanded_names.push(cov_names[j].clone());
        } else {
            let levels = cat_levels[j].as_ref().unwrap();
            if !quiet {
                eprintln!(
                    "Covariate '{}' is categorical with {} levels (reference: '{}')",
                    cov_names[j],
                    levels.len(),
                    levels[0]
                );
            }
            // Skip the first level (reference), create a column for each remaining level
            for level in &levels[1..] {
                expanded_names.push(format!("{}_{}", cov_names[j], level));
            }
        }
    }

    // Build numeric matrix
    let mut matrix = Vec::with_capacity(n_samples);
    for row in raw {
        let mut numeric_row = Vec::with_capacity(expanded_names.len());
        for j in 0..n_cov {
            if is_numeric[j] {
                numeric_row.push(row[j].parse::<f64>().unwrap());
            } else {
                let levels = cat_levels[j].as_ref().unwrap();
                // One-hot for levels[1..], reference level gets all zeros
                for level in &levels[1..] {
                    numeric_row.push(if row[j] == *level { 1.0 } else { 0.0 });
                }
            }
        }
        matrix.push(numeric_row);
    }

    (matrix, expanded_names)
}

// ---------------------------------------------------------------------------
// Variant result
// ---------------------------------------------------------------------------

struct VariantResult {
    variant_id: String,
    effect: f64, // OR for binary, Beta for continuous
    effect_l95: f64,
    effect_u95: f64,
    std_err: f64,
    pvalue: f64,
    n: usize,
    avg_size: f64,
    // Binary-specific
    group_stats: Option<Vec<(usize, f64, f64)>>, // (N, AvgSize, MaxSize) per group
    // Continuous-specific
    min_size: Option<f64>,
    max_size: Option<f64>,
    // Bonferroni
    pvalue_bonf: Option<f64>,
    /// Refitted with Firth's penalised regression because of separation (binary only)
    firth: bool,
}

/// What happened to one variant line
enum VariantOutcome {
    Tested(Box<VariantResult>),
    /// Left out by a filter (call rate, no variation, minimal length) or malformed
    Filtered,
    /// The model could not be fitted, even with Firth's penalised regression
    FitFailed,
}

// ---------------------------------------------------------------------------
// Per-variant processing
// ---------------------------------------------------------------------------

#[allow(clippy::too_many_arguments)]
fn process_variant_line(
    line: &str,
    sample_names: &[String],
    sample_mapping: &[Option<usize>],
    pheno: &PhenotypeData,
    str_mode: &str,
    outcometype: &str,
    missing_cutoff: f64,
    minimal_length: Option<f64>,
    input_type: &InputType,
    total_phenotyped: usize,
) -> VariantOutcome {
    let fields: Vec<&str> = line.trim().split('\t').collect();

    let (variant_id, values) = match input_type {
        InputType::Kmer => {
            if fields.len() < 1 + sample_names.len() {
                return VariantOutcome::Filtered;
            }
            let kmer = fields[0].to_string();
            let vals: Vec<Option<f64>> = fields[1..1 + sample_names.len()]
                .iter()
                .map(|f| parse_field(f))
                .collect();
            (kmer, vals)
        }
        InputType::Str => {
            if fields.len() < 4 + 2 * sample_names.len() {
                return VariantOutcome::Filtered;
            }
            let vid = format!("{}:{}-{}", fields[0], fields[1], fields[2]);
            let mut vals = Vec::with_capacity(sample_names.len());
            for i in 0..sample_names.len() {
                let h1 = parse_field(fields[4 + i * 2]);
                let h2 = parse_field(fields[4 + i * 2 + 1]);
                let combined = match (h1, h2) {
                    (Some(a), Some(b)) => Some(combine_alleles(a, b, str_mode)),
                    (Some(a), None) | (None, Some(a)) => Some(a),
                    (None, None) => None,
                };
                vals.push(combined);
            }
            (vid, vals)
        }
    };

    // Map variant values to phenotyped samples
    let mut variant_vals = Vec::new();
    let mut pheno_vals = Vec::new();
    let mut cov_rows: Vec<&Vec<f64>> = Vec::new();

    for (sample_idx, mapping) in sample_mapping.iter().enumerate() {
        if let Some(pheno_idx) = mapping
            && let Some(val) = values[sample_idx]
        {
            variant_vals.push(val);
            pheno_vals.push(pheno.phenotype_values[*pheno_idx]);
            if !pheno.covariate_matrix.is_empty() {
                cov_rows.push(&pheno.covariate_matrix[*pheno_idx]);
            }
        }
    }

    let n = variant_vals.len();

    // Check call rate
    if total_phenotyped == 0 || (n as f64 / total_phenotyped as f64) < missing_cutoff {
        return VariantOutcome::Filtered;
    }

    // Check variance
    let first = variant_vals[0];
    if variant_vals
        .iter()
        .all(|&v| (v - first).abs() < f64::EPSILON)
    {
        return VariantOutcome::Filtered;
    }

    // Check minimal length filter
    if let Some(min_len) = minimal_length {
        let max_val = variant_vals
            .iter()
            .cloned()
            .fold(f64::NEG_INFINITY, f64::max);
        if max_val <= min_len {
            return VariantOutcome::Filtered;
        }
    }

    // Build design matrix: intercept + variant_value + covariates
    let n_cov = pheno.covariate_names.len();
    let p = 2 + n_cov; // intercept + variant + covariates
    let mut x = vec![0.0; n * p];
    for i in 0..n {
        x[i * p] = 1.0; // intercept
        x[i * p + 1] = variant_vals[i]; // variant value
        for j in 0..n_cov {
            x[i * p + 2 + j] = cov_rows[i][j];
        }
    }

    // Fit model; for the variant coefficient (index 1) keep estimate, standard error, p-value
    // A model with no residual degrees of freedom cannot be fitted: too few called samples
    // for the covariates is a filter outcome, not a failed fit
    if n <= p {
        return VariantOutcome::Filtered;
    }
    // 95% interval for β: Wald, or the profile interval for Firth fits
    let (variant_beta, variant_se, variant_pval, (beta_l95, beta_u95), firth) =
        if outcometype == "binary" {
            let Some(fit) = fit_logistic(&x, &pheno_vals, n, p) else {
                return VariantOutcome::FitFailed;
            };
            if fit.needs_firth() {
                match fit_firth(&x, &pheno_vals, n, p) {
                    Some(f) => (f.beta, f.se, f.pval, (f.lower, f.upper), true),
                    None => return VariantOutcome::FitFailed,
                }
            } else {
                let (b, se) = (fit.beta[1], fit.se[1]);
                (b, se, fit.pval[1], (b - 1.96 * se, b + 1.96 * se), false)
            }
        } else {
            let Some((beta, se, pval)) = fit_gaussian(&x, &pheno_vals, n, p) else {
                return VariantOutcome::FitFailed;
            };
            let (b, s) = (beta[1], se[1]);
            (b, s, pval[1], (b - 1.96 * s, b + 1.96 * s), false)
        };

    // Calculate effect and CI
    let avg_size = variant_vals.iter().sum::<f64>() / n as f64;

    if outcometype == "binary" {
        let or = variant_beta.exp();
        let or_l95 = beta_l95.exp();
        let or_u95 = beta_u95.exp();

        // Group statistics
        let group_stats = pheno.binary_levels.as_ref().map(|_levels| {
            let mut stats = Vec::new();
            for level_val in [0.0, 1.0] {
                let group_variant_vals: Vec<f64> = pheno_vals
                    .iter()
                    .zip(variant_vals.iter())
                    .filter(|&(&p, _)| (p - level_val).abs() < f64::EPSILON)
                    .map(|(_, &v)| v)
                    .collect();
                let group_n = group_variant_vals.len();
                let (group_avg, group_max) = if group_n > 0 {
                    (
                        group_variant_vals.iter().sum::<f64>() / group_n as f64,
                        group_variant_vals
                            .iter()
                            .cloned()
                            .fold(f64::NEG_INFINITY, f64::max),
                    )
                } else {
                    (f64::NAN, f64::NAN)
                };
                stats.push((group_n, group_avg, group_max));
            }
            stats
        });

        VariantOutcome::Tested(Box::new(VariantResult {
            variant_id,
            effect: or,
            effect_l95: or_l95,
            effect_u95: or_u95,
            std_err: variant_se,
            pvalue: variant_pval,
            n,
            avg_size,
            group_stats,
            min_size: None,
            max_size: None,
            pvalue_bonf: None,
            firth,
        }))
    } else {
        let min_size = variant_vals.iter().cloned().fold(f64::INFINITY, f64::min);
        let max_size = variant_vals
            .iter()
            .cloned()
            .fold(f64::NEG_INFINITY, f64::max);

        VariantOutcome::Tested(Box::new(VariantResult {
            variant_id,
            effect: variant_beta,
            effect_l95: beta_l95,
            effect_u95: beta_u95,
            std_err: variant_se,
            pvalue: variant_pval,
            n,
            avg_size,
            group_stats: None,
            min_size: Some(min_size),
            max_size: Some(max_size),
            pvalue_bonf: None,
            firth,
        }))
    }
}

fn parse_field(s: &str) -> Option<f64> {
    let s = s.trim();
    if s.is_empty() || s.eq_ignore_ascii_case("nan") || s.eq_ignore_ascii_case("na") {
        None
    } else {
        s.parse().ok()
    }
}

fn combine_alleles(h1: f64, h2: f64, mode: &str) -> f64 {
    match mode {
        "MEAN" => (h1 + h2) / 2.0,
        "MAX" => h1.max(h2),
        "MIN" => h1.min(h2),
        _ => h1.max(h2),
    }
}

// ---------------------------------------------------------------------------
// Linear algebra helpers (using nalgebra)
// ---------------------------------------------------------------------------

use nalgebra::{DMatrix, DVector};

/// Solve ordinary least squares: β = (X'X)^{-1} X'y
/// Returns (coefficients, standard errors, p-values) or None on failure.
/// Uses a flat row-major slice to avoid per-variant DMatrix allocation for small systems.
fn fit_gaussian(
    x_flat: &[f64],
    y: &[f64],
    n: usize,
    p: usize,
) -> Option<(Vec<f64>, Vec<f64>, Vec<f64>)> {
    if n <= p {
        return None;
    }

    // For small p (typical: 2-10), use direct fixed-size math to avoid DMatrix overhead
    // X'X is p×p, X'y is p×1
    let mut xtx = vec![0.0; p * p];
    let mut xty = vec![0.0; p];

    for i in 0..n {
        let row = &x_flat[i * p..(i + 1) * p];
        for j in 0..p {
            xty[j] += row[j] * y[i];
            for k in j..p {
                let val = row[j] * row[k];
                xtx[j * p + k] += val;
                if k != j {
                    xtx[k * p + j] += val;
                }
            }
        }
    }

    // Use nalgebra only for the p×p inversion (p is small)
    let xtx_mat = DMatrix::from_row_slice(p, p, &xtx);
    let xtx_inv = xtx_mat.try_inverse()?;
    let xty_vec = DVector::from_column_slice(&xty);
    let beta = &xtx_inv * &xty_vec;

    // Compute RSS without forming full n-vectors
    let mut rss = 0.0;
    for i in 0..n {
        let row = &x_flat[i * p..(i + 1) * p];
        let mut y_hat_i = 0.0;
        for j in 0..p {
            y_hat_i += row[j] * beta[j];
        }
        let r = y[i] - y_hat_i;
        rss += r * r;
    }

    let df = (n - p) as f64;
    let sigma2 = rss / df;
    let cov = &xtx_inv * sigma2;

    let mut betas = Vec::with_capacity(p);
    let mut ses = Vec::with_capacity(p);
    let mut pvals = Vec::with_capacity(p);

    for j in 0..p {
        let b = beta[j];
        let se = cov[(j, j)].sqrt();
        let t_stat = if se > 0.0 { b / se } else { 0.0 };
        let pval = if se > 0.0 {
            2.0 * t_cdf_upper(t_stat.abs(), df)
        } else {
            1.0
        };
        betas.push(b);
        ses.push(se);
        pvals.push(pval);
    }

    Some((betas, ses, pvals))
}

/// Result of the standard logistic fit
struct LogisticFit {
    beta: Vec<f64>,
    se: Vec<f64>,
    pval: Vec<f64>,
    /// IRLS reached the (relative) tolerance within the iteration limit
    converged: bool,
}

impl LogisticFit {
    /// Under (quasi-)complete separation the maximum likelihood estimate does not exist: the
    /// coefficient grows every iteration and IRLS never converges, while the clamped weights
    /// kept its standard error small, which turned a few separating samples into a p of ~0.
    /// Such loci are refitted with Firth.
    ///
    /// Non-convergence is the criterion, not a fitted probability at 0 or 1: a single huge
    /// expansion within overlapping groups also drives one probability to 0 or 1 (glm warns
    /// about it), yet the estimate exists, IRLS converges, and the standard fit is right.
    fn needs_firth(&self) -> bool {
        !self.converged
    }
}

/// Fit logistic regression via IRLS (iteratively reweighted least squares).
/// Returns None if X'WX cannot be inverted.
/// Avoids constructing n×n diagonal weight matrices by using element-wise operations.
fn fit_logistic(x_flat: &[f64], y: &[f64], n: usize, p: usize) -> Option<LogisticFit> {
    if n <= p {
        return None;
    }

    // Initialize beta to zeros
    let mut beta = vec![0.0; p];

    let max_iter = 25;
    let tol = 1e-8;

    // Scratch buffers reused across iterations
    let mut eta = vec![0.0; n];
    let mut mu = vec![0.0; n];
    let mut w = vec![0.0; n];
    let mut z = vec![0.0; n];
    let mut xtwx = vec![0.0; p * p];
    let mut xtwz = vec![0.0; p];

    let mut converged = false;
    for _iter in 0..max_iter {
        // η = X β, μ = sigmoid(η), w = μ(1-μ)
        for i in 0..n {
            let row = &x_flat[i * p..(i + 1) * p];
            let mut e = 0.0;
            for j in 0..p {
                e += row[j] * beta[j];
            }
            eta[i] = e;
            mu[i] = sigmoid(e);
            w[i] = mu[i] * (1.0 - mu[i]);
        }

        // Clamp near-zero weights to avoid division by zero (quasi-separation)
        // Instead of dropping the locus, this produces large coefficients (Inf OR),
        // matching R's glm() behavior.
        for wi in w.iter_mut() {
            if *wi < 1e-10 {
                *wi = 1e-10;
            }
        }

        // Working response: z = η + (y - μ) / w
        for i in 0..n {
            z[i] = eta[i] + (y[i] - mu[i]) / w[i];
        }

        // X'WX and X'Wz — no n×n matrix needed
        xtwx.fill(0.0);
        xtwz.fill(0.0);
        for i in 0..n {
            let row = &x_flat[i * p..(i + 1) * p];
            let wi = w[i];
            for j in 0..p {
                let wj = row[j] * wi;
                xtwz[j] += wj * z[i];
                for k in j..p {
                    let val = wj * row[k];
                    xtwx[j * p + k] += val;
                    if k != j {
                        xtwx[k * p + j] += val;
                    }
                }
            }
        }

        let xtwx_mat = DMatrix::from_row_slice(p, p, &xtwx);
        let xtwx_inv = xtwx_mat.try_inverse()?;
        let xtwz_vec = DVector::from_column_slice(&xtwz);
        let beta_new = &xtwx_inv * &xtwz_vec;

        // Check convergence, relative to the size of beta so that it does not depend on the
        // units of the predictors (bp, or kmer counts in the millions)
        let mut diff_sq = 0.0;
        let mut norm_sq = 0.0;
        for j in 0..p {
            let d = beta_new[j] - beta[j];
            diff_sq += d * d;
            norm_sq += beta_new[j] * beta_new[j];
        }
        for j in 0..p {
            beta[j] = beta_new[j];
        }

        if diff_sq.sqrt() < tol * (norm_sq.sqrt() + tol) {
            converged = true;
            break;
        }
    }

    // Final variance: recompute weights at converged beta, invert X'WX
    for i in 0..n {
        let row = &x_flat[i * p..(i + 1) * p];
        let mut e = 0.0;
        for j in 0..p {
            e += row[j] * beta[j];
        }
        let m = sigmoid(e);
        w[i] = m * (1.0 - m);
    }

    for wi in w.iter_mut() {
        if *wi < 1e-10 {
            *wi = 1e-10;
        }
    }

    xtwx.fill(0.0);
    for i in 0..n {
        let row = &x_flat[i * p..(i + 1) * p];
        let wi = w[i];
        for j in 0..p {
            let wj = row[j] * wi;
            for k in j..p {
                let val = wj * row[k];
                xtwx[j * p + k] += val;
                if k != j {
                    xtwx[k * p + j] += val;
                }
            }
        }
    }

    let xtwx_mat = DMatrix::from_row_slice(p, p, &xtwx);
    let cov = xtwx_mat.try_inverse()?;

    let mut betas = Vec::with_capacity(p);
    let mut ses = Vec::with_capacity(p);
    let mut pvals = Vec::with_capacity(p);

    for j in 0..p {
        let b = beta[j];
        let se = cov[(j, j)].sqrt();
        let z_stat = if se > 0.0 { b / se } else { 0.0 };
        let pval = if se > 0.0 {
            2.0 * normal_cdf_upper(z_stat.abs())
        } else {
            1.0
        };
        betas.push(b);
        ses.push(se);
        pvals.push(pval);
    }

    Some(LogisticFit { beta: betas, se: ses, pval: pvals, converged })
}

/// State of the Firth fit at one β
struct FirthState {
    /// Penalised log-likelihood l*(β)
    loglik: f64,
    /// Fitted probabilities μ and 1 - μ, both computed directly from η: 1 - sigmoid(η) loses
    /// all precision for large η, while sigmoid(-η) keeps it
    mu: Vec<f64>,
    one_minus_mu: Vec<f64>,
    /// Inverse of the information X'WX
    cov: DMatrix<f64>,
}

/// Penalised log-likelihood of Firth's logistic regression at `beta`, with the quantities the
/// Newton step needs: l*(β) = Σ [y log μ + (1-y) log(1-μ)] + ½ log det I(β), I = X'WX.
/// Returns None if I is not positive definite.
fn firth_state(x_flat: &[f64], y: &[f64], n: usize, p: usize, beta: &[f64]) -> Option<FirthState> {
    let mut mu = vec![0.0; n];
    let mut one_minus_mu = vec![0.0; n];
    let mut info = DMatrix::<f64>::zeros(p, p);
    let mut loglik = 0.0;
    for i in 0..n {
        let row = &x_flat[i * p..(i + 1) * p];
        let eta: f64 = row.iter().zip(beta).map(|(a, b)| a * b).sum();
        // log μ and log(1-μ) from η directly: stable where μ rounds to 0 or 1, and for the
        // |η| in the thousands that a 1 kb expansion times a trial step produces
        let log_mu = -softplus(-eta);
        let log_1mu = -softplus(eta);
        loglik += y[i] * log_mu + (1.0 - y[i]) * log_1mu;
        mu[i] = sigmoid(eta);
        one_minus_mu[i] = sigmoid(-eta);
        let w = mu[i] * one_minus_mu[i];
        for j in 0..p {
            for k in j..p {
                info[(j, k)] += w * row[j] * row[k];
            }
        }
    }
    for j in 0..p {
        for k in 0..j {
            info[(j, k)] = info[(k, j)];
        }
    }
    let chol = info.cholesky()?;
    let log_det: f64 = chol.l().diagonal().iter().map(|d| 2.0 * d.ln()).sum();
    if !log_det.is_finite() || !loglik.is_finite() {
        return None;
    }
    Some(FirthState { loglik: loglik + 0.5 * log_det, mu, one_minus_mu, cov: chol.inverse() })
}

/// Maximise Firth's penalised likelihood by Newton-Raphson with step halving, as R's logistf
/// does (maxstep 5, 5 halvings). Converged when the Newton decrement U*' I^-1 U* (the expected
/// gain of another step) is negligible: unlike logistf's bound on the raw score, this does not
/// depend on the units of the predictors, and STR lengths in the hundreds of bp with PCs of
/// +-40 left the score at ~1e-2 at the optimum, failing ~1,000 loci. `fixed` = (j, b) holds
/// coefficient j at b: at 0 for the restricted model of the likelihood-ratio test, elsewhere
/// for the profile-likelihood interval; as in logistf, the penalty still uses the information
/// matrix of the full design. `start` is a starting β (zeros if None).
/// Returns (β, final state) or None if it does not converge.
fn fit_firth_model(
    x_flat: &[f64],
    y: &[f64],
    n: usize,
    p: usize,
    fixed: Option<(usize, f64)>,
    start: Option<&[f64]>,
) -> Option<(Vec<f64>, FirthState)> {
    // Convergence is linear near the optimum; very sparse loci (a few non-zero samples among
    // a thousand) need ~150 iterations, as in logistf. Iterations are cheap (n p^2).
    let max_iter = 500;
    let max_step = 5.0;
    let max_halvings = 5;
    // Newton decrement ~ twice the log-likelihood still to gain: 1e-9 is far below what a
    // likelihood-ratio p-value can resolve
    let tol = 1e-9;
    let free: Vec<usize> = (0..p).filter(|&j| Some(j) != fixed.map(|f| f.0)).collect();

    let mut beta = start.map_or_else(|| vec![0.0; p], |b| b.to_vec());
    if let Some((j, value)) = fixed {
        beta[j] = value;
    }
    let mut state = firth_state(x_flat, y, n, p, &beta)?;
    for _ in 0..max_iter {
        // Modified score U*_j = Σ x_ij (y_i - μ_i + h_i (½ - μ_i)), h the hat-matrix diagonal
        // and the information of the augmented data, X' diag(w(1+h)) X (as in logistf's IRLS)
        let mut score = vec![0.0; p];
        let mut info = DMatrix::<f64>::zeros(p, p);
        for i in 0..n {
            let row = &x_flat[i * p..(i + 1) * p];
            let (mu, one_minus_mu) = (state.mu[i], state.one_minus_mu[i]);
            let w = mu * one_minus_mu;
            let mut quad = 0.0;
            for j in 0..p {
                for k in 0..p {
                    quad += row[j] * state.cov[(j, k)] * row[k];
                }
            }
            let h = w * quad;
            // y - μ as y(1-μ) - (1-y)μ, so it stays exact where μ is close to 1
            let r = y[i] * one_minus_mu - (1.0 - y[i]) * mu + h * (0.5 - mu);
            let wh = w * (1.0 + h);
            for j in 0..p {
                score[j] += row[j] * r;
                for k in 0..p {
                    info[(j, k)] += wh * row[j] * row[k];
                }
            }
        }
        // Step on the free coefficients: Δ_F = (I_FF)^-1 U*_F. With the plain X'WX the step
        // ignores the curvature of the penalty, overshoots, and oscillates towards the optimum
        // at a few percent per iteration on cohort data.
        let info_ff = DMatrix::from_fn(free.len(), free.len(), |a, b| info[(free[a], free[b])]);
        let score_f = DVector::from_iterator(free.len(), free.iter().map(|&j| score[j]));
        let step_f = info_ff.try_inverse()? * &score_f;
        let mut step = vec![0.0; p];
        for (a, &j) in free.iter().enumerate() {
            step[j] = step_f[a];
        }
        let largest = step.iter().fold(0.0f64, |m, s| m.max(s.abs()));
        if largest > max_step {
            for s in step.iter_mut() {
                *s *= max_step / largest;
            }
        }
        let decrement: f64 = step_f.iter().zip(score_f.iter()).map(|(d, u)| d * u).sum();
        if decrement.abs() < tol {
            return Some((beta, state));
        }

        // Step halving: halve a step that lowers the penalised likelihood, up to 5 times;
        // after that the step is taken anyway, as in logistf (convergence is still only
        // declared on the Newton decrement at the current β)
        let mut halvings = 0;
        loop {
            let candidate: Vec<f64> = beta.iter().zip(&step).map(|(b, s)| b + s).collect();
            match firth_state(x_flat, y, n, p, &candidate) {
                Some(next) if next.loglik >= state.loglik || halvings >= max_halvings => {
                    beta = candidate;
                    state = next;
                    break;
                }
                None if halvings >= max_halvings => return None,
                _ => {
                    for s in step.iter_mut() {
                        *s *= 0.5;
                    }
                    halvings += 1;
                }
            }
        }
    }
    None
}

/// Firth fit for the variant (coefficient 1)
struct FirthFit {
    beta: f64,
    se: f64,
    pval: f64,
    /// Profile penalised-likelihood 95% interval for β; NaN where a bound could not be found,
    /// infinite where the likelihood never drops far enough on that side
    lower: f64,
    upper: f64,
}

/// Firth logistic regression for the variant (coefficient 1): penalised estimate, standard
/// error, the p-value of the penalised likelihood-ratio test against the model with the variant
/// coefficient fixed at 0, and the profile penalised-likelihood 95% interval. As in logistf,
/// the interval is the profile one, not β ± 1.96 SE: the Wald interval is poor exactly where
/// Firth is needed, and could include OR = 1 next to a likelihood-ratio p of 1e-5.
fn fit_firth(x_flat: &[f64], y: &[f64], n: usize, p: usize) -> Option<FirthFit> {
    if n <= p {
        return None;
    }
    let (beta, full) = fit_firth_model(x_flat, y, n, p, None, None)?;
    let (_, null) = fit_firth_model(x_flat, y, n, p, Some((1, 0.0)), Some(&beta))?;
    let lr = (2.0 * (full.loglik - null.loglik)).max(0.0);
    let pval = ChiSquared::new(1.0).unwrap().sf(lr);

    // Standard error from the curvature of the penalised likelihood, (X' diag(w(1+h)) X)^-1,
    // as logistf reports it; the plain (X'WX)^-1 overstates it by 10-20% in small samples
    let mut info_pen = DMatrix::<f64>::zeros(p, p);
    for i in 0..n {
        let row = &x_flat[i * p..(i + 1) * p];
        let w = full.mu[i] * full.one_minus_mu[i];
        let mut quad = 0.0;
        for j in 0..p {
            for k in 0..p {
                quad += row[j] * full.cov[(j, k)] * row[k];
            }
        }
        let wh = w * (1.0 + w * quad);
        for j in 0..p {
            for k in 0..p {
                info_pen[(j, k)] += wh * row[j] * row[k];
            }
        }
    }
    let se = info_pen.try_inverse()?[(1, 1)].sqrt();

    // Profile interval: where 2 (l*(β̂) - l*_profile(b)) reaches the 95% point of χ²(1)
    let target = full.loglik - 0.5 * ChiSquared::new(1.0).unwrap().inverse_cdf(0.95);
    let lower = profile_bound(x_flat, y, n, p, &beta, target, se, -1.0);
    let upper = profile_bound(x_flat, y, n, p, &beta, target, se, 1.0);
    Some(FirthFit { beta: beta[1], se, pval, lower, upper })
}

/// One end of the profile penalised-likelihood interval for coefficient 1: the b on side
/// `direction` (±1) of the estimate where the profile log-likelihood falls to `target`.
/// Brackets the root by doubling steps of one standard error, then refines it with the
/// Illinois variant of regula falsi; each profile fit starts from the previous one.
#[allow(clippy::too_many_arguments)]
fn profile_bound(
    x_flat: &[f64],
    y: &[f64],
    n: usize,
    p: usize,
    beta_hat: &[f64],
    target: f64,
    se: f64,
    direction: f64,
) -> f64 {
    let mut start = beta_hat.to_vec();
    // g(b) = profile l*(b) - target: positive at the estimate, negative beyond the bound
    let mut g = |b: f64| -> Option<f64> {
        let (fit_beta, state) = fit_firth_model(x_flat, y, n, p, Some((1, b)), Some(&start))?;
        start = fit_beta;
        Some(state.loglik - target)
    };
    let b_hat = beta_hat[1];
    let (mut inside, mut g_inside) = (b_hat, 0.5 * 3.841458820694124);
    let mut step = if se.is_finite() && se > 0.0 { se } else { 1.0 };
    let mut outside = f64::NAN;
    let mut g_outside = f64::NAN;
    for _ in 0..60 {
        let b = b_hat + direction * step;
        let Some(gb) = g(b) else { return f64::NAN };
        if gb < 0.0 {
            (outside, g_outside) = (b, gb);
            break;
        }
        (inside, g_inside) = (b, gb);
        step *= 2.0;
    }
    if outside.is_nan() {
        // The likelihood never drops far enough: the interval is open on this side
        return direction * f64::INFINITY;
    }
    // Illinois: regula falsi that halves the stale end's value so both ends keep moving
    let tol = 1e-6 * se.max(1e-12);
    let mut stale = 0i8;
    for _ in 0..100 {
        let b = outside - g_outside * (outside - inside) / (g_outside - g_inside);
        let Some(gb) = g(b) else { return f64::NAN };
        if gb < 0.0 {
            (outside, g_outside) = (b, gb);
            if stale == -1 {
                g_inside *= 0.5;
            }
            stale = -1;
        } else {
            (inside, g_inside) = (b, gb);
            if stale == 1 {
                g_outside *= 0.5;
            }
            stale = 1;
        }
        if (outside - inside).abs() < tol || gb.abs() < 1e-9 {
            return b;
        }
    }
    f64::NAN
}

/// ln(1 + e^x) without overflow: e^x is infinite for x > 709
fn softplus(x: f64) -> f64 {
    if x > 0.0 {
        x + (-x).exp().ln_1p()
    } else {
        x.exp().ln_1p()
    }
}

fn sigmoid(x: f64) -> f64 {
    1.0 / (1.0 + (-x).exp())
}

// ---------------------------------------------------------------------------
// Statistical distribution functions
// ---------------------------------------------------------------------------

use statrs::distribution::{ChiSquared, ContinuousCDF, Normal, StudentsT};

/// Upper-tail probability of the standard normal: P(Z > z)
///
/// The survival function, not `1 - cdf`: the subtraction rounds every p below ~2e-16 to
/// exactly 0, which ranks the strongest associations as ties and hides how strong they are.
fn normal_cdf_upper(z: f64) -> f64 {
    let n = Normal::new(0.0, 1.0).unwrap();
    n.sf(z)
}

/// Upper-tail probability of Student's t distribution: P(T > t), via the survival function
/// for the same reason as `normal_cdf_upper`
fn t_cdf_upper(t: f64, df: f64) -> f64 {
    let dist = StudentsT::new(0.0, 1.0, df).unwrap();
    dist.sf(t)
}

// ---------------------------------------------------------------------------
// Output writing
// ---------------------------------------------------------------------------

fn write_results(
    out: &std::path::Path,
    results: &[VariantResult],
    outcometype: &str,
    binary_levels: Option<&[String]>,
    _quiet: bool,
) {
    let file = std::fs::File::create(out).unwrap_or_else(|e| {
        eprintln!("ERROR: Could not create output file {}: {}", out.display(), e);
        std::process::exit(1);
    });
    let mut writer = BufWriter::new(file);

    // Write header
    if outcometype == "binary" {
        let mut header = "VariantID\tOR\tOR_L95\tOR_U95\tOR_stdErr\tPvalue\tN\tAvgSize".to_string();
        if let Some(levels) = binary_levels {
            for level in levels {
                header.push_str(&format!("\t{}_N\t{}_AvgSize\t{}_MaxSize", level, level, level));
            }
        }
        header.push_str("\tPvalue_bonf\tFirth");
        writeln!(writer, "{}", header).unwrap();
    } else {
        writeln!(
            writer,
            "VariantID\tBeta\tBeta_L95\tBeta_U95\tBeta_stdErr\tPvalue\tN\tAvgSize\tMinSize\tMaxSize\tPvalue_bonf"
        )
        .unwrap();
    }

    for r in results {
        if outcometype == "binary" {
            let mut line = format!(
                "{}\t{:.3}\t{:.3}\t{:.3}\t{:.3}\t{}\t{}\t{:.3}",
                r.variant_id,
                r.effect,
                r.effect_l95,
                r.effect_u95,
                r.std_err,
                r.pvalue,
                r.n,
                r.avg_size,
            );
            if let Some(ref gs) = r.group_stats {
                for (gn, gavg, gmax) in gs {
                    line.push_str(&format!("\t{}\t{:.3}\t{:.3}", gn, gavg, gmax));
                }
            }
            line.push_str(&format!(
                "\t{}\t{}",
                r.pvalue_bonf.unwrap_or(f64::NAN),
                if r.firth { "yes" } else { "no" }
            ));
            writeln!(writer, "{}", line).unwrap();
        } else {
            writeln!(
                writer,
                "{}\t{:.3}\t{:.3}\t{:.3}\t{:.3}\t{}\t{}\t{:.3}\t{:.3}\t{:.3}\t{}",
                r.variant_id,
                r.effect,
                r.effect_l95,
                r.effect_u95,
                r.std_err,
                r.pvalue,
                r.n,
                r.avg_size,
                r.min_size.unwrap_or(f64::NAN),
                r.max_size.unwrap_or(f64::NAN),
                r.pvalue_bonf.unwrap_or(f64::NAN),
            )
            .unwrap();
        }
    }

    writer.flush().unwrap();
}

// ---------------------------------------------------------------------------
// Manhattan plot
// ---------------------------------------------------------------------------

fn parse_str_coords(variant_id: &str) -> Option<(String, f64)> {
    let colon = variant_id.find(':')?;
    let chrom = variant_id[..colon].to_string();
    let rest = &variant_id[colon + 1..];
    let dash = rest.find('-')?;
    let begin: f64 = rest[..dash].parse().ok()?;
    Some((chrom, begin))
}

fn write_manhattan_plot(results: &[VariantResult], plot_path: &std::path::Path, quiet: bool) {
    use kuva::prelude::*;

    let data: Vec<(String, f64, f64)> = results
        .iter()
        .filter_map(|r| {
            let (chrom, pos) = parse_str_coords(&r.variant_id)?;
            Some((chrom, pos, r.pvalue))
        })
        .collect();

    if data.is_empty() {
        eprintln!(
            "WARNING: Cannot generate Manhattan plot: no genomic coordinates found in variant IDs \
             (Manhattan plots require STR data, not kmer data)."
        );
        return;
    }

    let n_tests = results.len();
    let bonf_threshold = -(0.05_f64 / n_tests as f64).log10();

    let mp = ManhattanPlot::new()
        .with_data_bp(data, GenomeBuild::Hg38)
        .with_genome_wide(bonf_threshold)
        .with_legend("Association thresholds")
        // Drop chromosome labels that would collide (e.g. the narrow 17-22 bands),
        // which the larger publication tick font would otherwise overlap.
        .with_thin_overlapping_labels();

    let plots = vec![Plot::Manhattan(mp)];
    let layout = Layout::auto_from_plots(&plots)
        .with_title("inquiSTR STR Association")
        .with_x_label("Chromosome")
        .with_y_label("−log₁₀(p-value)")
        // Larger fonts for publication-ready figures (kuva defaults are 18/14/12/12).
        // Margins auto-adapt to the bigger text, so nothing is clipped.
        .with_title_size(28)
        .with_label_size(22)
        .with_tick_size(18)
        .with_body_size(18)
        // kuva auto-sizes the legend box at ~8 px/char (tuned for the ~13px default font), so
        // the larger 18px legend text overflows. Widen the box explicitly to fit "Genome-wide".
        .with_legend_width(185.0);

    let svg = render_to_svg(plots, layout);
    std::fs::write(plot_path, svg).unwrap_or_else(|e| {
        eprintln!("ERROR: Could not write Manhattan plot to {}: {}", plot_path.display(), e);
    });

    if !quiet {
        eprintln!("Manhattan plot written to: {}", plot_path.display());
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_tail_probabilities_keep_precision() {
        // P(Z > 10) = 7.62e-24; 1 - cdf gave exactly 0
        let p = normal_cdf_upper(10.0);
        assert!(p > 0.0 && (p / 7.619853024160527e-24 - 1.0).abs() < 1e-6, "{p:e}");
        // Ordinary values are unchanged
        assert!((normal_cdf_upper(1.959963984540054) - 0.025).abs() < 1e-9);
        // t with 1000 df, t = 12: 2.162e-31 (scipy.stats.t.sf), not 0
        let pt = t_cdf_upper(12.0, 1000.0);
        assert!((pt / 2.16202869338729e-31 - 1.0).abs() < 1e-6, "{pt:e}");
        assert!((t_cdf_upper(0.0, 10.0) - 0.5).abs() < 1e-12);
    }

    /// Design matrix (intercept, x) flattened row by row
    fn design(x: &[f64]) -> Vec<f64> {
        x.iter().flat_map(|&v| [1.0, v]).collect()
    }

    #[test]
    fn test_logistic_without_separation_matches_glm() {
        // Reference: R glm(y ~ x, family = binomial)
        let x: Vec<f64> = (1..=10).map(f64::from).collect();
        let y = [0., 0., 1., 0., 0., 1., 1., 0., 1., 1.];
        let fit = fit_logistic(&design(&x), &y, 10, 2).unwrap();
        assert!(!fit.needs_firth(), "no separation here: the standard fit stands");
        assert!((fit.beta[1] - 0.443870536467).abs() < 1e-5);
        assert!((fit.se[1] - 0.298085016976).abs() < 1e-5); // glm stops at a deviance tolerance of 1e-8
        assert!((fit.pval[1] - 0.136467982498).abs() < 1e-5);
    }

    #[test]
    fn test_one_huge_expansion_without_separation_keeps_standard_fit() {
        // Overlapping groups (cases 9-2000 bp, controls 6-14) plus one 2 kb expansion: one
        // fitted probability is 0 or 1 to machine precision, but the estimate exists and glm
        // converges. Reference: glm(y ~ x, family = binomial), which warns but converges.
        let mut x = Vec::new();
        let mut y = Vec::new();
        for i in 1..=60u32 {
            let case = i % 2 == 0;
            let v = 10.0 + 4.0 * (f64::from(i) * 1.7).sin() + if case { 3.0 } else { 0.0 };
            x.push(if i == 60 { 2000.0 } else { v });
            y.push(if case { 1.0 } else { 0.0 });
        }
        let fit = fit_logistic(&design(&x), &y, 60, 2).unwrap();
        assert!(!fit.needs_firth(), "no separation: the standard fit stands");
        assert!((fit.beta[1] / 0.334088551601 - 1.0).abs() < 1e-5, "{}", fit.beta[1]);
        assert!((fit.se[1] / 0.104401664781 - 1.0).abs() < 1e-4, "{}", fit.se[1]);
        assert!((fit.pval[1] / 0.00137412862458 - 1.0).abs() < 1e-3, "{}", fit.pval[1]);
    }

    #[test]
    fn test_quasi_separation_is_detected() {
        let x = [1., 2., 3., 4., 4., 5., 6., 7.];
        let y = [0., 0., 0., 0., 1., 1., 1., 1.];
        assert!(fit_logistic(&design(&x), &y, 8, 2).unwrap().needs_firth());
    }

    #[test]
    fn test_complete_separation_is_detected() {
        // glm() warns "fitted probabilities numerically 0 or 1" and reports p ~ 1
        let x: Vec<f64> = (1..=6).map(f64::from).collect();
        let y = [0., 0., 0., 1., 1., 1.];
        let fit = fit_logistic(&design(&x), &y, 6, 2).unwrap();
        assert!(fit.needs_firth());
    }

    /// Firth estimate, standard error and penalised-LRT p-value against R logistf 1.26.1
    fn assert_matches_logistf(x_flat: &[f64], y: &[f64], p: usize, expected: [f64; 3]) -> FirthFit {
        let fit = fit_firth(x_flat, y, y.len(), p).expect("Firth fit");
        for (got, want, what) in [
            (fit.beta, expected[0], "beta"),
            (fit.se, expected[1], "se"),
            (fit.pval, expected[2], "p"),
        ] {
            assert!((got / want - 1.0).abs() < 1e-4, "{what}: got {got}, logistf {want}");
        }
        fit
    }

    /// Profile 95% interval against logistf (ci.lower/ci.upper, method "Profile Likelihood")
    fn assert_interval(fit: &FirthFit, lower: f64, upper: f64) {
        for (got, want, what) in [(fit.lower, lower, "lower"), (fit.upper, upper, "upper")] {
            assert!((got / want - 1.0).abs() < 1e-3, "{what}: got {got}, logistf {want}");
        }
    }

    #[test]
    fn test_firth_complete_separation_matches_logistf() {
        // logistf(y ~ x): finite estimate where glm diverges
        let x: Vec<f64> = (1..=6).map(f64::from).collect();
        let y = [0., 0., 0., 1., 1., 1.];
        let fit =
            assert_matches_logistf(&design(&x), &y, 2, [1.1289119622, 0.7395341495, 0.0495378530]);
        assert_interval(&fit, 0.001732603993, 6.070008168);
    }

    #[test]
    fn test_firth_quasi_separation_matches_logistf() {
        let x = [1., 2., 3., 4., 4., 5., 6., 7.];
        let y = [0., 0., 0., 0., 1., 1., 1., 1.];
        let fit =
            assert_matches_logistf(&design(&x), &y, 2, [1.0500738697, 0.6510582199, 0.0315827226]);
        assert_interval(&fit, 0.06874638926, 4.913643063);
    }

    #[test]
    fn test_firth_handles_kilobase_expansions() {
        // Mostly zeros and two expansions of 1.5 and 0.9 kb, as in real STR data: a trial step
        // multiplied by 1500 used to overflow ln(1 + e^η) and fail the fit
        let mut x = vec![0.0; 12];
        x.extend([2., 0., 0., 1500., 0., 900.]);
        let mut y = vec![0.0; 12];
        y.extend([0., 1., 1., 1., 0., 1.]);
        let fit = assert_matches_logistf(
            &design(&x),
            &y,
            2,
            [0.00279441831874, 0.0015325988634, 0.0229406565694],
        );
        assert_interval(&fit, 0.0003331356389, 0.008343640435);
    }

    #[test]
    fn test_firth_converges_with_cohort_scale_predictors() {
        // Repeat lengths of hundreds of bp and a PC-like covariate of +-40, n = 200: the score
        // stays ~1e-2 at the optimum, so a convergence bound on the raw score never fired and
        // ~1,000 cohort loci failed. Reference: logistf + logistftest(test = ~x - 1), 1 df.
        let (mut flat, mut y) = (Vec::new(), Vec::new());
        for i in 1..=200u32 {
            let x = if i % 17 == 0 { f64::from(i) * 7.0 } else { 0.0 };
            flat.extend([1.0, x, 40.0 * f64::from(i).sin()]);
            y.push(if i % 3 == 0 || i % 17 == 0 { 1.0 } else { 0.0 });
        }
        let fit = assert_matches_logistf(
            &flat,
            &y,
            3,
            [0.00778114461819, 0.00411654812436, 3.34491363654e-05],
        );
        // logistf's own profile interval fails here (LAPACK dpotrf); it must at least agree
        // with the p-value of 3e-5 and exclude 0, which the Wald interval did not
        assert!(fit.lower > 0.0 && fit.upper > fit.beta, "{} {}", fit.lower, fit.upper);
    }

    #[test]
    fn test_firth_with_covariate_matches_logistf() {
        // logistf(y ~ x + z), converged with maxit = 1000 (the default 25 stops short here)
        let x = [1., 2., 3., 4., 5., 6., 7., 8., 9., 10.];
        let z = [0.5, -1., 2., 0.3, -0.7, 1.1, 0., -2., 0.9, 0.2];
        let y = [0., 0., 0., 0., 0., 1., 1., 1., 1., 1.];
        let flat: Vec<f64> = x.iter().zip(&z).flat_map(|(&a, &b)| [1.0, a, b]).collect();
        let fit = assert_matches_logistf(&flat, &y, 3, [1.0060353487, 0.5664341798, 0.0073350624]);
        assert_interval(&fit, 0.1658790324, 4.318186227);
    }
}
