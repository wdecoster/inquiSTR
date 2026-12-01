use bio::io::bed;
use std::collections::{HashMap, HashSet};
use std::io::{self, BufRead, Write};
use std::path::{Path, PathBuf};

/// Simple BED interval for filtering
#[derive(Debug)]
struct BedInterval {
    start: u32,
    end: u32,
}

/// Parse a BED file and return intervals grouped by chromosome (sorted within each chromosome)
fn parse_bed_file(bed_path: &Path) -> io::Result<HashMap<String, Vec<BedInterval>>> {
    let file_reader = crate::utils::reader(&bed_path.to_string_lossy());
    let mut reader = bed::Reader::new(file_reader);
    let mut intervals: HashMap<String, Vec<BedInterval>> = HashMap::new();

    for record in reader.records() {
        let rec = record.map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
        let chrom = rec.chrom().to_string();
        let start: u32 = rec.start().try_into().unwrap();
        let end: u32 = rec.end().try_into().unwrap();

        intervals
            .entry(chrom.clone())
            .or_default()
            .push(BedInterval { start, end });
    }

    Ok(intervals)
}

/// Check if a locus overlaps with any BED interval using binary search for efficiency
/// Both the locus file and BED file are sorted, so we can skip intervals that are before the locus
fn overlaps_bed(
    chrom: &str,
    start: u32,
    end: u32,
    bed_intervals: &HashMap<String, Vec<BedInterval>>,
    bed_index: &mut HashMap<String, usize>,
) -> bool {
    if let Some(intervals) = bed_intervals.get(chrom) {
        let idx = bed_index.entry(chrom.to_string()).or_insert(0);

        // Start from the last position we checked for this chromosome
        // Skip intervals that end before our locus starts
        while *idx < intervals.len() && intervals[*idx].end <= start {
            *idx += 1;
        }

        // Check remaining intervals until we pass the locus
        let mut check_idx = *idx;
        while check_idx < intervals.len() {
            let interval = &intervals[check_idx];

            // If this interval starts after our locus ends, no more overlaps possible
            if interval.start >= end {
                break;
            }

            // Check for overlap: locus.start < interval.end && locus.end > interval.start
            if start < interval.end && end > interval.start {
                return true;
            }

            check_idx += 1;
        }
    }
    false
}

/// Verify that a file is sorted by chromosome and position
fn verify_sorted<R: BufRead>(reader: &mut R, file_name: &str, skip_header: bool) -> io::Result<()> {
    let mut prev_chrom: Option<String> = None;
    let mut prev_start: Option<u32> = None;
    let mut line_num = 0;
    let mut header_skipped = !skip_header;

    for line in reader.lines() {
        let line = line?;
        line_num += 1;

        // Ignore metadata/comment and empty lines.
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }

        // Skip the first non-metadata line if requested (column header for TSV input files).
        if !header_skipped {
            header_skipped = true;
            continue;
        }

        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 3 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "Malformed line {} in {} (expected at least 3 columns, got {})",
                    line_num,
                    file_name,
                    fields.len()
                ),
            ));
        }

        let chrom = fields[0].to_string();
        let start: u32 = fields[1].parse().map_err(|_| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("Invalid start position at line {} in {}", line_num, file_name),
            )
        })?;

        // Check if sorted
        if let Some(ref prev_chr) = prev_chrom
            && chrom == *prev_chr
            && let Some(prev_pos) = prev_start
            && start < prev_pos
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "File {} is not sorted: found {}:{} after {}:{}",
                    file_name, chrom, start, prev_chr, prev_pos
                ),
            ));
        }

        prev_chrom = Some(chrom);
        prev_start = Some(start);
    }

    Ok(())
}

/// Calculate coefficient of variation for a set of values
fn calculate_cv(values: &[f64]) -> f64 {
    let valid_values: Vec<f64> = values
        .iter()
        .filter(|v| v.is_finite() && **v > 0.0)
        .copied()
        .collect();

    if valid_values.len() < 2 {
        return 0.0;
    }

    let mean: f64 = valid_values.iter().sum::<f64>() / valid_values.len() as f64;

    if mean == 0.0 {
        return 0.0;
    }

    let variance: f64 =
        valid_values.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / valid_values.len() as f64;

    let stdev = variance.sqrt();
    stdev / mean
}

/// Count the total number of lines in a file (for progress indicator)
fn count_lines(file_path: &Path) -> io::Result<usize> {
    let reader = crate::utils::reader(&file_path.to_string_lossy());
    Ok(reader.lines().count())
}

/// Verify file has a valid header (must start with "chromosome")
fn verify_header(file_path: &Path) -> io::Result<()> {
    let reader = crate::utils::reader(&file_path.to_string_lossy());
    let mut lines = reader.lines();

    // Skip metadata lines starting with #
    let first_line = crate::utils::skip_metadata_lines(&mut lines, &file_path.to_string_lossy());

    if !first_line.starts_with("chromosome") {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "Invalid inquiSTR file: missing header. First line should start with 'chromosome', got: {}",
                first_line.split('\t').next().unwrap_or("<empty>")
            ),
        ));
    }
    Ok(())
}

/// Determine if input is a single-sample or combined file based on number of columns
/// First tries to read file_type metadata, then falls back to heuristics for backward compatibility
fn is_combined_file(file_path: &Path) -> io::Result<bool> {
    // Try reading metadata first
    if let Some(file_type) = crate::filetype::read_file_type_metadata(file_path) {
        return Ok(file_type == crate::filetype::FileType::CombinedCall);
    }

    // Fall back to heuristic detection for files without metadata
    let reader = crate::utils::reader(&file_path.to_string_lossy());
    let mut lines = reader.lines();

    // Skip metadata lines starting with #
    let first_line = crate::utils::skip_metadata_lines(&mut lines, &file_path.to_string_lossy());

    // Count number of columns
    // Single sample: chr, start, end, info, H1, H2 = 6 columns
    // Combined: chr, start, end, info, sample1_H1, sample1_H2, sample2_H1, sample2_H2, ... = > 6 columns
    let num_cols = first_line.trim_end().split('\t').count();
    Ok(num_cols > 6)
}

/// Helper function to clean sample names by removing _H1/_H2 suffixes
#[inline]
fn clean_sample_name(sample_name: &str) -> &str {
    sample_name
        .strip_suffix("_H1")
        .or_else(|| sample_name.strip_suffix("_H2"))
        .unwrap_or(sample_name)
}

/// Validate that a column pair represents a valid phased sample (matching base names with _H1/_H2 suffixes)
fn validate_column_pair(column_pair: &[&str], pair_index: usize) -> Result<String, String> {
    if column_pair.len() != 2 {
        return Err(format!(
            "Sample column pair {} has {} column(s), expected 2 (one for each haplotype)",
            pair_index + 1,
            column_pair.len()
        ));
    }

    let col1 = column_pair[0];
    let col2 = column_pair[1];

    // Check that both columns have proper _H1/_H2 suffixes
    if !col1.ends_with("_H1") && !col1.ends_with("_H2") {
        return Err(format!(
            "Column '{}' at position {} does not have _H1 or _H2 suffix",
            col1,
            4 + pair_index * 2
        ));
    }
    if !col2.ends_with("_H1") && !col2.ends_with("_H2") {
        return Err(format!(
            "Column '{}' at position {} does not have _H1 or _H2 suffix",
            col2,
            4 + pair_index * 2 + 1
        ));
    }

    // Check that one is _H1 and the other is _H2
    let has_h1 = col1.ends_with("_H1") || col2.ends_with("_H1");
    let has_h2 = col1.ends_with("_H2") || col2.ends_with("_H2");

    if !has_h1 || !has_h2 {
        return Err(format!(
            "Column pair {} ('{}', '{}') must have one _H1 and one _H2 column",
            pair_index + 1,
            col1,
            col2
        ));
    }

    // Get base sample names (without _H1/_H2)
    let sample1 = clean_sample_name(col1);
    let sample2 = clean_sample_name(col2);

    // Verify both columns belong to the same sample
    if sample1 != sample2 {
        return Err(format!(
            "Column pair {} has mismatched sample names: '{}' (from '{}') and '{}' (from '{}')",
            pair_index + 1,
            sample1,
            col1,
            sample2,
            col2
        ));
    }

    Ok(sample1.to_string())
}

/// Determine which column indices to keep based on sample selection
/// Returns tuple of (selected_columns, filtered_samples) where filtered_samples are unique sample names
fn determine_columns_to_keep(
    header_line: &str,
    samples_to_keep: Option<&Vec<String>>,
    samples_to_drop: Option<&Vec<String>>,
) -> (Vec<usize>, Vec<String>) {
    let header_fields: Vec<&str> = header_line.split('\t').collect();

    // Extract sample columns (everything after chr, start, end, info)
    let sample_columns: Vec<&str> = header_fields
        .iter()
        .skip(crate::filetype::STR_FIXED_COLUMNS)
        .copied()
        .collect();

    // Validate that we have an even number of sample columns (paired H1/H2)
    if !sample_columns.len().is_multiple_of(2) {
        eprintln!(
            "ERROR: Invalid file format - expected even number of sample columns (paired haplotypes)"
        );
        eprintln!("Found {} sample columns after chr/start/end/info", sample_columns.len());
        eprintln!("Each sample should have exactly 2 columns (e.g., sample_H1 and sample_H2)");
        std::process::exit(1);
    }

    // Validate all column pairs upfront
    for (pair_index, column_pair) in sample_columns.as_chunks::<2>().0.iter().enumerate() {
        if let Err(e) = validate_column_pair(column_pair, pair_index) {
            eprintln!("ERROR: Invalid sample column structure: {}", e);
            eprintln!(
                "\nExpected format: Each sample should have two columns with _H1 and _H2 suffixes"
            );
            eprintln!("Example: sample1_H1, sample1_H2, sample2_H1, sample2_H2, ...");
            std::process::exit(1);
        }
    }

    // If no sample filtering requested, keep all columns
    if samples_to_keep.is_none() && samples_to_drop.is_none() {
        let all_indices: Vec<usize> = (0..header_fields.len()).collect();
        let all_samples: Vec<String> = sample_columns
            .as_chunks::<2>()
            .0
            .iter()
            .map(|pair| clean_sample_name(pair[0]).to_string())
            .collect();
        return (all_indices, all_samples);
    }

    let mut selected_indices = vec![0, 1, 2, 3]; // Always keep chr, start, end, info
    let mut selected_samples = Vec::new();

    if let Some(to_keep) = samples_to_keep {
        // Keep only specified samples
        let keep_set: HashSet<String> = to_keep.iter().cloned().collect();

        for (i, column_pair) in sample_columns.as_chunks::<2>().0.iter().enumerate() {
            let sample_name = clean_sample_name(column_pair[0]);

            if keep_set.contains(sample_name) {
                // Add both H1 and H2 columns for this sample
                selected_indices.push(crate::filetype::STR_FIXED_COLUMNS + i * 2);
                selected_indices.push(crate::filetype::STR_FIXED_COLUMNS + i * 2 + 1);

                if !selected_samples.contains(&sample_name.to_string()) {
                    selected_samples.push(sample_name.to_string());
                }
            }
        }

        // Validate all requested samples were found
        let found_samples: HashSet<_> = selected_samples.iter().cloned().collect();
        let missing: Vec<_> = keep_set.difference(&found_samples).collect();
        if !missing.is_empty() {
            eprintln!("ERROR: The following samples were not found in the input file:");
            for sample in &missing {
                eprintln!("  - {}", sample);
            }
            eprintln!("\nAvailable samples:");
            let mut available: Vec<String> = sample_columns
                .as_chunks::<2>()
                .0
                .iter()
                .map(|pair| clean_sample_name(pair[0]).to_string())
                .collect();
            available.sort();
            available.dedup();
            for sample in available {
                eprintln!("  - {}", sample);
            }
            std::process::exit(1);
        }
    } else if let Some(to_drop) = samples_to_drop {
        // Drop specified samples, keep all others
        let drop_set: HashSet<String> = to_drop.iter().cloned().collect();

        for (i, column_pair) in sample_columns.as_chunks::<2>().0.iter().enumerate() {
            let sample_name = clean_sample_name(column_pair[0]);

            if !drop_set.contains(sample_name) {
                // Add both H1 and H2 columns for this sample
                selected_indices.push(crate::filetype::STR_FIXED_COLUMNS + i * 2);
                selected_indices.push(crate::filetype::STR_FIXED_COLUMNS + i * 2 + 1);

                if !selected_samples.contains(&sample_name.to_string()) {
                    selected_samples.push(sample_name.to_string());
                }
            }
        }

        // Check if all dropped samples existed
        let all_samples: Vec<String> = sample_columns
            .as_chunks::<2>()
            .0
            .iter()
            .map(|pair| clean_sample_name(pair[0]).to_string())
            .collect();
        let found_samples: HashSet<_> = all_samples.into_iter().collect();
        let not_found: Vec<_> = drop_set.difference(&found_samples).collect();
        if !not_found.is_empty() {
            eprintln!("WARNING: The following samples to drop were not found in the input file:");
            for sample in not_found {
                eprintln!("  - {}", sample);
            }
        }
    }

    (selected_indices, selected_samples)
}

/// Filter a tab-separated line to keep only selected columns
fn filter_columns(line: &str, selected_indices: &[usize]) -> String {
    let fields: Vec<&str> = line.split('\t').collect();
    selected_indices
        .iter()
        .map(|&i| fields.get(i).unwrap_or(&""))
        .cloned()
        .collect::<Vec<&str>>()
        .join("\t")
}

/// Fraction of alleles at a locus that were called. A `HAPLOID` marker is an allele that does not
/// exist, not one that failed to be called, so it counts towards neither side.
fn allele_call_rate(alleles: &[&str]) -> f64 {
    let expected = alleles
        .iter()
        .filter(|a| !crate::filetype::is_haploid_allele(a))
        .count();
    let called = alleles
        .iter()
        .filter(|a| crate::filetype::parse_allele(a).is_some())
        .count();
    if expected == 0 {
        1.0
    } else {
        called as f64 / expected as f64
    }
}

#[allow(clippy::too_many_arguments)]
pub fn filter(
    input: PathBuf,
    minlen: Option<u32>,
    minchange: Option<u32>,
    bed: Option<PathBuf>,
    call_rate: Option<f64>,
    min_cv: Option<f64>,
    samples: Option<String>,
    drop_samples: Option<String>,
) {
    // Validate call_rate range
    if let Some(rate) = call_rate
        && !(0.0..=1.0).contains(&rate)
    {
        eprintln!("ERROR: call-rate must be between 0.0 and 1.0");
        std::process::exit(1);
    }

    // Check if input exists
    if !input.exists() {
        eprintln!("ERROR: Input file does not exist: {}", input.display());
        std::process::exit(1);
    }

    // Verify input file has a valid header
    verify_header(&input).expect("Invalid input file format");

    // Determine if single-sample or combined file
    let is_combined = is_combined_file(&input).expect("Failed to read input file");

    // Validate min_cv is only used with combined files
    if min_cv.is_some() && !is_combined {
        eprintln!("ERROR: --min-cv filter can only be used with combined files (multi-sample)");
        std::process::exit(1);
    }

    // Warn about call_rate with single-sample files
    if call_rate.is_some() && !is_combined {
        eprintln!("WARNING: --call-rate filter is ignored for single-sample files");
    }

    // Validate samples/drop-samples with single-sample files
    if (samples.is_some() || drop_samples.is_some()) && !is_combined {
        eprintln!(
            "ERROR: --samples and --drop-samples filters can only be used with combined files (multi-sample)"
        );
        std::process::exit(1);
    }

    // Parse sample lists if provided
    let samples_to_keep = samples
        .as_ref()
        .map(|s| crate::utils::parse_sample_input(s));
    let samples_to_drop = drop_samples
        .as_ref()
        .map(|s| crate::utils::parse_sample_input(s));

    // Verify input file is sorted if bed filter is specified
    if bed.is_some() {
        eprintln!("Verifying input file is sorted...");
        let mut reader = crate::utils::reader(&input.to_string_lossy());
        if let Err(e) = verify_sorted(&mut reader, &input.to_string_lossy(), true) {
            eprintln!("ERROR: Input file is not sorted by chromosome and position: {}", e);
            std::process::exit(1);
        }
        eprintln!("✓ Input file is sorted");
    }

    // Load and verify BED file if specified
    let bed_intervals = if let Some(ref bed_path) = bed {
        if !bed_path.exists() {
            eprintln!("ERROR: BED file does not exist: {}", bed_path.display());
            std::process::exit(1);
        }

        eprintln!("Verifying BED file is sorted...");
        let mut bed_reader = crate::utils::reader(&bed_path.to_string_lossy());
        if let Err(e) = verify_sorted(&mut bed_reader, &bed_path.to_string_lossy(), false) {
            eprintln!("ERROR: BED file is not sorted by chromosome and position: {}", e);
            std::process::exit(1);
        }
        eprintln!("✓ BED file is sorted");

        eprintln!("Loading BED intervals...");
        let intervals = parse_bed_file(bed_path).expect("Failed to parse BED file");
        let total_intervals: usize = intervals.values().map(|v| v.len()).sum();
        eprintln!("✓ Loaded {} intervals from {} chromosomes", total_intervals, intervals.len());
        Some(intervals)
    } else {
        None
    };

    // Count total lines for progress indicator
    eprintln!("Counting lines...");
    let total_lines = count_lines(&input).expect("Failed to count lines");
    eprintln!("✓ Processing {} lines", total_lines);

    // Initialize counters for statistics
    let mut total_loci = 0;
    let mut filtered_by_bed = 0;
    let mut filtered_by_minlen = 0;
    let mut filtered_by_minchange = 0;
    let mut filtered_by_call_rate = 0;
    let mut filtered_by_cv = 0;
    let mut passed_loci = 0;

    // Initialize BED interval index for efficient sorted traversal
    let mut bed_index: HashMap<String, usize> = HashMap::new();

    // Process file line by line
    let reader = crate::utils::reader(&input.to_string_lossy());
    let stdout = io::stdout();
    let mut writer = io::BufWriter::new(stdout.lock());

    let mut line_num = 0;
    let progress_interval = (total_lines / 100).max(1000); // Update every 1% or 1000 lines
    let mut header_written = false;
    let mut selected_columns: Vec<usize> = Vec::new();

    for line in reader.lines() {
        let line = line.expect("Failed to read line");
        line_num += 1;

        // Print progress
        if line_num % progress_interval == 0 {
            eprint!(
                "\rProcessing: {}/{} ({:.1}%)",
                line_num,
                total_lines,
                (line_num as f64 / total_lines as f64) * 100.0
            );
        }

        // Skip and write metadata lines
        if line.starts_with('#') {
            writeln!(writer, "{}", line).expect("Failed to write metadata");
            continue;
        }

        // Write header (first non-metadata line)
        if !header_written {
            // Validate and store expected field count from header
            let header_fields: Vec<&str> = line.split('\t').collect();
            if header_fields.len() < crate::filetype::STR_MIN_COLUMNS {
                eprintln!("ERROR: Invalid header format");
                eprintln!(
                    "Expected at least {} columns (chromosome, begin, end, info, sample_H1, sample_H2)",
                    crate::filetype::STR_MIN_COLUMNS
                );
                eprintln!("Got {} columns", header_fields.len());
                std::process::exit(1);
            }

            // Use validation function if this is a STR file with proper header
            if header_fields[0] == "chromosome"
                && let Err(e) = crate::filetype::validate_str_header(&header_fields)
            {
                eprintln!("ERROR: Invalid STR file header: {}", e);
                std::process::exit(1);
            }

            // Determine which columns to keep based on sample selection
            let (cols, filtered_samples) = determine_columns_to_keep(
                &line,
                samples_to_keep.as_ref(),
                samples_to_drop.as_ref(),
            );
            selected_columns = cols;

            // Report sample filtering if applicable
            if samples_to_keep.is_some() || samples_to_drop.is_some() {
                eprintln!("✓ Selected {} samples for output", filtered_samples.len());
            }

            // Write filtered header
            let filtered_header = filter_columns(&line, &selected_columns);
            writeln!(writer, "{}", filtered_header).expect("Failed to write header");
            header_written = true;
            continue;
        }

        // Parse line
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < crate::filetype::STR_MIN_COLUMNS {
            eprintln!("ERROR: Invalid line {} in input file", line_num);
            eprintln!(
                "Expected at least {} columns (chr, start, end, info, H1, H2), got {}",
                crate::filetype::STR_MIN_COLUMNS,
                fields.len()
            );
            eprintln!("Line content: '{}'", line);
            eprintln!("\nThe file may be corrupted or in an incorrect format.");
            std::process::exit(1);
        }

        total_loci += 1;

        let chrom = fields[0];
        let start: u32 = fields[1].parse().expect("Invalid start position");
        let end: u32 = fields[2].parse().expect("Invalid end position");
        // Skip info field at index 3

        // Apply filters in order

        // 1. BED overlap filter (using efficient sorted traversal)
        if let Some(ref intervals) = bed_intervals
            && !overlaps_bed(chrom, start, end, intervals, &mut bed_index)
        {
            filtered_by_bed += 1;
            continue;
        }

        // Parse allele values (columns after fixed columns, skipping info at column 3)
        let alleles: Vec<&str> = fields[crate::filetype::STR_FIXED_COLUMNS..].to_vec();

        // 2. minlen filter (only positive values >= minlen)
        if let Some(min) = minlen {
            let has_expansion = alleles.iter().any(|&allele| {
                if let Ok(val) = allele.parse::<f64>() {
                    val.is_finite() && val >= min as f64
                } else {
                    false
                }
            });

            if !has_expansion {
                filtered_by_minlen += 1;
                continue;
            }
        }

        // 3. minchange filter (absolute value >= minchange)
        if let Some(min) = minchange {
            let has_change = alleles.iter().any(|&allele| {
                if let Ok(val) = allele.parse::<f64>() {
                    val.is_finite() && val.abs() >= min as f64
                } else {
                    false
                }
            });

            if !has_change {
                filtered_by_minchange += 1;
                continue;
            }
        }

        // 4. Call rate filter (only for combined files)
        if let Some(rate) = call_rate
            && is_combined
            && allele_call_rate(&alleles) < rate
        {
            filtered_by_call_rate += 1;
            continue;
        }

        // 5. Coefficient of variation filter (only for combined files)
        if let Some(min_cv_threshold) = min_cv
            && is_combined
        {
            let values: Vec<f64> = alleles
                .iter()
                .filter_map(|&a| a.parse::<f64>().ok())
                .collect();

            let cv = calculate_cv(&values);
            if cv < min_cv_threshold {
                filtered_by_cv += 1;
                continue;
            }
        }

        // Locus passed all filters
        passed_loci += 1;
        let filtered_line = filter_columns(&line, &selected_columns);
        writeln!(writer, "{}", filtered_line).expect("Failed to write output");
    }

    eprint!("\r"); // Clear progress line

    // Print statistics to stderr
    eprintln!("\n=== Filtering Statistics ===");
    eprintln!("Total loci processed: {}", total_loci);
    if bed.is_some() {
        eprintln!(
            "  Filtered by BED overlap: {} ({:.1}%)",
            filtered_by_bed,
            (filtered_by_bed as f64 / total_loci as f64) * 100.0
        );
    }
    if minlen.is_some() {
        eprintln!(
            "  Filtered by minlen: {} ({:.1}%)",
            filtered_by_minlen,
            (filtered_by_minlen as f64 / total_loci as f64) * 100.0
        );
    }
    if minchange.is_some() {
        eprintln!(
            "  Filtered by minchange: {} ({:.1}%)",
            filtered_by_minchange,
            (filtered_by_minchange as f64 / total_loci as f64) * 100.0
        );
    }
    if call_rate.is_some() && is_combined {
        eprintln!(
            "  Filtered by call-rate: {} ({:.1}%)",
            filtered_by_call_rate,
            (filtered_by_call_rate as f64 / total_loci as f64) * 100.0
        );
    }
    if min_cv.is_some() && is_combined {
        eprintln!(
            "  Filtered by min-cv: {} ({:.1}%)",
            filtered_by_cv,
            (filtered_by_cv as f64 / total_loci as f64) * 100.0
        );
    }
    eprintln!(
        "Loci passing filters: {} ({:.1}%)",
        passed_loci,
        (passed_loci as f64 / total_loci as f64) * 100.0
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_call_rate_ignores_haploid_alleles() {
        // A male sample on chrX (one allele, HAPLOID) next to a fully called female sample
        assert_eq!(allele_call_rate(&["10", "HAPLOID", "12", "14"]), 1.0);
        // A failed haploid call is still missing
        assert_eq!(allele_call_rate(&["NaN", "HAPLOID", "12", "14"]), 2.0 / 3.0);
        assert_eq!(allele_call_rate(&["10", "NaN", "12", "14"]), 0.75);
    }
}
