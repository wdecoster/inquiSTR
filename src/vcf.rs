use std::io::{self, Write};

/// Columns of the intermediate TSV the VCF is built from: the call columns, then the reads
/// supporting each haplotype and the read depth (see `Genotype::format_output_with_support`).
const SUPPORT_COLUMNS: usize = crate::filetype::STR_MIN_COLUMNS + 3;

use crate::filetype::{is_haploid_allele, parse_allele};

struct SampleFields {
    gt: &'static str,
    rb: [String; 2],
    frb: [String; 2],
    svlen: String,
}

/// `haploid` marks a locus on a chromosome given to `--haploid` (H2 is `HAPLOID`): its single
/// allele sits in phase1, so the genotype is written with one allele (`1`, or `.` for a
/// no-call) rather than as a diploid call with a missing second allele (`1/.`).
fn sample_fields(
    phase1: Option<f64>,
    phase2: Option<f64>,
    interval_length: f64,
    haploid: bool,
) -> SampleFields {
    let fmt = |v: f64| format!("{:.0}", v);
    let missing = ".".to_string();

    if haploid {
        return match phase1 {
            None => SampleFields {
                gt: ".",
                rb: [missing.clone(), missing.clone()],
                frb: [missing.clone(), missing.clone()],
                svlen: missing,
            },
            Some(p1) => SampleFields {
                gt: "1",
                rb: [fmt(p1), missing.clone()],
                frb: [fmt(p1 + interval_length), missing],
                svlen: fmt(p1),
            },
        };
    }

    match (phase1, phase2) {
        (None, None) => SampleFields {
            gt: "./.",
            rb: [missing.clone(), missing.clone()],
            frb: [missing.clone(), missing.clone()],
            svlen: missing,
        },
        (None, Some(p2)) => SampleFields {
            gt: "./1",
            rb: [missing.clone(), fmt(p2)],
            frb: [missing.clone(), fmt(p2 + interval_length)],
            svlen: fmt(p2),
        },
        (Some(p1), None) => SampleFields {
            gt: "1/.",
            rb: [fmt(p1), missing.clone()],
            frb: [fmt(p1 + interval_length), missing],
            svlen: fmt(p1),
        },
        (Some(p1), Some(p2)) => {
            let gt = if (p1 - p2).abs() < 0.5 { "1|1" } else { "1|2" };
            SampleFields {
                gt,
                rb: [fmt(p1), fmt(p2)],
                frb: [fmt(p1 + interval_length), fmt(p2 + interval_length)],
                svlen: fmt(p1.max(p2)),
            }
        }
    }
}

/// Write VCF to stdout by reading from a TSV file (avoids keeping all genotypes in memory).
/// Loci whose second allele is `HAPLOID` get a haploid genotype.
pub fn write_vcf_to_stdout(
    tsv_path: &std::path::Path,
    sample: &str,
    reference: &Option<String>,
    bam: &str,
) -> crate::errors::InquiSTRResult<()> {
    use crate::errors::InquiSTRError;
    use std::fs::File;
    use std::io::{BufRead, BufReader};

    let stdout = io::stdout();
    let mut writer = io::BufWriter::new(stdout);

    // Write VCF header
    writeln!(writer, "##fileformat=VCFv4.3").expect("Failed writing VCF header");
    writeln!(writer, "##source=inquiSTR").expect("Failed writing VCF header");

    // Add reference if provided
    if let Some(ref_path) = reference {
        writeln!(writer, "##reference={}", ref_path).expect("Failed writing VCF header");
    }

    // Add contig lines from BAM/CRAM header
    if let Ok(chrom_lengths) =
        crate::bam_utils::get_chrom_lengths_from_bam_header(bam.to_string(), reference)
    {
        let mut contigs: Vec<_> = chrom_lengths.into_iter().collect();
        contigs.sort_by(|a, b| a.0.cmp(&b.0));
        for (name, length) in contigs {
            writeln!(writer, "##contig=<ID={},length={}>", name, length)
                .expect("Failed writing VCF header");
        }
    }

    // Add INFO fields
    writeln!(
        writer,
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position of the variant\">"
    )
    .expect("Failed writing VCF header");
    writeln!(
        writer,
        "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of structural variant\">"
    )
    .expect("Failed writing VCF header");
    writeln!(writer, "##INFO=<ID=SVLEN,Number=.,Type=Integer,Description=\"Difference in length between REF and ALT alleles\">").expect("Failed writing VCF header");

    // Add FORMAT fields
    writeln!(writer, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">")
        .expect("Failed writing VCF header");
    writeln!(
        writer,
        "##FORMAT=<ID=RB,Number=2,Type=Integer,Description=\"Repeat length of the two alleles in bases relative to reference\">"
    )
    .expect("Failed writing VCF header");
    writeln!(
        writer,
        "##FORMAT=<ID=FRB,Number=2,Type=Integer,Description=\"Full repeat length of the two alleles in bases\">"
    )
    .expect("Failed writing VCF header");

    // Add ALT definition for STR
    writeln!(
        writer,
        "##FORMAT=<ID=SUPPORT,Number=2,Type=Integer,Description=\"Number of reads assigned to each haplotype\">"
    )
    .expect("Failed writing VCF header");
    writeln!(
        writer,
        "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Number of reads counted at the locus (MAPQ above 10, a split read once)\">"
    )
    .expect("Failed writing VCF header");

    // Add ALT definition for STR
    writeln!(writer, "##ALT=<ID=STR,Description=\"Short Tandem Repeat\">")
        .expect("Failed writing VCF header");

    // Write column headers
    writeln!(writer, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}", sample)
        .expect("Failed writing VCF header");

    // Read TSV and convert to VCF records
    let reader = BufReader::new(File::open(tsv_path)?);

    let mut idx = 0;
    for (line_number, line) in reader.lines().enumerate() {
        let line = line?;
        // On a malformed line, finish the VCF records written so far before reporting it
        let malformed = |writer: &mut io::BufWriter<io::Stdout>, what: String| {
            writer.flush().ok();
            InquiSTRError::new(format!(
                "Malformed line {} in intermediate file {}: {what}",
                line_number + 1,
                tsv_path.display()
            ))
        };

        // Skip header line
        if line.starts_with("chromosome") || line.starts_with('#') {
            continue;
        }

        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() != SUPPORT_COLUMNS {
            let what = format!("expected {SUPPORT_COLUMNS} columns, got {}", fields.len());
            return Err(malformed(&mut writer, what));
        }

        let chrom = fields[0];
        let (Ok(start), Ok(end)) = (fields[1].parse::<u32>(), fields[2].parse::<u32>()) else {
            let what = format!("invalid coordinates {}-{}", fields[1], fields[2]);
            return Err(malformed(&mut writer, what));
        };
        let _info = fields[3]; // Currently unused, but available if needed
        let phase1_str = fields[crate::filetype::STR_FIXED_COLUMNS];
        let phase2_str = fields[crate::filetype::STR_FIXED_COLUMNS + 1];

        idx += 1;
        let pos = start + 1; // VCF is 1-based
        let id = format!("STR_{}", idx);

        let phase1 = parse_allele(phase1_str);
        let phase2 = parse_allele(phase2_str);
        let support = &fields[crate::filetype::STR_MIN_COLUMNS..];

        let haploid = is_haploid_allele(phase2_str);
        let s = sample_fields(phase1, phase2, (end - start) as f64, haploid);

        let info = format!("END={};SVTYPE=STR;SVLEN={}", end, s.svlen);
        let sample_data = format!(
            "{}:{},{}:{},{}:{},{}:{}",
            s.gt, s.rb[0], s.rb[1], s.frb[0], s.frb[1], support[0], support[1], support[2]
        );

        writeln!(
            writer,
            "{}\t{}\t{}\tN\t<STR>\t.\t.\t{}\tGT:RB:FRB:SUPPORT:DP\t{}",
            chrom, pos, id, info, sample_data
        )
        .expect("Failed writing VCF record");
    }

    writer.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_nan_allele_is_missing() {
        // The TSV writes no-calls as `NaN`, which `f64::from_str` accepts
        assert_eq!(parse_allele("NaN"), None);
        assert_eq!(parse_allele("nan"), None);
        assert_eq!(parse_allele("12.5"), Some(12.5));
        assert_eq!(parse_allele("-3"), Some(-3.0));
    }

    #[test]
    fn test_nocall_writes_missing_genotype() {
        let s = sample_fields(parse_allele("NaN"), parse_allele("NaN"), 30.0, false);
        assert_eq!(s.gt, "./.");
        assert_eq!(s.rb, [".".to_string(), ".".to_string()]);
        assert_eq!(s.frb, [".".to_string(), ".".to_string()]);
        assert_eq!(s.svlen, ".");
    }

    #[test]
    fn test_one_allele_nocall() {
        let s = sample_fields(parse_allele("6"), parse_allele("NaN"), 30.0, false);
        assert_eq!(s.gt, "1/.");
        assert_eq!(s.rb, ["6".to_string(), ".".to_string()]);
        assert_eq!(s.frb, ["36".to_string(), ".".to_string()]);
    }

    #[test]
    fn test_haploid_locus_writes_single_allele_genotype() {
        let s = sample_fields(parse_allele("104"), parse_allele("HAPLOID"), 62.0, true);
        assert_eq!(s.gt, "1");
        assert_eq!(s.rb, ["104".to_string(), ".".to_string()]);
        assert_eq!(s.frb, ["166".to_string(), ".".to_string()]);

        let s = sample_fields(parse_allele("NaN"), parse_allele("HAPLOID"), 62.0, true);
        assert_eq!(s.gt, ".");
    }

    #[test]
    fn test_malformed_intermediate_is_an_error_not_an_exit() {
        // Two records run together, as when concurrent runs shared one intermediate file
        let mut tsv = tempfile::NamedTempFile::new().unwrap();
        writeln!(tsv, "chromosome\tbegin\tend\tinfo\ts_H1\ts_H2").unwrap();
        writeln!(tsv, "chr7\t100\t130\t.\t0\t3\t5\t6\t11").unwrap();
        writeln!(tsv, "chr7\t200\t230\t.\t0\t3\tchr7\t300\t330\t.\t0\t3\t5\t6\t11").unwrap();
        tsv.flush().unwrap();

        let err = write_vcf_to_stdout(tsv.path(), "s", &None, "test-data/small-test.bam")
            .expect_err("a 15-column line must be rejected");
        let msg = err.to_string();
        assert!(msg.contains("line 3"), "{msg}");
        assert!(msg.contains("expected 9 columns, got 15"), "{msg}");
    }
}
