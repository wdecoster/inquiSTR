//! `call --haploid`, end to end through the binary: the second allele on a haploid chromosome
//! is written as `HAPLOID` in the TSV and as a single-allele genotype in the VCF, for called
//! loci and for loci without enough reads alike.
//!
//! Driven through the binary because the no-call path only runs on a real batch fetch, and
//! `call` writes to stdout.

use std::process::Command;

const BIN: &str = env!("CARGO_BIN_EXE_inquiSTR");

/// Data lines of `call` on the test BAM, with chr7 haploid
fn call(extra: &[&str]) -> Vec<String> {
    let output = Command::new(BIN)
        .args([
            "call",
            "test-data/small-test.bam",
            "--region-file",
            "test-data/test.bed",
        ])
        .args(["--unphased", "--haploid", "chr7"])
        .args(extra)
        .output()
        .expect("failed to run inquiSTR");
    assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
    String::from_utf8(output.stdout)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#') && !l.starts_with("chromosome"))
        .map(String::from)
        .collect()
}

fn columns(line: &str) -> Vec<&str> {
    line.split('\t').collect()
}

#[test]
fn test_haploid_tsv_marks_second_allele() {
    let lines = call(&[]);
    assert!(!lines.is_empty());
    for line in &lines {
        let f = columns(line);
        assert_eq!(f[5], "HAPLOID", "{line}");
        assert!(f[4].parse::<f64>().unwrap().is_finite(), "{line}");
    }
}

#[test]
fn test_haploid_nocall_keeps_marker() {
    // Far more support than the test BAM has: every locus fails
    for line in call(&["--support", "1000"]) {
        let f = columns(&line);
        assert_eq!((f[4], f[5]), ("NaN", "HAPLOID"), "{line}");
    }
}

#[test]
fn test_haploid_vcf_genotype() {
    for line in call(&["--vcf"]) {
        let f = columns(&line);
        assert_eq!(f[8], "GT:RB:FRB:SUPPORT:DP");
        let sample: Vec<&str> = f[9].split(':').collect();
        assert_eq!(sample[0], "1", "{line}");
        assert!(sample[1].ends_with(",."), "{line}");
        assert!(sample[3].ends_with(",0"), "{line}");
    }
    for line in call(&["--vcf", "--support", "1000"]) {
        let sample: Vec<&str> = columns(&line)[9].split(':').collect();
        assert_eq!(sample[0], ".", "{line}");
    }
}
