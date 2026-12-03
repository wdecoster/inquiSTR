//! A read split over several alignments counts once per locus. In the test BAM, three of the
//! fourteen alignments at the chr7 locus are extra alignments of reads that also have one there;
//! counted as separate reads, their near-reference pieces made up a spurious short allele.

use std::process::Command;

const BIN: &str = env!("CARGO_BIN_EXE_inquiSTR");

#[test]
fn test_split_reads_count_once_per_locus() {
    let output = Command::new(BIN)
        .args([
            "call",
            "test-data/small-test.bam",
            "--region-file",
            "test-data/test.bed",
        ])
        .args(["--unphased", "--vcf"])
        .output()
        .expect("failed to run inquiSTR");
    assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
    let stdout = String::from_utf8(output.stdout).unwrap();
    let record = stdout
        .lines()
        .find(|l| l.starts_with("chr7\t"))
        .expect("no chr7 record");
    let sample: Vec<&str> = record.split('\t').nth(9).unwrap().split(':').collect();
    // GT:RB:FRB:SUPPORT:DP
    assert_eq!(sample[1], "587,610", "{record}");
    assert_eq!(sample[4], "11", "{record}");
}
