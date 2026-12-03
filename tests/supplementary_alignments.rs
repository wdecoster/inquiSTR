//! Secondary and supplementary alignments are not counted as reads. In the test BAM, three of
//! the fourteen alignments at the chr7 locus are such pieces of reads already counted through
//! their primary alignment; counted as reads, they made up a spurious near-reference allele.

use std::process::Command;

const BIN: &str = env!("CARGO_BIN_EXE_inquiSTR");

#[test]
fn test_supplementary_alignments_do_not_form_an_allele() {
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
