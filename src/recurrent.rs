//! Rank loci by how many outlier carriers come from one group of samples.
//!
//! `prioritize` ranks candidates within each genome. This step asks the cohort-level question
//! instead: at which loci do several members of one group (a disease subtype, a family, a
//! clinical presentation) carry an outlier allele, more often than their share of the cohort
//! would predict? That is how a recurrent expansion shows itself in a cohort too small for an
//! association test, and it is meant to produce candidates for follow-up, not proof.
//!
//! Enrichment is a one-sided hypergeometric tail: given the carriers at a locus, how surprising
//! is it that this many of them belong to the group. It conditions on the number of carriers,
//! so a locus where everyone is an outlier (a noisy locus) earns nothing, and it is exact for
//! the small counts involved. It does not correct for structure that correlates with group
//! membership: ancestry, sequencing batch or contributing site will produce enrichment too.
//! The p-values rank candidates; the rows written are already selected on their counts, so
//! their number is not a multiple-testing denominator.
//!
//! Like `prioritize`, it reads only the outlier table, so regrouping is cheap.

use statrs::distribution::{DiscreteCDF, Hypergeometric};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::{BufRead, Write};
use std::path::{Path, PathBuf};

/// Configuration for the recurrence step
#[derive(Debug, Clone)]
pub struct RecurrentConfig {
    /// Outlier calls written by `inquiSTR outlier`
    pub calls: PathBuf,
    /// Two columns, sample and group; defines the cohort the enrichment is computed against
    pub groups: PathBuf,
    pub output: Option<PathBuf>,
    /// Report a locus for a group only when at least this many group members are carriers
    pub min_carriers: usize,
    /// Count a call as a carrier only when its score exceeds this many repeat units
    pub min_units: f64,
    /// Groups that are counted in the cohort but not reported as the group of interest
    pub background: Vec<String>,
}

/// The parts of the outlier table's header this step relies on
#[derive(Debug, Default)]
struct CallsHeader {
    file_type: Option<String>,
    method: Option<String>,
    zygosity: Option<String>,
    max_exceedance: Option<usize>,
    scanned_samples: Option<usize>,
}

/// One carrier at one locus
#[derive(Clone, Debug)]
struct Carrier {
    sample: String,
    length: f64,
    score: f64,
}

/// Carriers at one locus, and how many alleles passed the scan's gate before any filtering here
#[derive(Default)]
struct LocusCalls {
    carriers: Vec<Carrier>,
    passing_alleles: usize,
}

type LocusId = (String, u32, u32, String);

fn fail(msg: String) -> ! {
    eprintln!("ERROR: {}", msg);
    std::process::exit(1);
}

/// Read `sample<TAB>group` lines. Blank lines and lines starting with `#` are skipped.
fn read_groups(path: &Path) -> HashMap<String, String> {
    let reader = crate::utils::reader(&path.to_string_lossy());
    let mut groups = HashMap::new();
    for (i, line) in reader.lines().enumerate() {
        let line =
            line.unwrap_or_else(|e| fail(format!("Failed reading {}: {}", path.display(), e)));
        let line = line.trim_end_matches(['\r', '\n']);
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 2 || f[0].is_empty() || f[1].is_empty() {
            fail(format!(
                "{} line {}: expected two tab-separated columns, sample and group",
                path.display(),
                i + 1
            ));
        }
        if let Some(prev) = groups.insert(f[0].to_string(), f[1].to_string())
            && prev != f[1]
        {
            fail(format!(
                "{}: sample {} is listed in two groups ({} and {})",
                path.display(),
                f[0],
                prev,
                f[1]
            ));
        }
    }
    if groups.is_empty() {
        fail(format!("{} holds no samples", path.display()));
    }
    groups
}

/// Read outlier calls, keeping one carrier per sample per locus
fn read_calls(path: &Path, min_units: f64) -> (CallsHeader, BTreeMap<LocusId, LocusCalls>) {
    let reader = crate::utils::reader(&path.to_string_lossy());
    let mut header = CallsHeader::default();
    let mut columns: HashMap<String, usize> = HashMap::new();
    let mut loci: BTreeMap<LocusId, LocusCalls> = BTreeMap::new();

    for line in reader.lines() {
        let line =
            line.unwrap_or_else(|e| fail(format!("Failed reading {}: {}", path.display(), e)));
        if let Some(meta) = line.strip_prefix("# ") {
            if let Some((k, v)) = meta.split_once('=') {
                match k {
                    "file_type" => header.file_type = Some(v.to_string()),
                    "method" => header.method = Some(v.to_string()),
                    "zygosity" => header.zygosity = Some(v.to_string()),
                    "max_exceedance" => header.max_exceedance = v.parse().ok(),
                    "scanned_samples" => header.scanned_samples = v.parse().ok(),
                    _ => {}
                }
            }
            continue;
        }
        if line.starts_with('#') {
            continue;
        }
        if columns.is_empty() {
            match header.file_type.as_deref() {
                Some("outlier_calls") => {}
                other => fail(format!(
                    "{} has file_type={}; recurrent needs the complete output of inquiSTR \
                     outlier (file_type=outlier_calls). A prioritised shortlist is truncated per \
                     sample and would give wrong carrier counts.",
                    path.display(),
                    other.unwrap_or("<missing>")
                )),
            }
            for (i, name) in line.split('\t').enumerate() {
                columns.insert(name.to_string(), i);
            }
            for required in [
                "chromosome",
                "begin",
                "end",
                "motif",
                "sample",
                "event",
                "length",
                "score",
            ] {
                if !columns.contains_key(required) {
                    fail(format!(
                        "{} is missing the '{}' column; it does not look like inquiSTR outlier output",
                        path.display(),
                        required
                    ));
                }
            }
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        let get = |name: &str| -> &str {
            columns
                .get(name)
                .and_then(|i| f.get(*i))
                .copied()
                .unwrap_or("")
        };
        if get("event") != "outlier" {
            continue;
        }
        let (begin, end) = match (get("begin").parse::<u32>(), get("end").parse::<u32>()) {
            (Ok(b), Ok(e)) => (b, e),
            _ => fail(format!("{}: malformed coordinates in line: {}", path.display(), line)),
        };
        let key = (get("chromosome").to_string(), begin, end, get("motif").to_string());
        let locus = loci.entry(key).or_default();
        locus.passing_alleles += get("alleles_passing").parse::<usize>().unwrap_or(1);
        let score: f64 = get("score").parse().unwrap_or(f64::NAN);
        // Same rule as the scan's --min-units; a NaN score never exceeds it
        if min_units > 0.0 && (score.is_nan() || score <= min_units) {
            continue;
        }
        let sample = get("sample");
        if locus.carriers.iter().any(|c| c.sample == sample) {
            continue;
        }
        locus.carriers.push(Carrier {
            sample: sample.to_string(),
            length: get("length").parse().unwrap_or(f64::NAN),
            score,
        });
    }
    if columns.is_empty() {
        fail(format!("{} has no header line", path.display()));
    }
    (header, loci)
}

/// P(X >= observed) for the number of group members among `carriers` drawn from the cohort
fn enrichment_p(cohort: usize, group_size: usize, carriers: usize, observed: usize) -> f64 {
    if observed == 0 {
        return 1.0;
    }
    let dist = Hypergeometric::new(cohort as u64, group_size as u64, carriers as u64)
        .expect("carriers and group size never exceed the cohort");
    dist.sf(observed as u64 - 1)
}

fn median(values: &[f64]) -> f64 {
    let mut v: Vec<f64> = values.iter().copied().filter(|x| x.is_finite()).collect();
    if v.is_empty() {
        return f64::NAN;
    }
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2]
    } else {
        (v[n / 2 - 1] + v[n / 2]) / 2.0
    }
}

struct OutRow {
    locus: LocusId,
    group: String,
    group_size: usize,
    carriers_group: usize,
    carriers_total: usize,
    others: String,
    p: f64,
    median_length: f64,
    median_score: f64,
    capped: bool,
    samples: String,
}

/// Check the scan's settings against this run, failing where no result is possible and warning
/// where results would be misleading. Returns the scan's cap on passing alleles per locus.
fn check_header(header: &CallsHeader, config: &RecurrentConfig, cohort: usize) -> Option<usize> {
    let cap = match (header.method.as_deref(), header.max_exceedance) {
        (Some("percentile"), Some(k)) => Some(k + 1),
        (Some("percentile"), None) | (None, _) => {
            eprintln!(
                "WARNING: the calls do not record the scan's --max-exceedance; loci where more \
                 carriers exist than the scan reported cannot be flagged"
            );
            None
        }
        (Some(m), _) => {
            eprintln!(
                "WARNING: calls were made with --method {}; recurrence is designed for the \
                 percentile method, whose --max-exceedance sets how many carriers it can see",
                m
            );
            None
        }
    };
    if let Some(cap) = cap
        && cap < config.min_carriers
    {
        fail(format!(
            "the outlier scan reports at most {} allele(s) per locus (--max-exceedance {}), so \
             no locus can reach --min-carriers {}. Rerun the scan with --max-exceedance at least \
             as high as the number of carriers you want to see, minus one.",
            cap,
            cap - 1,
            config.min_carriers
        ));
    }
    if header.zygosity.as_deref() == Some("both") {
        eprintln!(
            "WARNING: the scan used --zygosity both, where --max-exceedance counts alleles, so a \
             homozygous carrier uses two of the places. --zygosity max counts one per sample."
        );
    }
    match header.scanned_samples {
        Some(n) if n != cohort => eprintln!(
            "WARNING: the outlier scan reported on {} samples, the groups file lists {}. \
             Enrichment is computed against the samples in the groups file, which should be \
             exactly the scanned samples.",
            n, cohort
        ),
        None => eprintln!(
            "WARNING: the calls do not record how many samples were scanned (inquiSTR older than \
             this version); make sure the groups file lists exactly the scanned samples"
        ),
        _ => {}
    }
    cap
}

pub fn recurrent(config: RecurrentConfig) {
    if config.min_carriers == 0 {
        fail("--min-carriers must be at least 1".to_string());
    }
    let groups = read_groups(&config.groups);
    let cohort = groups.len();
    let mut sizes: HashMap<&str, usize> = HashMap::new();
    for g in groups.values() {
        *sizes.entry(g.as_str()).or_default() += 1;
    }
    for b in &config.background {
        if !sizes.contains_key(b.as_str()) {
            fail(format!(
                "background group '{}' does not occur in {}",
                b,
                config.groups.display()
            ));
        }
    }

    let (header, loci) = read_calls(&config.calls, config.min_units);
    let cap = check_header(&header, &config, cohort);

    let mut unknown: HashSet<&str> = HashSet::new();
    for locus in loci.values() {
        for c in &locus.carriers {
            if !groups.contains_key(&c.sample) {
                unknown.insert(c.sample.as_str());
            }
        }
    }
    if !unknown.is_empty() {
        let mut list: Vec<&str> = unknown.into_iter().collect();
        list.sort_unstable();
        fail(format!(
            "{} sample(s) with outlier calls are missing from {}, e.g. {}. List every scanned \
             sample, with a group such as 'unassigned' where none applies.",
            list.len(),
            config.groups.display(),
            list.iter().take(5).cloned().collect::<Vec<_>>().join(", ")
        ));
    }

    let mut rows: Vec<OutRow> = Vec::new();
    for (locus, calls) in &loci {
        let mut by_group: BTreeMap<&str, Vec<&Carrier>> = BTreeMap::new();
        for c in &calls.carriers {
            by_group
                .entry(groups[&c.sample].as_str())
                .or_default()
                .push(c);
        }
        let total = calls.carriers.len();
        let capped = cap.is_some_and(|c| calls.passing_alleles >= c);
        for (group, members) in &by_group {
            if members.len() < config.min_carriers || config.background.iter().any(|b| b == group) {
                continue;
            }
            let mut others: Vec<(&str, usize)> = by_group
                .iter()
                .filter(|(g, _)| *g != group)
                .map(|(g, m)| (*g, m.len()))
                .collect();
            others.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(b.0)));
            let lengths: Vec<f64> = members.iter().map(|c| c.length).collect();
            let scores: Vec<f64> = members.iter().map(|c| c.score).collect();
            let mut names: Vec<&str> = members.iter().map(|c| c.sample.as_str()).collect();
            names.sort_unstable();
            rows.push(OutRow {
                locus: locus.clone(),
                group: group.to_string(),
                group_size: sizes[group],
                carriers_group: members.len(),
                carriers_total: total,
                others: if others.is_empty() {
                    ".".to_string()
                } else {
                    others
                        .iter()
                        .map(|(g, n)| format!("{}:{}", g, n))
                        .collect::<Vec<_>>()
                        .join(";")
                },
                p: enrichment_p(cohort, sizes[group], total, members.len()),
                median_length: median(&lengths),
                median_score: median(&scores),
                capped,
                samples: names.join(","),
            });
        }
    }
    rows.sort_by(|a, b| {
        a.p.partial_cmp(&b.p)
            .unwrap()
            .then(b.carriers_group.cmp(&a.carriers_group))
            .then(a.locus.cmp(&b.locus))
            .then(a.group.cmp(&b.group))
    });

    write_output(&config, cohort, cap, &rows);
    eprintln!(
        "{} loci with outlier carriers; {} locus-group rows with at least {} carriers in the group",
        loci.len(),
        rows.len(),
        config.min_carriers
    );
}

fn write_output(config: &RecurrentConfig, cohort: usize, cap: Option<usize>, rows: &[OutRow]) {
    let mut text = String::new();
    let mut line = |s: String| {
        text.push_str(&s);
        text.push('\n');
    };
    line("# file_type=recurrent_loci".to_string());
    line(format!("# version={}", crate::VERSION));
    line("# command=recurrent".to_string());
    line(format!("# calls={}", config.calls.display()));
    line(format!("# groups={}", config.groups.display()));
    line(format!("# cohort_size={}", cohort));
    line(format!("# min_carriers={}", config.min_carriers));
    line(format!("# min_units={}", config.min_units));
    line(format!("# background={}", config.background.join(",")));
    line(format!(
        "# carrier_cap={}",
        cap.map(|c| c.to_string())
            .unwrap_or_else(|| "none".to_string())
    ));
    line(format!("# rows={}", rows.len()));
    line(
        "chromosome\tbegin\tend\tmotif\tgroup\tgroup_size\tcarriers_group\tcarriers_total\t\
         carriers_other\tenrichment_p\tmedian_length\tmedian_score\tcapped\tsamples"
            .to_string(),
    );
    for r in rows {
        line(format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.6e}\t{:.1}\t{:.2}\t{}\t{}",
            r.locus.0,
            r.locus.1,
            r.locus.2,
            r.locus.3,
            r.group,
            r.group_size,
            r.carriers_group,
            r.carriers_total,
            r.others,
            r.p,
            r.median_length,
            r.median_score,
            r.capped,
            r.samples
        ));
    }
    let written = match &config.output {
        None => {
            let mut out = std::io::stdout().lock();
            out.write_all(text.as_bytes()).and_then(|_| out.flush())
        }
        Some(p) => {
            let f = std::fs::File::create(p)
                .unwrap_or_else(|e| fail(format!("Failed to create {}: {}", p.display(), e)));
            if p.extension().is_some_and(|e| e == "gz") {
                let mut gz = flate2::write::GzEncoder::new(f, flate2::Compression::default());
                gz.write_all(text.as_bytes())
                    .and_then(|_| gz.finish().map(|_| ()))
            } else {
                let mut f = f;
                f.write_all(text.as_bytes()).and_then(|_| f.flush())
            }
        }
    };
    written.unwrap_or_else(|e| fail(format!("Failed writing output: {}", e)));
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tmp(content: &str) -> tempfile::NamedTempFile {
        let mut f = tempfile::NamedTempFile::new().unwrap();
        f.write_all(content.as_bytes()).unwrap();
        f
    }

    const HEAD: &str = "# file_type=outlier_calls\n# method=percentile\n# zygosity=max\n# max_exceedance=3\n# samples=10\n# scanned_samples=10\n\
chromosome\tbegin\tend\tmotif\tsample\tevent\tallele\tlength\talleles_passing\tscore\tsignificance\tmethod\tevidence\n";

    fn call(locus: u32, sample: &str, score: f64) -> String {
        format!(
            "chr1\t{}\t{}\tCAG\t{}\toutlier\tH1\t{}\t1\t{}\t0.1\tpercentile\t.\n",
            locus,
            locus + 30,
            sample,
            100.0 + score,
            score
        )
    }

    fn groups() -> tempfile::NamedTempFile {
        // 10 samples: a1-a3 in A, b1-b5 in B, c1-c2 in C
        let mut s = String::new();
        for i in 1..=3 {
            s += &format!("a{}\tA\n", i);
        }
        for i in 1..=5 {
            s += &format!("b{}\tB\n", i);
        }
        s += "c1\tC\nc2\tC\n";
        tmp(&s)
    }

    fn run(
        calls: &str,
        min_carriers: usize,
        min_units: f64,
        background: Vec<String>,
    ) -> Vec<Vec<String>> {
        let c = tmp(calls);
        let g = groups();
        let out = tempfile::NamedTempFile::new().unwrap();
        recurrent(RecurrentConfig {
            calls: c.path().to_path_buf(),
            groups: g.path().to_path_buf(),
            output: Some(out.path().to_path_buf()),
            min_carriers,
            min_units,
            background,
        });
        std::fs::read_to_string(out.path())
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with('#') && !l.starts_with("chromosome"))
            .map(|l| l.split('\t').map(String::from).collect())
            .collect()
    }

    #[test]
    fn test_hypergeometric_tail_matches_hand_calculation() {
        // 3 of 3 carriers from a group of 3 in a cohort of 10: 1 / C(10,3) = 1/120
        assert!((enrichment_p(10, 3, 3, 3) - 1.0 / 120.0).abs() < 1e-12);
        // At least 2 of 3 carriers from that group: (C(3,2)*7 + 1) / 120 = 22/120
        assert!((enrichment_p(10, 3, 3, 2) - 22.0 / 120.0).abs() < 1e-12);
        // Tiny tails stay exact rather than rounding to zero
        let p = enrichment_p(1000, 20, 20, 20);
        assert!(p > 0.0 && p < 1e-40);
    }

    #[test]
    fn test_group_concentrated_locus_ranks_above_spread_locus() {
        let mut calls = HEAD.to_string();
        // locus 100: three carriers, all from A
        for s in ["a1", "a2", "a3"] {
            calls += &call(100, s, 10.0);
        }
        // locus 200: two A carriers among four, spread over groups
        for s in ["a1", "a2", "b1", "c1"] {
            calls += &call(200, s, 10.0);
        }
        let rows = run(&calls, 2, 0.0, vec![]);
        assert_eq!(rows.len(), 2, "only group A reaches two carriers anywhere");
        assert_eq!(rows[0][1], "100");
        assert_eq!(rows[0][6], "3");
        assert_eq!(rows[0][7], "3");
        assert_eq!(rows[0][8], ".");
        assert_eq!(rows[1][1], "200");
        assert_eq!(rows[1][8], "B:1;C:1");
        assert_eq!(rows[0][13], "a1,a2,a3");
    }

    #[test]
    fn test_min_units_drops_weak_carriers_and_cap_is_flagged() {
        let mut calls = HEAD.to_string();
        for (s, score) in [("b1", 8.0), ("b2", 9.0), ("b3", 1.0), ("b4", 7.0)] {
            calls += &call(300, s, score);
        }
        let all = run(&calls, 2, 0.0, vec![]);
        assert_eq!(all[0][7], "4");
        assert_eq!(all[0][12], "true", "4 carriers reach the cap of max_exceedance + 1");
        let strong = run(&calls, 2, 5.0, vec![]);
        assert_eq!(strong[0][6], "3");
        assert_eq!(strong[0][7], "3");
        assert_eq!(strong[0][12], "true", "the cap is judged on what the scan reported");
    }

    #[test]
    fn test_background_groups_are_counted_but_not_reported() {
        let mut calls = HEAD.to_string();
        for s in ["c1", "c2", "a1"] {
            calls += &call(400, s, 10.0);
        }
        let rows = run(&calls, 2, 0.0, vec!["C".to_string()]);
        assert!(rows.is_empty());
        let rows = run(&calls, 1, 0.0, vec!["C".to_string()]);
        assert_eq!(rows.len(), 1);
        assert_eq!(rows[0][4], "A");
        assert_eq!(rows[0][8], "C:2");
    }

    #[test]
    fn test_dropout_rows_and_duplicate_samples_are_not_carriers() {
        let mut calls = HEAD.to_string();
        calls += &call(500, "a1", 10.0);
        calls += &call(500, "a1", 12.0);
        calls += "chr1\t500\t530\tCAG\ta2\tdropout\tboth\tNaN\t0\tNaN\tNaN\tpercentile\t.\n";
        let rows = run(&calls, 1, 0.0, vec![]);
        assert_eq!(rows.len(), 1);
        assert_eq!(rows[0][6], "1");
        assert_eq!(rows[0][7], "1");
    }

    #[test]
    fn test_end_to_end_from_a_combined_file() {
        let names = ["a1", "a2", "a3", "b1", "b2", "b3", "b4", "b5", "c1", "c2"];
        let mut combined = String::from("# file_type=combined_call\nchromosome\tbegin\tend\tinfo");
        for n in names {
            combined += &format!("\t{}_H1\t{}_H2", n, n);
        }
        combined += "\n";
        // locus 1: a1-a3 share an expansion of about +60 bp; locus 2: one b sample only
        let mut l1 = String::from("chr1\t100\t130\tCAG");
        let mut l2 = String::from("chr2\t100\t130\tCAG");
        for (i, n) in names.iter().enumerate() {
            let v = if n.starts_with('a') {
                60 + 3 * i as i32
            } else {
                (i % 2) as i32 * 3
            };
            l1 += &format!("\t{}\t0", v);
            l2 += &format!("\t{}\t0", if *n == "b2" { 90 } else { 0 });
        }
        combined += &format!("{}\n{}\n", l1, l2);
        let dir = tempfile::tempdir().unwrap();
        let combined_path = dir.path().join("combined.tsv");
        std::fs::write(&combined_path, combined).unwrap();
        let calls_path = dir.path().join("calls.tsv.gz");
        crate::outlier_scan::scan(crate::outlier_scan::ScanConfig {
            combined: combined_path,
            output: Some(calls_path.clone()),
            method: crate::outlier_methods::Method::Percentile,
            threads: 0,
            zygosity: crate::outlier_scan::Zygosity::Max,
            max_exceedance: 4,
            zscore: 3.0,
            min_units: 0.0,
            minsize: 0,
            samples: None,
            related: None,
            report_dropout: false,
            min_call_rate: 0.0,
            regions: None,
        });
        let g = groups();
        let out = dir.path().join("recurrent.tsv.gz");
        recurrent(RecurrentConfig {
            calls: calls_path,
            groups: g.path().to_path_buf(),
            output: Some(out.clone()),
            min_carriers: 2,
            min_units: 5.0,
            background: vec![],
        });
        let text = crate::utils::reader(&out.to_string_lossy())
            .lines()
            .map(|l| l.unwrap())
            .collect::<Vec<_>>();
        assert!(text.iter().any(|l| l == "# carrier_cap=5"));
        let rows: Vec<Vec<&str>> = text
            .iter()
            .filter(|l| !l.starts_with('#') && !l.starts_with("chromosome"))
            .map(|l| l.split('\t').collect())
            .collect();
        assert_eq!(rows.len(), 1, "only the shared expansion has two carriers in one group");
        let r = &rows[0];
        assert_eq!((r[0], r[4], r[6], r[7]), ("chr1", "A", "3", "3"));
        assert_eq!(r[13], "a1,a2,a3");
        assert!((r[9].parse::<f64>().unwrap() - 1.0 / 120.0).abs() < 1e-9);
    }
}
