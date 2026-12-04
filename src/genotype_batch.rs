use log::{error, warn};
use rust_htslib::bam::Read;
use rust_htslib::bam::ext::BamRecordExtensions;
use std::collections::HashMap;
use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, Ordering};

use crate::bam_utils::{get_bam_reader, get_bam_reader_with_validation, is_accidental_2d};
use crate::batching::Batch;
use crate::call::Genotype;
use crate::errors::{InquiSTRError, InquiSTRResult};
use crate::repeats::RepeatInterval;

// Global mutex to serialize BAM/CRAM reader creation and fetch operations
// This prevents concurrent htslib index operations that can cause segfaults in cram_index_free
static BAM_READER_LOCK: Mutex<()> = Mutex::new(());

// Track whether phasing validation has been performed (only needed once, on first batch)
static PHASING_VALIDATED: AtomicBool = AtomicBool::new(false);

/// Represents a STR call from a single read
#[derive(Clone, Copy)] // Make it Copy for better performance
pub enum CallType {
    Span(i64),
    Clip(i64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Phase {
    Phase1,
    Phase2,
}

impl Phase {
    pub fn from_u8(value: u8) -> Option<Phase> {
        match value {
            1 => Some(Phase::Phase1),
            2 => Some(Phase::Phase2),
            _ => None,
        }
    }
}

pub struct Call {
    value: CallType,
    hp_tag: Option<Phase>,
    /// Phase set (PS tag) of an HP-tagged read; HP values only compare within one phase set
    phase_set: Option<i64>,
    /// Identifies the read when it is split over several alignments (it carries an SA tag), so
    /// a locus counts it once; `None` otherwise
    molecule: Option<u64>,
    /// Whether this is a supplementary alignment; a read only counts at a locus through its
    /// primary alignment
    supplementary: bool,
}

impl Call {
    /// Extract the numeric STR length difference regardless of call type
    ///
    /// Returns the signed length difference from reference for both
    /// spanning reads (Call::Span) and soft-clipped reads (Call::Clip).
    #[inline]
    pub fn value(&self) -> i64 {
        match self.value {
            CallType::Span(v) | CallType::Clip(v) => v,
        }
    }
}

/// Calculate the median STR length difference from reference genome
///
/// Spanning reads (Call::Span) are preferred over soft-clipped reads (Call::Clip)
/// for more accurate genotyping. The algorithm:
///
/// 1. If fewer than `support` calls, return NaN (insufficient data)
/// 2. Separate calls into spanning and clipped groups
/// 3. If ≥ `support` spanning reads exist, use only those for median
/// 4. If `require_spanning` is set and spanning reads < `support`, return NaN
/// 5. Otherwise, use all spanning reads + largest soft-clips to reach `support` threshold
/// 6. Return median of the selected reads
///
/// # Arguments
/// * `array` - Array of STR calls (sorted or unsorted)
/// * `support` - Minimum number of reads required
/// * `require_spanning` - If true, return NaN when fewer than `support` spanning reads are available
///
/// # Returns
/// Median STR length difference from reference, or NaN if insufficient support
pub fn median_str_length(array: &[&Call], support: usize, require_spanning: bool) -> f64 {
    if array.len() < support {
        return f64::NAN;
    }

    // Separate spanning and clipped reads
    // Pre-size to actual array length since we'll likely use most/all of them
    let mut spanning = Vec::with_capacity(array.len());
    let mut clipped = Vec::with_capacity(array.len());

    for call in array {
        match call.value {
            CallType::Span(v) => spanning.push(v),
            CallType::Clip(v) => clipped.push(v),
        }
    }

    // Use spanning reads if we have enough, otherwise supplement with largest clips
    let mut values = if spanning.len() >= support {
        spanning
    } else if require_spanning {
        return f64::NAN;
    } else {
        // Sort clipped from large to small to get the largest clips
        clipped.sort_unstable_by(|a, b| b.cmp(a));
        spanning.extend_from_slice(&clipped[0..(support - spanning.len()).min(clipped.len())]);
        spanning
    };

    values.sort_unstable();

    // Calculate median
    if (values.len() % 2) == 0 {
        let ind_left = values.len() / 2 - 1;
        let ind_right = values.len() / 2;
        (values[ind_left] + values[ind_right]) as f64 / 2.0
    } else {
        values[values.len() / 2] as f64
    }
}

fn from_record_with_target(
    record: &rust_htslib::bam::Record,
    minlen: u32,
    target_interval: &(u32, u32), // (start, end)
    no_extend: bool,
) -> Call {
    // Pre-compute STR calls for all overlapping targets
    let &(target_start, target_end) = target_interval;

    // Calculate STR call using the original coordinates, optionally with 10bp analysis padding
    let (analysis_start, analysis_end) = if no_extend {
        (target_start, target_end)
    } else {
        (target_start.saturating_sub(10), target_end + 10)
    };
    calculate_str_call_for_region(record, minlen, analysis_start, analysis_end)
}

/// An identifier for a read that is split over several alignments, so its alignments at one
/// locus can be recognised as one molecule; `None` for reads aligned in one piece.
///
/// Every alignment of a split read lists the read's other alignments in its SA tag, so the set
/// of pieces (the alignment itself plus its SA entries) is the same from each piece and
/// identifies the read. Each piece is described by its chromosome, position, strand, leading
/// clip and reference span, which every piece reports the same way whether the clips are soft
/// or hard, so reads that start and split at the same positions (as in targeted sequencing)
/// still differ by where in the read they split. Unlike the read name, this does not depend on
/// names being decoded, which inquiSTR skips for CRAM files.
///
/// `chromosome` is the name of the record's own chromosome, as the SA tag would write it.
fn molecule_id(record: &rust_htslib::bam::Record, chromosome: &str) -> Option<u64> {
    use std::hash::{Hash, Hasher};
    let Ok(rust_htslib::bam::record::Aux::String(sa)) = record.aux(b"SA") else {
        return None;
    };
    let own_ops = record
        .cigar()
        .iter()
        .map(|op| (op.char(), op.len()))
        .collect::<Vec<_>>();
    let (clip, span) = clip_and_span(own_ops.into_iter());
    let mut pieces = vec![(chromosome, record.pos() + 1, record.is_reverse(), clip, span)];
    // SA entries: rname,pos,strand,CIGAR,mapQ,NM; with 1-based positions
    for entry in sa.split(';').filter(|e| !e.is_empty()) {
        let mut fields = entry.split(',');
        let (Some(rname), Some(pos), Some(strand), Some(cigar)) =
            (fields.next(), fields.next(), fields.next(), fields.next())
        else {
            return None;
        };
        let (clip, span) = clip_and_span(parse_cigar(cigar)?.into_iter());
        pieces.push((rname, pos.parse().ok()?, strand == "-", clip, span));
    }
    pieces.sort_unstable();
    let mut hasher = std::hash::DefaultHasher::new();
    pieces.hash(&mut hasher);
    Some(hasher.finish())
}

/// The (operation, length) pairs of a CIGAR string such as `100S4M2D`, or `None` if malformed
fn parse_cigar(cigar: &str) -> Option<Vec<(char, u32)>> {
    let mut ops = Vec::new();
    let mut len: u32 = 0;
    for c in cigar.chars() {
        if let Some(d) = c.to_digit(10) {
            len = len.checked_mul(10)?.checked_add(d)?;
        } else {
            ops.push((c, len));
            len = 0;
        }
    }
    Some(ops)
}

/// The leading clip (soft and hard alike) and reference span of an alignment's CIGAR
fn clip_and_span(ops: impl Iterator<Item = (char, u32)>) -> (u32, u32) {
    let (mut clip, mut span, mut leading) = (0, 0, true);
    for (op, len) in ops {
        match op {
            'S' | 'H' if leading => clip += len,
            'M' | 'D' | 'N' | '=' | 'X' => {
                leading = false;
                span += len;
            }
            _ => leading = false,
        }
    }
    (clip, span)
}

/// The haplotype (HP) and, for HP-tagged reads, phase set (PS) tags of a read
fn phase_tags(record: &rust_htslib::bam::Record) -> (Option<Phase>, Option<i64>) {
    let hp_tag = record.aux(b"HP").ok().and_then(|aux| match aux {
        rust_htslib::bam::record::Aux::U8(val) => Some(Phase::from_u8(val)?),
        rust_htslib::bam::record::Aux::I32(val) if (0..=255).contains(&val) => {
            Some(Phase::from_u8(val as u8)?)
        }
        _ => None,
    });
    // The phase set only matters for reads with an HP tag, so untagged reads skip the lookup
    let phase_set = hp_tag.and_then(|_| match record.aux(b"PS").ok()? {
        rust_htslib::bam::record::Aux::I8(v) => Some(i64::from(v)),
        rust_htslib::bam::record::Aux::U8(v) => Some(i64::from(v)),
        rust_htslib::bam::record::Aux::I16(v) => Some(i64::from(v)),
        rust_htslib::bam::record::Aux::U16(v) => Some(i64::from(v)),
        rust_htslib::bam::record::Aux::I32(v) => Some(i64::from(v)),
        rust_htslib::bam::record::Aux::U32(v) => Some(i64::from(v)),
        _ => None,
    });
    (hp_tag, phase_set)
}

/// Count each molecule once at a locus. A read split over several alignments (primary and
/// supplementary) can have more than one overlapping the locus: at a long expansion typically
/// the alignment ending in a soft clip that holds the expansion, and a short piece of the repeat
/// aligned as if it were reference length.
///
/// A read counts only if its primary alignment overlaps the locus, so a supplementary piece
/// whose read is aligned elsewhere is not counted as a read of its own. Of the read's
/// alignments here, the one with the largest length change is kept (a spanning one on a tie),
/// and it inherits a haplotype tag from the others if it has none itself.
fn one_call_per_molecule(calls: &mut Vec<Call>) {
    if calls
        .iter()
        .all(|c| c.molecule.is_none() && !c.supplementary)
    {
        return;
    }
    let with_primary: std::collections::HashSet<u64> = calls
        .iter()
        .filter(|c| !c.supplementary)
        .filter_map(|c| c.molecule)
        .collect();
    let mut kept: HashMap<u64, usize> = HashMap::new();
    let mut drop = vec![false; calls.len()];
    for i in 0..calls.len() {
        let Some(id) = calls[i].molecule.filter(|id| with_primary.contains(id)) else {
            // A supplementary piece without its primary here (or without an SA tag to link it)
            drop[i] = calls[i].supplementary;
            continue;
        };
        let Some(&k) = kept.get(&id) else {
            kept.insert(id, i);
            continue;
        };
        let better = |a: &Call, b: &Call| {
            (a.value().abs(), matches!(a.value, CallType::Span(_)))
                > (b.value().abs(), matches!(b.value, CallType::Span(_)))
        };
        let (winner, loser) = if better(&calls[i], &calls[k]) {
            (i, k)
        } else {
            (k, i)
        };
        if calls[winner].hp_tag.is_none() && calls[loser].hp_tag.is_some() {
            calls[winner].hp_tag = calls[loser].hp_tag;
            calls[winner].phase_set = calls[loser].phase_set;
        }
        drop[loser] = true;
        kept.insert(id, winner);
    }
    let mut i = 0;
    calls.retain(|_| {
        i += 1;
        !drop[i - 1]
    });
}

/// Whether the HP-tagged reads at a locus come from more than one phase set (PS). HP=1 in one
/// phase set and HP=1 in another are not the same haplotype, so their tags cannot be combined.
/// Reads without a PS are ignored.
fn spans_multiple_phase_sets(calls: &[Call]) -> bool {
    let mut tagged = calls
        .iter()
        .filter(|c| c.hp_tag.is_some())
        .filter_map(|c| c.phase_set);
    match tagged.next() {
        Some(first) => tagged.any(|ps| ps != first),
        None => false,
    }
}

/// Retrieve pre-computed STR call for a specific target region
///
/// Looks up the STR call that was computed during `from_record_with_targets()`
/// for the given target coordinates. Returns `None` if this read doesn't overlap
/// the specified target (overlap was checked during ReadInfo creation).
///
/// # Arguments
/// * `target_start` - Start coordinate of the target region (with 10bp padding)
/// * `target_end` - End coordinate of the target region (with 10bp padding)
///
/// # Returns
/// The pre-computed STR call if this read overlaps the target, None otherwise
/// Calculate STR call from BAM record by analyzing CIGAR string
///
/// Walks through the CIGAR string to identify insertions, deletions, and soft-clips
/// within the specified target region that exceed the minimum length threshold.
///
/// The algorithm:
/// - Insertions (I) and soft-clips (S) add to the call value (expansions)
/// - Deletions (D) subtract from the call value (contractions)
/// - Only events occurring within the target region and at least `minlen` long are counted
/// - Returns `Call::Clip` if soft-clips contributed, `Call::Span` otherwise
///
/// # Arguments
/// * `record` - BAM record containing CIGAR string
/// * `minlen` - Minimum length (inclusive) for indels/clips to be counted
/// * `start` - Start of target region
/// * `end` - End of target region
///
/// # Returns
/// Call::Span or Call::Clip with the computed STR length difference
fn calculate_str_call_for_region(
    record: &rust_htslib::bam::Record,
    minlen: u32,
    start: u32,
    end: u32,
) -> Call {
    let mut call: i64 = 0;
    let mut reference_position = record.reference_start() as u32;
    let mut clipped = false;

    for entry in record.cigar().iter() {
        match entry {
            rust_htslib::bam::record::Cigar::Match(len)
            | rust_htslib::bam::record::Cigar::Equal(len)
            | rust_htslib::bam::record::Cigar::Diff(len) => {
                reference_position += *len;
            }
            rust_htslib::bam::record::Cigar::Del(len) => {
                if *len >= minlen && start < reference_position && reference_position < end {
                    call -= i64::from(*len);
                }
                reference_position += *len;
            }
            rust_htslib::bam::record::Cigar::SoftClip(len)
                if !is_accidental_2d(record)
                    && *len >= minlen
                    && start < reference_position
                    && reference_position < end =>
            {
                call += i64::from(*len);
                clipped = true;
            }
            rust_htslib::bam::record::Cigar::Ins(len)
                if *len >= minlen && start < reference_position && reference_position < end =>
            {
                call += i64::from(*len);
            }
            rust_htslib::bam::record::Cigar::RefSkip(len) => reference_position += *len,
            _ => (),
        }
    }

    // Haplotype tags and the molecule are filled in by the caller, once per read
    let (hp_tag, phase_set) = (None, None);

    if clipped {
        Call {
            value: CallType::Clip(call),
            hp_tag,
            phase_set,
            molecule: None,
            supplementary: false,
        }
    } else {
        Call {
            value: CallType::Span(call),
            hp_tag,
            phase_set,
            molecule: None,
            supplementary: false,
        }
    }
}

fn get_str_call_for_region(
    calls: &HashMap<(u32, u32), Vec<Call>>,
    target_start: u32,
    target_end: u32,
) -> Option<&Vec<Call>> {
    calls.get(&(target_start, target_end))
}

/// Process a single STR target using pre-computed read information
///
/// Uses the lightweight ReadInfo structures (which contain pre-computed STR calls)
/// to genotype a single STR target. This avoids re-parsing BAM records and CIGAR strings.
///
/// Depending on the genotype configuration:
/// - **Unphased mode**: Splits all reads into two groups and returns median of each
/// - **Phased mode**: Separates reads by HP tag (1 vs 2) and returns median per haplotype
///   - Falls back to a rank-order split of all reads, tagged and untagged, when either
///     haplotype has fewer than `--support` tagged reads (e.g. runs of homozygosity, gaps
///     between phase blocks) or the tagged reads come from more than one phase set
///
/// # Arguments
/// * `read_infos` - Pre-computed read information for all reads in the batch
/// * `repeat` - The STR target to genotype
/// * `genotype` - Configuration (minlen, support threshold, phasing)
///
/// # Returns
/// Tuple of (Genotype, found_hp_tags) or error if insufficient read support
fn process_target_from_read_info(
    batch_calls: &mut HashMap<(u32, u32), Vec<Call>>,
    repeat: &RepeatInterval,
    genotype: &crate::call::GenotypeConfig,
    chromosome: &str,
) -> Result<(Genotype, bool), String> {
    // Haploid path: pool all reads regardless of HP tags, produce single allele + NaN
    if genotype.is_haploid(chromosome) {
        let repeat_calls = match batch_calls.get(&(repeat.start, repeat.end)) {
            Some(calls) => calls,
            None => return Err(format!("Insufficient support: {} < {}", 0, genotype.support)),
        };

        if repeat_calls.len() < genotype.support {
            return Err(format!(
                "Insufficient support: {} < {}",
                repeat_calls.len(),
                genotype.support
            ));
        }

        let all_refs: Vec<&Call> = repeat_calls.iter().collect();
        let median = median_str_length(&all_refs, genotype.support, genotype.require_spanning);
        let n = repeat_calls.len();
        return Ok((
            Genotype {
                repeat: repeat.clone(),
                phase1: median,
                phase2: f64::NAN,
                support: [n, 0],
                depth: n,
                haploid: true,
            },
            false,
        ));
    }

    if genotype.unphased {
        let repeat_calls: &mut Vec<Call> = match batch_calls.get_mut(&(repeat.start, repeat.end)) {
            Some(calls) => calls,
            None => return Err(format!("Insufficient support: {} < {}", 0, genotype.support)),
        };

        if repeat_calls.len() < genotype.support {
            return Err(format!(
                "Insufficient support: {} < {}",
                repeat_calls.len(),
                genotype.support
            ));
        }

        repeat_calls.sort_unstable_by_key(|call| call.value());
        let top_fraction = genotype.imbalance.unwrap_or(0.5);
        let cut: usize = ((repeat_calls.len() as f64) * (1.0 - top_fraction)) as usize;
        // Clamp to valid range to avoid empty slices
        // With fewer than two reads there is nothing to split: everything goes to hap1 and
        // hap2 stays empty (reported as NaN), instead of panicking in clamp(1, 0).
        let cut = if repeat_calls.len() < 2 {
            repeat_calls.len()
        } else {
            cut.clamp(1, repeat_calls.len() - 1)
        };
        let depth = repeat_calls.len();
        let (hap1, hap2) = repeat_calls.split_at(cut);

        Ok((
            Genotype {
                repeat: repeat.clone(),
                support: [hap1.len(), hap2.len()],
                haploid: false,
                depth,
                // TODO: code below looks awful
                phase1: median_str_length(
                    &hap1.iter().collect::<Vec<_>>(),
                    genotype.support,
                    genotype.require_spanning,
                ),
                phase2: median_str_length(
                    &hap2.iter().collect::<Vec<_>>(),
                    genotype.support,
                    genotype.require_spanning,
                ),
            },
            false,
        )) // unphased mode never has HP tags
    } else {
        // Phased processing
        let mut phase1_calls = Vec::with_capacity(25);
        let mut phase2_calls = Vec::with_capacity(25);
        let mut unphased_calls = Vec::with_capacity(10);
        let mut found_hp_tags = false;

        let repeat_calls = match get_str_call_for_region(batch_calls, repeat.start, repeat.end) {
            Some(calls) => calls,
            None => return Err(format!("Insufficient support: {} < {}", 0, genotype.support)),
        };

        // HP=1 in one phase set and HP=1 in another are not the same haplotype: a locus with
        // tagged reads from several phase sets ignores the tags and falls through to the length
        // split below
        let ignore_hp = spans_multiple_phase_sets(repeat_calls);
        for c in repeat_calls.iter() {
            let hp_tag = if ignore_hp { None } else { c.hp_tag };
            // Check for phasing information
            match hp_tag {
                Some(Phase::Phase1) => phase1_calls.push(c),
                Some(Phase::Phase2) => phase2_calls.push(c),
                None => unphased_calls.push(c),
            }
            if c.hp_tag.is_some() {
                found_hp_tags = true;
            }
        }

        let total_reads = phase1_calls.len() + phase2_calls.len() + unphased_calls.len();
        if total_reads < genotype.support {
            return Err(format!("Insufficient support: {total_reads} < {}", genotype.support));
        }

        phase1_calls.sort_unstable_by_key(|call| call.value());
        phase2_calls.sort_unstable_by_key(|call| call.value());
        unphased_calls.sort_unstable_by_key(|call| call.value());

        // Each haplotype needs enough tagged reads of its own; otherwise the untagged reads
        // would go unused, so the locus is split by length with all reads instead (#77)
        let min_tagged = genotype.support.max(1);
        let is_phased = phase1_calls.len() >= min_tagged && phase2_calls.len() >= min_tagged;

        if is_phased {
            Ok((
                Genotype {
                    repeat: repeat.clone(),
                    support: [phase1_calls.len(), phase2_calls.len()],
                    haploid: false,
                    depth: total_reads,
                    phase1: median_str_length(
                        &phase1_calls,
                        genotype.support,
                        genotype.require_spanning,
                    ),
                    phase2: median_str_length(
                        &phase2_calls,
                        genotype.support,
                        genotype.require_spanning,
                    ),
                },
                found_hp_tags,
            ))
        } else {
            // Not both haplotypes have enough tagged reads here: one or both have fewer than
            // --support, or none is tagged, as in runs of homozygosity or gaps between phase
            // blocks, where the phaser has no heterozygous variants to assign reads with. Split
            // all reads by length rank instead, as in --unphased; whether the file is phased at
            // all is checked up front.
            let mut all_calls = phase1_calls;
            all_calls.extend(phase2_calls);
            all_calls.extend(unphased_calls);
            all_calls.sort_unstable_by_key(|call| call.value());

            let (hap1, hap2) = all_calls.split_at(all_calls.len() / 2);
            Ok((
                Genotype {
                    repeat: repeat.clone(),
                    support: [hap1.len(), hap2.len()],
                    haploid: false,
                    depth: total_reads,
                    phase1: median_str_length(hap1, genotype.support, genotype.require_spanning),
                    phase2: median_str_length(hap2, genotype.support, genotype.require_spanning),
                },
                found_hp_tags,
            ))
        }
    }
}

/// Process a batch with an existing BAM reader (more efficient, avoids reopening file)
///
/// This is the preferred method for processing multiple batches from the same file,
/// as it reuses the BAM reader and avoids file descriptor exhaustion.
///
/// The function:
/// 1. Fetches all reads in the batch region from the BAM file
/// 2. Filters reads by quality (MAPQ > 10) and overlap with STR targets
/// 3. Pre-computes STR calls for all overlapping targets during read processing
/// 4. Processes each target using the pre-computed read information
///
/// # Arguments
/// * `batch` - The batch of STR targets to process
/// * `bam` - Mutable reference to an indexed BAM/CRAM reader
/// * `genotype` - Configuration for genotyping (minlen, support, phasing)
///
/// # Returns
/// Vector of genotypes for each target in the batch (NaN for failed targets)
pub fn process_batch_with_reader(
    batch: &Batch,
    bam: &mut rust_htslib::bam::IndexedReader,
    genotype: &crate::call::GenotypeConfig,
) -> InquiSTRResult<Vec<Genotype>> {
    let mut results = Vec::new();

    // Serialize both header access and fetch for CRAM stability
    let fetch_result = {
        let _guard = BAM_READER_LOCK.lock().unwrap();

        let tid = match bam.header().tid(batch.chromosome.as_bytes()) {
            Some(t) => t,
            None => {
                warn!("Chromosome {} not found in BAM header", batch.chromosome);
                return Ok(results);
            }
        };

        bam.fetch((tid, batch.start, batch.end))
    };

    if let Err(e) = fetch_result {
        warn!(
            "Warning: Failed to fetch region {}:{}-{}: {}",
            batch.chromosome, batch.start, batch.end, e
        );
        return Ok(results);
    }

    // Create a hashmap with keys as (start, end) for quick lookup, and value is a vector of Calls
    let mut calls_map = std::collections::HashMap::new();

    for record_result in bam.rc_records() {
        match record_result {
            Ok(record) => {
                // Skip low quality reads early
                if record.mapq() <= 10 {
                    continue;
                }
                // Secondary alignments are alternative placements of a read counted elsewhere
                if record.is_secondary() {
                    continue;
                }
                // Looked up once per read, and only once it produces a call, so reads that miss
                // every locus skip the tags
                let mut molecule: Option<Option<u64>> = None;
                let mut phase: Option<(Option<Phase>, Option<i64>)> = None;
                let read_start = record.reference_start() as u32;
                let read_end = record.reference_end() as u32;

                // Check if read overlaps with a target interval
                for repeat in &batch.repeats {
                    // Repeats are sorted by start position, so we can break early
                    if repeat.start >= read_end {
                        break;
                    }
                    if read_start < repeat.end && read_end > repeat.start {
                        let mut call = from_record_with_target(
                            &record,
                            genotype.minlen,
                            &(repeat.start, repeat.end),
                            genotype.no_extend,
                        );
                        call.molecule = *molecule
                            .get_or_insert_with(|| molecule_id(&record, &batch.chromosome));
                        (call.hp_tag, call.phase_set) =
                            *phase.get_or_insert_with(|| phase_tags(&record));
                        call.supplementary = record.is_supplementary();

                        calls_map
                            .entry((repeat.start, repeat.end))
                            .or_insert_with(Vec::new)
                            .push(call);
                    }
                }
            }
            Err(e) => {
                let error_str = e.to_string();
                if error_str.contains("CRC32 failure") {
                    error!(
                        "CRAM decoding error (CRC32 mismatch) in batch {}: {}. The reference genome likely doesn't match the CRAM file.",
                        batch.chromosome, error_str
                    );
                    return Err(InquiSTRError::new(format!(
                        "CRAM decoding error (CRC32 mismatch) in batch {}: {}. The reference genome likely doesn't match the CRAM file.",
                        batch.chromosome, error_str
                    )));
                } else if error_str.contains("truncated record") {
                    error!(
                        "Truncated read in batch {}: {}. This is usually a transient network interruption for remote files.",
                        batch.chromosome, error_str
                    );
                    return Err(InquiSTRError::new(format!(
                        "truncated record in batch {}: {}",
                        batch.chromosome, error_str
                    )));
                } else {
                    error!("Error reading BAM record in batch {}: {}", batch.chromosome, e);
                    return Err(InquiSTRError::new(format!(
                        "Error reading BAM record in batch {}: {}",
                        batch.chromosome, e
                    )));
                }
            }
        }
    }

    for calls in calls_map.values_mut() {
        one_call_per_molecule(calls);
    }

    // Process each target in the batch using the lightweight read info
    for repeat in &batch.repeats {
        let result =
            process_target_from_read_info(&mut calls_map, repeat, genotype, &batch.chromosome);

        match result {
            Ok((genotype, _had_hp_tags)) => {
                results.push(genotype);
            }
            Err(_e) => {
                // Output NaN genotype for failed targets (matches original behavior)
                // Too few reads to split into haplotypes; still report how many there were
                let failed_genotype = Genotype {
                    repeat: repeat.clone(),
                    phase1: f64::NAN,
                    phase2: f64::NAN,
                    support: [0, 0],
                    depth: calls_map
                        .get(&(repeat.start, repeat.end))
                        .map_or(0, Vec::len),
                    haploid: genotype.is_haploid(&batch.chromosome),
                };
                results.push(failed_genotype);
            }
        }
    }

    Ok(results)
}

/// Process a batch using a thread-local BAM reader (no global lock)
///
/// This version is designed for use with per-thread BAM readers where no
/// synchronization is needed because each thread has exclusive access to its reader.
/// This enables true parallel processing without lock contention.
///
/// Each reader is independent with its own file handle, so concurrent fetch()
/// operations are safe. Reader creation is still serialized in bam_pool.rs.
///
/// **IMPORTANT**: Only use this when you can guarantee the reader is not shared
/// between threads (e.g., thread-local storage or indexed reader pool).
///
/// # Arguments
/// * `batch` - The batch of STR targets to process
/// * `bam` - Mutable reference to an indexed BAM/CRAM reader (thread-local)
/// * `genotype` - Configuration for genotyping (minlen, support, phasing)
///
/// # Returns
/// Vector of genotypes for each target in the batch (NaN for failed targets)
pub fn process_batch_with_dedicated_reader(
    batch: &Batch,
    bam: &mut rust_htslib::bam::IndexedReader,
    genotype: &crate::call::GenotypeConfig,
) -> InquiSTRResult<Vec<Genotype>> {
    let mut results = Vec::new();

    // No lock - each thread has its own independent reader
    // Concurrent fetch() calls on different readers are safe
    let tid = match bam.header().tid(batch.chromosome.as_bytes()) {
        Some(t) => t,
        None => {
            warn!("Chromosome {} not found in BAM header", batch.chromosome);
            return Ok(results);
        }
    };

    if let Err(e) = bam.fetch((tid, batch.start, batch.end)) {
        warn!(
            "Warning: Failed to fetch region {}:{}-{}: {}",
            batch.chromosome, batch.start, batch.end, e
        );
        return Ok(results);
    }

    // Create a hashmap with keys as (start, end) for quick lookup, and value is a vector of Calls
    let mut calls_map = std::collections::HashMap::new();

    for record_result in bam.rc_records() {
        match record_result {
            Ok(record) => {
                // Skip low quality reads early
                if record.mapq() <= 10 {
                    continue;
                }
                // Secondary alignments are alternative placements of a read counted elsewhere
                if record.is_secondary() {
                    continue;
                }
                // Looked up once per read, and only once it produces a call, so reads that miss
                // every locus skip the tags
                let mut molecule: Option<Option<u64>> = None;
                let mut phase: Option<(Option<Phase>, Option<i64>)> = None;
                let read_start = record.reference_start() as u32;
                let read_end = record.reference_end() as u32;

                // Check if read overlaps with a target interval
                for repeat in &batch.repeats {
                    // Repeats are sorted by start position, so we can break early
                    if repeat.start >= read_end {
                        break;
                    }
                    if read_start < repeat.end && read_end > repeat.start {
                        let mut call = from_record_with_target(
                            &record,
                            genotype.minlen,
                            &(repeat.start, repeat.end),
                            genotype.no_extend,
                        );
                        call.molecule = *molecule
                            .get_or_insert_with(|| molecule_id(&record, &batch.chromosome));
                        (call.hp_tag, call.phase_set) =
                            *phase.get_or_insert_with(|| phase_tags(&record));
                        call.supplementary = record.is_supplementary();

                        calls_map
                            .entry((repeat.start, repeat.end))
                            .or_insert_with(Vec::new)
                            .push(call);
                    }
                }
            }
            Err(e) => {
                let error_str = e.to_string();
                if error_str.contains("CRC32 failure") {
                    error!(
                        "CRAM decoding error (CRC32 mismatch) in batch {}: {}. The reference genome likely doesn't match the CRAM file.",
                        batch.chromosome, error_str
                    );
                    return Err(InquiSTRError::new(format!(
                        "CRAM decoding error (CRC32 mismatch) in batch {}: {}. The reference genome likely doesn't match the CRAM file.",
                        batch.chromosome, error_str
                    )));
                } else if error_str.contains("truncated record") {
                    error!(
                        "Truncated read in batch {}: {}. This is usually a transient network interruption for remote files.",
                        batch.chromosome, error_str
                    );
                    return Err(InquiSTRError::new(format!(
                        "truncated record in batch {}: {}",
                        batch.chromosome, error_str
                    )));
                } else {
                    error!("Error reading BAM record in batch {}: {}", batch.chromosome, e);
                    return Err(InquiSTRError::new(format!(
                        "Error reading BAM record in batch {}: {}",
                        batch.chromosome, e
                    )));
                }
            }
        }
    }

    for calls in calls_map.values_mut() {
        one_call_per_molecule(calls);
    }

    // Process each target in the batch using the lightweight read info
    for repeat in &batch.repeats {
        let result =
            process_target_from_read_info(&mut calls_map, repeat, genotype, &batch.chromosome);

        match result {
            Ok((genotype, _had_hp_tags)) => {
                results.push(genotype);
            }
            Err(_e) => {
                // Output NaN genotype for failed targets (matches original behavior)
                // Too few reads to split into haplotypes; still report how many there were
                let failed_genotype = Genotype {
                    repeat: repeat.clone(),
                    phase1: f64::NAN,
                    phase2: f64::NAN,
                    support: [0, 0],
                    depth: calls_map
                        .get(&(repeat.start, repeat.end))
                        .map_or(0, Vec::len),
                    haploid: genotype.is_haploid(&batch.chromosome),
                };
                results.push(failed_genotype);
            }
        }
    }

    Ok(results)
}

/// Unified batch processor that handles a single batch and returns results
///
/// **NOTE**: This creates a new BAM reader for each batch. For processing many batches,
/// use `process_batch_with_reader()` instead to reuse a single reader and avoid
/// file descriptor exhaustion.
///
/// This function is thread-safe and serializes BAM reader creation to prevent
/// concurrent htslib index operations that can cause segfaults. On the first batch
/// (if phasing is enabled), it also validates that HP tags are present in the BAM.
///
/// # Arguments
/// * `batch` - The batch of STR targets to process
/// * `bamp` - Path to the BAM/CRAM file
/// * `reference` - Optional path to reference genome (required for CRAM)
/// * `genotype` - Configuration for genotyping (minlen, support, phasing)
///
/// # Returns
/// Vector of genotypes for each target in the batch (NaN for failed targets)
pub fn process_batch_worker(
    batch: &Batch,
    bamp: &String,
    reference: &Option<String>,
    genotype: &crate::call::GenotypeConfig,
) -> InquiSTRResult<Vec<Genotype>> {
    // Serialize BAM reader creation and fetch to prevent concurrent htslib index operations
    // This prevents segfaults in cram_index_free when multiple threads open the same CRAM
    // On the first batch (if not unphased), also validate phasing using the same reader
    let mut bam = {
        let _guard = BAM_READER_LOCK.lock().unwrap();

        // Check if we need to validate phasing (only once, on first batch)
        let need_validation = !genotype.unphased && !PHASING_VALIDATED.load(Ordering::Relaxed);

        if need_validation {
            PHASING_VALIDATED.store(true, Ordering::Relaxed);
            get_bam_reader_with_validation(bamp, reference)?
        } else {
            get_bam_reader(bamp, reference)?
        }
    };

    // Use the new efficient function
    let results = process_batch_with_reader(batch, &mut bam, genotype)?;

    // Explicitly drop the BAM reader to free file descriptors immediately
    drop(bam);

    Ok(results)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::call::GenotypeConfig;

    fn unphased_config(support: usize) -> GenotypeConfig {
        GenotypeConfig {
            minlen: 5,
            support,
            unphased: true,
            require_spanning: false,
            no_extend: false,
            imbalance: None,
            haploid: None,
        }
    }

    fn run(n_reads: usize, support: usize) -> Result<(Genotype, bool), String> {
        let repeat = RepeatInterval { chrom_id: 0, start: 100, end: 200, info: "".into() };
        let calls = (0..n_reads)
            .map(|i| Call {
                value: CallType::Span(i as i64 * 10),
                hp_tag: None,
                phase_set: None,
                molecule: None,
                supplementary: false,
            })
            .collect();
        let mut batch_calls = HashMap::from([((100, 200), calls)]);
        process_target_from_read_info(&mut batch_calls, &repeat, &unphased_config(support), "chr1")
    }

    #[test]
    fn test_unphased_single_read_support_1_does_not_panic() {
        let (g, _) = run(1, 1).unwrap();
        assert_eq!(g.phase1, 0.0);
        assert!(g.phase2.is_nan());
        assert_eq!(g.support, [1, 0]);
    }

    #[test]
    fn test_haploid_locus_writes_haploid_marker() {
        let mut mapper = crate::repeats::ChromosomeMapper::new();
        let chrom_id = mapper.get_or_insert("chrX");
        let repeat = RepeatInterval { chrom_id, start: 100, end: 200, info: ".".into() };
        let calls = (0..4)
            .map(|i| Call {
                value: CallType::Span(10 + i),
                hp_tag: None,
                phase_set: None,
                molecule: None,
                supplementary: false,
            })
            .collect();
        let mut batch_calls = HashMap::from([((100, 200), calls)]);
        let config = GenotypeConfig { haploid: Some(vec!["chrX".into()]), ..unphased_config(3) };

        let (g, _) =
            process_target_from_read_info(&mut batch_calls, &repeat, &config, "chrX").unwrap();
        assert!(g.haploid);
        assert_eq!(g.support, [4, 0]);
        assert_eq!(g.format_output(&mapper), "chrX\t100\t200\t.\t11.5\tHAPLOID");

        // Other chromosomes stay diploid
        assert!(!config.is_haploid("chr1"));
    }

    /// A read starting at reference position 90 with a single indel inside the target (100-200)
    fn read_with_indel(op: rust_htslib::bam::record::Cigar) -> rust_htslib::bam::Record {
        use rust_htslib::bam::record::{Cigar, CigarString};
        let cigar = CigarString(vec![Cigar::Match(20), op, Cigar::Match(20)]);
        let mut record = rust_htslib::bam::Record::new();
        let seq_len = cigar
            .iter()
            .map(|c| match c {
                Cigar::Match(n) | Cigar::Ins(n) => *n as usize,
                _ => 0,
            })
            .sum();
        record.set(b"read", Some(&cigar), &vec![b'A'; seq_len], &vec![30; seq_len]);
        record.set_pos(90);
        record
    }

    #[test]
    fn test_minlen_is_inclusive() {
        use rust_htslib::bam::record::Cigar;
        // --minlen N keeps indels of N bp and longer, so the default of 1 keeps a 1 bp indel
        let ins = read_with_indel(Cigar::Ins(1));
        let del = read_with_indel(Cigar::Del(1));
        assert!(matches!(
            calculate_str_call_for_region(&ins, 1, 100, 200).value,
            CallType::Span(1)
        ));
        assert!(matches!(
            calculate_str_call_for_region(&del, 1, 100, 200).value,
            CallType::Span(-1)
        ));
        assert!(matches!(
            calculate_str_call_for_region(&ins, 2, 100, 200).value,
            CallType::Span(0)
        ));
        assert!(matches!(
            calculate_str_call_for_region(&del, 2, 100, 200).value,
            CallType::Span(0)
        ));
    }

    /// Runs phased mode on reads given as (length, HP tag), with HP 0 meaning untagged
    fn run_phased(reads: &[(i64, u8)]) -> Genotype {
        let with_ps: Vec<_> = reads.iter().map(|&(v, hp)| (v, hp, None)).collect();
        run_phased_with_ps(&with_ps)
    }

    /// Runs phased mode on reads given as (length, HP tag, PS tag)
    fn run_phased_with_ps(reads: &[(i64, u8, Option<i64>)]) -> Genotype {
        let repeat = RepeatInterval { chrom_id: 0, start: 100, end: 200, info: "".into() };
        let calls = reads
            .iter()
            .map(|&(v, hp, ps)| Call {
                value: CallType::Span(v),
                hp_tag: match hp {
                    1 => Some(Phase::Phase1),
                    2 => Some(Phase::Phase2),
                    _ => None,
                },
                phase_set: ps,
                molecule: None,
                supplementary: false,
            })
            .collect();
        let mut batch_calls = HashMap::from([((100, 200), calls)]);
        let config = GenotypeConfig { unphased: false, ..unphased_config(3) };
        process_target_from_read_info(&mut batch_calls, &repeat, &config, "chr1")
            .unwrap()
            .0
    }

    #[test]
    fn test_reads_from_several_phase_sets_are_split_by_length() {
        // PS 7 tags 12 vs 0; PS 9's HP=1 reads (40) are not PS 7's HP=1
        let reads = [
            (12, 1, Some(7)),
            (12, 1, Some(7)),
            (12, 1, Some(7)),
            (0, 2, Some(7)),
            (0, 2, Some(7)),
            (0, 2, Some(7)),
            (40, 1, Some(9)),
            (40, 1, Some(9)),
            (40, 1, Some(9)),
            (40, 1, Some(9)),
        ];
        // HP tags are ignored and all ten reads are split by length rank
        let g = run_phased_with_ps(&reads);
        assert_eq!(g.support, [5, 5]);
        assert_eq!((g.phase1, g.phase2), (0.0, 40.0));
    }

    #[test]
    fn test_hp_tags_are_used_within_one_phase_set() {
        // One phase set, plus untagged reads with another PS and tagged reads without one
        let reads = [
            (12, 1, Some(7)),
            (12, 1, Some(7)),
            (12, 1, None),
            (0, 2, Some(7)),
            (0, 2, Some(7)),
            (0, 2, Some(7)),
            (40, 0, Some(9)),
        ];
        let g = run_phased_with_ps(&reads);
        assert_eq!(g.support, [3, 3]);
        assert_eq!((g.phase1, g.phase2), (12.0, 0.0));
    }

    #[test]
    fn test_untagged_reads_are_used_when_a_haplotype_lacks_support() {
        // Issue #77: 2 reads on each haplotype (support 3) and 10 untagged reads
        let mut reads = vec![(0, 1), (0, 1), (30, 2), (30, 2)];
        reads.extend((0..5).map(|_| (0, 0)));
        reads.extend((0..5).map(|_| (30, 0)));
        let g = run_phased(&reads);
        assert_eq!(g.support, [7, 7]);
        assert_eq!((g.phase1, g.phase2), (0.0, 30.0));
    }

    #[test]
    fn test_split_read_keeps_the_alignment_holding_the_expansion() {
        let call = |value, hp, molecule, supplementary| Call {
            value,
            hp_tag: hp,
            phase_set: None,
            molecule,
            supplementary,
        };
        let mut calls = vec![
            // Read 1: primary ends in a 4 kb clip, a supplementary piece spans as reference length
            call(CallType::Clip(4000), None, Some(1), false),
            call(CallType::Span(0), Some(Phase::Phase2), Some(1), true),
            // Read 2: aligned in one piece
            call(CallType::Span(0), None, None, false),
            // Read 3: split, but only its primary is at this locus
            call(CallType::Span(12), None, Some(3), false),
            // Read 4: the supplementary comes first in the file
            call(CallType::Span(3), None, Some(4), true),
            call(CallType::Clip(2500), None, Some(4), false),
            // Read 5: only a supplementary piece here, its primary is aligned elsewhere
            call(CallType::Span(0), None, Some(5), true),
        ];
        one_call_per_molecule(&mut calls);
        let kept: Vec<(i64, Option<Phase>)> = calls.iter().map(|c| (c.value(), c.hp_tag)).collect();
        assert_eq!(
            kept,
            vec![
                (4000, Some(Phase::Phase2)),
                (0, None),
                (12, None),
                (2500, None)
            ]
        );
    }

    /// An alignment at `pos` (0-based) with `cigar`, carrying `sa` as its SA tag
    fn aligned(pos: i64, reverse: bool, cigar: &str, sa: Option<&str>) -> rust_htslib::bam::Record {
        use rust_htslib::bam::record::{Aux, CigarString};
        let cigar = CigarString::try_from(cigar).unwrap();
        let len = cigar
            .iter()
            .filter(|op| matches!(op.char(), 'M' | 'I' | 'S' | '=' | 'X'))
            .map(|op| op.len() as usize)
            .sum();
        let mut r = rust_htslib::bam::Record::new();
        // An empty name, as CRAM records have when names are not decoded
        r.set(b"", Some(&cigar), &vec![b'A'; len], &vec![30; len]);
        r.set_pos(pos);
        if reverse {
            r.set_reverse();
        }
        if let Some(sa) = sa {
            r.push_aux(b"SA", Aux::String(sa)).unwrap();
        }
        r
    }

    #[test]
    fn test_molecule_id_comes_from_the_alignments_not_the_name() {
        // One read in two pieces: 1-based 1000 (+, 4M100S) and 5000 (-, 100S4M in reference
        // orientation, here hard-clipped), each listing the other
        let primary = aligned(999, false, "4M100S", Some("chr9,5000,-,100S4M,60,0;"));
        let supplementary = aligned(4999, true, "100H4M", Some("chr9,1000,+,4M100S,60,0;"));
        let id = molecule_id(&primary, "chr9");
        assert!(id.is_some());
        assert_eq!(id, molecule_id(&supplementary, "chr9"));

        // Another split read is a different molecule, although names are equal (empty)
        let other = aligned(999, false, "4M100S", Some("chr9,7000,-,100S4M,60,0;"));
        assert_ne!(id, molecule_id(&other, "chr9"));

        // So is one starting and splitting at the same positions but elsewhere in the read
        // (targeted sequencing), or with its other piece on another chromosome
        let same_positions = aligned(999, false, "4M250S", Some("chr9,5000,-,250S4M,60,0;"));
        assert_ne!(id, molecule_id(&same_positions, "chr9"));
        let other_chromosome = aligned(999, false, "4M100S", Some("chr2,5000,-,100S4M,60,0;"));
        assert_ne!(id, molecule_id(&other_chromosome, "chr9"));

        // A read aligned in one piece has no molecule id, and a malformed SA tag gives none
        assert_eq!(molecule_id(&aligned(999, false, "4M", None), "chr9"), None);
        assert_eq!(molecule_id(&aligned(999, false, "4M", Some("chr9,x,+,4M")), "chr9"), None);
    }

    #[test]
    fn test_clip_and_span_treat_soft_and_hard_clips_alike() {
        let soft = clip_and_span(parse_cigar("30S5M2I3D4N2=1X10S").unwrap().into_iter());
        assert_eq!(soft, (30, 15));
        assert_eq!(clip_and_span(parse_cigar("20H10S5M").unwrap().into_iter()), (30, 5));
        assert_eq!(parse_cigar("4294967296M"), None);
    }

    #[test]
    fn test_split_read_prefers_spanning_alignment_on_a_tie() {
        let call = |value, supplementary| Call {
            value,
            hp_tag: None,
            phase_set: None,
            molecule: Some(7),
            supplementary,
        };
        let mut calls = vec![
            call(CallType::Clip(30), false),
            call(CallType::Span(30), true),
        ];
        one_call_per_molecule(&mut calls);
        assert_eq!(calls.len(), 1);
        assert!(matches!(calls[0].value, CallType::Span(30)));
    }

    #[test]
    fn test_spans_multiple_phase_sets_only_counts_tagged_reads() {
        let call = |hp: Option<Phase>, ps: Option<i64>| Call {
            value: CallType::Span(0),
            hp_tag: hp,
            phase_set: ps,
            molecule: None,
            supplementary: false,
        };
        let one = [
            call(Some(Phase::Phase1), Some(5)),
            call(Some(Phase::Phase2), Some(5)),
        ];
        assert!(!spans_multiple_phase_sets(&one));
        let untagged_other = [call(Some(Phase::Phase1), Some(5)), call(None, Some(3))];
        assert!(!spans_multiple_phase_sets(&untagged_other));
        let two = [
            call(Some(Phase::Phase1), Some(5)),
            call(Some(Phase::Phase2), Some(9)),
        ];
        assert!(spans_multiple_phase_sets(&two));
        assert!(!spans_multiple_phase_sets(&[call(Some(Phase::Phase1), None)]));
    }

    #[test]
    fn test_phased_locus_without_hp_tags_is_called_by_rank_split() {
        // A locus in a run of homozygosity: plenty of reads, none of them HP-tagged
        let g = run_phased(&[(0, 0), (0, 0), (0, 0), (12, 0), (12, 0), (12, 0)]);
        assert_eq!((g.phase1, g.phase2), (0.0, 12.0));
        assert_eq!(g.support, [3, 3]);
        assert_eq!(g.depth, 6);
    }

    #[test]
    fn test_phased_locus_uses_hp_tags_when_both_present() {
        let g = run_phased(&[(12, 1), (12, 1), (12, 1), (0, 2), (0, 2), (0, 2), (50, 0)]);
        assert_eq!((g.phase1, g.phase2), (12.0, 0.0));
    }

    #[test]
    fn test_unphased_two_reads_support_1_splits() {
        let (g, _) = run(2, 1).unwrap();
        assert_eq!(g.phase1, 0.0);
        assert_eq!(g.phase2, 10.0);
    }
}
