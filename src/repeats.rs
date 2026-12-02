use bio::io::bed;
use clap::ValueEnum;
use std::sync::Arc;
use std::{collections::HashMap, path::PathBuf};

use crate::bam_utils::get_chrom_lengths_from_bam_header;
use crate::errors::{InquiSTRError, InquiSTRResult};

/// Maps chromosome names to numeric IDs to reduce memory usage
/// Instead of storing chromosome names as Strings in every RepeatInterval,
/// we store a small u32 ID and use this mapper for lookups during I/O
#[derive(Debug, Clone, Default)]
pub struct ChromosomeMapper {
    // Name to ID lookup
    name_to_id: HashMap<String, u32>,
    // ID to name lookup (stored as Vec for fast indexed access)
    id_to_name: Vec<String>,
}

impl ChromosomeMapper {
    pub fn new() -> Self {
        Self::default()
    }

    /// Get or create an ID for a chromosome name
    pub fn get_or_insert(&mut self, chrom: &str) -> u32 {
        if let Some(&id) = self.name_to_id.get(chrom) {
            id
        } else {
            let id = self.id_to_name.len() as u32;
            let chrom_owned = chrom.to_string();
            self.id_to_name.push(chrom_owned.clone());
            self.name_to_id.insert(chrom_owned, id);
            id
        }
    }

    /// Get chromosome name from ID
    pub fn get_name(&self, id: u32) -> &str {
        &self.id_to_name[id as usize]
    }

    /// Get chromosome ID from name (returns None if not found)
    pub fn get_id(&self, chrom: &str) -> Option<u32> {
        self.name_to_id.get(chrom).copied()
    }
}

/// Predefined tandem repeat (TR) catalogs for genotyping
///
/// These presets allow quick access to well-known TR catalogs without manually
/// downloading and specifying BED files. Downloaded catalogs are cached locally
/// for 7 days to avoid repeated downloads.
///
/// # Adding new presets
/// To add a new TR catalog preset:
/// 1. Add a new variant to this enum with a descriptive doc comment
/// 2. Add its metadata (URL, cache filename) to the `TRPreset::metadata()` method
/// 3. Update tests if needed
#[derive(Debug, Clone, Copy, ValueEnum)]
pub enum TRPreset {
    /// STRchive pathogenic disease-associated STRs
    Pathogenic,
    /// ADOTTO TR regions catalog v1.2.1
    Adotto,
    /// Broad Institute TR Explorer catalog (1-1000bp motifs)
    Trexplorer,
    /// CODIS forensic STR markers (USAT catalog)
    Codis,
}

impl TRPreset {
    /// Get metadata for this preset (URL and cache filename)
    pub fn metadata(&self) -> (&'static str, &'static str) {
        match self {
            TRPreset::Pathogenic => (
                "https://raw.githubusercontent.com/dashnowlab/STRchive/refs/heads/main/data/catalogs/STRchive-disease-loci.hg38.longTR.bed",
                "STRchive-disease-loci.hg38.TRGT.bed",
            ),
            TRPreset::Adotto => (
                "https://zenodo.org/records/13987414/files/adotto_TRregions_v1.2.1.bed.gz",
                "adotto_TRregions_v1.2.1.bed.gz",
            ),
            TRPreset::Trexplorer => (
                "https://github.com/broadinstitute/tandem-repeat-catalog/releases/download/v1.0/repeat_catalog_v1.hg38.1_to_1000bp_motifs.bed.gz",
                "repeat_catalog_v1.hg38.1_to_1000bp_motifs.bed.gz",
            ),
            TRPreset::Codis => (
                "https://raw.githubusercontent.com/XuewenWangUGA/USAT/refs/heads/main/settings/STRRegionsV5xwlinuxBest.bed",
                "USAT-CODIS-STRRegionsV5.bed",
            ),
        }
    }

    /// Get a human-readable name for this preset
    pub fn display_name(&self) -> &'static str {
        match self {
            TRPreset::Pathogenic => "STRchive pathogenic STRs",
            TRPreset::Adotto => "ADOTTO TR regions v1.2.1",
            TRPreset::Trexplorer => "TR Explorer catalog (1-1000bp motifs)",
            TRPreset::Codis => "CODIS forensic markers (USAT)",
        }
    }
}

/// Configuration for target selection (what STRs to genotype)
#[derive(Clone, Debug)]
pub struct TargetConfig {
    pub region: Option<String>,
    pub region_file: Option<PathBuf>,
    pub preset: Option<TRPreset>,
    pub max_locus: Option<u32>,
}

/// Directory where downloaded preset catalogs are cached
pub fn preset_cache_dir() -> std::path::PathBuf {
    std::env::var_os("XDG_CACHE_HOME")
        .map(std::path::PathBuf::from)
        .filter(|p| p.is_absolute())
        .or_else(|| {
            std::env::var_os("HOME").map(|h| {
                let home = std::path::PathBuf::from(h);
                if cfg!(target_os = "macos") {
                    home.join("Library").join("Caches")
                } else {
                    home.join(".cache")
                }
            })
        })
        .unwrap_or_else(std::env::temp_dir)
        .join("inquistr")
}

impl TargetConfig {
    /// The catalog file this configuration reads, when there is one.
    ///
    /// A single `--region` has no catalog file to fingerprint; a `--region-file` is used
    /// directly, and a preset resolves to its cached download.
    pub fn catalog_path(&self) -> Option<std::path::PathBuf> {
        if let Some(f) = &self.region_file {
            return Some(f.clone());
        }
        self.preset.map(|p| preset_cache_dir().join(p.metadata().1))
    }

    /// Human-readable catalog name for the metadata header
    pub fn catalog_name(&self) -> Option<String> {
        if let Some(p) = self.preset {
            return Some(format!("{:?}", p).to_lowercase());
        }
        self.region_file
            .as_ref()
            .and_then(|f| f.file_name())
            .map(|n| n.to_string_lossy().to_string())
    }
}

impl TargetConfig {
    /// Get target intervals based on the configuration
    /// Returns both the repeat intervals and the chromosome mapper for ID->name lookups
    pub fn get_targets(
        &self,
        bam: &str,
        reference: &Option<String>,
    ) -> InquiSTRResult<(Vec<RepeatInterval>, ChromosomeMapper)> {
        get_targets(self.clone(), bam, reference)
    }
}

#[derive(Debug)]
pub struct TargetLoader {
    data: Vec<RepeatInterval>,
    pub num_intervals: usize,
    pub chrom_mapper: ChromosomeMapper,
}

enum DownloadError {
    /// Download failed but a cached version may be available. `transport` marks the
    /// failures that mean "this machine could not reach the server" (as opposed to a
    /// 404, or a server that answered with something unusable), which are the only
    /// ones for which offline advice is the right advice.
    FallbackToCache { msg: String, transport: bool },
    /// Cache write failed but the data is available in memory
    InMemoryData(Vec<u8>),
}

/// Render an error together with its underlying cause chain.
///
/// `reqwest::Error`'s own `Display` stops at "error sending request for url (...)",
/// which hides the distinction that matters on a cluster: no DNS, no route to the
/// host, or a proxy that still needs configuring.
fn describe_error(err: &dyn std::error::Error) -> String {
    // A cause is dropped only when it repeats the segment before it verbatim:
    // a substring test would swallow a distinct cause whose text happens to occur
    // in, say, the URL. The depth cap guards against a pathological chain.
    let mut msg = err.to_string();
    let mut previous = msg.clone();
    let mut source = err.source();
    let mut depth = 0;
    while let Some(cause) = source {
        if depth >= 8 {
            break;
        }
        let text = cause.to_string();
        if !text.is_empty() && text != previous {
            msg.push_str(": ");
            msg.push_str(&text);
            previous = text;
        }
        source = cause.source();
        depth += 1;
    }
    msg
}

impl TargetLoader {
    // parse a region string in format "chr:start-end"
    pub fn from_string(reg: &str, chrom_lengths: HashMap<String, u64>) -> Self {
        let reg = reg.trim();

        // Validate format
        let parts: Vec<&str> = reg.split(':').collect();
        if parts.len() != 2 {
            panic!("Invalid region format '{}'. Expected format: chr:start-end", reg);
        }

        let chrom = parts[0];
        let interval = parts[1];

        let interval_parts: Vec<&str> = interval.split('-').collect();
        if interval_parts.len() != 2 {
            panic!("Invalid region format '{}'. Expected format: chr:start-end", reg);
        }

        let start: u32 = interval_parts[0]
            .parse()
            .unwrap_or_else(|_| panic!("Invalid start position in region '{}'", reg));
        let end: u32 = interval_parts[1]
            .parse()
            .unwrap_or_else(|_| panic!("Invalid end position in region '{}'", reg));

        let mut chrom_mapper = ChromosomeMapper::new();
        let chrom_id = chrom_mapper.get_or_insert(chrom);
        let repeat = RepeatInterval::new_interval(
            chrom_id,
            chrom,
            start,
            end,
            Arc::from("."),
            &chrom_lengths,
        )
        .expect("Failed to create repeat interval");
        TargetLoader { data: vec![repeat], num_intervals: 1, chrom_mapper }
    }
    pub fn from_bed(
        region_file: &str,
        chrom_lengths: HashMap<String, u64>,
        max_locus: Option<u32>,
    ) -> Self {
        // utils::reader handles gzipped files
        let reader = crate::utils::reader(region_file);
        Self::from_reader(reader, chrom_lengths, max_locus, region_file)
    }

    /// Parse a BED catalog from a stream, one line at a time, so peak memory stays at the
    /// parsed intervals rather than copies of the whole (decompressed) file.
    ///
    /// Blank and `#` comment lines are skipped, and the first remaining line is dropped when it
    /// looks like a header. `source` names the input in messages.
    fn from_reader<R: std::io::BufRead>(
        reader: R,
        chrom_lengths: HashMap<String, u64>,
        max_locus: Option<u32>,
        source: &str,
    ) -> Self {
        let mut lines = CatalogLines::new(reader);
        let mut data = Vec::new();
        let mut filtered_count = 0;
        let mut chrom_mapper = ChromosomeMapper::new();

        for record in bed::Reader::new(&mut lines).records() {
            let rec = match record {
                Ok(rec) => rec,
                // Reading or decompressing failed (e.g. a truncated .gz): not a format problem
                Err(e) if e.is_io_error() => {
                    eprintln!("ERROR: Failed to read catalog {source}: {e}");
                    eprintln!(
                        "If this is a cached preset catalog, delete it so it is downloaded again."
                    );
                    std::process::exit(1);
                }
                Err(e) => {
                    panic!(
                        "Error reading bed record from {source}: {e}. Is it valid and tab-delimited?"
                    )
                }
            };

            let repeat = RepeatInterval::from_bed(&rec, &chrom_lengths, &mut chrom_mapper);
            if let Some(repeat) = repeat {
                // Filter by max_locus size if specified
                let locus_size = repeat.end - repeat.start;
                if let Some(max_size) = max_locus
                    && locus_size > max_size
                {
                    filtered_count += 1;
                    continue;
                }
                data.push(repeat);
            }
        }
        if lines.skipped_header {
            eprintln!("INFO: Skipped 1 header line(s) in {source}");
        }
        if filtered_count > 0 {
            eprintln!(
                "INFO: Filtered out {} intervals larger than {} bp (max-locus limit)",
                filtered_count,
                max_locus.unwrap()
            );
        }
        TargetLoader { num_intervals: data.len(), data, chrom_mapper }
    }

    /// Download and cache a predefined TR catalog preset
    ///
    /// This method handles downloading TR catalogs from remote URLs, caching them
    /// locally for 7 days, and handling network failures gracefully by falling back
    /// to cached versions when available. When multiple inquiSTR instances run
    /// concurrently, a lock file prevents them from corrupting the cache.
    pub fn from_preset(
        preset: TRPreset,
        chrom_lengths: HashMap<String, u64>,
        max_locus: Option<u32>,
    ) -> Self {
        let (url, cache_filename) = preset.metadata();
        let preset_name = preset.display_name();

        let cache_dir = std::env::var_os("XDG_CACHE_HOME")
            .map(std::path::PathBuf::from)
            .filter(|p| p.is_absolute())
            .or_else(|| {
                std::env::var_os("HOME").map(|h| {
                    let home = std::path::PathBuf::from(h);
                    if cfg!(target_os = "macos") {
                        home.join("Library").join("Caches")
                    } else {
                        home.join(".cache")
                    }
                })
            })
            .unwrap_or_else(std::env::temp_dir)
            .join("inquistr");

        // Create cache directory if it doesn't exist
        if let Err(e) = std::fs::create_dir_all(&cache_dir) {
            eprintln!("ERROR: Failed to create cache directory {}: {}", cache_dir.display(), e);
            std::process::exit(1);
        }

        let cache_file = cache_dir.join(cache_filename);

        // A cached catalog younger than 7 days is used as-is.
        if Self::is_cache_fresh(&cache_file) {
            return Self::read_cached(&cache_file, cache_filename, chrom_lengths, max_locus);
        }

        // The catalog is missing or stale and must be (re)downloaded. Concurrent
        // inquiSTR instances coordinate through a lock file so that exactly one
        // process downloads at a time while the others block until it finishes;
        // everyone then reads the same, fully written and validated catalog.
        // The download itself writes to a temp file and is atomically renamed
        // into place (see download_to_cache), so a reader never observes a
        // partially written or unvalidated cache file.
        let lock_file = cache_dir.join(format!("{}.lock", cache_filename));
        // Upper bound on a single download, used only to recover from a holder
        // that crashed without releasing its lock. The lock's mtime is not
        // refreshed during a download, so keep this comfortably larger than any
        // realistic download time to avoid stealing an active lock.
        const STALE_LOCK: std::time::Duration = std::time::Duration::from_secs(15 * 60);
        let mut announced_wait = false;

        loop {
            match std::fs::OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(&lock_file)
            {
                // We acquired the lock: this process performs the download.
                Ok(mut lock) => {
                    use std::io::Write;
                    let _ = writeln!(lock, "{}", std::process::id());
                    drop(lock);

                    // Another process may have finished the download while we were
                    // contending for the lock; re-check before fetching again.
                    if Self::is_cache_fresh(&cache_file) {
                        let _ = std::fs::remove_file(&lock_file);
                        break;
                    }

                    eprintln!("Downloading {} catalog...", preset_name);
                    let download_result = Self::download_to_cache(url, &cache_file, &cache_dir);
                    // Always release the lock, whatever the outcome.
                    let _ = std::fs::remove_file(&lock_file);

                    match download_result {
                        Ok(()) => {
                            eprintln!(
                                "Cached {} catalog to: {}",
                                preset_name,
                                cache_file.display()
                            );
                        }
                        Err(DownloadError::FallbackToCache { msg, transport }) => {
                            if cache_file.exists() {
                                eprintln!("Warning: {}, using cached version", msg);
                            } else {
                                eprintln!(
                                    "ERROR: Failed to download {} catalog: {}",
                                    preset_name, msg
                                );
                                eprintln!();
                                if transport {
                                    eprintln!(
                                        "If this machine has no internet access (a compute node on an"
                                    );
                                    eprintln!(
                                        "HPC cluster, for example), there are two ways forward:"
                                    );
                                } else {
                                    eprintln!(
                                        "The server was reachable but did not return a usable catalog."
                                    );
                                    eprintln!("Two ways forward:");
                                }
                                eprintln!();
                                eprintln!(
                                    "  1. Pass your own BED file of target regions with --region-file"
                                );
                                eprintln!("     <targets.bed> instead of --preset.");
                                eprintln!();
                                eprintln!("  2. Fetch the catalog somewhere with internet access:");
                                eprintln!("       curl -L -o {} \\", cache_filename);
                                eprintln!("         {}", url);
                                eprintln!("     then copy it to this path on this machine:");
                                eprintln!("       {}", cache_file.display());
                                std::process::exit(1);
                            }
                        }
                        Err(DownloadError::InMemoryData(data)) => {
                            // Cache write failed but we have validated in-memory data
                            let source = "downloaded catalog";
                            return if cache_filename.ends_with(".gz") {
                                let decoder = flate2::read::MultiGzDecoder::new(data.as_slice());
                                Self::from_reader(
                                    std::io::BufReader::new(decoder),
                                    chrom_lengths,
                                    max_locus,
                                    source,
                                )
                            } else {
                                Self::from_reader(data.as_slice(), chrom_lengths, max_locus, source)
                            };
                        }
                    }
                    break;
                }
                // Another process holds the lock.
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {
                    // If the lock is older than STALE_LOCK the holder likely
                    // crashed; reclaim it and retry. Otherwise block until the
                    // active download finishes (the holder removes the lock),
                    // then loop: we acquire the lock, see a fresh cache, and read.
                    let stale = std::fs::metadata(&lock_file)
                        .and_then(|m| m.modified())
                        .map(|t| {
                            std::time::SystemTime::now()
                                .duration_since(t)
                                .map(|age| age > STALE_LOCK)
                                .unwrap_or(false)
                        })
                        .unwrap_or(false);
                    if stale {
                        eprintln!(
                            "Removing stale {} download lock (no progress for over {} minutes)",
                            preset_name,
                            STALE_LOCK.as_secs() / 60
                        );
                        let _ = std::fs::remove_file(&lock_file);
                        continue;
                    }
                    if !announced_wait {
                        eprintln!(
                            "Waiting for another process to finish downloading the {} catalog...",
                            preset_name
                        );
                        announced_wait = true;
                    }
                    std::thread::sleep(std::time::Duration::from_secs(1));
                }
                Err(e) => {
                    eprintln!("ERROR: Failed to open lock file {}: {}", lock_file.display(), e);
                    std::process::exit(1);
                }
            }
        }

        Self::read_cached(&cache_file, cache_filename, chrom_lengths, max_locus)
    }

    /// Returns true if the cached catalog exists and is younger than 7 days.
    fn is_cache_fresh(cache_file: &std::path::Path) -> bool {
        match std::fs::metadata(cache_file).and_then(|m| m.modified()) {
            Ok(modified) => std::time::SystemTime::now()
                .duration_since(modified)
                .map(|age| age <= std::time::Duration::from_secs(7 * 24 * 60 * 60))
                .unwrap_or(false),
            Err(_) => false, // missing file or unreadable mtime: treat as not fresh
        }
    }

    /// Read a cached catalog file (gzipped or plain) into a TargetLoader.
    fn read_cached(
        cache_file: &std::path::Path,
        cache_filename: &str,
        chrom_lengths: HashMap<String, u64>,
        max_locus: Option<u32>,
    ) -> Self {
        if cache_filename.ends_with(".gz") {
            Self::from_gzipped_bed(&cache_file.to_string_lossy(), chrom_lengths, max_locus)
        } else {
            Self::from_bed(&cache_file.to_string_lossy(), chrom_lengths, max_locus)
        }
    }

    /// Download a URL to the cache file atomically (write to temp, then rename).
    /// Returns Ok(()) on success, or a DownloadError variant on failure.
    fn download_to_cache(
        url: &str,
        cache_file: &std::path::Path,
        cache_dir: &std::path::Path,
    ) -> Result<(), DownloadError> {
        // `reqwest::blocking` defaults to a 30 s request timeout, which is re-applied
        // as a fresh budget for the body read - too tight for the multi-megabyte
        // catalogs on a slow link. Raise the overall budget, and bound the connect
        // phase separately so an unreachable host fails promptly and legibly.
        let client = match reqwest::blocking::Client::builder()
            .connect_timeout(std::time::Duration::from_secs(15))
            .timeout(std::time::Duration::from_secs(180))
            .build()
        {
            Ok(c) => c,
            Err(e) => {
                return Err(DownloadError::FallbackToCache {
                    msg: format!("Failed to create HTTP client: {}", e),
                    transport: false,
                });
            }
        };

        let resp = match client.get(url).send() {
            Ok(r) => r,
            Err(e) => {
                return Err(DownloadError::FallbackToCache {
                    msg: describe_error(&e),
                    transport: true,
                });
            }
        };

        if !resp.status().is_success() {
            return Err(DownloadError::FallbackToCache {
                msg: format!("HTTP status {}", resp.status()),
                transport: false,
            });
        }

        // Capture the advertised length (if any) before consuming the response,
        // so we can detect a truncated transfer below.
        let expected_len = resp.content_length();

        let body = match resp.bytes() {
            Ok(b) => b,
            Err(e) => {
                return Err(DownloadError::FallbackToCache {
                    msg: format!("Failed to read response body ({})", describe_error(&e)),
                    transport: true,
                });
            }
        };

        // Reject truncated or corrupt downloads before publishing them to the
        // cache, so concurrent readers never genotype against a partial catalog.
        if let Some(expected) = expected_len
            && body.len() as u64 != expected
        {
            return Err(DownloadError::FallbackToCache {
                msg: format!("incomplete download ({} of {} bytes received)", body.len(), expected),
                transport: true,
            });
        }
        if let Err(msg) = Self::validate_catalog_bytes(&body, cache_file) {
            return Err(DownloadError::FallbackToCache { msg, transport: false });
        }

        // Write to a temporary file in the same directory, then atomically rename.
        // This prevents concurrent readers from seeing a partially-written file.
        let tmp_file = cache_dir.join(format!(
            ".{}.tmp.{}",
            cache_file.file_name().unwrap().to_string_lossy(),
            std::process::id()
        ));
        if let Err(e) = std::fs::write(&tmp_file, &body) {
            eprintln!("Warning: Failed to write temp cache file: {}", e);
            // Clean up the temp file if it was partially written
            let _ = std::fs::remove_file(&tmp_file);
            return Err(DownloadError::InMemoryData(body.to_vec()));
        }
        if let Err(e) = std::fs::rename(&tmp_file, cache_file) {
            eprintln!("Warning: Failed to move temp file to cache: {}", e);
            let _ = std::fs::remove_file(&tmp_file);
            return Err(DownloadError::InMemoryData(body.to_vec()));
        }
        Ok(())
    }

    /// Validate downloaded catalog bytes before they are published to the cache.
    /// For gzipped catalogs this verifies the gzip stream decompresses cleanly
    /// (catching truncated transfers); for all catalogs it requires at least one
    /// non-empty, non-comment record line.
    fn validate_catalog_bytes(body: &[u8], cache_file: &std::path::Path) -> Result<(), String> {
        if body.is_empty() {
            return Err("downloaded catalog is empty".to_string());
        }
        let is_gz = cache_file
            .extension()
            .map(|e| e.eq_ignore_ascii_case("gz"))
            .unwrap_or(false);
        // Stream through the whole catalog, so a truncated gzip transfer fails to decompress and
        // a line the parser would reject as invalid UTF-8 is caught before it is cached
        let mut reader: Box<dyn std::io::BufRead> = if is_gz {
            Box::new(std::io::BufReader::new(flate2::read::MultiGzDecoder::new(body)))
        } else {
            Box::new(body)
        };
        let mut has_record = false;
        let mut line = Vec::new();
        loop {
            line.clear();
            let n = reader
                .read_until(b'\n', &mut line)
                .map_err(|e| format!("downloaded gzip catalog is corrupt or incomplete: {e}"))?;
            if n == 0 {
                break;
            }
            let t = std::str::from_utf8(&line)
                .map_err(|e| format!("downloaded catalog is not valid UTF-8: {e}"))?
                .trim();
            has_record |= !t.is_empty() && !t.starts_with('#');
        }
        if has_record {
            Ok(())
        } else {
            Err("downloaded catalog contains no records".to_string())
        }
    }

    /// Read from a gzipped BED file
    ///
    /// Uses `MultiGzDecoder` so block-gzip (BGZF) catalogs are read in full
    /// rather than truncated to their first gzip member.
    fn from_gzipped_bed(
        path: &str,
        chrom_lengths: HashMap<String, u64>,
        max_locus: Option<u32>,
    ) -> Self {
        use flate2::read::MultiGzDecoder;
        let file = std::fs::File::open(path).unwrap_or_else(|e| {
            eprintln!("ERROR: Failed to open gzipped BED file {}: {}", path, e);
            std::process::exit(1);
        });

        let decoder = std::io::BufReader::new(MultiGzDecoder::new(file));
        Self::from_reader(decoder, chrom_lengths, max_locus, path)
    }
}

/// The lines of a BED catalog that `bed::Reader` should see, read one at a time: blank and
/// `#` comment lines are dropped (including indented ones, which the csv reader would not
/// recognise), and so is the first remaining line when it looks like a header. Line endings are
/// normalised to `\n`.
struct CatalogLines<R> {
    inner: R,
    /// The current line, ready to hand out from `pos`
    line: Vec<u8>,
    pos: usize,
    header_checked: bool,
    skipped_header: bool,
}

impl<R: std::io::BufRead> CatalogLines<R> {
    fn new(inner: R) -> Self {
        CatalogLines {
            inner,
            line: Vec::new(),
            pos: 0,
            header_checked: false,
            skipped_header: false,
        }
    }

    /// Whether the first data line of a catalog is a column header rather than a locus
    fn is_header(trimmed: &str) -> bool {
        let first_field = trimmed.split('\t').next().unwrap_or("").to_lowercase();
        first_field.contains("chrom")
            || first_field.contains("chr") && !first_field.starts_with("chr")
            || first_field == "name"
            || first_field == "id"
    }

    /// Load the next line to keep into `self.line`; returns false at the end of the input
    fn next_line(&mut self) -> std::io::Result<bool> {
        loop {
            self.line.clear();
            self.pos = 0;
            if self.inner.read_until(b'\n', &mut self.line)? == 0 {
                return Ok(false);
            }
            if self.line.last() == Some(&b'\n') {
                self.line.pop();
                if self.line.last() == Some(&b'\r') {
                    self.line.pop();
                }
            }
            let text = std::str::from_utf8(&self.line)
                .map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidData, e))?;
            let trimmed = text.trim();
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            if !self.header_checked {
                self.header_checked = true;
                if Self::is_header(trimmed) {
                    self.skipped_header = true;
                    continue;
                }
            }
            self.line.push(b'\n');
            return Ok(true);
        }
    }
}

impl<R: std::io::BufRead> std::io::Read for CatalogLines<R> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        if self.pos >= self.line.len() && !self.next_line()? {
            return Ok(0);
        }
        let n = buf.len().min(self.line.len() - self.pos);
        buf[..n].copy_from_slice(&self.line[self.pos..self.pos + n]);
        self.pos += n;
        Ok(n)
    }
}

impl Clone for RepeatInterval {
    fn clone(&self) -> Self {
        RepeatInterval {
            chrom_id: self.chrom_id,
            start: self.start,
            end: self.end,
            info: Arc::clone(&self.info),
        }
    }
}

#[derive(Debug)]
pub struct RepeatInterval {
    pub chrom_id: u32,
    pub start: u32,
    pub end: u32,
    pub info: Arc<str>,
}

impl RepeatInterval {
    /// Get chromosome name using the mapper
    pub fn chrom_name<'a>(&self, mapper: &'a ChromosomeMapper) -> &'a str {
        mapper.get_name(self.chrom_id)
    }
}

impl RepeatInterval {
    // parse a bed record
    pub fn from_bed(
        rec: &bed::Record,
        chrom_lengths: &HashMap<String, u64>,
        chrom_mapper: &mut ChromosomeMapper,
    ) -> Option<Self> {
        let chrom = rec.chrom();
        let chrom_id = chrom_mapper.get_or_insert(chrom);
        let start = rec.start().try_into().unwrap();
        let end = rec.end().try_into().unwrap();
        // Extract 4th column (name field) or use "." if not present
        let info: Arc<str> = rec.name().map(Arc::from).unwrap_or_else(|| Arc::from("."));
        RepeatInterval::new_interval(chrom_id, chrom, start, end, info, chrom_lengths)
    }

    fn new_interval(
        chrom_id: u32,
        chrom: &str,
        start: u32,
        end: u32,
        info: Arc<str>,
        chrom_lengths: &HashMap<String, u64>,
    ) -> Option<Self> {
        if end < start {
            eprintln!(
                "ERROR: Invalid coordinates. End position ({}) is less than start position ({}) for {}:{}-{}",
                end, start, chrom, start, end
            );
            std::process::exit(1);
        }

        // check if the chromosome exists in the chrom lengths hashmap
        // and if the end coordinate is within the chromosome length
        if chrom_lengths.contains_key(chrom) && (end as u64) < chrom_lengths[chrom] {
            return Some(Self { chrom_id, start, end, info });
        }
        // if the chromosome is not in the fai file or the end does not fit the interval, return None
        eprintln!(
            "ERROR: Chromosome '{}' not found in reference or coordinate {} is out of bounds",
            chrom, end
        );
        eprintln!(
            "Available chromosomes: {}",
            chrom_lengths
                .keys()
                .map(|s| s.as_str())
                .collect::<Vec<_>>()
                .join(", ")
        );
        std::process::exit(1);
    }
    pub fn new(chrom_id: u32, start: u32, end: u32) -> Self {
        Self { chrom_id, start, end, info: Arc::from(".") }
    }
}

/// Get targets from region string, region file, or preset catalog
/// Returns both the repeat intervals and the chromosome mapper for ID->name lookups
pub fn get_targets(
    targets: TargetConfig,
    bam: &str,
    reference: &Option<String>,
) -> InquiSTRResult<(Vec<RepeatInterval>, ChromosomeMapper)> {
    let chrom_lengths = get_chrom_lengths_from_bam_header(bam.to_string(), reference)?;
    let loader = match (&targets.region, &targets.region_file, &targets.preset) {
        // a region string
        (Some(region), None, None) => TargetLoader::from_string(region, chrom_lengths),
        // a region file
        (None, Some(region_file), None) => TargetLoader::from_bed(
            &region_file.to_string_lossy(),
            chrom_lengths,
            targets.max_locus,
        ),
        // preset catalog
        (None, None, Some(preset)) => {
            TargetLoader::from_preset(*preset, chrom_lengths, targets.max_locus)
        }
        // invalid input
        _ => {
            return Err(InquiSTRError::new(
                "Specify a region string (-r), a region_file (-R), or --preset <pathogenic|adotto|trexplorer>".to_string()
            ))
        }
    };
    // Extract data directly without iterating (since we already have it in a Vec)
    let repeats = loader.data;
    let chrom_mapper = loader.chrom_mapper;
    Ok((repeats, chrom_mapper))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bam_utils::get_chrom_lengths_from_bam_header;
    use std::fs::File;
    use std::io::Write;

    /// A layered error, mimicking the reqwest -> hyper -> io chain a failed
    /// download produces, without touching a socket.
    #[derive(Debug)]
    struct ChainedError {
        message: String,
        cause: Option<Box<ChainedError>>,
    }

    impl std::fmt::Display for ChainedError {
        fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
            write!(f, "{}", self.message)
        }
    }

    impl std::error::Error for ChainedError {
        fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
            self.cause
                .as_ref()
                .map(|c| c.as_ref() as &(dyn std::error::Error + 'static))
        }
    }

    fn chained(messages: &[&str]) -> ChainedError {
        let mut iter = messages.iter().rev();
        let mut err = ChainedError {
            message: iter.next().expect("at least one message").to_string(),
            cause: None,
        };
        for message in iter {
            err = ChainedError { message: message.to_string(), cause: Some(Box::new(err)) };
        }
        err
    }

    /// A connection failure must report why it failed, not just that it did:
    /// on an offline cluster node the cause is the whole diagnosis.
    #[test]
    fn test_describe_error_includes_cause_chain() {
        let err = chained(&[
            "error sending request for url (https://example.org/catalog.bed)",
            "client error (Connect)",
            "Connection refused (os error 111)",
        ]);
        assert_eq!(
            describe_error(&err),
            "error sending request for url (https://example.org/catalog.bed): \
             client error (Connect): Connection refused (os error 111)"
        );
    }

    /// An error without a cause is reported as-is, not decorated.
    #[test]
    fn test_describe_error_without_source() {
        let err = chained(&["HTTP status 404 Not Found"]);
        assert_eq!(describe_error(&err), "HTTP status 404 Not Found");
    }

    /// A cause that merely repeats its parent adds nothing and is skipped, but a
    /// cause whose text appears in an *earlier* segment (here, in the URL) is kept.
    #[test]
    fn test_describe_error_skips_repeats_but_keeps_distinct_causes() {
        let err = chained(&[
            "error sending request for url (https://example.org/timeout/catalog.bed)",
            "error sending request for url (https://example.org/timeout/catalog.bed)",
            "timeout",
        ]);
        assert_eq!(
            describe_error(&err),
            "error sending request for url (https://example.org/timeout/catalog.bed): timeout"
        );
    }

    #[test]
    fn test_max_locus_filter() {
        // Test filtering functionality by creating a test BED file and checking results

        // Create a temporary test BED file
        let test_bed_content = "chr7\t154778571\t154779363\tsmall_interval\nchr7\t154780000\t154900000\thuge_interval\n";
        let mut file = File::create("test_temp_max_locus.bed").expect("Could not create test file");
        file.write_all(test_bed_content.as_bytes())
            .expect("Could not write test file");

        let chrom_lengths =
            get_chrom_lengths_from_bam_header(String::from("test-data/small-test.bam"), &None)
                .expect("Failed to get chromosome lengths");

        // Test without max_locus - should include both intervals
        let repeats_no_filter = TargetLoader::from_bed(
            &String::from("test_temp_max_locus.bed"),
            chrom_lengths.clone(),
            None,
        );
        assert_eq!(repeats_no_filter.num_intervals, 2);

        // Test with max_locus 1000 - should filter out the huge interval (120000 bp)
        let repeats_with_filter = TargetLoader::from_bed(
            &String::from("test_temp_max_locus.bed"),
            chrom_lengths,
            Some(1000),
        );
        assert_eq!(repeats_with_filter.num_intervals, 1);

        // Clean up
        std::fs::remove_file("test_temp_max_locus.bed").expect("Could not remove test file");
    }

    /// The (start, end, info) of every interval parsed from `bed`
    fn parse(bed: &[u8]) -> Vec<(u32, u32, String)> {
        let lengths = HashMap::from([("chr1".to_string(), 1_000_000u64)]);
        let loader = TargetLoader::from_reader(bed, lengths, None, "test");
        loader
            .data
            .iter()
            .map(|r| (r.start, r.end, r.info.to_string()))
            .collect()
    }

    #[test]
    fn test_catalog_lines_skip_comments_blanks_and_header() {
        let bed = b"# comment\n\n  # indented comment\nchrom\tstart\tend\tinfo\n\
                    chr1\t100\t130\tCAG\n   \nchr1\t200\t240\tGT\n";
        assert_eq!(parse(bed), vec![(100, 130, "CAG".into()), (200, 240, "GT".into())]);
    }

    #[test]
    fn test_catalog_header_check_does_not_consume_a_data_line() {
        assert_eq!(
            parse(b"chr1\t100\t130\tCAG\nchr1\t200\t240\tGT"),
            vec![(100, 130, "CAG".into()), (200, 240, "GT".into())]
        );
    }

    #[test]
    fn test_catalog_crlf_matches_lf() {
        let lf = parse(b"chr1\t100\t130\tCAG\nchr1\t200\t240\tGT\n");
        assert_eq!(parse(b"chr1\t100\t130\tCAG\r\nchr1\t200\t240\tGT\r\n"), lf);
    }

    #[test]
    fn test_catalog_quoted_json_info_is_kept_whole() {
        // adotto's last column is JSON, with quotes and commas
        let bed = b"chr1\t100\t130\t[{\"motif\":\"CAG\",\"n\":2}]\n";
        assert_eq!(parse(bed), vec![(100, 130, r#"[{"motif":"CAG","n":2}]"#.into())]);
    }

    #[test]
    fn test_catalog_header_like_line_after_data_is_kept() {
        // Only the first data line can be a header; "id" later on is a (bad) record, not skipped
        let lengths = HashMap::from([("chr1".to_string(), 1_000_000u64), ("id".to_string(), 10)]);
        let bed: &[u8] = b"chr1\t100\t130\tCAG\nid\t1\t5\tx\n";
        let loader = TargetLoader::from_reader(bed, lengths, None, "test");
        assert_eq!(loader.num_intervals, 2);
    }

    #[test]
    fn test_catalog_line_longer_than_read_buffer() {
        // Longer than csv's 8 KiB buffer, so the line is handed out over several reads
        let info = "A".repeat(100_000);
        let bed = format!("chr1\t100\t130\t{info}\nchr1\t200\t240\tGT\n");
        assert_eq!(parse(bed.as_bytes()), vec![(100, 130, info), (200, 240, "GT".into())]);
    }

    #[test]
    fn test_gzipped_catalog_reads_every_member() {
        use flate2::Compression;
        use flate2::write::GzEncoder;
        let member = |bytes: &[u8]| {
            let mut e = GzEncoder::new(Vec::new(), Compression::default());
            e.write_all(bytes).unwrap();
            e.finish().unwrap()
        };
        let mut gz = tempfile::Builder::new()
            .suffix(".bed.gz")
            .tempfile()
            .unwrap();
        gz.write_all(&member(b"chr1\t100\t130\tCAG\n")).unwrap();
        gz.write_all(&member(b"chr1\t200\t240\tGT\n")).unwrap();
        gz.flush().unwrap();
        let lengths = HashMap::from([("chr1".to_string(), 1_000_000u64)]);
        let loader = TargetLoader::from_gzipped_bed(&gz.path().to_string_lossy(), lengths, None);
        assert_eq!(loader.num_intervals, 2);
    }

    /// Test that all preset catalog URLs are accessible
    /// This test requires network access and is ignored by default
    /// Run with: cargo test test_preset_urls -- --ignored
    #[test]
    #[ignore]
    fn test_preset_urls_accessible() {
        use super::TRPreset;

        // Request only the first 1KB to minimize data transfer while still validating URL accessibility
        const TEST_RANGE_BYTES: usize = 1023;

        let presets = vec![TRPreset::Pathogenic, TRPreset::Adotto, TRPreset::Trexplorer];

        for preset in presets {
            let (url, _cache_filename) = preset.metadata();
            let preset_name = preset.display_name();

            eprintln!("Testing URL for {}: {}", preset_name, url);

            // Try to make a HEAD request first (faster and more polite)
            // Add user agent following RFC 7231 format to help identify requests and reduce blocking
            let client = reqwest::blocking::Client::builder()
                .timeout(std::time::Duration::from_secs(30))
                .user_agent("inquiSTR-test/1.0 (+https://github.com/wdecoster/inquiSTR)")
                .build()
                .expect("Failed to build HTTP client");

            let response = client.head(url).send().unwrap_or_else(|e| {
                panic!("Failed to connect to {} ({}): {}", preset_name, url, e)
            });

            let status = response.status();

            // Some servers (like Zenodo) may block HEAD requests with 403/405
            // but still allow GET requests. Try GET if HEAD fails with these codes.
            let is_accessible = if status.is_success() {
                eprintln!("✓ {} URL is accessible via HEAD (status: {})", preset_name, status);
                true
            } else if status == reqwest::StatusCode::FORBIDDEN
                || status == reqwest::StatusCode::METHOD_NOT_ALLOWED
            {
                eprintln!("  HEAD request returned {}, trying GET request...", status);
                // Try a GET request with a range header to minimize data transfer
                match client
                    .get(url)
                    .header("Range", format!("bytes=0-{}", TEST_RANGE_BYTES))
                    .send()
                {
                    Ok(get_response) => {
                        let get_status = get_response.status();
                        // Accept 200 (full response), 206 (Partial Content), or 416 (Range Not Satisfiable)
                        // Status 416 occurs when the file is smaller than our requested range, which still
                        // indicates the URL is accessible and the file exists
                        if get_status.is_success()
                            || get_status == reqwest::StatusCode::RANGE_NOT_SATISFIABLE
                        {
                            eprintln!(
                                "✓ {} URL is accessible via GET (status: {})",
                                preset_name, get_status
                            );
                            true
                        } else {
                            eprintln!(
                                "✗ {} URL GET request returned status: {}",
                                preset_name, get_status
                            );
                            false
                        }
                    }
                    Err(e) => {
                        eprintln!("✗ {} URL GET request failed: {}", preset_name, e);
                        false
                    }
                }
            } else {
                eprintln!("✗ {} URL returned status: {}", preset_name, status);
                false
            };

            assert!(is_accessible, "{} URL ({}) is not accessible", preset_name, url);
        }
    }

    /// Test that preset catalog URLs return valid content
    /// This is a more thorough test that actually downloads the full files
    /// Run with: cargo test test_preset_urls_content -- --ignored
    /// Note: ADOTTO and TRexplorer are large files (90MB+ and 38MB+) and may take time to download
    #[test]
    #[ignore]
    fn test_preset_urls_content() {
        use super::TRPreset;

        let presets = vec![TRPreset::Pathogenic, TRPreset::Adotto, TRPreset::Trexplorer];
        let mut failed_presets = Vec::new();

        for preset in presets {
            let (url, cache_filename) = preset.metadata();
            let preset_name = preset.display_name();
            let is_gzipped = cache_filename.ends_with(".gz");

            eprintln!("Testing content for {}: {}", preset_name, url);

            let client = reqwest::blocking::Client::builder()
                .timeout(std::time::Duration::from_secs(180)) // Increased to 3 minutes for large files
                .connect_timeout(std::time::Duration::from_secs(30))
                .build()
                .expect("Failed to build HTTP client");

            let response = match client.get(url).send() {
                Ok(r) => r,
                Err(e) => {
                    let error_msg = format!("Failed to download {} ({}): {}", preset_name, url, e);
                    eprintln!("✗ {}", error_msg);
                    failed_presets.push((preset_name.to_string(), error_msg));
                    continue;
                }
            };

            if !response.status().is_success() {
                let error_msg =
                    format!("{} URL ({}) returned status: {}", preset_name, url, response.status());
                eprintln!("✗ {}", error_msg);
                failed_presets.push((preset_name.to_string(), error_msg));
                continue;
            }

            let bytes = match response.bytes() {
                Ok(b) => b,
                Err(e) => {
                    let error_msg =
                        format!("Failed to read response for {} ({}): {}", preset_name, url, e);
                    eprintln!("✗ {}", error_msg);
                    failed_presets.push((preset_name.to_string(), error_msg));
                    continue;
                }
            };

            if bytes.is_empty() {
                let error_msg = format!("{} returned empty content", preset_name);
                eprintln!("✗ {}", error_msg);
                failed_presets.push((preset_name.to_string(), error_msg));
                continue;
            }

            // Verify content type based on file format
            if is_gzipped {
                // Check for gzip magic bytes (0x1f 0x8b)
                if bytes.len() < 2 || bytes[0] != 0x1f || bytes[1] != 0x8b {
                    let error_msg =
                        format!("{} does not appear to be a valid gzip file", preset_name);
                    eprintln!("✗ {}", error_msg);
                    failed_presets.push((preset_name.to_string(), error_msg));
                    continue;
                }
                eprintln!("✓ {} content is valid gzip ({} bytes)", preset_name, bytes.len());
            } else {
                // For plain BED files, check if it looks like valid BED format
                let content = String::from_utf8_lossy(&bytes[..std::cmp::min(1000, bytes.len())]);
                // BED files should have tab-separated columns with chromosome names
                let is_valid_bed = content.lines().any(|line| {
                    let fields: Vec<&str> = line.split('\t').collect();
                    fields.len() >= 3 && !line.starts_with('#')
                });
                if !is_valid_bed {
                    let error_msg =
                        format!("{} does not appear to be a valid BED file", preset_name);
                    eprintln!("✗ {}", error_msg);
                    failed_presets.push((preset_name.to_string(), error_msg));
                    continue;
                }
                eprintln!("✓ {} content is valid BED format ({} bytes)", preset_name, bytes.len());
            }
        }

        // Report all failures at once with detailed information
        if !failed_presets.is_empty() {
            let failure_summary: Vec<String> = failed_presets
                .iter()
                .map(|(name, msg)| format!("  - {}: {}", name, msg))
                .collect();
            panic!(
                "\n\n{} preset catalog(s) failed validation:\n{}\n\nFailed presets: {}\n",
                failed_presets.len(),
                failure_summary.join("\n"),
                failed_presets
                    .iter()
                    .map(|(name, _)| name.as_str())
                    .collect::<Vec<_>>()
                    .join(", ")
            );
        }
    }

    #[test]
    fn test_validate_catalog_bytes() {
        use flate2::Compression;
        use flate2::write::GzEncoder;
        use std::path::Path;

        let bed = b"chr1\t100\t200\tCAG\nchr2\t300\t400\tGT\n";

        // Plain catalog with records is accepted.
        assert!(TargetLoader::validate_catalog_bytes(bed, Path::new("catalog.bed")).is_ok());

        // Empty body is rejected.
        assert!(TargetLoader::validate_catalog_bytes(b"", Path::new("catalog.bed")).is_err());

        // Body with only comments/blank lines has no records and is rejected.
        assert!(
            TargetLoader::validate_catalog_bytes(b"# header only\n\n", Path::new("catalog.bed"))
                .is_err()
        );

        // A valid gzip catalog (judged by the .gz extension) is accepted.
        let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
        encoder.write_all(bed).unwrap();
        let gz = encoder.finish().unwrap();
        assert!(TargetLoader::validate_catalog_bytes(&gz, Path::new("catalog.bed.gz")).is_ok());

        // Truncated gzip stream fails the decompression check.
        let truncated = &gz[..gz.len() / 2];
        assert!(
            TargetLoader::validate_catalog_bytes(truncated, Path::new("catalog.bed.gz")).is_err()
        );

        // Also when the cut is near the end, after many records decompress fine
        let many: String = (0..20_000)
            .map(|i| format!("chr1\t{i}\t{}\tCAG\n", i + 30))
            .collect();
        let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
        encoder.write_all(many.as_bytes()).unwrap();
        let gz = encoder.finish().unwrap();
        assert!(TargetLoader::validate_catalog_bytes(&gz, Path::new("catalog.bed.gz")).is_ok());
        for cut in [1, 4, 8, 100] {
            let truncated = &gz[..gz.len() - cut];
            assert!(
                TargetLoader::validate_catalog_bytes(truncated, Path::new("catalog.bed.gz"))
                    .is_err(),
                "cut {cut} bytes from the end"
            );
        }

        // Invalid UTF-8 would fail to parse later, so it is not cached
        let latin1 = b"chr1\t100\t200\tCA\xe9\n";
        assert!(TargetLoader::validate_catalog_bytes(latin1, Path::new("catalog.bed")).is_err());
    }
}
