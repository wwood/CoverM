use std;
use std::io::Read;
use std::process;
use std::sync::atomic::{compiler_fence, Ordering};
use std::sync::OnceLock;

use bam_reads::BamReadsToFastq;
use filter::*;
use mapping_index_maintenance::MappingIndex;
use mapping_parameters::ReadFormat;
use FlagFilter;

use rust_htslib::bam;
use rust_htslib::bam::Read as BamRead;

use nix::sys::stat;
use nix::unistd;
use tempdir::TempDir;
use tempfile;

use rust_htslib::errors::Result as HtslibResult;

pub trait NamedBamReader {
    // Name of the stoit
    fn name(&self) -> &str;

    // Read a record into record parameter
    fn read(&mut self, record: &mut bam::record::Record) -> Option<HtslibResult<()>>;

    // Return the bam header of the final BAM file
    fn header(&self) -> &bam::HeaderView;

    fn finish(self);

    //set the number of threads for Bam reading
    fn set_threads(&mut self, n_threads: usize);

    // Number of reads that were detected
    fn num_detected_primary_alignments(&self) -> u64;
}

pub trait NamedBamReaderGenerator<T> {
    // For readers that map, start the process of mapping
    fn start(self) -> T;
}

#[derive(Debug, Clone, Copy)]
#[allow(non_camel_case_types)]
pub enum MappingProgram {
    BWA_MEM,
    BWA_MEM2,
    MINIMAP2_SR,
    MINIMAP2_ONT,
    MINIMAP2_PB,
    MINIMAP2_HIFI,
    MINIMAP2_LR_HQ,
    MINIMAP2_NO_PRESET,
    STROBEALIGN,
    MINIBWA,
    // rammap is a minimap2-compatible aligner and is offered with the same set
    // of presets as minimap2 (rammap-sr, rammap-ont, ..).
    RAMMAP_SR,
    RAMMAP_ONT,
    RAMMAP_PB,
    RAMMAP_HIFI,
    RAMMAP_LR_HQ,
    RAMMAP_NO_PRESET,
}

/// Whether a mapping program uses a long-read preset for which coverm only
/// accepts single/unpaired reads (paired -1/-2 or interleaved input is
/// rejected). Covers both the minimap2 and rammap long-read presets.
pub fn is_long_read_only_preset(mapping_program: MappingProgram) -> bool {
    matches!(
        mapping_program,
        MappingProgram::MINIMAP2_ONT
            | MappingProgram::MINIMAP2_PB
            | MappingProgram::MINIMAP2_HIFI
            | MappingProgram::MINIMAP2_LR_HQ
            | MappingProgram::RAMMAP_ONT
            | MappingProgram::RAMMAP_PB
            | MappingProgram::RAMMAP_HIFI
            | MappingProgram::RAMMAP_LR_HQ
    )
}

/// The minimap2/rammap `-x` preset name for a rammap mapping program (e.g.
/// "sr", "map-ont", "lr:hq"), or None for RAMMAP_NO_PRESET. Panics if called on
/// a non-rammap program.
pub fn rammap_preset_name(mapping_program: MappingProgram) -> Option<&'static str> {
    match mapping_program {
        MappingProgram::RAMMAP_SR => Some("sr"),
        MappingProgram::RAMMAP_ONT => Some("map-ont"),
        MappingProgram::RAMMAP_PB => Some("map-pb"),
        MappingProgram::RAMMAP_HIFI => Some("map-hifi"),
        MappingProgram::RAMMAP_LR_HQ => Some("lr:hq"),
        MappingProgram::RAMMAP_NO_PRESET => None,
        _ => panic!(
            "rammap_preset_name called on non-rammap program {:?}",
            mapping_program
        ),
    }
}

pub struct BamFileNamedReader {
    stoit_name: String,
    bam_reader: bam::Reader,
    num_detected_primary_alignments: u64,
}

impl NamedBamReader for BamFileNamedReader {
    fn name(&self) -> &str {
        &(self.stoit_name)
    }
    fn read(&mut self, record: &mut bam::record::Record) -> Option<HtslibResult<()>> {
        let res = self.bam_reader.read(record);
        if res == Some(Ok(())) && !record.is_secondary() && !record.is_supplementary() {
            self.num_detected_primary_alignments += 1;
        }
        res
    }
    fn header(&self) -> &bam::HeaderView {
        self.bam_reader.header()
    }
    fn finish(self) {}

    fn set_threads(&mut self, n_threads: usize) {
        if n_threads > 1 {
            self.bam_reader.set_threads(n_threads - 1).unwrap();
        }
    }

    fn num_detected_primary_alignments(&self) -> u64 {
        self.num_detected_primary_alignments
    }
}

/// Opens a BAM file only when its sample is processed, so that the headers of
/// all input BAM files are not held in memory at once.
pub struct BamFileNamedReaderGenerator {
    stoit_name: String,
    path: String,
}

impl NamedBamReaderGenerator<BamFileNamedReader> for BamFileNamedReaderGenerator {
    fn start(self) -> BamFileNamedReader {
        BamFileNamedReader {
            stoit_name: self.stoit_name,
            bam_reader: open_bam_file(&self.path),
            num_detected_primary_alignments: 0,
        }
    }
}

fn open_bam_file(path: &str) -> bam::Reader {
    match bam::Reader::from_path(path) {
        Ok(reader) => reader,
        Err(e) => {
            error!("Unable to open BAM file {path}: {e}");
            process::exit(1);
        }
    }
}

/// Fail early if a BAM file cannot be opened or its header cannot be parsed,
/// before processing any sample. The reader, and so the header, is dropped
/// straight away so that headers are not all held in memory at once.
///
/// Only regular files are opened here. A pipe or other stream (e.g. -b
/// /dev/stdin or process substitution) can only be read once, so it is just
/// checked to exist and is left to be opened when its sample is processed.
fn check_bam_file_readable(path: &str) {
    match std::fs::metadata(path) {
        Ok(metadata) if metadata.is_file() => {
            if let Err(e) = bam::Reader::from_path(path) {
                error!("Unable to open BAM file {path}: {e}");
                process::exit(1);
            }
        }
        Ok(_) => {}
        Err(e) => {
            error!("Unable to open BAM file {path}: {e}");
            process::exit(1);
        }
    }
}

fn stoit_name_from_bam_path(path: &str) -> String {
    std::path::Path::new(path)
        .file_stem()
        .unwrap()
        .to_str()
        .expect("failure to convert bam file name to stoit name - UTF8 error maybe?")
        .to_string()
}

pub struct StreamingNamedBamReader {
    stoit_name: String,
    bam_reader: bam::Reader,
    tempdir: TempDir,
    processes: Vec<std::process::Child>,
    command_strings: Vec<String>,
    log_file_descriptions: Vec<String>,
    log_files: Vec<tempfile::TempPath>,
    num_detected_primary_alignments: u64,
    minimap2_log_file_index: Option<usize>,
}

pub struct StreamingNamedBamReaderGenerator {
    stoit_name: String,
    tempdir: TempDir,
    fifo_path: std::path::PathBuf,
    pre_processes: Vec<std::process::Command>,
    command_strings: Vec<String>,
    log_file_descriptions: Vec<String>,
    log_files: Vec<tempfile::TempPath>,
    minimap2_log_file_index: Option<usize>,
    bam_reads_converter: Option<BamReadsToFastq>,
}

impl NamedBamReaderGenerator<StreamingNamedBamReader> for StreamingNamedBamReaderGenerator {
    fn start(self) -> StreamingNamedBamReader {
        // Must be started before the BAM output is opened below, since that
        // blocks until the mapper has consumed all of its input reads.
        if let Some(converter) = self.bam_reads_converter {
            converter.start();
        }
        debug!("Starting mapping processes");
        let mut processes = vec![];
        for (i, mut preprocess) in self.pre_processes.into_iter().enumerate() {
            debug!("Running mapping command: {}", self.command_strings[i]);
            processes.push(preprocess.spawn().expect("Unable to execute bash"));
        }
        let bam_reader = match bam::Reader::from_path(&self.fifo_path) {
            Ok(reader) => reader,
            Err(upstream_error) => {
                error!(
                    "Failed to correctly find or parse BAM file at {:?}: {}",
                    self.fifo_path, upstream_error
                );
                complete_processes(
                    processes,
                    self.command_strings,
                    self.log_file_descriptions,
                    self.log_files,
                    Some(self.tempdir),
                );
                panic!("Failure to find or parse BAM file, cannot continue");
            }
        };
        StreamingNamedBamReader {
            stoit_name: self.stoit_name,
            bam_reader,
            tempdir: self.tempdir,
            processes,
            command_strings: self.command_strings,
            log_file_descriptions: self.log_file_descriptions,
            log_files: self.log_files,
            num_detected_primary_alignments: 0,
            minimap2_log_file_index: self.minimap2_log_file_index,
        }
    }
}

pub fn name_stoit(
    index_path: &str,
    read1_path: &str,
    include_reference_in_stoit_name: bool,
) -> String {
    (match include_reference_in_stoit_name {
        true => (std::path::Path::new(&index_path)
            .file_name()
            .expect("Unable to convert reference to file name")
            .to_str()
            .expect("Unable to covert file name into str")
            .to_string()
            + "/")
            .to_string(),
        false => "".to_string(),
    }) + std::path::Path::new(read1_path)
        .file_name()
        .expect("Unable to convert read1 name to file name")
        .to_str()
        .expect("Unable to covert file name into str")
}

pub fn complete_processes(
    processes: Vec<std::process::Child>,
    command_strings: Vec<String>,
    log_file_descriptions: Vec<String>,
    log_files: Vec<impl AsRef<std::path::Path>>,
    tempdir: Option<TempDir>,
) {
    let mut failed_any = false;
    let mut overall_stderrs = vec![];
    for mut process in processes {
        let es = process
            .wait()
            .expect("Failed to glean exitstatus from mapping process");
        let failed = !es.success();
        if failed || log_enabled!(log::Level::Debug) {
            if failed {
                failed_any = true;
                error!("Error when running mapping process. Exitstatus was {es:?}. Command run was: {command_strings:?}");
            } else {
                debug!("Successfully finished process {process:?}");
            }
            let mut err = String::new();
            process
                .stderr
                .expect("Failed to grab stderr from failed mapping process")
                .read_to_string(&mut err)
                .expect("Failed to read stderr into string");
            debug!("The overall STDERR was: {err:?}");
            overall_stderrs.push(err);
        }
    }
    if failed_any || log_enabled!(log::Level::Debug) {
        report_log_contents(&log_file_descriptions, log_files, failed_any);
    }
    if failed_any {
        error!("Cannot continue since mapping failed.");
        process::exit(1);
    }

    // There's (maybe) a (difficult to reproduce) single-thread issue where the
    // tempdir gets dropped before the process is finished. Hopefully putting a
    // compiler fence here stops this.
    compiler_fence(Ordering::SeqCst);
    debug!("After fence, for tempdir {tempdir:?}");
}

// Reads bytes rather than a UTF-8 string since mapper stderr can contain non-UTF-8 output (e.g. progress characters).
fn report_log_contents(
    log_file_descriptions: &[String],
    log_files: Vec<impl AsRef<std::path::Path>>,
    failed_any: bool,
) {
    for (description, log_file) in log_file_descriptions.iter().zip(log_files) {
        match std::fs::read(log_file) {
            Ok(bytes) => {
                let contents = String::from_utf8_lossy(&bytes);
                if failed_any {
                    error!("The STDERR for the {description:} part was: {contents}");
                } else {
                    debug!("The STDERR for the {description:} part was: {contents}");
                }
            }
            Err(e) => {
                warn!("Failed to read log file for {}: {}", description, e);
            }
        }
    }
}

impl NamedBamReader for StreamingNamedBamReader {
    fn name(&self) -> &str {
        &(self.stoit_name)
    }
    fn read(&mut self, record: &mut bam::record::Record) -> Option<HtslibResult<()>> {
        let res = self.bam_reader.read(record);
        if res == Some(Ok(())) && !record.is_secondary() && !record.is_supplementary() {
            self.num_detected_primary_alignments += 1;
        }
        res
    }
    fn header(&self) -> &bam::HeaderView {
        self.bam_reader.header()
    }
    fn finish(self) {
        // Check minimap2 didn't complain about unequal numbers of reads
        match self.minimap2_log_file_index {
            None => {}
            Some(log_file_index) => {
                let mut contents = String::new();
                std::fs::File::open(&self.log_files[log_file_index])
                    .expect("Failed to read minimap2 log file")
                    .read_to_string(&mut contents)
                    .expect("Failed to read minimap2 log file to string");
                if contents.contains("query files have different number of records") {
                    error!("The STDERR for the minimap2 part was: {contents}");
                    error!(
                        "Not continuing since when input file pairs have \
                        unequal numbers of reads this usually means \
                        incorrect / corrupt files were specified"
                    );
                    process::exit(1);
                }
            }
        };

        complete_processes(
            self.processes,
            self.command_strings,
            self.log_file_descriptions,
            self.log_files,
            Some(self.tempdir),
        );
    }

    fn set_threads(&mut self, n_threads: usize) {
        if n_threads > 1 {
            self.bam_reader.set_threads(n_threads - 1).unwrap();
        }
    }

    fn num_detected_primary_alignments(&self) -> u64 {
        self.num_detected_primary_alignments
    }
}

static SAMTOOLS_SORT_MEMORY: OnceLock<String> = OnceLock::new();

/// Set the memory per thread used by samtools sort (its -m) in all mapping
/// commands run by this process. Only the first call has an effect.
pub fn set_samtools_sort_memory(memory: &str) {
    let _ = SAMTOOLS_SORT_MEMORY.set(memory.to_string());
}

/// samtools sort arguments setting memory per thread, if one was set.
pub fn samtools_sort_memory_arg() -> String {
    match SAMTOOLS_SORT_MEMORY.get() {
        Some(memory) => format!("-m {memory} "),
        None => String::new(),
    }
}

pub fn generate_named_bam_readers_from_bam_files(
    bam_paths: Vec<&str>,
) -> Vec<BamFileNamedReaderGenerator> {
    bam_paths
        .iter()
        .map(|path| {
            check_bam_file_readable(path);
            BamFileNamedReaderGenerator {
                stoit_name: stoit_name_from_bam_path(path),
                path: path.to_string(),
            }
        })
        .collect()
}

/// Build the command to map the given reads. For reads supplied in BAM format,
/// also return the converter which supplies them to the mapper as FASTQ, which
/// must be started before (or at the same time as) the returned command.
pub fn build_mapping_command_for_reads(
    mapping_program: MappingProgram,
    read_format: ReadFormat,
    threads: u16,
    read1_path: &str,
    reference: &dyn MappingIndex,
    read2_path: Option<&str>,
    mapping_options: Option<&str>,
) -> (String, Option<BamReadsToFastq>) {
    match read_format {
        ReadFormat::SingleBam | ReadFormat::InterleavedBam => {
            let paired = matches!(read_format, ReadFormat::InterleavedBam);
            let converter = BamReadsToFastq::new(read1_path, paired);
            let mapping_command = build_mapping_command(
                mapping_program,
                if paired {
                    ReadFormat::Interleaved
                } else {
                    ReadFormat::Single
                },
                threads,
                converter
                    .fastq_path()
                    .to_str()
                    .expect("Failed to convert named pipe path to str"),
                reference,
                None,
                mapping_options,
            );
            let command = format!("{{ {}; {}; }}", mapping_command, converter.finish_command());
            (command, Some(converter))
        }
        ReadFormat::Coupled | ReadFormat::Interleaved | ReadFormat::Single => (
            build_mapping_command(
                mapping_program,
                read_format,
                threads,
                read1_path,
                reference,
                read2_path,
                mapping_options,
            ),
            None,
        ),
    }
}

#[allow(clippy::too_many_arguments)]
pub fn generate_named_bam_readers_from_reads(
    mapping_program: MappingProgram,
    index: &dyn MappingIndex,
    read1_path: &str,
    read2_path: Option<&str>,
    read_format: ReadFormat,
    threads: u16,
    cached_bam_file: Option<&str>,
    discard_unmapped: bool,
    mapping_options: Option<&str>,
    include_reference_in_stoit_name: bool,
) -> StreamingNamedBamReaderGenerator {
    let tmp_dir = TempDir::new("coverm_fifo").expect("Unable to create temporary directory");
    let fifo_path = tmp_dir.path().join("foo.pipe");

    // create new fifo and give read, write and execute rights to the owner.
    // This is required because we cannot open a Rust stream as a BAM file with
    // rust-htslib.
    unistd::mkfifo(&fifo_path, stat::Mode::S_IRWXU)
        .unwrap_or_else(|_| panic!("Error creating named pipe {:?}", fifo_path));

    let mapping_log = tempfile::Builder::new()
        .prefix("coverm-mapping-log")
        .tempfile()
        .unwrap_or_else(|_| panic!("Failed to create {:?} log tempfile", mapping_program))
        .into_temp_path();
    let samtools2_log = tempfile::Builder::new()
        .prefix("coverm-samtools2-log")
        .tempfile()
        .expect("Failed to create second samtools log tempfile")
        .into_temp_path();
    // tempfile does not need to be created but easier to create than get around
    // borrow checker.
    let samtools_view_cache_log = tempfile::Builder::new()
        .prefix("coverm-samtools-view-log")
        .tempfile()
        .expect("Failed to create cache samtools view log tempfile")
        .into_temp_path();

    let cached_bam_file_args = match cached_bam_file {
        Some(path) => {
            format!(
                "|tee {:?} |samtools view {} -@ {} -b -o '{}' 2>{}",
                // tee
                fifo_path,
                // samtools view
                match discard_unmapped {
                    true => "-F4",
                    false => "",
                },
                threads - 1,
                path,
                samtools_view_cache_log
                    .to_str()
                    .expect("Failed to convert tempfile path to str")
            )
        }
        None => format!("> {fifo_path:?}"),
    };

    let (mapping_command, bam_reads_converter) = build_mapping_command_for_reads(
        mapping_program,
        read_format,
        threads,
        read1_path,
        index,
        read2_path,
        mapping_options,
    );
    let bwa_sort_prefix = tempfile::Builder::new()
        .prefix("coverm-make-samtools-sort")
        .tempfile_in(tmp_dir.path())
        .expect("Failed to create tempfile as samtools sort prefix");
    let cmd_string = format!(
        "set -e -o pipefail; \
         {} 2>{} \
         | samtools sort {}-T '{}' -l0 -@ {} 2>{} \
         {}",
        // Mapping program
        mapping_command,
        mapping_log
            .to_str()
            .expect("Failed to convert tempfile path to str"),
        // samtools
        samtools_sort_memory_arg(),
        bwa_sort_prefix
            .path()
            .to_str()
            .expect("Failed to convert bwa_sort_prefix tempfile to str"),
        threads - 1,
        samtools2_log
            .to_str()
            .expect("Failed to convert tempfile path to str"),
        // Caching (or not)
        cached_bam_file_args
    );
    debug!("Queuing cmd_string: {cmd_string}");
    let mut cmd = std::process::Command::new("bash");
    cmd.arg("-c")
        .arg(&cmd_string)
        .stderr(std::process::Stdio::piped());

    // Required because of https://github.com/wwood/CoverM/issues/58
    let minimap2_log_file_index = match mapping_program {
        MappingProgram::BWA_MEM
        | MappingProgram::BWA_MEM2
        | MappingProgram::STROBEALIGN
        | MappingProgram::MINIBWA => None,
        MappingProgram::RAMMAP_SR
        | MappingProgram::RAMMAP_ONT
        | MappingProgram::RAMMAP_PB
        | MappingProgram::RAMMAP_HIFI
        | MappingProgram::RAMMAP_LR_HQ
        | MappingProgram::RAMMAP_NO_PRESET => None,
        // Required because of https://github.com/lh3/minimap2/issues/527
        MappingProgram::MINIMAP2_SR
        | MappingProgram::MINIMAP2_ONT
        | MappingProgram::MINIMAP2_PB
        | MappingProgram::MINIMAP2_HIFI
        | MappingProgram::MINIMAP2_LR_HQ
        | MappingProgram::MINIMAP2_NO_PRESET => Some(0),
    };

    let mut log_descriptions = vec![
        format!("{:?}", mapping_program),
        "samtools sort".to_string(),
    ];
    let mut log_files = vec![mapping_log, samtools2_log];
    if cached_bam_file.is_some() {
        log_descriptions.push("samtools view for cache".to_string());
        log_files.push(samtools_view_cache_log);
    }

    let stoit_name = name_stoit(
        index.index_path(),
        read1_path,
        include_reference_in_stoit_name,
    );

    StreamingNamedBamReaderGenerator {
        stoit_name,
        tempdir: tmp_dir,
        fifo_path,
        pre_processes: vec![cmd],
        command_strings: vec![format!("bash -c \"{}\"", cmd_string)],
        log_file_descriptions: log_descriptions,
        log_files,
        minimap2_log_file_index,
        bam_reads_converter,
    }
}

pub struct FilteredBamReader {
    stoit_name: String,
    filtered_stream: ReferenceSortedBamFilter,
}

impl NamedBamReader for FilteredBamReader {
    fn name(&self) -> &str {
        &(self.stoit_name)
    }
    fn read(&mut self, record: &mut bam::record::Record) -> Option<HtslibResult<()>> {
        self.filtered_stream.read(record)
    }
    fn header(&self) -> &bam::HeaderView {
        self.filtered_stream.reader.header()
    }
    fn finish(self) {}
    fn set_threads(&mut self, n_threads: usize) {
        if n_threads > 1 {
            self.filtered_stream
                .reader
                .set_threads(n_threads - 1)
                .unwrap();
        }
    }
    fn num_detected_primary_alignments(&self) -> u64 {
        self.filtered_stream.num_detected_primary_alignments
    }
}

/// Opens and filters a BAM file only when its sample is processed, so that the
/// headers of all input BAM files are not held in memory at once.
pub struct FilteredBamReaderGenerator {
    stoit_name: String,
    path: String,
    flag_filters: FlagFilter,
    min_aligned_length_single: u32,
    min_percent_identity_single: f32,
    min_aligned_percent_single: f32,
    min_mapq: u8,
    min_aligned_length_pair: u32,
    min_percent_identity_pair: f32,
    min_aligned_percent_pair: f32,
}

impl NamedBamReaderGenerator<FilteredBamReader> for FilteredBamReaderGenerator {
    fn start(self) -> FilteredBamReader {
        FilteredBamReader {
            filtered_stream: ReferenceSortedBamFilter::new(
                open_bam_file(&self.path),
                self.flag_filters,
                self.min_aligned_length_single,
                self.min_percent_identity_single,
                self.min_aligned_percent_single,
                self.min_mapq,
                self.min_aligned_length_pair,
                self.min_percent_identity_pair,
                self.min_aligned_percent_pair,
                true,
            ),
            stoit_name: self.stoit_name,
        }
    }
}

#[allow(clippy::too_many_arguments)]
pub fn generate_filtered_bam_readers_from_bam_files(
    bam_paths: Vec<&str>,
    flag_filters: FlagFilter,
    min_aligned_length_single: u32,
    min_percent_identity_single: f32,
    min_aligned_percent_single: f32,
    min_mapq: u8,
    min_aligned_length_pair: u32,
    min_percent_identity_pair: f32,
    min_aligned_percent_pair: f32,
) -> Vec<FilteredBamReaderGenerator> {
    bam_paths
        .iter()
        .map(|path| {
            check_bam_file_readable(path);
            FilteredBamReaderGenerator {
                stoit_name: stoit_name_from_bam_path(path),
                path: path.to_string(),
                flag_filters: flag_filters.clone(),
                min_aligned_length_single,
                min_percent_identity_single,
                min_aligned_percent_single,
                min_mapq,
                min_aligned_length_pair,
                min_percent_identity_pair,
                min_aligned_percent_pair,
            }
        })
        .collect()
}

pub struct StreamingFilteredNamedBamReader {
    stoit_name: String,
    filtered_stream: ReferenceSortedBamFilter,
    tempdir: TempDir,
    processes: Vec<std::process::Child>,
    command_strings: Vec<String>,
    log_file_descriptions: Vec<String>,
    log_files: Vec<tempfile::TempPath>,
}

pub struct StreamingFilteredNamedBamReaderGenerator {
    stoit_name: String,
    tempdir: TempDir,
    fifo_path: std::path::PathBuf,
    pre_processes: Vec<std::process::Command>,
    command_strings: Vec<String>,
    flag_filters: FlagFilter,
    min_aligned_length_single: u32,
    min_percent_identity_single: f32,
    min_aligned_percent_single: f32,
    min_mapq: u8,
    min_aligned_length_pair: u32,
    min_percent_identity_pair: f32,
    min_aligned_percent_pair: f32,
    log_file_descriptions: Vec<String>,
    log_files: Vec<tempfile::TempPath>,
    bam_reads_converter: Option<BamReadsToFastq>,
}

impl NamedBamReaderGenerator<StreamingFilteredNamedBamReader>
    for StreamingFilteredNamedBamReaderGenerator
{
    fn start(self) -> StreamingFilteredNamedBamReader {
        // Must be started before the BAM output is opened below, since that
        // blocks until the mapper has consumed all of its input reads.
        if let Some(converter) = self.bam_reads_converter {
            converter.start();
        }
        debug!("Starting mapping processes");
        let mut processes = vec![];
        for mut preprocess in self.pre_processes {
            processes.push(preprocess.spawn().expect("Unable to execute bash"));
        }
        let bam_reader = match bam::Reader::from_path(&self.fifo_path) {
            Ok(reader) => reader,
            Err(upstream_error) => {
                error!(
                    "Failed to correctly find or parse BAM file at {:?}: {}",
                    self.fifo_path, upstream_error
                );
                complete_processes(
                    processes,
                    self.command_strings,
                    self.log_file_descriptions,
                    self.log_files,
                    Some(self.tempdir),
                );
                panic!("Failure to find or parse BAM file, cannot continue");
            }
        };

        let filtered_stream = ReferenceSortedBamFilter::new(
            bam_reader,
            self.flag_filters,
            self.min_aligned_length_single,
            self.min_percent_identity_single,
            self.min_aligned_percent_single,
            self.min_mapq,
            self.min_aligned_length_pair,
            self.min_percent_identity_pair,
            self.min_aligned_percent_pair,
            true,
        );
        StreamingFilteredNamedBamReader {
            stoit_name: self.stoit_name,
            filtered_stream,
            tempdir: self.tempdir,
            processes,
            command_strings: self.command_strings,
            log_file_descriptions: self.log_file_descriptions,
            log_files: self.log_files,
        }
    }
}

impl NamedBamReader for StreamingFilteredNamedBamReader {
    fn name(&self) -> &str {
        &(self.stoit_name)
    }
    fn read(&mut self, record: &mut bam::record::Record) -> Option<HtslibResult<()>> {
        self.filtered_stream.read(record)
    }
    fn header(&self) -> &bam::HeaderView {
        self.filtered_stream.reader.header()
    }
    fn finish(self) {
        debug!(
            "Finishing StreamingFilteredNamedBamReader. Tempdir is {:?}",
            self.tempdir.path()
        );
        complete_processes(
            self.processes,
            self.command_strings,
            self.log_file_descriptions,
            self.log_files,
            Some(self.tempdir),
        )
    }

    fn set_threads(&mut self, n_threads: usize) {
        if n_threads > 1 {
            self.filtered_stream
                .reader
                .set_threads(n_threads - 1)
                .unwrap();
        }
    }
    fn num_detected_primary_alignments(&self) -> u64 {
        self.filtered_stream.num_detected_primary_alignments
    }
}

#[allow(clippy::too_many_arguments)]
pub fn generate_filtered_named_bam_readers_from_reads(
    mapping_program: MappingProgram,
    index: &dyn MappingIndex,
    read1_path: &str,
    read2_path: Option<&str>,
    read_format: ReadFormat,
    threads: u16,
    cached_bam_file: Option<&str>,
    flag_filters: FlagFilter,
    min_aligned_length_single: u32,
    min_percent_identity_single: f32,
    min_aligned_percent_single: f32,
    min_mapq: u8,
    min_aligned_length_pair: u32,
    min_percent_identity_pair: f32,
    min_aligned_percent_pair: f32,
    bwa_options: Option<&str>,
    discard_unmapped: bool,
    include_reference_in_stoit_name: bool,
) -> StreamingFilteredNamedBamReaderGenerator {
    let streaming = generate_named_bam_readers_from_reads(
        mapping_program,
        index,
        read1_path,
        read2_path,
        read_format,
        threads,
        cached_bam_file,
        discard_unmapped,
        bwa_options,
        include_reference_in_stoit_name,
    );
    StreamingFilteredNamedBamReaderGenerator {
        stoit_name: streaming.stoit_name,
        tempdir: streaming.tempdir,
        fifo_path: streaming.fifo_path,
        pre_processes: streaming.pre_processes,
        command_strings: streaming.command_strings,
        log_file_descriptions: streaming.log_file_descriptions,
        log_files: streaming.log_files,
        flag_filters,
        min_aligned_length_single,
        min_percent_identity_single,
        min_aligned_percent_single,
        min_mapq,
        min_aligned_length_pair,
        min_percent_identity_pair,
        min_aligned_percent_pair,
        bam_reads_converter: streaming.bam_reads_converter,
    }
}

pub struct BamGeneratorSet<T> {
    pub generators: Vec<T>,
    pub index: Box<dyn MappingIndex>,
}

pub struct NamedBamMaker {
    stoit_name: String,
    processes: Vec<std::process::Child>,
    command_strings: Vec<String>,
    log_file_descriptions: Vec<String>,
    log_files: Vec<tempfile::TempPath>,
}

pub struct NamedBamMakerGenerator {
    stoit_name: String,
    pre_processes: Vec<std::process::Command>,
    command_strings: Vec<String>,
    log_file_descriptions: Vec<String>,
    log_files: Vec<tempfile::TempPath>,
    bam_reads_converter: Option<BamReadsToFastq>,
}

#[allow(clippy::too_many_arguments)]
pub fn generate_bam_maker_generator_from_reads(
    mapping_program: MappingProgram,
    index: &dyn MappingIndex,
    read1_path: &str,
    read2_path: Option<&str>,
    read_format: ReadFormat,
    threads: u16,
    cached_bam_file: &str,
    discard_unmapped: bool,
    mapping_options: Option<&str>,
) -> NamedBamMakerGenerator {
    let mapping_log = tempfile::Builder::new()
        .prefix("coverm-mapping-log")
        .tempfile()
        .unwrap_or_else(|_| panic!("Failed to create {:?} log tempfile", mapping_program))
        .into_temp_path();
    let samtools2_log = tempfile::Builder::new()
        .prefix("coverm-samtools2-log")
        .tempfile()
        .expect("Failed to create second samtools log tempfile")
        .into_temp_path();
    // tempfile does not need to be created but easier to create than get around
    // borrow checker.
    let samtools_view_cache_log = tempfile::Builder::new()
        .prefix("coverm-samtools-view-log")
        .tempfile()
        .expect("Failed to create cache samtools view log tempfile")
        .into_temp_path();

    let (mapping_command, bam_reads_converter) = build_mapping_command_for_reads(
        mapping_program,
        read_format,
        threads,
        read1_path,
        index,
        read2_path,
        mapping_options,
    );

    let bwa_sort_prefix = tempfile::Builder::new()
        .prefix("coverm-make-samtools-sort")
        .tempfile()
        .expect("Failed to create tempfile as samtools sort prefix");
    let cmd_string = format!(
        "set -e -o pipefail; \
         {} 2>{} \
         | samtools sort {}-T '{}' -l0 -@ {} 2>{} \
         | samtools view {} -b -@ {} -o '{}' 2>{}",
        // Mapping program
        mapping_command,
        mapping_log
            .to_str()
            .expect("Failed to convert tempfile path to str"),
        // samtools
        samtools_sort_memory_arg(),
        bwa_sort_prefix
            .path()
            .to_str()
            .expect("Failed to convert bwa_sort_prefix tempfile to str"),
        threads - 1,
        samtools2_log
            .to_str()
            .expect("Failed to convert tempfile path to str"),
        // samtools view
        match discard_unmapped {
            true => "-F4",
            false => "",
        },
        threads - 1,
        cached_bam_file,
        samtools_view_cache_log
            .to_str()
            .expect("Failed to convert tempfile path to str")
    );
    debug!("Queuing cmd_string: {cmd_string}");
    let mut cmd = std::process::Command::new("bash");
    cmd.arg("-c")
        .arg(&cmd_string)
        .stderr(std::process::Stdio::piped());

    let log_descriptions = vec![
        format!("{:?}", mapping_program),
        "samtools sort".to_string(),
        "samtools view for cache".to_string(),
    ];
    let log_files = vec![mapping_log, samtools2_log, samtools_view_cache_log];

    NamedBamMakerGenerator {
        stoit_name: name_stoit(index.index_path(), read1_path, true),
        pre_processes: vec![cmd],
        command_strings: vec![format!("bash -c \"{}\"", cmd_string)],
        log_file_descriptions: log_descriptions,
        log_files,
        bam_reads_converter,
    }
}

impl NamedBamReaderGenerator<NamedBamMaker> for NamedBamMakerGenerator {
    fn start(self) -> NamedBamMaker {
        if let Some(converter) = self.bam_reads_converter {
            converter.start();
        }
        debug!("Starting mapping processes");
        let mut processes = vec![];
        for (i, mut preprocess) in self.pre_processes.into_iter().enumerate() {
            debug!("Running mapping command: {}", self.command_strings[i]);
            processes.push(preprocess.spawn().expect("Unable to execute bash"));
        }
        NamedBamMaker {
            stoit_name: self.stoit_name,
            processes,
            command_strings: self.command_strings,
            log_file_descriptions: self.log_file_descriptions,
            log_files: self.log_files,
        }
    }
}

impl NamedBamMaker {
    pub fn name(&self) -> &str {
        &(self.stoit_name)
    }
    pub fn finish(self) {
        complete_processes(
            self.processes,
            self.command_strings,
            self.log_file_descriptions,
            self.log_files,
            None,
        )
    }
}

pub fn build_mapping_command(
    mapping_program: MappingProgram,
    read_format: ReadFormat,
    threads: u16,
    read1_path: &str,
    reference: &dyn MappingIndex,
    read2_path: Option<&str>,
    mapping_options: Option<&str>,
) -> String {
    let read_params1 = match mapping_program {
        // minimap2 auto-detects interleaved input based on read names
        MappingProgram::MINIMAP2_SR
        | MappingProgram::MINIMAP2_ONT
        | MappingProgram::MINIMAP2_HIFI
        | MappingProgram::MINIMAP2_PB
        | MappingProgram::MINIMAP2_LR_HQ
        | MappingProgram::MINIMAP2_NO_PRESET
        // minibwa pairs reads from two input files (coupled) or maps a single
        // file; it has no interleaved-pairing flag, and interleaved input is
        // rejected earlier in mapping_parameters.rs.
        | MappingProgram::MINIBWA => "",
        // rammap's `sr` preset turns on fragment mode, which pulls read pairs
        // from a single input file (this is how it maps interleaved reads). For
        // genuinely single-end reads that would incorrectly consume the file as
        // interleaved pairs, so disable fragment mode. The long-read presets do
        // not use fragment mode, and paired input is rejected earlier.
        MappingProgram::RAMMAP_SR => match read_format {
            ReadFormat::Single | ReadFormat::SingleBam => "--frag no",
            ReadFormat::Coupled | ReadFormat::Interleaved | ReadFormat::InterleavedBam => "",
        },
        MappingProgram::RAMMAP_ONT
        | MappingProgram::RAMMAP_PB
        | MappingProgram::RAMMAP_HIFI
        | MappingProgram::RAMMAP_LR_HQ
        | MappingProgram::RAMMAP_NO_PRESET => "",
        MappingProgram::BWA_MEM | MappingProgram::BWA_MEM2 => match read_format {
            ReadFormat::Interleaved | ReadFormat::InterleavedBam => "-p",
            ReadFormat::Coupled | ReadFormat::Single | ReadFormat::SingleBam => "",
        },
        MappingProgram::STROBEALIGN => match read_format {
            ReadFormat::Interleaved | ReadFormat::InterleavedBam => "--interleaved",
            ReadFormat::Coupled | ReadFormat::Single | ReadFormat::SingleBam => "",
        },
    };

    // Reads supplied as BAM are expected to have been converted to FASTQ by
    // prepare_reads_for_mapping, so read1_path is the FASTQ path.
    let read_params2 = match read_format {
        ReadFormat::Coupled => format!("'{}' '{}'", read1_path, read2_path.unwrap()),
        ReadFormat::Interleaved
        | ReadFormat::Single
        | ReadFormat::InterleavedBam
        | ReadFormat::SingleBam => format!("'{read1_path}'"),
    };

    format!(
        "{} {} -t {} {} {} '{}' {}",
        match mapping_program {
            MappingProgram::BWA_MEM => "bwa mem".to_string(),
            MappingProgram::BWA_MEM2 => "bwa-mem2 mem".to_string(),
            MappingProgram::STROBEALIGN => "strobealign".to_string(),
            MappingProgram::MINIBWA => "minibwa map".to_string(),
            // rammap is a minimap2-compatible aligner; emit SAM with -a and
            // select the preset matching the requested read type.
            MappingProgram::RAMMAP_SR
            | MappingProgram::RAMMAP_ONT
            | MappingProgram::RAMMAP_PB
            | MappingProgram::RAMMAP_HIFI
            | MappingProgram::RAMMAP_LR_HQ
            | MappingProgram::RAMMAP_NO_PRESET => match rammap_preset_name(mapping_program) {
                Some(preset) => format!("rammap -x {preset} -a"),
                None => "rammap -a".to_string(),
            },
            _ => {
                let split_prefix = tempfile::Builder::new()
                    .prefix("coverm-minimap2-split-index")
                    .tempfile()
                    .unwrap_or_else(|_| {
                        panic!(
                            "Failed to create {:?} minimap2 split_prefix file",
                            mapping_program
                        )
                    });
                format!(
                    "minimap2 --split-prefix {} -a {}",
                    split_prefix
                        .path()
                        .to_str()
                        .expect("Failed to convert split prefix tempfile path to str"),
                    match mapping_program {
                        MappingProgram::BWA_MEM
                        | MappingProgram::BWA_MEM2
                        | MappingProgram::STROBEALIGN
                        | MappingProgram::MINIBWA => unreachable!(),
                        MappingProgram::RAMMAP_SR
                        | MappingProgram::RAMMAP_ONT
                        | MappingProgram::RAMMAP_PB
                        | MappingProgram::RAMMAP_HIFI
                        | MappingProgram::RAMMAP_LR_HQ
                        | MappingProgram::RAMMAP_NO_PRESET => unreachable!(),
                        MappingProgram::MINIMAP2_SR => "-x sr",
                        MappingProgram::MINIMAP2_ONT => "-x map-ont",
                        MappingProgram::MINIMAP2_HIFI => "-x map-hifi",
                        MappingProgram::MINIMAP2_PB => "-x map-pb",
                        MappingProgram::MINIMAP2_LR_HQ => "-x lr:hq",
                        MappingProgram::MINIMAP2_NO_PRESET => "",
                    }
                )
            }
        },
        mapping_options.unwrap_or(""),
        threads,
        read_params1,
        reference.command_prefix(),
        reference.index_path(),
        read_params2
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::panic::{catch_unwind, AssertUnwindSafe};

    #[test]
    #[cfg(target_os = "linux")]
    fn queued_mapping_generators_do_not_hold_log_file_descriptors() {
        use mapping_index_maintenance::VanillaIndexStruct;

        let index = VanillaIndexStruct::new("fixture.fasta");
        let generators: Vec<_> = (0..128)
            .map(|_| {
                (
                    generate_named_bam_readers_from_reads(
                        MappingProgram::MINIMAP2_SR,
                        &index,
                        "fixture.fastq",
                        None,
                        ReadFormat::Single,
                        1,
                        Some("fixture.bam"),
                        false,
                        None,
                        false,
                    ),
                    generate_bam_maker_generator_from_reads(
                        MappingProgram::MINIMAP2_SR,
                        &index,
                        "fixture.fastq",
                        None,
                        ReadFormat::Single,
                        1,
                        "fixture.bam",
                        false,
                        None,
                    ),
                )
            })
            .collect();

        let open_paths: std::collections::HashSet<_> = std::fs::read_dir("/proc/self/fd")
            .unwrap()
            .filter_map(|entry| std::fs::read_link(entry.ok()?.path()).ok())
            .collect();
        for (reader, maker) in &generators {
            for path in reader.log_files.iter().chain(&maker.log_files) {
                let path: &std::path::Path = path.as_ref();
                assert!(path.is_file());
                assert!(
                    !open_paths.contains(&std::fs::canonicalize(path).unwrap()),
                    "mapping log is still open: {:?}",
                    path
                );
            }
        }
    }

    // Non-UTF-8 stderr bytes made read_to_string() error, which used to panic and hide the real mapping error.
    #[test]
    fn test_report_log_contents_does_not_panic_on_invalid_utf8() {
        let tf = tempfile::NamedTempFile::new().unwrap();
        // Write via the path (like the subprocess's `2>path` redirect) so tf's own handle stays at offset 0.
        std::fs::write(
            tf.path(),
            [0x53, 0x54, 0x44, 0x45, 0x52, 0x52, 0xff, 0xfe, 0x0a],
        )
        .unwrap();

        let result = catch_unwind(AssertUnwindSafe(|| {
            report_log_contents(&["STROBEALIGN".to_string()], vec![tf], true);
        }));

        assert!(
            result.is_ok(),
            "reading a log file containing invalid UTF-8 must not panic"
        );
    }

    #[test]
    fn test_report_log_contents_does_not_panic_on_valid_utf8() {
        let tf = tempfile::NamedTempFile::new().unwrap();
        std::fs::write(
            tf.path(),
            b"strobealign: mmap failed to open file: reads.fastq.gz: Invalid argument\n",
        )
        .unwrap();

        let result = catch_unwind(AssertUnwindSafe(|| {
            report_log_contents(&["STROBEALIGN".to_string()], vec![tf], true);
        }));

        assert!(result.is_ok());
    }
}
