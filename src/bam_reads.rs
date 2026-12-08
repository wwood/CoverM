//! Support for supplying reads to be mapped in BAM format (e.g. unaligned BAM
//! files, or BAM files of reads mapped to some other reference), rather than
//! as FASTA/Q.
//!
//! The reads are converted to FASTQ in a background thread and written to a
//! named pipe, which the mapping program reads like any other reads file. The
//! reads are served again each time the pipe is reopened, since some mappers
//! read their input more than once (minimap2 with --split-prefix re-reads the
//! reads to merge the results from each index part). For
//! paired input, each read must be immediately followed by its mate in the BAM
//! file (as after `samtools collate` or `samtools sort -n`). This is checked
//! during conversion, and coverm exits with an error as soon as a violation is
//! found.

use std::fmt;
use std::fs::OpenOptions;
use std::io::{BufWriter, Write};
use std::os::unix::fs::OpenOptionsExt;
use std::path::{Path, PathBuf};
use std::process;

use nix::sys::stat;
use nix::unistd;
use rust_htslib::bam;
use rust_htslib::bam::Read as BamRead;
use tempdir::TempDir;

/// Quality given to each base when the BAM record has no base qualities,
/// matching the default of `samtools fastq`.
const DEFAULT_BASE_QUALITY: u8 = 1;

/// Number of extra threads used to decompress each input BAM file.
const BAM_DECOMPRESSION_THREADS: usize = 2;

#[derive(Debug)]
pub enum BamReadsError {
    /// The reads do not satisfy the requirements of the input type, e.g.
    /// paired reads that are not interleaved.
    InvalidInput(String),
    /// The BAM file could not be opened or parsed.
    Htslib(String),
    /// Writing the FASTQ output failed, e.g. because the mapper exited early.
    Io(std::io::Error),
}

impl fmt::Display for BamReadsError {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        match self {
            BamReadsError::InvalidInput(s) => write!(f, "{}", s),
            BamReadsError::Htslib(s) => write!(f, "{}", s),
            BamReadsError::Io(e) => write!(f, "{}", e),
        }
    }
}

impl From<std::io::Error> for BamReadsError {
    fn from(e: std::io::Error) -> Self {
        BamReadsError::Io(e)
    }
}

/// Write the reads in the BAM file at `bam_path` to `out` as FASTQ.
///
/// Secondary and supplementary records are skipped, so each read is output
/// once. Reads on the reverse strand are reverse complemented to recover the
/// original read sequence.
///
/// If `paired` is true, the output is interleaved (read1 then read2 of each
/// pair), and an error is returned if any read is not immediately followed in
/// the BAM file by its mate.
pub fn write_fastq_from_bam<W: Write>(
    bam_path: &str,
    paired: bool,
    out: &mut W,
) -> Result<(), BamReadsError> {
    let mut reader = bam::Reader::from_path(bam_path).map_err(|e| {
        BamReadsError::Htslib(format!("Unable to open reads BAM file {bam_path}: {e}"))
    })?;
    reader
        .set_threads(BAM_DECOMPRESSION_THREADS)
        .map_err(|e| BamReadsError::Htslib(format!("{e}")))?;

    let mut record = bam::Record::new();
    // For paired input, the first read of the current pair, waiting for its
    // mate.
    let mut pending = bam::Record::new();
    let mut have_pending = false;
    let mut num_reads: u64 = 0;

    while let Some(result) = reader.read(&mut record) {
        result.map_err(|e| {
            BamReadsError::Htslib(format!("Error reading reads BAM file {bam_path}: {e}"))
        })?;
        if record.is_secondary() || record.is_supplementary() {
            continue;
        }
        num_reads += 1;

        if !paired {
            write_fastq_record(&record, out)?;
            continue;
        }

        if !record.is_paired() {
            return Err(not_interleaved_error(
                bam_path,
                format!(
                    "Read '{}' (read number {num_reads}) is not flagged as paired.",
                    String::from_utf8_lossy(record.qname())
                ),
            ));
        }
        if !have_pending {
            std::mem::swap(&mut pending, &mut record);
            have_pending = true;
            continue;
        }

        if pending.qname() != record.qname() {
            return Err(not_interleaved_error(
                bam_path,
                format!(
                    "Read '{}' (read number {}) was not immediately followed by its mate; \
                    the next read was '{}'.",
                    String::from_utf8_lossy(pending.qname()),
                    num_reads - 1,
                    String::from_utf8_lossy(record.qname())
                ),
            ));
        }
        let (first, second) = if pending.is_first_in_template() && record.is_last_in_template() {
            (&pending, &record)
        } else if pending.is_last_in_template() && record.is_first_in_template() {
            (&record, &pending)
        } else {
            return Err(not_interleaved_error(
                bam_path,
                format!(
                    "Adjacent reads named '{}' (read numbers {} and {num_reads}) are not \
                    a read1/read2 pair.",
                    String::from_utf8_lossy(record.qname()),
                    num_reads - 1,
                ),
            ));
        };
        write_fastq_record(first, out)?;
        write_fastq_record(second, out)?;
        have_pending = false;
    }

    // Check this before the output is closed, so the mapper does not see the
    // end of its input before coverm exits.
    if have_pending {
        return Err(not_interleaved_error(
            bam_path,
            format!(
                "The last read '{}' has no mate following it.",
                String::from_utf8_lossy(pending.qname())
            ),
        ));
    }
    out.flush()?;
    Ok(())
}

fn not_interleaved_error(bam_path: &str, detail: String) -> BamReadsError {
    BamReadsError::InvalidInput(format!(
        "Reads given with --paired-input-reads-bam must be interleaved, with each \
        read immediately followed by its mate, but {bam_path} is not: {detail} \
        Reads can be made interleaved e.g. with 'samtools collate' or \
        'samtools sort -n'."
    ))
}

fn write_fastq_record<W: Write>(record: &bam::Record, out: &mut W) -> std::io::Result<()> {
    let mut seq = record.seq().as_bytes();
    let qual = record.qual();
    let mut fastq_qual: Vec<u8> = if qual.first().is_none_or(|q| *q == 255) {
        // Base qualities are absent (shown as '*' in SAM).
        vec![DEFAULT_BASE_QUALITY + 33; seq.len()]
    } else {
        qual.iter().map(|q| q + 33).collect()
    };
    if record.is_reverse() {
        seq.reverse();
        for base in seq.iter_mut() {
            *base = complement(*base);
        }
        fastq_qual.reverse();
    }

    out.write_all(b"@")?;
    out.write_all(record.qname())?;
    out.write_all(b"\n")?;
    out.write_all(&seq)?;
    out.write_all(b"\n+\n")?;
    out.write_all(&fastq_qual)?;
    out.write_all(b"\n")
}

fn complement(base: u8) -> u8 {
    match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        b'U' => b'A',
        b'R' => b'Y',
        b'Y' => b'R',
        b'K' => b'M',
        b'M' => b'K',
        b'B' => b'V',
        b'V' => b'B',
        b'D' => b'H',
        b'H' => b'D',
        // N, S, W and anything else are their own complement.
        other => other,
    }
}

/// Converts a BAM file of reads to FASTQ in a background thread, writing to a
/// named pipe which can be given to a mapping program as its reads file.
///
/// The reads are written in full each time the pipe is opened for reading.
/// Once the mapper has finished, the command returned by
/// [`BamReadsToFastq::finish_command`] must be run: it removes the temporary
/// directory containing the pipe, which tells the thread to stop.
pub struct BamReadsToFastq {
    bam_path: String,
    paired: bool,
    fifo_path: PathBuf,
    tempdir: TempDir,
}

impl BamReadsToFastq {
    pub fn new(bam_path: &str, paired: bool) -> BamReadsToFastq {
        let tempdir =
            TempDir::new("coverm_bam_reads").expect("Unable to create temporary directory");
        let converter = BamReadsToFastq {
            bam_path: bam_path.to_string(),
            paired,
            fifo_path: tempdir.path().join("reads.fq"),
            tempdir,
        };
        converter.replace_fifo();
        converter
    }

    /// Atomically create a new named pipe at the FASTQ path, replacing any
    /// existing one (which remains usable by those who already opened it).
    fn replace_fifo(&self) {
        let tmp_path = self.tempdir.path().join("reads.fq.new");
        unistd::mkfifo(&tmp_path, stat::Mode::S_IRWXU)
            .unwrap_or_else(|e| panic!("Error creating named pipe {:?}: {e}", tmp_path));
        std::fs::rename(&tmp_path, &self.fifo_path)
            .unwrap_or_else(|e| panic!("Error renaming named pipe {:?}: {e}", tmp_path));
    }

    /// Path of the named pipe the FASTQ reads will be written to.
    pub fn fastq_path(&self) -> &Path {
        &self.fifo_path
    }

    fn replace_fifo_with_empty_file(&self) {
        let tmp_path = self.tempdir.path().join("reads.fq.empty");
        if let Err(e) = std::fs::File::create(&tmp_path)
            .and_then(|_| std::fs::rename(&tmp_path, &self.fifo_path))
        {
            warn!("Failed to replace named pipe {:?}: {e}", self.fifo_path);
        }
    }

    /// Shell command to run after the mapper has finished. It removes the
    /// temporary directory containing the named pipe, telling the conversion
    /// thread that the reads are not needed again.
    pub fn finish_command(&self) -> String {
        format!(
            "rm -rf '{}'",
            self.tempdir
                .path()
                .to_str()
                .expect("Failed to convert temporary directory path to str")
        )
    }

    /// Wait until the mapper opens the named pipe for reading, returning the
    /// pipe opened for writing, or None once the mapper has finished (and so
    /// the pipe has been removed). Polls rather than blocking in open() so
    /// that the removal can be noticed.
    fn wait_for_reader(&self) -> Option<std::fs::File> {
        loop {
            // Opening a pipe for writing without blocking fails with ENXIO
            // when it is not open for reading.
            match OpenOptions::new()
                .write(true)
                .custom_flags(nix::libc::O_NONBLOCK)
                .open(&self.fifo_path)
            {
                Ok(nonblocking) => {
                    // Writes should block, so open again normally. This
                    // returns immediately since there is a reader.
                    let file = OpenOptions::new()
                        .write(true)
                        .open(&self.fifo_path)
                        .unwrap_or_else(|e| {
                            error!("Failed to open named pipe {:?}: {e}", self.fifo_path);
                            process::exit(1);
                        });
                    drop(nonblocking);
                    return Some(file);
                }
                Err(e) if e.raw_os_error() == Some(nix::libc::ENXIO) => {
                    std::thread::sleep(std::time::Duration::from_millis(10));
                }
                Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
                    return None;
                }
                Err(e) => {
                    error!("Failed to open named pipe {:?}: {e}", self.fifo_path);
                    process::exit(1);
                }
            }
        }
    }

    /// Start converting in a background thread. Each time the mapping program
    /// opens the named pipe, the reads are written to it in full. If the reads
    /// are invalid (e.g. paired reads are not interleaved), or the BAM file
    /// cannot be read, coverm exits with an error.
    pub fn start(self) {
        std::thread::spawn(move || {
            while let Some(file) = self.wait_for_reader() {
                // Replace the pipe so that a later open by the mapper gets a
                // new pipe. Otherwise, if the mapper had not yet read to the
                // end of this one when the next pass opened it for writing,
                // the reads would be appended to the current pass rather than
                // starting a new one.
                self.replace_fifo();
                let mut writer = BufWriter::with_capacity(1 << 20, file);
                match write_fastq_from_bam(&self.bam_path, self.paired, &mut writer) {
                    Ok(()) => {
                        debug!("Finished converting reads from {} to FASTQ", self.bam_path);
                    }
                    Err(BamReadsError::Io(e)) => {
                        // The mapper stopped reading, presumably because it
                        // failed. That failure is reported when the mapping
                        // process is completed.
                        debug!(
                            "Stopped writing reads from {} to the mapper: {e}",
                            self.bam_path
                        );
                    }
                    Err(e) => {
                        error!("{e}");
                        // The mapper may reopen the reads file after reading
                        // this pass to its end (once coverm has exited), which
                        // would block forever on a pipe with no writer. Give it
                        // an empty file instead so that it finishes.
                        self.replace_fifo_with_empty_file();
                        process::exit(1);
                    }
                }
            }
            // The temporary directory has already been removed by the
            // mapping command.
            debug!("Finished supplying reads from {}", self.bam_path);
        });
    }
}

/// Check that a reads BAM file can be opened, so that a missing or invalid
/// file is reported before any mapping is done. It must be a regular file
/// rather than e.g. a pipe, because some mappers read their input more than
/// once (see [`BamReadsToFastq`]), so it is read once per pass.
pub fn check_reads_bam_readable(path: &str) {
    match std::fs::metadata(path) {
        Ok(metadata) if metadata.is_file() => {
            if let Err(e) = bam::Reader::from_path(path) {
                error!("Unable to open reads BAM file {path}: {e}");
                process::exit(1);
            }
        }
        Ok(_) => {
            error!(
                "Reads BAM file {path} is not a regular file. Reads supplied in BAM \
                format must be in a regular file, not e.g. a pipe or process \
                substitution, since some mappers read their input more than once."
            );
            process::exit(1);
        }
        Err(e) => {
            error!("Unable to open reads BAM file {path}: {e}");
            process::exit(1);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn convert(bam_path: &str, paired: bool) -> Result<String, BamReadsError> {
        let mut out = vec![];
        write_fastq_from_bam(bam_path, paired, &mut out)?;
        Ok(String::from_utf8(out).unwrap())
    }

    #[test]
    fn test_paired_name_sorted() {
        let fq = convert("tests/data/reads_for_seq1_and_seq2.name_sorted.bam", true).unwrap();
        let lines: Vec<&str> = fq.lines().collect();
        assert_eq!(24 * 4, lines.len());
        // Mates are adjacent, and each record is well formed.
        for pair in lines.chunks(8) {
            assert_eq!(pair[0], pair[4]);
            assert_eq!(pair[1].len(), pair[3].len());
        }
    }

    #[test]
    fn test_reverse_strand_read_is_reverse_complemented() {
        // Read 7/2 maps to the reverse strand (flag 147); its original
        // sequence (as given to bwa) starts with CTTGCCTGAAGGACAACTAGC.
        let fq = convert("tests/data/reads_for_seq1_and_seq2.name_sorted.bam", true).unwrap();
        let lines: Vec<&str> = fq.lines().collect();
        let i = lines
            .chunks(8)
            .position(|pair| pair[0] == "@7")
            .expect("read 7 not found");
        assert!(lines[i * 8 + 5].starts_with("CTTGCCTGAAGGACAACTAGC"));
        // No base qualities in the BAM, so the samtools default is used.
        assert!(lines[i * 8 + 7].chars().all(|c| c == '"'));
    }

    #[test]
    fn test_paired_coordinate_sorted_is_rejected() {
        match convert("tests/data/7seqs.reads_for_seq1_and_seq2.bam", true) {
            Err(BamReadsError::InvalidInput(msg)) => {
                assert!(
                    msg.contains("not immediately followed by its mate"),
                    "{}",
                    msg
                )
            }
            other => panic!("Expected an InvalidInput error, got {:?}", other),
        }
    }

    #[test]
    fn test_single_coordinate_sorted_is_accepted() {
        let fq = convert("tests/data/7seqs.reads_for_seq1_and_seq2.bam", false).unwrap();
        assert_eq!(24 * 4, fq.lines().count());
    }
}
