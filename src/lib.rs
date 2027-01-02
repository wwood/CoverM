pub mod bam_generator;
pub mod bam_reads;
pub mod cli;
pub mod contig;
pub mod coverage_printer;
pub mod coverage_takers;
pub mod external_command_checker;
pub mod filter;
pub mod genes;
pub mod genome;
pub mod genome_exclusion;
pub mod genome_parsing;
pub mod genomes_and_contigs;
pub mod mapping_index_maintenance;
pub mod mapping_parameters;
pub mod mosdepth_genome_coverage_estimators;
pub mod shard_bam_reader;
pub mod strobealign_aemb;

use rust_htslib::bam::record::Record;
use std::sync::Arc;

extern crate bio;
#[macro_use]
extern crate log;

extern crate env_logger;
extern crate nix;
extern crate rand;
extern crate rust_htslib;
extern crate tempdir;
extern crate tempfile;
#[macro_use]
extern crate serde;
extern crate clap;
extern crate clap_complete;
#[macro_use]
extern crate lazy_static;
extern crate bird_tool_utils;
extern crate bird_tool_utils_man;
extern crate csv;
extern crate galah;
extern crate needletail;
extern crate roff;
extern crate version_compare;

pub const CONCATENATED_FASTA_FILE_SEPARATOR: &str = "~";

pub const AUTHOR: &str =
    "Ben J. Woodcroft, Centre for Microbiome Research, School of Biomedical Sciences, Faculty of Health, Queensland University of Technology";
pub const AUTHOR_AND_EMAIL: &str =
    "Ben J. Woodcroft, Centre for Microbiome Research, School of Biomedical Sciences, Faculty of Health, Queensland University of Technology <benjwoodcroft near gmail.com>";

#[derive(PartialEq, Debug, Clone)]
pub struct ReadsMapped {
    num_mapped_reads: u64,
    num_reads: u64,
}

#[derive(Clone, Debug)]
pub struct FlagFilter {
    pub include_improper_pairs: bool,
    pub include_supplementary: bool,
    pub include_secondary: bool,
}

impl FlagFilter {
    pub fn passes(&self, record: &Record) -> bool {
        if !self.include_secondary && record.is_secondary() {
            return false;
        }
        if !self.include_supplementary && record.is_supplementary() {
            return false;
        }
        if !self.include_improper_pairs && !record.is_proper_pair() {
            return false;
        }
        true
    }
}

pub struct OutputWriter {
    // Buffered: output is written in many small pieces (one per field), and an
    // unbuffered File turns each into a write syscall. Flushed, with errors
    // checked, by CoveragePrinter::finalise_printing.
    pub output_file: Option<Arc<std::sync::Mutex<std::io::BufWriter<std::fs::File>>>>,
}

impl OutputWriter {
    pub fn generate(file_path_opt: Option<&str>) -> OutputWriter {
        debug!("Generating output writer from path {file_path_opt:?}");
        match file_path_opt {
            Some(file_path) => {
                if file_path == "-" {
                    info!("Outputing to STDOUT");
                    OutputWriter { output_file: None }
                } else {
                    let path = std::path::Path::new(&file_path);
                    info!("Writing output to file: {file_path}");
                    OutputWriter {
                        output_file: Some(Arc::new(std::sync::Mutex::new(
                            std::io::BufWriter::new(std::fs::File::create(path).unwrap_or_else(
                                |_| panic!("Failed to create output file: {}", file_path),
                            )),
                        ))),
                    }
                }
            }
            None => {
                debug!("Outputing to STDOUT");
                OutputWriter { output_file: None }
            }
        }
    }
}

impl std::io::Write for OutputWriter {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        match &mut self.output_file {
            None => std::io::stdout().write(buf),
            Some(f) => f.lock().expect("failed to unlock output file").write(buf),
        }
    }
    fn flush(&mut self) -> std::io::Result<()> {
        match &mut self.output_file {
            None => std::io::stdout().flush(),
            Some(f) => f.lock().expect("failed to unlock output file").flush(),
        }
    }
}

impl Clone for OutputWriter {
    fn clone(&self) -> OutputWriter {
        OutputWriter {
            output_file: self.output_file.as_ref().cloned(),
        }
    }
}

// Verbose to do this many times throughout the code so making a function to
// abstract.
fn nm(record: &rust_htslib::bam::Record) -> u64 {
    match record.aux("NM".as_bytes()) {
        Ok(value) => match value {
            rust_htslib::bam::record::Aux::U8(v) => v as u64,
            rust_htslib::bam::record::Aux::U16(v) => v as u64,
            rust_htslib::bam::record::Aux::U32(v) => v as u64,
            // The SAM spec allows any integer type for NM, and some aligners write a signed one.
            rust_htslib::bam::record::Aux::I8(v) if v >= 0 => v as u64,
            rust_htslib::bam::record::Aux::I16(v) if v >= 0 => v as u64,
            rust_htslib::bam::record::Aux::I32(v) if v >= 0 => v as u64,
            _ => panic!(
                "Unexpected data type of NM aux tag, found {:?} from record {:?}",
                value, record
            ),
        },
        Err(e) => {
            panic!(
                "Mapping record encountered that does not have an 'NM' \
                        auxiliary tag in the SAM/BAM format. This is required \
                        to work out some coverage statistics. Error was {}",
                e
            )
        }
    }
}

fn aux_as(record: &rust_htslib::bam::Record) -> i64 {
    match record.aux("AS".as_bytes()) {
        Ok(value) => {
            if let rust_htslib::bam::record::Aux::U8(v) = value {
                v as i64
            } else if let rust_htslib::bam::record::Aux::U16(v) = value {
                v as i64
            } else {
                panic!("Unexpected data type of AS aux tag, found {:?}", value)
            }
        }
        Err(e) => {
            panic!(
                "Mapping record encountered that does not have an 'AS' \
                        auxiliary tag in the SAM/BAM format. This is required \
                        for ranking pairs of alignments. Error was {}",
                e
            )
        }
    }
}

#[cfg(test)]
mod nm_tests {
    use super::*;
    use rust_htslib::bam::record::{Aux, Record};

    fn record_with_nm(value: Aux) -> Record {
        let mut record = Record::new();
        record.push_aux(b"NM", value).unwrap();
        record
    }

    #[test]
    fn test_nm_accepts_signed_integer_types() {
        assert_eq!(nm(&record_with_nm(Aux::I8(2))), 2);
        assert_eq!(nm(&record_with_nm(Aux::I16(300))), 300);
        assert_eq!(nm(&record_with_nm(Aux::I32(70000))), 70000);
    }

    #[test]
    fn test_nm_accepts_unsigned_integer_types() {
        assert_eq!(nm(&record_with_nm(Aux::U8(2))), 2);
        assert_eq!(nm(&record_with_nm(Aux::U16(300))), 300);
        assert_eq!(nm(&record_with_nm(Aux::U32(70000))), 70000);
    }
}
