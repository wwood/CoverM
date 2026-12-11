use std::collections::BTreeMap;
use std::rc::Rc;
use std::str;

use nm;
use FlagFilter;

use rust_htslib::bam;
use rust_htslib::bam::record::Cigar;
use rust_htslib::bam::Read;
use rust_htslib::errors::Result as HtslibResult;

const MAPQ_UNAVAILABLE: u8 = 255;

pub struct ReferenceSortedBamFilter {
    first_set: BTreeMap<Rc<String>, Rc<bam::Record>>,
    current_reference: i32,
    known_next_read: Option<bam::Record>,
    pub reader: bam::Reader,
    filter_single_reads: bool,
    min_aligned_length_single: u32,
    min_percent_identity_single: f32,
    min_aligned_percent_single: f32,
    min_mapq_single: u8, // 255 indicates no filtering
    filter_pairs: bool,
    min_aligned_length_pair: u32,
    min_percent_identity_pair: f32,
    min_aligned_percent_pair: f32,
    pub num_detected_primary_alignments: u64,
    flag_filters: FlagFilter,
    filter_out: bool, // true if we are filtering out reads
}

impl ReferenceSortedBamFilter {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        reader: bam::Reader,
        flag_filters: FlagFilter,
        min_aligned_length_single: u32,
        min_percent_identity_single: f32,
        min_aligned_percent_single: f32,
        min_mapq_single: u8,
        min_aligned_length_pair: u32,
        min_percent_identity_pair: f32,
        min_aligned_percent_pair: f32,
        filter_out: bool,
    ) -> ReferenceSortedBamFilter {
        let filtering_single_initial = min_aligned_length_single > 0
            || min_percent_identity_single > 0.0
            || min_aligned_percent_single > 0.0;
        let filtering_pairs_initial = min_aligned_length_pair > 0
            || min_percent_identity_pair > 0.0
            || min_aligned_percent_pair > 0.0;
        // MAPQ filtering is only applied if the MAPQ is not 255.
        // MAPQ filtering doesn't require both single and pair filtering to be enabled, but at least one of them
        let filtering_single = filtering_single_initial
            || (!filtering_pairs_initial && min_mapq_single != MAPQ_UNAVAILABLE);
        // When MAPQ filtering is enabled, filter pairs if we are filtering out proper pairs
        let filtering_pairs = filtering_pairs_initial
            || ((!filtering_single || !flag_filters.include_improper_pairs)
                && min_mapq_single != MAPQ_UNAVAILABLE);
        debug!("filtering_single: {filtering_single}, filtering_pairs: {filtering_pairs}");

        ReferenceSortedBamFilter {
            first_set: BTreeMap::new(),
            current_reference: -1,
            known_next_read: None,
            reader,
            filter_single_reads: filtering_single,
            min_aligned_length_single,
            min_percent_identity_single,
            min_aligned_percent_single,
            min_mapq_single,
            filter_pairs: filtering_pairs,
            min_aligned_length_pair,
            min_percent_identity_pair,
            min_aligned_percent_pair,
            num_detected_primary_alignments: 0,
            flag_filters,
            filter_out,
        }
    }
}

impl ReferenceSortedBamFilter {
    pub fn read(&mut self, record: &mut bam::record::Record) -> Option<HtslibResult<()>> {
        // if doing only singles, remove filter them and return
        if self.filter_single_reads && !self.filter_pairs {
            loop {
                let res = self.reader.read(record);
                if res.is_none() {
                    return res;
                }
                if !record.is_supplementary() && !record.is_secondary() {
                    self.num_detected_primary_alignments += 1;
                }
                if record.is_unmapped() && !self.filter_out {
                    return res;
                }
                let passes_filter1 = !record.is_unmapped()
                    && (self.flag_filters.include_supplementary || !record.is_supplementary())
                    && (self.flag_filters.include_secondary || !record.is_secondary());
                if passes_filter1 {
                    let passes_filter2 = single_read_passes_filter(
                        record,
                        self.min_aligned_length_single,
                        self.min_percent_identity_single,
                        self.min_aligned_percent_single,
                        self.min_mapq_single,
                    );
                    if passes_filter2 == self.filter_out {
                        return res;
                    }
                }
                // else this read shall not pass, try another
            }
        } else if self.known_next_read.is_none() {
            // else doing pairs, so do as before except maybe filter out single reads too
            while self.reader.read(record) == Some(Ok(())) {
                debug!("record: {record:?}");

                debug!(
                    "passed flags, {} {} {}",
                    record.is_secondary(),
                    record.is_supplementary(),
                    !record.is_proper_pair()
                );

                if !record.is_supplementary() && !record.is_secondary() {
                    self.num_detected_primary_alignments += 1;
                }

                if record.is_unmapped() && !self.filter_out {
                    return Some(Ok(()));
                }

                // TODO: make usage ensure flag_filtering when mapping
                if record.is_secondary() || record.is_supplementary() {
                    continue;
                }
                if !record.is_proper_pair() {
                    if self.filter_out {
                        continue;
                    } else {
                        return Some(Ok(()));
                    }
                }

                // if a new reference ID is encountered, instantiate a new first read set
                if record.tid() != self.current_reference {
                    if !self.first_set.is_empty() {
                        warn!(
                            "After processing reference tid '{}', there were pairs \
                               of reads marked as proper, but appear to be improperly \
                               mapped since only one read was found mapping to this \
                               reference",
                            self.current_reference
                        );
                    }
                    self.current_reference = record.tid();
                    self.first_set = BTreeMap::new();
                }

                let qname = String::from(
                    str::from_utf8(record.qname()).expect("UTF8 error in conversion of read name"),
                );

                match self.first_set.remove(&qname) {
                    None => {
                        debug!("Processing qname1 {qname}");
                        if record.mtid() == self.current_reference {
                            // if tlen is +ve and < threshold
                            // add to first read set
                            self.first_set
                                .insert(Rc::new(qname), Rc::new(record.clone()));
                        // continue the loop without returning as we need to see the second record
                        }
                        // pairs from different contigs are ignored.
                        else {
                            warn!(
                                "Found a mapping record marked as being a proper pair, \
                                 but mtid != tid, indicating it was an improper pair. Record was {record:?} with name {qname}");
                        }
                    }
                    Some(record1) => {
                        debug!("Testing qname2 {qname}");
                        // if filtering single and paired reads then
                        // both must pass QC, as well as the pair
                        // together.
                        let passes_filter = (!self.filter_single_reads
                            || (single_read_passes_filter(
                                &record1,
                                self.min_aligned_length_single,
                                self.min_percent_identity_single,
                                self.min_aligned_percent_single,
                                self.min_mapq_single,
                            ) && single_read_passes_filter(
                                record,
                                self.min_aligned_length_single,
                                self.min_percent_identity_single,
                                self.min_aligned_percent_single,
                                self.min_mapq_single,
                            )))
                            && read_pair_passes_filter(
                                record,
                                &record1,
                                self.min_aligned_length_pair,
                                self.min_percent_identity_pair,
                                self.min_aligned_percent_pair,
                                self.min_mapq_single,
                            );
                        if passes_filter == self.filter_out {
                            debug!("Read pair passed QC");
                            self.known_next_read = Some(record.clone());
                            record.clone_from(
                                &Rc::try_unwrap(record1).expect("Cannot get strong RC pointer"),
                            );
                            debug!("Returning..");
                            return Some(Ok(()));
                        } else {
                            debug!("Read pair did not pass QC");
                        }
                    }
                }
            }

            // No more records, we are finished.
            None
        } else {
            record.clone_from(self.known_next_read.as_ref().unwrap());
            self.known_next_read = None;
            Some(Ok(()))
        }
    }

    pub fn set_threads(&mut self, n_threads: usize) {
        if n_threads > 1 {
            self.reader.set_threads(n_threads - 1).unwrap();
        }
    }
}

fn single_read_passes_filter(
    record: &bam::Record,
    min_aligned_length_single: u32,
    min_percent_identity_single: f32,
    min_aligned_percent_single: f32,
    min_mapq_single: u8,
) -> bool {
    if min_mapq_single != MAPQ_UNAVAILABLE
        && (record.mapq() < min_mapq_single || record.mapq() == MAPQ_UNAVAILABLE)
    {
        return false;
    }

    let edit_distance1 = nm(record);

    let (aligned, alignment_columns) = aligned_lengths(record);

    debug!(
        "num_bases {}, distance {}, perc id {}, percent aligned {}",
        aligned,
        edit_distance1,
        1.0 - edit_distance1 as f32 / alignment_columns as f32,
        aligned as f32 / record.seq().len() as f32
    );

    aligned >= min_aligned_length_single
        && aligned as f32 / record.seq().len() as f32 >= min_aligned_percent_single
        && 1.0 - edit_distance1 as f32 / alignment_columns as f32 >= min_percent_identity_single
}

/// Returns (aligned read bases, alignment columns) for a record.
///
/// Aligned read bases count only bases from the read itself (M, I, =, X), so
/// they never exceed the read length; these are used for the minimum aligned
/// length and aligned percent thresholds. Alignment columns additionally
/// include deleted reference bases (D), which matches how NM counts edits, and
/// are used as the denominator for percent identity.
fn aligned_lengths(record: &bam::Record) -> (u32, u32) {
    let mut aligned: u32 = 0;
    let mut deleted: u32 = 0;
    for cig in record.cigar().iter() {
        match cig {
            Cigar::Match(i) | Cigar::Ins(i) | Cigar::Diff(i) | Cigar::Equal(i) => {
                aligned += i;
            }
            Cigar::Del(i) => {
                deleted += i;
            }
            _ => {}
        }
    }
    (aligned, aligned + deleted)
}

fn read_pair_passes_filter(
    record1: &bam::Record,
    record2: &bam::Record,
    min_aligned_length_pair: u32,
    min_percent_identity_pair: f32,
    min_aligned_percent_pair: f32,
    min_mapq_single: u8,
) -> bool {
    if min_mapq_single != MAPQ_UNAVAILABLE
        && (record1.mapq() < min_mapq_single
            || record2.mapq() < min_mapq_single
            || record1.mapq() == MAPQ_UNAVAILABLE
            || record2.mapq() == MAPQ_UNAVAILABLE)
    {
        return false;
    }

    let edit_distance1 = nm(record1);
    let edit_distance2 = nm(record2);

    let (aligned_length1, alignment_columns1) = aligned_lengths(record1);
    let (aligned_length2, alignment_columns2) = aligned_lengths(record2);

    let aligned = aligned_length1 + aligned_length2;
    let alignment_columns = alignment_columns1 + alignment_columns2;
    debug!(
        "num_bases {} {}, edit distances {} {}, perc id {}, percent aligned {}",
        aligned_length1,
        aligned_length2,
        edit_distance1,
        edit_distance2,
        1.0 - ((edit_distance1 + edit_distance2) as f32 / alignment_columns as f32),
        aligned as f32 / ((record1.seq().len() + record2.seq().len()) as f32)
    );

    aligned >= min_aligned_length_pair
        && aligned as f32 / (record1.seq().len() + record2.seq().len()) as f32
            >= min_aligned_percent_pair
        && 1.0 - ((edit_distance1 + edit_distance2) as f32 / alignment_columns as f32)
            >= min_percent_identity_pair
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_hello_world() {
        let reader =
            bam::Reader::from_path("tests/data/7seqs.reads_for_seq1_and_seq2.bam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: false,
                include_secondary: false,
                include_supplementary: false,
            },
            0,
            0.0,
            0.0,
            0,
            90,
            0.99,
            0.0,
            true,
        );
        let queries = vec![
            "9", "9", "12", "12", "7", "7", "11", "11", "10", "10", "8", "8", "4", "4", "6", "6",
            "1", "1", "2", "2", "3", "3", "5", "5",
        ];
        let mut record = bam::record::Record::new();
        for i in queries {
            println!("query: {i}");
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }
        assert!(sorted.read(&mut record).is_none())
    }

    #[test]
    fn test_hello_world_inverse() {
        let reader =
            bam::Reader::from_path("tests/data/7seqs.reads_for_seq1_and_seq2.bam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: false,
                include_secondary: false,
                include_supplementary: false,
            },
            0,
            0.0,
            0.0,
            0,
            90,
            0.99,
            0.0,
            false,
        );
        let queries: Vec<&str> = vec![];
        let mut record = bam::record::Record::new();
        for i in queries {
            println!("query: {i}");
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }
        assert!(sorted.read(&mut record).is_none())
    }

    #[test]
    fn test_one_bad_read() {
        let reader = bam::Reader::from_path("tests/data/2seqs.bad_read.1.bam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: false,
                include_secondary: false,
                include_supplementary: false,
            },
            0,
            0.0,
            0.0,
            0,
            250,
            0.995,
            0.0,
            true,
        ); // perc too high
        let queries = vec!["2", "2", "3", "3"];
        let mut record = bam::record::Record::new();
        for i in queries {
            println!("query: {i}");
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }

        let reader = bam::Reader::from_path("tests/data/2seqs.bad_read.1.bam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: false,
                include_secondary: false,
                include_supplementary: false,
            },
            0,
            0.0,
            0.0,
            0,
            300,
            0.98,
            0.0,
            true,
        ); // aligned length too high
        let queries = vec!["2", "2", "3", "3"];
        for i in queries {
            println!("query: {i}");
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }

        let reader = bam::Reader::from_path("tests/data/2seqs.bad_read.1.with_extra.bam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: false,
                include_secondary: false,
                include_supplementary: false,
            },
            0,
            0.0,
            0.0,
            0,
            0,
            0.98,
            0.94,
            true,
        ); // aligned percent too high
        let queries = vec!["2", "2", "3", "3"];
        for i in queries {
            println!("query: {i}");
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }

        let reader = bam::Reader::from_path("tests/data/2seqs.bad_read.1.bam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: false,
                include_secondary: false,
                include_supplementary: false,
            },
            0,
            0.0,
            0.0,
            0,
            299,
            0.98,
            0.0,
            true,
        );
        let queries = vec!["1", "1", "2", "2"];
        for i in queries {
            println!("query: {i}");
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }
    }

    #[test]
    fn test_one_bad_read_inverse() {
        let reader = bam::Reader::from_path("tests/data/2seqs.bad_read.1.bam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: false,
                include_secondary: false,
                include_supplementary: false,
            },
            0,
            0.0,
            0.0,
            0,
            250,
            0.995,
            0.0,
            false,
        ); // perc too high
        let queries = vec!["1", "1"];
        let mut record = bam::record::Record::new();
        for i in queries {
            println!("query: {i}");
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }

        let reader = bam::Reader::from_path("tests/data/2seqs.bad_read.1.bam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: false,
                include_secondary: false,
                include_supplementary: false,
            },
            0,
            0.0,
            0.0,
            0,
            300,
            0.98,
            0.0,
            false,
        ); // aligned length too high
        let queries = vec!["1", "1"];
        for i in queries {
            println!("query: {i}");
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }

        let reader = bam::Reader::from_path("tests/data/2seqs.bad_read.1.with_extra.bam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: false,
                include_secondary: false,
                include_supplementary: false,
            },
            0,
            0.0,
            0.0,
            0,
            0,
            0.98,
            0.94,
            false,
        ); // aligned percent too high
        let queries = vec!["1", "1"];
        for i in queries {
            println!("query: {i}");
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }

        let reader = bam::Reader::from_path("tests/data/2seqs.bad_read.1.bam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: false,
                include_secondary: false,
                include_supplementary: false,
            },
            0,
            0.0,
            0.0,
            0,
            299,
            0.98,
            0.0,
            false,
        );
        let queries: Vec<&str> = vec![];
        for i in queries {
            println!("query: {i}");
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }
    }

    #[test]
    fn test_filter_single_reads() {
        let reader = bam::Reader::from_path("tests/data/2seqs.bad_read.1.bam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: true,
                include_secondary: false,
                include_supplementary: false,
            },
            0,
            0.99,
            0.0,
            0,
            0,
            0.0,
            0.0,
            true,
        ); // perc too high
        assert!(sorted.filter_single_reads);
        assert!(!sorted.filter_pairs);
        let queries = vec!["2", "3", "4", "1"];
        let mut record = bam::record::Record::new();
        println!("query: {queries:?}");
        for i in queries {
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }
    }

    #[test]
    fn test_filter_single_reads_inverse() {
        let reader = bam::Reader::from_path("tests/data/2seqs.bad_read.1.bam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: true,
                include_secondary: false,
                include_supplementary: false,
            },
            0,
            0.99,
            0.0,
            0,
            0,
            0.0,
            0.0,
            false,
        ); // perc too high
        assert!(sorted.filter_single_reads);
        assert!(!sorted.filter_pairs);
        let queries = vec!["1"];
        let mut record = bam::record::Record::new();
        println!("query: {queries:?}");
        for i in queries {
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }
    }

    #[test]
    fn test_filter_single_and_paired_reads() {
        let reader = bam::Reader::from_path("tests/data/2seqs.bad_read.1.bam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: false,
                include_secondary: false,
                include_supplementary: false,
            },
            0,
            0.95,
            0.0,
            0,
            300,
            0.0,
            0.0,
            true,
        ); // perc OK, but pair fails on length
        assert!(sorted.filter_single_reads);
        assert!(sorted.filter_pairs);
        let queries = vec!["2", "2", "3", "3", "4", "4"];
        let mut record = bam::record::Record::new();
        println!("query: {queries:?}");
        for i in queries {
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }
    }

    #[test]
    fn test_filter_single_and_paired_reads_inverse() {
        let reader = bam::Reader::from_path("tests/data/2seqs.bad_read.1.bam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: false,
                include_secondary: false,
                include_supplementary: false,
            },
            0,
            0.95,
            0.0,
            0,
            300,
            0.0,
            0.0,
            false,
        ); // perc OK, but pair fails on length
        assert!(sorted.filter_single_reads);
        assert!(sorted.filter_pairs);
        let queries = vec!["1", "1"];
        let mut record = bam::record::Record::new();
        println!("query: {queries:?}");
        for i in queries {
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }
    }

    #[test]
    fn test_first_encountered_read_having_negative_insert_length() {
        // Rare, I think.
        let reader = bam::Reader::from_path("tests/data/eg2.bam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: false,
                include_secondary: false,
                include_supplementary: false,
            },
            // 1 base required from reads mapped in proper pair, all pass.
            0,
            0.0,
            0.0,
            0,
            1,
            0.0,
            0.0,
            true,
        );
        assert!(!sorted.filter_single_reads);
        assert!(sorted.filter_pairs);
        let mut num_passing: u64 = 0;
        let mut record = bam::record::Record::new();
        while sorted.read(&mut record) == Some(Ok(())) {
            num_passing += 1;
        }
        assert_eq!(11192, num_passing);
    }

    #[test]
    fn test_mapq_filtering_single_reads_no_bads() {
        let reader = bam::Reader::from_path("tests/data/mapq_test.sam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: true,
                include_secondary: false,
                include_supplementary: false,
            },
            // 1 base required from reads mapped in proper pair, all pass.
            0,
            0.0,
            0.0,
            1,
            0,
            0.0,
            0.0,
            true,
        );
        assert!(sorted.filter_single_reads);
        assert!(!sorted.filter_pairs);
        let queries = vec!["1", "1", "2", "2"];
        let mut record = bam::record::Record::new();
        for i in queries {
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }
    }

    #[test]
    fn test_mapq_filtering_single_reads_single_bad() {
        let reader = bam::Reader::from_path("tests/data/mapq_test.sam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: true,
                include_secondary: false,
                include_supplementary: false,
            },
            // 1 base required from reads mapped in proper pair, all pass.
            0,
            0.0,
            0.0,
            51,
            0,
            0.0,
            0.0,
            true,
        );
        assert!(sorted.filter_single_reads);
        assert!(!sorted.filter_pairs);
        let queries = vec!["1", "2", "2"];
        let mut record = bam::record::Record::new();
        for i in queries {
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }
    }

    #[test]
    fn test_mapq_filtering_pairs_one_bad() {
        let reader = bam::Reader::from_path("tests/data/mapq_test.sam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: true,
                include_secondary: false,
                include_supplementary: false,
            },
            // 1 base required from reads mapped in proper pair, all pass.
            0,
            0.0,
            0.0,
            51,
            1,
            0.0,
            0.0,
            true,
        );
        assert!(!sorted.filter_single_reads);
        assert!(sorted.filter_pairs);
        let queries = vec!["2", "2"]; // Only the first of the first pair passes, so both removed
        let mut record = bam::record::Record::new();
        for i in queries {
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }
    }

    /// A 10bp read aligned as 5M2D5M with NM:2, i.e. a 2bp deletion
    /// relative to the reference and otherwise identical.
    fn read_with_deletion(qname: &[u8]) -> bam::Record {
        use rust_htslib::bam::record::{Aux, CigarString};
        let mut record = bam::Record::new();
        record.set(
            qname,
            Some(&CigarString(vec![
                Cigar::Match(5),
                Cigar::Del(2),
                Cigar::Match(5),
            ])),
            b"ACGTACGTAC",
            &[30; 10],
        );
        record.set_mapq(60);
        record.push_aux(b"NM", Aux::U8(2)).unwrap();
        record
    }

    #[test]
    fn test_aligned_lengths_exclude_deletions() {
        let record = read_with_deletion(b"r1");
        assert_eq!((10, 12), aligned_lengths(&record));
    }

    #[test]
    fn test_single_read_with_deletion_aligned_percent_not_over_100() {
        let record = read_with_deletion(b"r1");
        // Aligned length is 10 (deletions don't count towards read bases)
        assert!(single_read_passes_filter(&record, 10, 0.0, 0.0, 0));
        assert!(!single_read_passes_filter(&record, 11, 0.0, 0.0, 0));
        // Aligned percent is exactly 100%, not 120%
        assert!(single_read_passes_filter(&record, 0, 0.0, 1.0, 0));
        assert!(!single_read_passes_filter(&record, 0, 0.0, 1.01, 0));
        // Percent identity is 1 - 2/12 = 0.8333 (deletions count as columns)
        assert!(single_read_passes_filter(&record, 0, 0.83, 0.0, 0));
        assert!(!single_read_passes_filter(&record, 0, 0.84, 0.0, 0));
    }

    #[test]
    fn test_read_pair_with_deletion_consistent_with_single() {
        let record1 = read_with_deletion(b"r1");
        let record2 = read_with_deletion(b"r1");
        // Aligned length 20, aligned percent 100%
        assert!(read_pair_passes_filter(&record1, &record2, 20, 0.0, 0.0, 0));
        assert!(!read_pair_passes_filter(
            &record1, &record2, 21, 0.0, 0.0, 0
        ));
        assert!(read_pair_passes_filter(&record1, &record2, 0, 0.0, 1.0, 0));
        assert!(!read_pair_passes_filter(
            &record1, &record2, 0, 0.0, 1.01, 0
        ));
        // Percent identity is 1 - 4/24 = 0.8333, same as for each single read
        assert!(read_pair_passes_filter(&record1, &record2, 0, 0.83, 0.0, 0));
        assert!(!read_pair_passes_filter(
            &record1, &record2, 0, 0.84, 0.0, 0
        ));
    }
}
