extern crate assert_cli;
extern crate rust_htslib;
extern crate tempfile;

#[cfg(test)]
mod tests {
    use assert_cli::Assert;
    extern crate tempfile;
    use rust_htslib::bam::header::{Header, HeaderRecord};
    use rust_htslib::bam::Read as BamRead;
    use rust_htslib::bam::{self, Record};
    use std;
    use std::io::Read;
    use std::io::Write;
    use std::str;

    // Path to a private copy of the coverm binary, for tests that run it
    // directly rather than via assert_cli.
    //
    // CARGO_BIN_EXE_coverm points at target/debug/coverm, which every
    // `cargo run` (as invoked by assert_cli's Assert::main_binary in
    // concurrently running tests) deletes and re-hardlinks even when nothing
    // was rebuilt. Spawning that path directly can therefore intermittently
    // fail with NotFound. Copying it once to a location cargo never touches
    // avoids the race; the copy itself is retried in case it hits the window.
    fn coverm_bin() -> &'static std::path::Path {
        static BIN: std::sync::OnceLock<std::path::PathBuf> = std::sync::OnceLock::new();
        BIN.get_or_init(|| {
            // Copy to a per-process temporary name then atomically rename over
            // a fixed path, so repeated test runs don't accumulate copies and
            // concurrent test processes never see a partially written file.
            let dir = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join("coverm-test-bin");
            std::fs::create_dir_all(&dir).unwrap();
            let dst = dir.join("coverm");
            let tmp = dir.join(format!("coverm.{}", std::process::id()));
            let mut attempts = 0;
            loop {
                match std::fs::copy(env!("CARGO_BIN_EXE_coverm"), &tmp) {
                    Ok(_) => break,
                    Err(e) if e.kind() == std::io::ErrorKind::NotFound && attempts < 50 => {
                        attempts += 1;
                        std::thread::sleep(std::time::Duration::from_millis(20));
                    }
                    Err(e) => panic!("Failed to copy coverm binary for testing: {}", e),
                }
            }
            std::fs::rename(&tmp, &dst).unwrap();
            dst
        })
    }

    fn assert_equal_table(expected: &str, observed: &str) -> bool {
        // assert the first lines are the same
        let mut expected_lines = expected.lines();
        let mut observed_lines = observed.lines();
        assert_eq!(expected_lines.next(), observed_lines.next());

        // assert the rest of the lines are equal after sorting
        let mut expected_contents: Vec<_> = expected_lines.collect();
        let mut observed_contents: Vec<_> = observed_lines.collect();
        expected_contents.sort();
        observed_contents.sort();
        assert_eq!(expected_contents.join("\n"), observed_contents.join("\n"));

        true
    }

    fn assert_equal_table_approx(expected: &str, observed: &str) -> bool {
        let tolerance = 0.001;
        // assert the first lines are the same
        let mut expected_lines = expected.lines();
        let mut observed_lines = observed.lines();
        assert_eq!(expected_lines.next(), observed_lines.next());

        // collect and sort the remaining lines
        let mut expected_contents: Vec<_> = expected_lines.collect();
        let mut observed_contents: Vec<_> = observed_lines.collect();
        expected_contents.sort();
        observed_contents.sort();

        assert_eq!(
            expected_contents.len(),
            observed_contents.len(),
            "Different number of data rows",
        );

        // compare each line with tolerance for numeric values
        for (expected_line, observed_line) in expected_contents.iter().zip(observed_contents.iter())
        {
            let expected_parts: Vec<&str> = expected_line.split('\t').collect();
            let observed_parts: Vec<&str> = observed_line.split('\t').collect();

            assert_eq!(
                expected_parts.len(),
                observed_parts.len(),
                "Different number of columns in line: expected '{expected_line}', observed '{observed_line}'",
            );

            for (i, (expected_part, observed_part)) in
                expected_parts.iter().zip(observed_parts.iter()).enumerate()
            {
                if i == 0 {
                    // First column is genome name, should be exact match
                    assert_eq!(
                        expected_part, observed_part,
                        "Genome names don't match: expected '{expected_part}', observed '{observed_part}'"
                    );
                } else {
                    // Other columns are numeric, use tolerance
                    match (expected_part.parse::<f64>(), observed_part.parse::<f64>()) {
                        (Ok(expected_val), Ok(observed_val)) => {
                            let diff = (expected_val - observed_val).abs();
                            assert!(diff <= tolerance,
                                   "Values differ by more than tolerance: expected {}, observed {}, diff {} > {}", 
                                   expected_val, observed_val, diff, tolerance);
                        }
                        _ => {
                            // If not numeric, compare as strings
                            assert_eq!(
                                expected_part, observed_part,
                                "Non-numeric values don't match: expected '{expected_part}', observed '{observed_part}'"
                            );
                        }
                    }
                }
            }
        }

        true
    }

    #[test]
    fn test_filter_all_reads() {
        let tf: tempfile::NamedTempFile = tempfile::NamedTempFile::new().unwrap();
        let t = tf.path().to_str().unwrap();
        Assert::main_binary()
            .with_args(&["filter", "-b", "tests/data/2seqs.bad_read.1.bam", "-o", t])
            .succeeds()
            .unwrap();
        Assert::command(&["samtools", "view", t])
            .stdout()
            .contains("1\t99\tseq1")
            .unwrap();
    }

    #[test]
    fn test_filter_filter_out() {
        let tf: tempfile::NamedTempFile = tempfile::NamedTempFile::new().unwrap();
        let t = tf.path().to_str().unwrap();
        Assert::main_binary()
            .with_args(&[
                "filter",
                "--min-read-percent-identity-pair",
                "0.995",
                "-b",
                "tests/data/2seqs.bad_read.1.bam",
                "-o",
                t,
                "--proper-pairs-only",
            ])
            .succeeds()
            .unwrap();
        Assert::command(&["samtools", "view", t])
            .stdout()
            .doesnt_contain("1\t99\tseq1")
            .unwrap();
    }

    #[test]
    fn test_contig_per_gene_coverage_from_gff() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--bam-files",
                "tests/data/2seqs.reads_for_seq1.bam",
                "--gff",
                "tests/data/2seqs.gff",
                "--methods",
                "mean",
                "--contig-end-exclusion",
                "0",
                "--output-format",
                "sparse",
            ])
            .succeeds()
            .stdout()
            .contains("Sample\tGene\tContig\tMean")
            .stdout()
            .contains("2seqs.reads_for_seq1\tgene1\tseq1\t1.2")
            .stdout()
            .contains("2seqs.reads_for_seq1\tgene3\tseq2\t0")
            .unwrap();
    }

    #[test]
    fn test_contig_per_gene_count_from_gff() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--bam-files",
                "tests/data/2seqs.reads_for_seq1.bam",
                "--gff",
                "tests/data/2seqs.gff",
                "--methods",
                "count",
                "--output-format",
                "sparse",
                "--no-zeros",
            ])
            .succeeds()
            .stdout()
            .contains("2seqs.reads_for_seq1\tgene1\tseq1\t12")
            .unwrap();
    }

    #[test]
    fn test_genome_per_gene_coverage_from_gff() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--bam-files",
                "tests/data/2seqs.reads_for_seq1.bam",
                "--gff",
                "tests/data/2seqs.gff",
                "--genome-definition",
                "tests/data/2seqs.genome-definition",
                "--methods",
                "mean",
                "--contig-end-exclusion",
                "0",
                "--min-covered-fraction",
                "0",
                "--output-format",
                "sparse",
            ])
            .succeeds()
            .stdout()
            .contains("Sample\tGene\tContig\tGenome\tMean")
            .stdout()
            .contains("2seqs.reads_for_seq1\tgene1\tseq1\tgenomeA\t1.2")
            .stdout()
            .contains("2seqs.reads_for_seq1\tgene3\tseq2\tgenomeB\t0")
            .unwrap();
    }

    #[test]
    fn test_genome_per_gene_coverage_generated_reference() {
        // When mapping to --genome-fasta-files, CoverM concatenates the
        // references and renames contigs to genome~contig. The GFF must use the
        // generated names, and the genome must be derived from the separator
        // rather than the original-contig GenomesAndContigs map.
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--genome-fasta-directory",
                "tests/data/2seqs_split_genomes",
                "-x",
                "fna",
                "-1",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "-2",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "-p",
                "minimap2-sr",
                "--gff",
                "tests/data/2seqs_prefixed.gff",
                "--methods",
                "mean",
                "--contig-end-exclusion",
                "0",
                "--min-covered-fraction",
                "0",
                "--output-format",
                "sparse",
            ])
            .succeeds()
            .stdout()
            .contains("\tgeneA\tgenomeA~seq1\tgenomeA\t1.2")
            .stdout()
            .contains("\tgeneB\tgenomeB~seq2\tgenomeB\t1.2")
            .unwrap();
    }

    #[test]
    fn test_contig_tempdir_index_creation() {
        let tf: tempfile::NamedTempFile = tempfile::NamedTempFile::new().unwrap();
        let t_full = tf.path().to_str().unwrap();
        std::fs::copy("tests/data/7seqs.fna", t_full).unwrap();
        let t = tf.path().file_name().unwrap().to_str().unwrap();
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--output-format",
                "sparse",
                "--min-read-percent-identity-pair",
                "0.95",
                "--contig-end-exclusion",
                "0",
                "-r",
                t_full,
                "-1",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "-2",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--proper-pairs-only",
                "-p",
                "minimap2-sr",
            ])
            .succeeds()
            .stdout()
            .contains(
                format!(
                    "{t}/reads_for_seq1_and_seq2.1.fq.gz\tgenome1~random_sequence_length_11000\t0
{t}/reads_for_seq1_and_seq2.1.fq.gz\tgenome1~random_sequence_length_11010\t0
{t}/reads_for_seq1_and_seq2.1.fq.gz\tgenome2~seq1\t1.2
{t}/reads_for_seq1_and_seq2.1.fq.gz\tgenome3~random_sequence_length_11001\t0
{t}/reads_for_seq1_and_seq2.1.fq.gz\tgenome4~random_sequence_length_11002\t0
{t}/reads_for_seq1_and_seq2.1.fq.gz\tgenome5~seq2\t1.2
{t}/reads_for_seq1_and_seq2.1.fq.gz\tgenome6~random_sequence_length_11003\t0"
                )
                .as_str(),
            )
            .unwrap();
    }

    #[test]
    #[ignore] // known failure, cannot currently take multiple references
    fn test_contig_multiple_references() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--output-format",
                "sparse",
                "--min-read-percent-identity-pair",
                "0.95",
                "--contig-end-exclusion",
                "0",
                "-r",
                "tests/data/7seqs.fna",
                "tests/data/2seqs.fasta",
                "-1",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "-2",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
            ])
            .succeeds()
            .stdout()
            .contains(
                "7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz\tgenome1~random_sequence_length_11000\t0
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz\tgenome1~random_sequence_length_11010\t0
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz\tgenome2~seq1\t1.2
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz\tgenome3~random_sequence_length_11001\t0
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz\tgenome4~random_sequence_length_11002\t0
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz\tgenome5~seq2\t1.2
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz\tgenome6~random_sequence_length_11003\t0
2seqs.fasta/reads_for_seq1_and_seq2.1.fq.gz\tseq1\t1.2
2seqs.fasta/reads_for_seq1_and_seq2.1.fq.gz\tseq2\t1.2",
            )
            .unwrap();
    }

    #[test]
    #[ignore] // cannot currently take multiple references
    fn test_coupled_reads_input() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--min-read-percent-identity",
                "0.95",
                "--contig-end-exclusion",
                "0",
                "-r",
                "tests/data/7seqs.fna",
                "tests/data/2seqs.fasta",
                "-1",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "-2",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "-c",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
            ])
            .succeeds()
            .stdout()
            .contains(
                "7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz\tgenome1~random_sequence_length_11000\t0
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz\tgenome1~random_sequence_length_11010\t0
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz\tgenome2~seq1\t1.2
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz\tgenome3~random_sequence_length_11001\t0
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz\tgenome4~random_sequence_length_11002\t0
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz\tgenome5~seq2\t1.2
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz\tgenome6~random_sequence_length_11003\t0
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz\tgenome1~random_sequence_length_11000\t0
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz\tgenome1~random_sequence_length_11010\t0
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz\tgenome2~seq1\t1.2
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz\tgenome3~random_sequence_length_11001\t0
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz\tgenome4~random_sequence_length_11002\t0
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz\tgenome5~seq2\t1.2
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz\tgenome6~random_sequence_length_11003\t0
2seqs.fasta/reads_for_seq1_and_seq2.1.fq.gz\tseq1\t1.2
2seqs.fasta/reads_for_seq1_and_seq2.1.fq.gz\tseq2\t1.2
2seqs.fasta/reads_for_seq1_and_seq2.1.fq.gz\tseq1\t1.2
2seqs.fasta/reads_for_seq1_and_seq2.1.fq.gz\tseq2\t1.2",
            )
            .unwrap();
    }

    #[test]
    fn test_unfiltered_interleaved_input() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--mapper",
                "minimap2-sr",
                "--contig-end-exclusion",
                "0",
                "-r",
                "tests/data/2seqs.fasta",
                "--output-format",
                "sparse",
                "--interleaved",
                "tests/data/bad_reads.interleaved.fq",
            ])
            .succeeds()
            .stdout()
            .contains(
                "2seqs.fasta/bad_reads.interleaved.fq\tseq1\t0.899\n\
                 2seqs.fasta/bad_reads.interleaved.fq\tseq2\t0",
            )
            .unwrap();
    }

    #[test]
    fn test_filtered_interleaved_input() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "-r",
                "tests/data/2seqs.fasta",
                "--interleaved",
                "tests/data/bad_reads.all.interleaved.fa",
                "--min-read-aligned-length-pair",
                "300",
                "--contig-end-exclusion",
                "0",
                "--proper-pairs-only",
                "--output-format",
                "sparse",
                "-p",
                "minimap2-sr",
            ])
            .succeeds()
            .stdout()
            .contains(
                "2seqs.fasta/bad_reads.all.interleaved.fa\tseq1\t1.2
2seqs.fasta/bad_reads.all.interleaved.fa\tseq2\t1.5",
            )
            .unwrap();
    }

    #[test]
    fn test_single_reads_input() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--mapper",
                "minimap2-sr",
                "--output-format",
                "sparse",
                "-r",
                "tests/data/2seqs.fasta",
                "--single",
                "tests/data/bad_reads.interleaved.fq",
                "--contig-end-exclusion",
                "0",
            ])
            .succeeds()
            .stdout()
            .contains(
                "2seqs.fasta/bad_reads.interleaved.fq\tseq1\t0.899\n\
                 2seqs.fasta/bad_reads.interleaved.fq\tseq2\t0",
            )
            .unwrap();
    }

    #[test]
    fn test_genome_coupled_read_input_argparsing() {
        // Had trouble (because of a bug in clap? with this previously)
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--output-format",
                "sparse",
                "--coupled",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--reference",
                "tests/data/7seqs.fna",
                "-s",
                "~",
                "-p",
                "minimap2-sr",
            ])
            .succeeds()
            .unwrap();
    }

    #[test]
    fn test_contig_coupled_read_input_argparsing() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--coupled",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--reference",
                "tests/data/7seqs.fna",
                "-p",
                "minimap2-sr",
            ])
            .succeeds()
            .unwrap();
    }

    #[test]
    fn test_sort_memory() {
        let run = |extra: &[&str]| {
            let mut args = vec![
                "contig",
                "--coupled",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--reference",
                "tests/data/7seqs.fna",
                "-p",
                "minimap2-sr",
            ];
            args.extend(extra);
            let output = std::process::Command::new(coverm_bin())
                .args(&args)
                .output()
                .unwrap();
            assert!(
                output.status.success(),
                "coverm failed: {}",
                String::from_utf8_lossy(&output.stderr)
            );
            (
                String::from_utf8(output.stdout).unwrap(),
                String::from_utf8(output.stderr).unwrap(),
            )
        };
        let (default_stdout, _) = run(&[]);
        let (stdout, stderr) = run(&["--sort-memory", "100M", "-v"]);
        assert_eq!(default_stdout, stdout);
        assert!(
            stderr.contains("samtools sort -m 100M "),
            "samtools sort was not given -m 100M: {}",
            stderr
        );
    }

    #[test]
    fn test_sort_memory_too_small_rejected() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--coupled",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--reference",
                "tests/data/7seqs.fna",
                "--sort-memory",
                "10K",
            ])
            .fails()
            .stderr()
            .contains("use at least 1M")
            .unwrap();
    }

    fn write_read_list(dir: &tempfile::TempDir, name: &str, contents: &str) -> String {
        let path = dir.path().join(name);
        std::fs::write(&path, contents).unwrap();
        path.to_str().unwrap().to_string()
    }

    #[test]
    fn test_single_list_input() {
        let td = tempfile::TempDir::new().unwrap();
        // Blank lines are ignored
        let list = write_read_list(&td, "single.txt", "tests/data/bad_reads.interleaved.fq\n\n");
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--mapper",
                "minimap2-sr",
                "--output-format",
                "sparse",
                "-r",
                "tests/data/2seqs.fasta",
                "--single-list",
                &list,
                "--contig-end-exclusion",
                "0",
            ])
            .succeeds()
            .stdout()
            .is("Sample\tContig\tMean\n\
                 2seqs.fasta/bad_reads.interleaved.fq\tseq1\t0.899\n\
                 2seqs.fasta/bad_reads.interleaved.fq\tseq2\t0")
            .unwrap();
    }

    #[test]
    fn test_single_and_single_list_input_combined() {
        let td = tempfile::TempDir::new().unwrap();
        let list = write_read_list(
            &td,
            "single.txt",
            "tests/data/bad_reads.all.interleaved.fa\n",
        );
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--mapper",
                "minimap2-sr",
                "--output-format",
                "sparse",
                "-r",
                "tests/data/2seqs.fasta",
                "--single",
                "tests/data/bad_reads.interleaved.fq",
                "--single-list",
                &list,
                "--contig-end-exclusion",
                "0",
            ])
            .succeeds()
            .stdout()
            .contains("2seqs.fasta/bad_reads.interleaved.fq\tseq1\t0.899\n")
            .stdout()
            .contains("2seqs.fasta/bad_reads.all.interleaved.fa\tseq1\t")
            .unwrap();
    }

    #[test]
    fn test_interleaved_list_input() {
        let td = tempfile::TempDir::new().unwrap();
        let list = write_read_list(
            &td,
            "interleaved.txt",
            "tests/data/bad_reads.interleaved.fq\n",
        );
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--mapper",
                "minimap2-sr",
                "--contig-end-exclusion",
                "0",
                "-r",
                "tests/data/2seqs.fasta",
                "--output-format",
                "sparse",
                "--interleaved-list",
                &list,
            ])
            .succeeds()
            .stdout()
            .contains(
                "2seqs.fasta/bad_reads.interleaved.fq\tseq1\t0.899\n\
                 2seqs.fasta/bad_reads.interleaved.fq\tseq2\t0",
            )
            .unwrap();
    }

    #[test]
    fn test_read1_read2_list_input() {
        let td = tempfile::TempDir::new().unwrap();
        let list1 = write_read_list(
            &td,
            "read1.txt",
            "tests/data/reads_for_seq1_and_seq2.1.fq.gz\n",
        );
        let list2 = write_read_list(
            &td,
            "read2.txt",
            "tests/data/reads_for_seq1_and_seq2.2.fq.gz\n",
        );
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--read1-list",
                &list1,
                "--read2-list",
                &list2,
                "--output-format",
                "sparse",
                "--reference",
                "tests/data/7seqs.fna",
                "-p",
                "minimap2-sr",
            ])
            .succeeds()
            .stdout()
            .contains("7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz\tgenome2~seq1\t1.4117647\n")
            .unwrap();
    }

    #[test]
    fn test_genome_read1_read2_list_input() {
        let td = tempfile::TempDir::new().unwrap();
        let list1 = write_read_list(
            &td,
            "read1.txt",
            "tests/data/reads_for_seq1_and_seq2.1.fq.gz\n",
        );
        let list2 = write_read_list(
            &td,
            "read2.txt",
            "tests/data/reads_for_seq1_and_seq2.2.fq.gz\n",
        );
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--output-format",
                "sparse",
                "--read1-list",
                &list1,
                "--read2-list",
                &list2,
                "--reference",
                "tests/data/7seqs.fna",
                "-s",
                "~",
                "-p",
                "minimap2-sr",
            ])
            .succeeds()
            .stdout()
            .contains("7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz\tgenome2\t")
            .unwrap();
    }

    #[test]
    fn test_read1_list_without_read2_list_fails() {
        let td = tempfile::TempDir::new().unwrap();
        let list1 = write_read_list(
            &td,
            "read1.txt",
            "tests/data/reads_for_seq1_and_seq2.1.fq.gz\n",
        );
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--read1-list",
                &list1,
                "--reference",
                "tests/data/7seqs.fna",
                "-p",
                "minimap2-sr",
            ])
            .fails()
            .unwrap();
    }

    #[test]
    fn test_read1_read2_list_unequal_lengths_fails() {
        let td = tempfile::TempDir::new().unwrap();
        let list1 = write_read_list(
            &td,
            "read1.txt",
            "tests/data/reads_for_seq1_and_seq2.1.fq.gz\n\
             tests/data/reads_for_seq1_and_seq2.1.fq.gz\n",
        );
        let list2 = write_read_list(
            &td,
            "read2.txt",
            "tests/data/reads_for_seq1_and_seq2.2.fq.gz\n",
        );
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--read1-list",
                &list1,
                "--read2-list",
                &list2,
                "--reference",
                "tests/data/7seqs.fna",
                "-p",
                "minimap2-sr",
            ])
            .fails()
            .stderr()
            .contains("there must be equal")
            .unwrap();
    }

    #[test]
    fn test_coupled_list_input() {
        let td = tempfile::TempDir::new().unwrap();
        let list = write_read_list(
            &td,
            "coupled.txt",
            "tests/data/reads_for_seq1_and_seq2.1.fq.gz\ttests/data/reads_for_seq1_and_seq2.2.fq.gz\n",
        );
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--coupled-list",
                &list,
                "--output-format",
                "sparse",
                "--reference",
                "tests/data/7seqs.fna",
                "-p",
                "minimap2-sr",
            ])
            .succeeds()
            .stdout()
            .contains("7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz\tgenome2~seq1\t1.4117647\n")
            .unwrap();
    }

    #[test]
    fn test_coupled_list_malformed_line_fails() {
        let td = tempfile::TempDir::new().unwrap();
        let list = write_read_list(
            &td,
            "coupled.txt",
            "tests/data/reads_for_seq1_and_seq2.1.fq.gz\n",
        );
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--coupled-list",
                &list,
                "--reference",
                "tests/data/7seqs.fna",
                "-p",
                "minimap2-sr",
            ])
            .fails()
            .stderr()
            .contains("Line 1 of --coupled-list file")
            .unwrap();
    }

    #[test]
    fn test_missing_read_list_file_fails() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--single-list",
                "tests/data/does_not_exist.txt",
                "--reference",
                "tests/data/7seqs.fna",
                "-p",
                "minimap2-sr",
            ])
            .fails()
            .stderr()
            .contains("Failed to open --single-list file")
            .unwrap();
    }

    #[test]
    fn test_read_list_conflicts_with_bam_files() {
        let td = tempfile::TempDir::new().unwrap();
        let list = write_read_list(&td, "single.txt", "tests/data/bad_reads.interleaved.fq\n");
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--bam-files",
                "tests/data/2seqs.bad_read.1.bam",
                "--single-list",
                &list,
            ])
            .fails()
            .unwrap();
    }

    #[test]
    fn test_coupled_list_cache_bam_files_names() {
        let td = tempfile::TempDir::new().unwrap();
        let list = write_read_list(
            &td,
            "coupled.txt",
            "tests/data/reads_for_seq1_and_seq2.1.fq.gz\ttests/data/reads_for_seq1_and_seq2.2.fq.gz\n",
        );
        let name = td.path().join("cached.bam");
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--coupled-list",
                &list,
                "--output-format",
                "sparse",
                "--reference",
                "tests/data/7seqs.fna",
                "-p",
                "minimap2-sr",
                "--cache-unfiltered-bam-files",
                name.to_str().unwrap(),
            ])
            .succeeds()
            .unwrap();
        assert!(name.is_file());
    }

    #[test]
    fn test_make_coupled_list() {
        let td = tempfile::TempDir::new().unwrap();
        let list = write_read_list(
            &td,
            "coupled.txt",
            "tests/data/reads_for_seq1_and_seq2.1.fq.gz\ttests/data/reads_for_seq1_and_seq2.2.fq.gz\n",
        );
        Assert::main_binary()
            .with_args(&[
                "make",
                "--coupled-list",
                &list,
                "--reference",
                "tests/data/7seqs.fna",
                "--output-directory",
                td.path().join("out").to_str().unwrap(),
                "-p",
                "minimap2-sr",
            ])
            .succeeds()
            .unwrap();
        assert!(td
            .path()
            .join("out")
            .join("7seqs.fna.reads_for_seq1_and_seq2.1.fq.gz.bam")
            .is_file());
    }

    #[test]
    fn test_cache_bam_files() {
        let td = tempfile::TempDir::new().unwrap();
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--coupled",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--output-format",
                "sparse",
                "--reference",
                "tests/data/7seqs.fna",
                "-p",
                "minimap2-sr",
                "--bam-file-cache-directory",
                td.path().to_str().unwrap(),
            ])
            .succeeds()
            .stdout()
            .contains(
                "Sample	Contig	Mean
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz	genome1~random_sequence_length_11000	0
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz	genome1~random_sequence_length_11010	0
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz	genome2~seq1	1.4117647
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz	genome3~random_sequence_length_11001	0
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz	genome4~random_sequence_length_11002	0
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz	genome5~seq2	1.2435294
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz	genome6~random_sequence_length_11003	0",
            )
            .unwrap();
        assert!(td
            .path()
            .join("7seqs.fna.reads_for_seq1_and_seq2.1.fq.gz.bam")
            .is_file());
    }

    #[test]
    fn test_non_existant_cache_bam_files() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--coupled",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--reference",
                "tests/data/7seqs.fna",
                "--cache-unfiltered-bam-directory",
                "/no/no/no/165",
            ])
            .fails()
            .unwrap();
    }

    #[test]
    fn test_unwriteable_cache_bam_files() {
        let td = tempfile::TempDir::new().unwrap();
        let dir = td.path().to_path_buf();
        let original_perms = std::fs::metadata(&dir).unwrap().permissions();
        let mut perms = original_perms.clone();
        perms.set_readonly(true);
        std::fs::set_permissions(&dir, perms).unwrap();

        Assert::main_binary()
            .with_args(&[
                "contig",
                "--coupled",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--reference",
                "tests/data/7seqs.fna",
                "--cache-unfiltered-bam-directory",
                dir.to_str().unwrap(),
            ])
            .fails()
            .unwrap();

        std::fs::set_permissions(&dir, original_perms).unwrap();
    }

    #[test]
    fn test_cache_bam_files_names() {
        let td = tempfile::TempDir::new().unwrap();
        let name = td.path().join("cached.bam");
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--coupled",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--output-format",
                "sparse",
                "--reference",
                "tests/data/7seqs.fna",
                "-p",
                "minimap2-sr",
                "--cache-unfiltered-bam-files",
                name.to_str().unwrap(),
            ])
            .succeeds()
            .unwrap();
        assert!(name.is_file());
    }

    #[test]
    fn test_make_with_mkdir() {
        let td = tempfile::TempDir::new().unwrap();
        Assert::main_binary()
            .with_args(&[
                "make",
                "--coupled",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--reference",
                "tests/data/7seqs.fna",
                "--output-directory",
                format!("{}/unmade_directory", td.path().to_str().unwrap()).as_str(),
                "-p",
                "minimap2-sr",
            ])
            .succeeds()
            .unwrap();
        assert!(td
            .path()
            .join("unmade_directory")
            .join("7seqs.fna.reads_for_seq1_and_seq2.1.fq.gz.bam")
            .is_file());
    }

    #[test]
    fn test_makedb_minimap2() {
        let td = tempfile::TempDir::new().unwrap();
        Assert::main_binary()
            .with_args(&[
                "makedb",
                "--reference",
                "tests/data/7seqs.fna",
                "--mapper",
                "minimap2-sr",
                "--output-directory",
                td.path().to_str().unwrap(),
            ])
            .succeeds()
            .unwrap();
        assert!(td.path().join("7seqs.fna.minimap2-sr.mmi").is_file());
    }

    #[test]
    fn test_makedb_multiple_mappers() {
        let td = tempfile::TempDir::new().unwrap();
        Assert::main_binary()
            .with_args(&[
                "makedb",
                "--reference",
                "tests/data/7seqs.fna",
                "--mapper",
                "minimap2-sr",
                "minimap2-ont",
                "--output-directory",
                format!("{}/db_dir", td.path().to_str().unwrap()).as_str(),
            ])
            .succeeds()
            .unwrap();
        assert!(td
            .path()
            .join("db_dir")
            .join("7seqs.fna.minimap2-sr.mmi")
            .is_file());
        assert!(td
            .path()
            .join("db_dir")
            .join("7seqs.fna.minimap2-ont.mmi")
            .is_file());
    }

    #[test]
    fn test_makedb_then_use_as_minimap2_index() {
        let td = tempfile::TempDir::new().unwrap();
        Assert::main_binary()
            .with_args(&[
                "makedb",
                "--reference",
                "tests/data/7seqs.fna",
                "--mapper",
                "minimap2-sr",
                "--output-directory",
                td.path().to_str().unwrap(),
            ])
            .succeeds()
            .unwrap();
        let db_path = td.path().join("7seqs.fna.minimap2-sr.mmi");
        assert!(db_path.is_file());

        // The generated database can be fed back into coverm contig as a
        // minimap2 index.
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--coupled",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--reference",
                db_path.to_str().unwrap(),
                "--minimap2-reference-is-index",
                "-p",
                "minimap2-sr",
                "-m",
                "mean",
            ])
            .succeeds()
            .stdout()
            .contains("genome2~seq1")
            .unwrap();
    }

    #[test]
    fn test_makedb_strobealign_then_use_as_index() {
        let td = tempfile::TempDir::new().unwrap();
        // The test reads are ~100bp, so build the index for read length 100 to
        // match the canonical read length strobealign estimates at mapping time.
        Assert::main_binary()
            .with_args(&[
                "makedb",
                "--reference",
                "tests/data/7seqs.fna",
                "--mapper",
                "strobealign",
                "--strobealign-params",
                "-r 100",
                "--output-directory",
                td.path().to_str().unwrap(),
            ])
            .succeeds()
            .unwrap();
        // The reference is copied into the output directory alongside the index.
        let copied_reference = td.path().join("7seqs.fna");
        assert!(copied_reference.is_file());
        assert!(td.path().join("7seqs.fna.r100.sti").is_file());

        // The generated database can be fed back into coverm contig as a
        // pregenerated strobealign index.
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--coupled",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--reference",
                copied_reference.to_str().unwrap(),
                "--strobealign-use-index",
                "-p",
                "strobealign",
                "-m",
                "mean",
            ])
            .succeeds()
            .stdout()
            .contains("genome2~seq1")
            .unwrap();
    }

    #[test]
    fn test_makedb_from_genome_fasta_directory() {
        let td = tempfile::TempDir::new().unwrap();
        // makedb accepts the same genome inputs as `coverm genome`, concatenating
        // the genomes on the fly into a single reference before building the index.
        Assert::main_binary()
            .with_args(&[
                "makedb",
                "--genome-fasta-directory",
                "tests/data/2seqs_split_genomes",
                "-x",
                "fna",
                "--mapper",
                "minimap2-sr",
                "--output-directory",
                td.path().to_str().unwrap(),
            ])
            .succeeds()
            .unwrap();
        // The concatenated reference and its minimap2 index are persisted.
        let concatenated = td.path().join("coverm_concatenated_genomes.fna");
        assert!(concatenated.is_file());
        let db_path = td
            .path()
            .join("coverm_concatenated_genomes.fna.minimap2-sr.mmi");
        assert!(db_path.is_file());

        // The generated database can be fed back into coverm genome using the
        // concatenation separator '~' to recover per-genome coverage.
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--coupled",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--reference",
                db_path.to_str().unwrap(),
                "--minimap2-reference-is-index",
                "-s",
                "~",
                "-p",
                "minimap2-sr",
                "-m",
                "mean",
            ])
            .succeeds()
            .stdout()
            .contains("genomeA")
            .stdout()
            .contains("genomeB")
            .unwrap();
    }

    #[test]
    fn test_makedb_rammap_then_use_as_index() {
        let td = tempfile::TempDir::new().unwrap();
        // rammap can pre-generate an index via `rammap --dump-index`; makedb
        // writes it with a .idx extension so rammap auto-detects it as an index
        // when passed as the mapping target.
        Assert::main_binary()
            .with_args(&[
                "makedb",
                "--reference",
                "tests/data/7seqs.fna",
                "--mapper",
                "rammap-sr",
                "--output-directory",
                td.path().to_str().unwrap(),
            ])
            .succeeds()
            .unwrap();
        let db_path = td.path().join("7seqs.fna.rammap-sr.idx");
        assert!(db_path.is_file());

        // The generated .idx can be fed straight back into coverm contig as the
        // reference; rammap auto-detects the index, so no special flag is needed.
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--coupled",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--reference",
                db_path.to_str().unwrap(),
                "-p",
                "rammap-sr",
                "-m",
                "mean",
            ])
            .succeeds()
            .stdout()
            .contains("genome2~seq1")
            .unwrap();
    }

    // Run the built coverm binary directly (rather than via assert_cli) so the
    // printed stderr can be inspected. Returns (success, stdout, stderr).
    fn run_coverm(args: &[&str]) -> (bool, String, String) {
        let output = std::process::Command::new(coverm_bin())
            .args(args)
            .output()
            .expect("Failed to run coverm binary");
        (
            output.status.success(),
            String::from_utf8_lossy(&output.stdout).to_string(),
            String::from_utf8_lossy(&output.stderr).to_string(),
        )
    }

    // Extract the example command that `coverm makedb` prints for the given
    // subcommand ("contig" or "genome"), returning its arguments with the leading
    // "coverm" removed, read-input placeholders substituted for real test files,
    // and surrounding single quotes stripped (e.g. '~' -> ~). This lets a test
    // run the *exact* command the tool advises the user to run.
    fn extract_makedb_example(stderr: &str, subcommand: &str) -> Vec<String> {
        let needle = format!("coverm {} ", subcommand);
        let line = stderr
            .lines()
            .map(|l| l.trim())
            .find(|l| l.starts_with(&needle))
            .unwrap_or_else(|| {
                panic!(
                    "No 'coverm {}' example found in makedb output:\n{}",
                    subcommand, stderr
                )
            });
        line.split_whitespace()
            .skip(1) // drop the leading "coverm"
            .map(|tok| {
                let tok = tok.trim_matches('\'');
                match tok {
                    "read1.fq" => "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                    "read2.fq" => "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                    "reads.fq" => "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                    other => other,
                }
                .to_string()
            })
            .collect()
    }

    // The `coverm contig` command printed by makedb must be runnable verbatim:
    // in particular it must include `-p <mapper>` (the default mapper is
    // strobealign, so omitting it silently mismaps the index) and must point at
    // the generated database file, not the -o output directory.
    #[test]
    fn test_makedb_minimap2_printed_instructions_are_correct() {
        let td = tempfile::TempDir::new().unwrap();
        let (ok, _out, err) = run_coverm(&[
            "makedb",
            "--reference",
            "tests/data/7seqs.fna",
            "--mapper",
            "minimap2-sr",
            "--output-directory",
            td.path().to_str().unwrap(),
        ]);
        assert!(ok, "makedb failed:\n{}", err);

        let mut args = extract_makedb_example(&err, "contig");
        // Guard against a regression to the buggy advice that omitted -p.
        assert!(
            args.iter().any(|a| a == "-p") && args.iter().any(|a| a == "minimap2-sr"),
            "printed contig instruction is missing '-p minimap2-sr': {:?}",
            args
        );
        args.push("-m".to_string());
        args.push("mean".to_string());
        let arg_refs: Vec<&str> = args.iter().map(|s| s.as_str()).collect();
        let (ok2, out2, err2) = run_coverm(&arg_refs);
        assert!(
            ok2,
            "advised contig command failed.\nargs: {:?}\nstderr:\n{}",
            arg_refs, err2
        );
        assert!(
            out2.contains("genome2~seq1"),
            "unexpected contig output:\n{}",
            out2
        );
    }

    // When the database is built from genomes, makedb additionally prints a
    // `coverm genome` example (using the '~' concatenation separator). That
    // command must also be runnable verbatim.
    #[test]
    fn test_makedb_genome_printed_instructions_are_correct() {
        let td = tempfile::TempDir::new().unwrap();
        let (ok, _out, err) = run_coverm(&[
            "makedb",
            "--genome-fasta-directory",
            "tests/data/2seqs_split_genomes",
            "-x",
            "fna",
            "--mapper",
            "minimap2-sr",
            "--output-directory",
            td.path().to_str().unwrap(),
        ]);
        assert!(ok, "makedb failed:\n{}", err);

        let mut args = extract_makedb_example(&err, "genome");
        assert!(
            args.iter().any(|a| a == "-s") && args.iter().any(|a| a == "~"),
            "printed genome instruction is missing the '-s ~' separator: {:?}",
            args
        );
        args.push("-m".to_string());
        args.push("mean".to_string());
        let arg_refs: Vec<&str> = args.iter().map(|s| s.as_str()).collect();
        let (ok2, out2, err2) = run_coverm(&arg_refs);
        assert!(
            ok2,
            "advised genome command failed.\nargs: {:?}\nstderr:\n{}",
            arg_refs, err2
        );
        assert!(
            out2.contains("genomeA") && out2.contains("genomeB"),
            "unexpected genome output:\n{}",
            out2
        );
    }

    // The rammap contig instruction printed by makedb must likewise be runnable
    // verbatim, including its `-p rammap-sr` flag.
    #[test]
    fn test_makedb_rammap_printed_instructions_are_correct() {
        let td = tempfile::TempDir::new().unwrap();
        let (ok, _out, err) = run_coverm(&[
            "makedb",
            "--reference",
            "tests/data/7seqs.fna",
            "--mapper",
            "rammap-sr",
            "--output-directory",
            td.path().to_str().unwrap(),
        ]);
        assert!(ok, "makedb failed:\n{}", err);

        let mut args = extract_makedb_example(&err, "contig");
        assert!(
            args.iter().any(|a| a == "-p") && args.iter().any(|a| a == "rammap-sr"),
            "printed rammap instruction is missing '-p rammap-sr': {:?}",
            args
        );
        args.push("-m".to_string());
        args.push("mean".to_string());
        let arg_refs: Vec<&str> = args.iter().map(|s| s.as_str()).collect();
        let (ok2, out2, err2) = run_coverm(&arg_refs);
        assert!(
            ok2,
            "advised rammap contig command failed.\nargs: {:?}\nstderr:\n{}",
            arg_refs, err2
        );
        assert!(
            out2.contains("genome2~seq1"),
            "unexpected rammap contig output:\n{}",
            out2
        );
    }

    // rammap is offered with the same presets as minimap2. Build a long-read
    // (lr-hq) rammap index and map single-end reads through it, mirroring the
    // (single-read) instruction makedb prints for long-read presets.
    #[test]
    fn test_makedb_rammap_lr_hq_then_use_as_index() {
        let td = tempfile::TempDir::new().unwrap();
        let (ok, _out, err) = run_coverm(&[
            "makedb",
            "--reference",
            "tests/data/7seqs.fna",
            "--mapper",
            "rammap-lr-hq",
            "--output-directory",
            td.path().to_str().unwrap(),
        ]);
        assert!(ok, "makedb failed:\n{}", err);
        let db_path = td.path().join("7seqs.fna.rammap-lr-hq.idx");
        assert!(db_path.is_file());

        // The printed instruction for a long-read preset uses --single (paired
        // input is rejected). rammap auto-detects the .idx, so no index flag.
        let (ok2, out2, err2) = run_coverm(&[
            "contig",
            "-p",
            "rammap-lr-hq",
            "--reference",
            db_path.to_str().unwrap(),
            "--single",
            "tests/data/reads_for_seq1.fna",
            "-m",
            "mean",
        ]);
        assert!(ok2, "rammap-lr-hq mapping failed:\n{}", err2);
        assert!(
            out2.contains("genome2~seq1"),
            "unexpected rammap-lr-hq output:\n{}",
            out2
        );
    }

    // A long-read preset must reject paired-end input (as advertised in the
    // instruction, which uses --single for such presets).
    #[test]
    fn test_rammap_long_read_preset_rejects_paired_input() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "-p",
                "rammap-ont",
                "--reference",
                "tests/data/7seqs.fna",
                "--coupled",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "-m",
                "mean",
            ])
            .fails()
            .unwrap();
    }

    #[test]
    fn test_makedb_dereplicate() {
        let td = tempfile::TempDir::new().unwrap();
        // 500kb dereplicates into 1mbp, so only 1mbp should survive into the
        // concatenated reference used to build the database.
        Assert::main_binary()
            .with_args(&[
                "makedb",
                "--genome-fasta-files",
                "tests/data/set1/1mbp.fna",
                "tests/data/set1/500kb.fna",
                "--dereplicate",
                "-t",
                "5",
                "--mapper",
                "minimap2-sr",
                "--output-directory",
                td.path().to_str().unwrap(),
            ])
            .succeeds()
            .unwrap();
        let concatenated = td.path().join("coverm_concatenated_genomes.fna");
        assert!(concatenated.is_file());
        assert!(td
            .path()
            .join("coverm_concatenated_genomes.fna.minimap2-sr.mmi")
            .is_file());

        // Only the representative genome's contigs (renamed 1mbp~..) are present.
        let mut contents = String::new();
        std::fs::File::open(&concatenated)
            .unwrap()
            .read_to_string(&mut contents)
            .unwrap();
        assert!(contents.contains(">1mbp~"));
        assert!(!contents.contains(">500kb~"));
    }

    #[test]
    fn test_relative_abundance_all_mapped() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--coupled",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--output-format",
                "sparse",
                "--reference",
                "tests/data/7seqs.fna",
                "-s",
                "~",
                "-p",
                "minimap2-sr",
            ])
            .succeeds()
            .stdout()
            .contains(
                "Sample	Genome	Relative Abundance (%)
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz	unmapped	0
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz	genome1	0
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz	genome2	53.16792
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz	genome3	0
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz	genome4	0
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz	genome5	46.832077
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz	genome6	0",
            )
            .unwrap();
    }

    #[test]
    fn test_relative_abundance_and_mean() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "-m",
                "relative_abundance",
                "mean",
                "-b",
                "tests/data/7seqs.reads_for_seq1_and_seq2.bam",
                "--output-format",
                "sparse",
                "-s",
                "~",
            ])
            .succeeds()
            .stdout()
            .contains(
                "Sample	Genome	Relative Abundance (%)	Mean
7seqs.reads_for_seq1_and_seq2	unmapped	0	NA
7seqs.reads_for_seq1_and_seq2	genome1	0	0
7seqs.reads_for_seq1_and_seq2	genome2	53.16792	1.4117647
7seqs.reads_for_seq1_and_seq2	genome3	0	0
7seqs.reads_for_seq1_and_seq2	genome4	0	0
7seqs.reads_for_seq1_and_seq2	genome5	46.832077	1.2435294
7seqs.reads_for_seq1_and_seq2	genome6	0	0",
            )
            .unwrap();
    }

    #[test]
    fn test_contig_dense_output_simple() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "-b",
                "tests/data/7seqs.reads_for_seq1_and_seq2.bam",
                "--output-format",
                "dense",
            ])
            .succeeds()
            .stdout()
            .contains(
                "Contig	7seqs.reads_for_seq1_and_seq2 Mean
genome1~random_sequence_length_11000	0
genome1~random_sequence_length_11010	0
genome2~seq1	1.4117647
genome3~random_sequence_length_11001	0
genome4~random_sequence_length_11002	0
genome5~seq2	1.2435294
genome6~random_sequence_length_11003	0",
            )
            .unwrap();
    }

    #[test]
    fn test_genome_dense_output_simple() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "-m",
                "relative_abundance",
                "-b",
                "tests/data/7seqs.reads_for_seq1_and_seq2.bam",
                "-s",
                "~",
                "--output-format",
                "dense",
            ])
            .succeeds()
            .stdout()
            .contains(
                "Genome	7seqs.reads_for_seq1_and_seq2 Relative Abundance (%)
unmapped	0
genome1	0
genome2	53.167923
genome3	0
genome4	0
genome5	46.832077
genome6	0",
            )
            .unwrap();
    }

    #[test]
    fn test_genome_unknown_reason() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "-m",
                "relative_abundance",
                "mean",
                "variance",
                "-r",
                "tests/data/7seqs.fna",
                "--output-format",
                "sparse",
                "-c",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--single",
                "tests/data/reads_for_seq1_and_seq2.fna",
                "-s",
                "~",
                "-p",
                "minimap2-sr",
            ])
            .succeeds()
            .stdout()
            .contains(
                "Sample	Genome	Relative Abundance (%)	Mean	Variance
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz	unmapped	0	NA	NA
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz	genome1	0	0	0
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz	genome2	53.16792	1.4117647	1.3049262
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz	genome3	0	0	0
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz	genome4	0	0	0
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz	genome5	46.832077	1.2435294	0.6862065
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz	genome6	0	0	0
7seqs.fna/reads_for_seq1_and_seq2.fna	unmapped	0	NA	NA
7seqs.fna/reads_for_seq1_and_seq2.fna	genome1	0	0	0
7seqs.fna/reads_for_seq1_and_seq2.fna	genome2	53.16792	1.4117647	1.3049262
7seqs.fna/reads_for_seq1_and_seq2.fna	genome3	0	0	0
7seqs.fna/reads_for_seq1_and_seq2.fna	genome4	0	0	0
7seqs.fna/reads_for_seq1_and_seq2.fna	genome5	46.832077	1.2435294	0.6862065
7seqs.fna/reads_for_seq1_and_seq2.fna	genome6	0	0	0
",
            )
            .unwrap();
    }

    #[test]
    fn test_contig_unknown_reason() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--output-format",
                "sparse",
                "-m",
                "mean",
                "variance",
                "-r",
                "tests/data/7seqs.fna",
                "-c",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--single",
                "tests/data/reads_for_seq1_and_seq2.fna",
                "-p",
                "minimap2-sr",
            ])
            .succeeds()
            .stdout()
            .contains(
                "Sample	Contig	Mean	Variance
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz	genome1~random_sequence_length_11000	0	0
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz	genome1~random_sequence_length_11010	0	0
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz	genome2~seq1	1.4117647	1.3049262
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz	genome3~random_sequence_length_11001	0	0
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz	genome4~random_sequence_length_11002	0	0
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz	genome5~seq2	1.2435294	0.6862065
7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz	genome6~random_sequence_length_11003	0	0
7seqs.fna/reads_for_seq1_and_seq2.fna	genome1~random_sequence_length_11000	0	0
7seqs.fna/reads_for_seq1_and_seq2.fna	genome1~random_sequence_length_11010	0	0
7seqs.fna/reads_for_seq1_and_seq2.fna	genome2~seq1	1.4117647	1.3049262
7seqs.fna/reads_for_seq1_and_seq2.fna	genome3~random_sequence_length_11001	0	0
7seqs.fna/reads_for_seq1_and_seq2.fna	genome4~random_sequence_length_11002	0	0
7seqs.fna/reads_for_seq1_and_seq2.fna	genome5~seq2	1.2435294	0.6862065
7seqs.fna/reads_for_seq1_and_seq2.fna	genome6~random_sequence_length_11003	0	0
",
            )
            .unwrap();
    }

    #[test]
    fn test_bwa_parameters() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--output-format",
                "sparse",
                "-p",
                "bwa-mem",
                "-r",
                "tests/data/2seqs.fasta",
                "--single",
                "tests/data/2seqs.fasta",
            ])
            .succeeds()
            .stdout()
            .contains(
                "Sample	Contig	Mean\n\
                 2seqs.fasta/2seqs.fasta	seq1	1\n\
                 2seqs.fasta/2seqs.fasta	seq2	1\n",
            )
            .unwrap();

        Assert::main_binary()
            .with_args(&[
                "contig",
                "--output-format",
                "sparse",
                "-p",
                "bwa-mem",
                "-r",
                "tests/data/2seqs.fasta",
                "--bwa-parameters",
                "'-k 5000'", // seed length longer than both sequences
                "--single",
                "tests/data/2seqs.fasta",
            ])
            .succeeds()
            .stdout()
            .contains(
                "Sample	Contig	Mean\n\
                 2seqs.fasta/2seqs.fasta	seq1	0\n\
                 2seqs.fasta/2seqs.fasta	seq2	0\n",
            )
            .unwrap();
    }

    #[test]
    fn test_minibwa_coupled_reads_input() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--output-format",
                "sparse",
                "-p",
                "minibwa",
                "--contig-end-exclusion",
                "0",
                "-r",
                "tests/data/7seqs.fna",
                "-1",
                "tests/data/7seqs.reads_for_7.1.fq",
                "-2",
                "tests/data/7seqs.reads_for_7.2.fq",
                "-m",
                "count",
            ])
            .succeeds()
            .stdout()
            .contains(
                "Sample	Contig	Read Count
7seqs.fna/7seqs.reads_for_7.1.fq	genome1~random_sequence_length_11000	8
7seqs.fna/7seqs.reads_for_7.1.fq	genome1~random_sequence_length_11010	8
7seqs.fna/7seqs.reads_for_7.1.fq	genome2~seq1	0
7seqs.fna/7seqs.reads_for_7.1.fq	genome3~random_sequence_length_11001	8
7seqs.fna/7seqs.reads_for_7.1.fq	genome4~random_sequence_length_11002	8
7seqs.fna/7seqs.reads_for_7.1.fq	genome5~seq2	0
7seqs.fna/7seqs.reads_for_7.1.fq	genome6~random_sequence_length_11003	8",
            )
            .unwrap();
    }

    #[test]
    fn test_minibwa_interleaved_input_rejected() {
        // minibwa has no interleaved-pairing option, so interleaved input
        // should be rejected rather than silently mapped as single-end.
        Assert::main_binary()
            .with_args(&[
                "contig",
                "-p",
                "minibwa",
                "-r",
                "tests/data/7seqs.fna",
                "--interleaved",
                "tests/data/bad_reads.interleaved.fq",
            ])
            .fails()
            .stderr()
            .contains("minibwa has no interleaved-pairing option")
            .unwrap();
    }

    #[test]
    fn test_bam_from_stdin_pipe() {
        // A BAM given as a pipe can only be read once, so the startup
        // readability check must not consume it before it is processed.
        let bam = "tests/data/7seqs.reads_for_seq1_and_seq2.bam";
        let expected = std::process::Command::new(coverm_bin())
            .args(["contig", "-b", bam])
            .output()
            .unwrap();
        assert!(expected.status.success());

        let mut child = std::process::Command::new(coverm_bin())
            .args(["contig", "-b", "/dev/stdin"])
            .stdin(std::process::Stdio::piped())
            .stdout(std::process::Stdio::piped())
            .stderr(std::process::Stdio::piped())
            .spawn()
            .unwrap();
        let mut stdin = child.stdin.take().unwrap();
        let bam_bytes = std::fs::read(bam).unwrap();
        let writer = std::thread::spawn(move || {
            // coverm may exit early on failure, so ignore broken pipes here.
            let _ = stdin.write_all(&bam_bytes);
        });
        let output = child.wait_with_output().unwrap();
        writer.join().unwrap();
        assert!(
            output.status.success(),
            "coverm failed: {}",
            String::from_utf8_lossy(&output.stderr)
        );

        // Only the sample name in the header line differs.
        let expected = String::from_utf8(expected.stdout).unwrap();
        let from_pipe = String::from_utf8(output.stdout).unwrap();
        assert_eq!(
            expected.lines().skip(1).collect::<Vec<_>>(),
            from_pipe.lines().skip(1).collect::<Vec<_>>()
        );
        assert!(from_pipe.starts_with("Contig\tstdin Mean\n"));
    }

    #[test]
    fn test_invalid_bam_rejected_before_processing() {
        // BAM files are opened lazily when their sample is processed, but an
        // unreadable BAM should still fail at startup, before earlier samples
        // are processed.
        let td = tempfile::TempDir::new().unwrap();
        let fake_bam = td.path().join("fake.bam");
        std::fs::write(&fake_bam, "not a BAM file\n").unwrap();
        Assert::main_binary()
            .with_args(&[
                "contig",
                "-b",
                "tests/data/7seqs.reads_for_seq1_and_seq2.bam",
                fake_bam.to_str().unwrap(),
            ])
            .fails()
            .stderr()
            .contains("Unable to open BAM file")
            .stderr()
            .doesnt_contain("In sample")
            .unwrap();
    }

    #[test]
    fn test_minibwa_pregenerated_index() {
        // Copy the reference to a temp dir so the generated index files (.l2b,
        // .mbw) don't race with other tests that also use tests/data/7seqs.fna.
        let td = tempfile::TempDir::new().unwrap();
        let ref_path = td.path().join("7seqs.fna");
        std::fs::copy("tests/data/7seqs.fna", &ref_path).unwrap();
        let ref_str = ref_path.to_str().unwrap();

        // Generate the index at runtime so the format always matches the installed minibwa version
        let out = std::process::Command::new("minibwa")
            .args(["index", ref_str, ref_str])
            .output()
            .expect("Failed to run minibwa index generation");
        assert!(
            out.status.success(),
            "minibwa index generation failed: {}",
            String::from_utf8_lossy(&out.stderr)
        );

        Assert::main_binary()
            .with_args(&[
                "genome",
                "--mapper",
                "minibwa",
                "-r",
                ref_str,
                "-1",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "-2",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--single-genome",
                "--min-covered-fraction",
                "0",
                "-m",
                "mean",
                "covered_fraction",
            ])
            .succeeds()
            .stderr()
            .contains("minibwa index appears to be complete, so going ahead and using it.")
            .stdout()
            .is(
                "Genome\t7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz Mean\t7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz Covered Fraction\n\
                    genome1\t0.040328056\t0.026624106\n".to_string()
                .as_str(),
            )
            .unwrap();
    }

    #[test]
    fn test_bwa_mem2_parameters() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--output-format",
                "sparse",
                "-p",
                "bwa-mem2",
                "-r",
                "tests/data/2seqs.fasta",
                "--single",
                "tests/data/2seqs.fasta",
            ])
            .succeeds()
            .stdout()
            .contains(
                "Sample	Contig	Mean\n\
                 2seqs.fasta/2seqs.fasta	seq1	1\n\
                 2seqs.fasta/2seqs.fasta	seq2	1\n",
            )
            .unwrap();

        Assert::main_binary()
            .with_args(&[
                "contig",
                "--output-format",
                "sparse",
                "-p",
                "bwa-mem2",
                "-r",
                "tests/data/2seqs.fasta",
                "--bwa-parameters",
                "'-k 5000'", // seed length longer than both sequences
                "--single",
                "tests/data/2seqs.fasta",
            ])
            .succeeds()
            .stdout()
            .contains(
                "Sample	Contig	Mean\n\
                 2seqs.fasta/2seqs.fasta	seq1	0\n\
                 2seqs.fasta/2seqs.fasta	seq2	0\n",
            )
            .unwrap();
    }

    #[test]
    fn test_bwa_mem2_genome() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--output-format",
                "sparse",
                "-p",
                "bwa-mem2",
                "-r",
                "tests/data/2seqs.fasta",
                "--single",
                "tests/data/2seqs.fasta",
                "--single-genome",
            ])
            .succeeds()
            .stdout()
            .contains(
                "Sample	Genome	Relative Abundance (%)\n\
                 2seqs.fasta/2seqs.fasta	unmapped	0\n\
                 2seqs.fasta/2seqs.fasta	genome1	100\n",
            )
            .unwrap();
    }

    #[test]
    fn test_bwa_mem2_prefix_no_original() {
        // https://github.com/wwood/CoverM/issues/112
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--output-format",
                "sparse",
                "-p",
                "bwa-mem2",
                "-r",
                "tests/data/bwa_ref_without_original/2seqs.fasta",
                "--single",
                "tests/data/2seqs.fasta",
            ])
            .succeeds()
            .stdout()
            .contains(
                "Sample	Contig	Mean\n\
                 2seqs.fasta/2seqs.fasta	seq1	1\n\
                 2seqs.fasta/2seqs.fasta	seq2	1\n",
            )
            .unwrap();
    }

    #[test]
    fn test_metabat_include_supplementary() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "-m",
                "metabat",
                "-b",
                "tests/data/k141_7.reheadered.bam", // includes a supplementary alignment
            ])
            .succeeds()
            .stdout()
            .contains(
                "contigName	contigLen	totalAvgDepth	k141_7.reheadered.bam	k141_7.reheadered.bam-var
k141_7	350	0.69	0.69	2.0843",
            )
            .unwrap();
    }

    #[test]
    fn test_metabat_97_of_100_bases_should_fail() {
        // 100 bases match, 3 mismatch. Seems metabat uses > 0.97 not >= 0.97
        Assert::main_binary()
            .with_args(&[
                "contig",
                "-m",
                "metabat",
                "-b",
                "tests/data/k141_2005182.head11.bam", // includes a supplementary alignment
            ])
            .succeeds()
            .stdout()
            .contains(
                "contigName	contigLen	totalAvgDepth	k141_2005182.head11.bam	k141_2005182.head11.bam-var
k141_2005182	225	1.9333	1.9333	0.0631",
            )
            .unwrap();
    }

    #[test]
    fn test_metabat_given_percent_identity_is_kept() {
        // Reads below 97% identity, excluded by the metabat default, pass a
        // given 90% threshold.
        Assert::main_binary()
            .with_args(&[
                "contig",
                "-m",
                "metabat",
                "--min-read-percent-identity",
                "90",
                "-b",
                "tests/data/k141_2005182.head11.bam",
            ])
            .succeeds()
            .stdout()
            .contains(
                "contigName	contigLen	totalAvgDepth	k141_2005182.head11.bam	k141_2005182.head11.bam-var
k141_2005182	225	6.04	6.04	1.12",
            )
            .unwrap();
    }

    #[test]
    fn test_metabat_given_97_uses_greater_or_equal() {
        // A given 97 uses CoverM's >=, unlike the metabat default which
        // approximates MetaBAT's > via 0.97001. Same BAM is 1.9333 by default.
        Assert::main_binary()
            .with_args(&[
                "contig",
                "-m",
                "metabat",
                "--min-read-percent-identity",
                "97",
                "-b",
                "tests/data/k141_2005182.head11.bam",
            ])
            .succeeds()
            .stdout()
            .contains(
                "contigName	contigLen	totalAvgDepth	k141_2005182.head11.bam	k141_2005182.head11.bam-var
k141_2005182	225	2.9333	2.9333	0.0631",
            )
            .unwrap();
    }

    #[test]
    fn test_deletions_count_towards_perc_id() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "-m",
                "metabat",
                "-b",
                "tests/data/k141_109815.stray_read.bam", // If D not counted, perc ID filters out
            ]).succeeds().stdout().contains(
        "contigName	contigLen	totalAvgDepth	k141_109815.stray_read.bam	k141_109815.stray_read.bam-var
k141_109815	362	0.6274	0.6274	0.2349").unwrap();
    }

    #[test]
    fn test_no_zeroes_missing_column_bug_genomes_and_contigs() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--output-format",
                "sparse",
                "-m",
                "trimmed_mean",
                "mean",
                "covered_fraction",
                "--no-zeros",
                "-r",
                "tests/data/2seqs.fasta",
                "-c",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--genome-fasta-files",
                "tests/data/genomes_dir/seq1.fna",
                "tests/data/genomes_dir/seq2.fna",
                "--trim-max",
                "0.01",
                "--trim-min",
                "0.009",
                "-p",
                "minimap2-sr",
            ])
            .succeeds()
            .stdout()
            .contains(
                "2seqs.fasta/reads_for_seq1_and_seq2.1.fq.gz	seq1	0	1.4117647	0.669
2seqs.fasta/reads_for_seq1_and_seq2.1.fq.gz	seq2	0	1.2435294	0.849",
            )
            .unwrap();
    }

    #[test]
    fn test_compressed_input_genome_fasta_files_with_reference() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--output-format",
                "sparse",
                "-m",
                "trimmed_mean",
                "mean",
                "covered_fraction",
                "--no-zeros",
                "-r",
                "tests/data/2seqs.fasta",
                "-c",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--genome-fasta-files",
                "tests/data/genomes_dir_compressed/seq1.fna.gz",
                "tests/data/genomes_dir_compressed/seq2.fna.gz",
                "--trim-max",
                "0.01",
                "--trim-min",
                "0.009",
                "-p",
                "minimap2-sr",
            ])
            .succeeds()
            .stdout()
            .contains(
                "2seqs.fasta/reads_for_seq1_and_seq2.1.fq.gz	seq1	0	1.4117647	0.669
2seqs.fasta/reads_for_seq1_and_seq2.1.fq.gz	seq2	0	1.2435294	0.849",
            )
            .unwrap();
    }

    #[test]
    fn test_compressed_input_genome_fasta_files_no_reference() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--output-format",
                "sparse",
                "-m",
                "trimmed_mean",
                "mean",
                "covered_fraction",
                "--no-zeros",
                "-c",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--genome-fasta-files",
                "tests/data/genomes_dir_compressed/seq1.fna.gz",
                "tests/data/genomes_dir_compressed/seq2.fna.gz",
                "--trim-max",
                "0.01",
                "--trim-min",
                "0.009",
                "-p",
                "minimap2-sr",
            ])
            .succeeds()
            .stdout()
            .contains(
                "reads_for_seq1_and_seq2.1.fq.gz	seq1	0	1.4117647	0.669
reads_for_seq1_and_seq2.1.fq.gz	seq2	0	1.2435294	0.849",
            )
            .unwrap();
    }

    #[test]
    fn test_compressed_input_genome_fasta_files_directory_and_extension() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--output-format",
                "sparse",
                "-m",
                "trimmed_mean",
                "mean",
                "covered_fraction",
                "--no-zeros",
                "-c",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--genome-fasta-directory",
                "tests/data/genomes_dir_compressed/",
                "--genome-fasta-extension",
                ".fna.gz",
                "--trim-max",
                "0.01",
                "--trim-min",
                "0.009",
                "-p",
                "minimap2-sr",
            ])
            .succeeds()
            .stdout()
            .contains("reads_for_seq1_and_seq2.1.fq.gz	seq1	0	1.4117647	0.669")
            .stdout()
            .contains("reads_for_seq1_and_seq2.1.fq.gz	seq2	0	1.2435294	0.849")
            .unwrap();
    }

    #[test]
    fn test_no_zeros_metabat_contig_missing_from_first_sample() {
        // The first sample has no reads for genome5~seq2, so its length must
        // come from the second sample. This used to panic.
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--no-zeros",
                "-m",
                "metabat",
                "-b",
                "tests/data/7seqs.reads_for_seq1.bam",
                "tests/data/7seqs.reads_for_seq1_and_seq2.bam",
            ])
            .succeeds()
            .stdout()
            .is("contigName\tcontigLen\ttotalAvgDepth\t\
                7seqs.reads_for_seq1.bam\t7seqs.reads_for_seq1.bam-var\t\
                7seqs.reads_for_seq1_and_seq2.bam\t7seqs.reads_for_seq1_and_seq2.bam-var\n\
                genome2~seq1\t1000\t1.3847\t1.3576\t0.9132\t1.4118\t1.3049\n\
                genome5~seq2\t1000\t0.6218\t0\t0\t1.2435\t0.6862\n")
            .unwrap();
    }

    #[test]
    fn test_no_zeros_tpm_differing_contigs_dense_and_sparse() {
        let args = [
            "contig",
            "--no-zeros",
            "-m",
            "mean",
            "tpm",
            "-b",
            "tests/data/7seqs.reads_for_seq1.bam",
            "tests/data/7seqs.reads_for_seq1_and_seq2.bam",
        ];
        Assert::main_binary()
            .with_args(&args)
            .succeeds()
            .stdout()
            .is(
                "Contig\t7seqs.reads_for_seq1 Mean\t7seqs.reads_for_seq1 TPM\t\
                7seqs.reads_for_seq1_and_seq2 Mean\t7seqs.reads_for_seq1_and_seq2 TPM\n\
                genome2~seq1\t1.3576471\t1000000\t1.4117647\t500000\n\
                genome5~seq2\t0\t0\t1.2435294\t500000\n",
            )
            .unwrap();
        let mut sparse_args = args.to_vec();
        sparse_args.extend(["--output-format", "sparse"]);
        Assert::main_binary()
            .with_args(&sparse_args)
            .succeeds()
            .stdout()
            .is("Sample\tContig\tMean\tTPM\n\
                7seqs.reads_for_seq1\tgenome2~seq1\t1.3576471\t1000000\n\
                7seqs.reads_for_seq1\tgenome5~seq2\t0\t0\n\
                7seqs.reads_for_seq1_and_seq2\tgenome2~seq1\t1.4117647\t500000\n\
                7seqs.reads_for_seq1_and_seq2\tgenome5~seq2\t1.2435294\t500000\n")
            .unwrap();
    }

    #[test]
    fn test_no_zeros_nothing_passes_filters() {
        // No contig has any coverage that passes the filters. This used to
        // panic for dense and metabat output; now only the header is printed.
        let bams = [
            "tests/data/7seqs.reads_for_seq1.bam",
            "tests/data/7seqs.reads_for_seq1_and_seq2.bam",
        ];
        for (methods, header) in [
            (
                vec!["mean"],
                "Contig\t7seqs.reads_for_seq1 Mean\t7seqs.reads_for_seq1_and_seq2 Mean\n",
            ),
            (
                vec!["metabat"],
                "contigName\tcontigLen\ttotalAvgDepth\t\
                7seqs.reads_for_seq1.bam\t7seqs.reads_for_seq1.bam-var\t\
                7seqs.reads_for_seq1_and_seq2.bam\t7seqs.reads_for_seq1_and_seq2.bam-var\n",
            ),
            (
                vec!["tpm"],
                "Contig\t7seqs.reads_for_seq1 TPM\t7seqs.reads_for_seq1_and_seq2 TPM\n",
            ),
            (
                vec!["rpkm"],
                "Contig\t7seqs.reads_for_seq1 RPKM\t7seqs.reads_for_seq1_and_seq2 RPKM\n",
            ),
        ] {
            let mut args = vec![
                "contig",
                "--no-zeros",
                "--min-read-aligned-length",
                "100000",
                "-b",
            ];
            args.extend(bams);
            args.push("-m");
            args.extend(methods);
            Assert::main_binary()
                .with_args(&args)
                .succeeds()
                .stdout()
                .is(header)
                .unwrap();
        }
    }

    #[test]
    fn test_no_zeros_nothing_passes_filters_genome_relative_abundance() {
        // No genome has any coverage that passes the filters, so every read is
        // unmapped. Sparse output used to print the 'unmapped' row only for
        // the first sample; it must be printed for each sample, as in dense
        // output.
        let bams = [
            "tests/data/7seqs.reads_for_seq1.bam",
            "tests/data/7seqs.reads_for_seq1_and_seq2.bam",
        ];
        for (methods, output_format, expected) in [
            (
                vec!["relative_abundance"],
                "dense",
                "Genome\t7seqs.reads_for_seq1 Relative Abundance (%)\t\
                7seqs.reads_for_seq1_and_seq2 Relative Abundance (%)\n\
                unmapped\t100\t100\n",
            ),
            (
                vec!["relative_abundance"],
                "sparse",
                "Sample\tGenome\tRelative Abundance (%)\n\
                7seqs.reads_for_seq1\tunmapped\t100\n\
                7seqs.reads_for_seq1_and_seq2\tunmapped\t100\n",
            ),
            (
                vec![
                    "mean",
                    "relative_abundance",
                    "trimmed_mean",
                    "covered_fraction",
                ],
                "sparse",
                "Sample\tGenome\tMean\tRelative Abundance (%)\tTrimmed Mean\tCovered Fraction\n\
                7seqs.reads_for_seq1\tunmapped\tNA\t100\tNA\tNA\n\
                7seqs.reads_for_seq1_and_seq2\tunmapped\tNA\t100\tNA\tNA\n",
            ),
        ] {
            let mut args = vec![
                "genome",
                "-s",
                "~",
                "--no-zeros",
                "--min-read-aligned-length",
                "100000",
                "--output-format",
                output_format,
                "-b",
            ];
            args.extend(bams);
            args.push("-m");
            args.extend(methods);
            Assert::main_binary()
                .with_args(&args)
                .succeeds()
                .stdout()
                .is(expected)
                .unwrap();
        }
    }

    #[test]
    fn test_no_zeros_metabat_single_sample() {
        // This used to panic even without any filtering.
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--no-zeros",
                "-m",
                "metabat",
                "-b",
                "tests/data/7seqs.reads_for_seq1.bam",
            ])
            .succeeds()
            .stdout()
            .is("contigName\tcontigLen\ttotalAvgDepth\t\
                7seqs.reads_for_seq1.bam\t7seqs.reads_for_seq1.bam-var\n\
                genome2~seq1\t1000\t1.3576\t1.3576\t0.9132\n")
            .unwrap();
    }

    #[test]
    fn test_no_zeroes_missing_column_bug_separator() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--output-format",
                "sparse",
                "-m",
                "trimmed_mean",
                "mean",
                "covered_fraction",
                "--no-zeros",
                "-r",
                "tests/data/2seqs.fasta",
                "-c",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "-s",
                "q",
                "--trim-max",
                "0.01",
                "--trim-min",
                "0.009",
                "-p",
                "minimap2-sr",
            ])
            .succeeds()
            .stdout()
            .contains("2seqs.fasta/reads_for_seq1_and_seq2.1.fq.gz	se	0	1.3276471	0.759")
            .unwrap();
    }

    #[test]
    fn test_autoconcatenation() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "-m",
                "trimmed_mean",
                "mean",
                "covered_fraction",
                "--no-zeros",
                "-c",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--genome-fasta-files",
                "tests/data/genomes_dir/seq1.fna",
                "tests/data/genomes_dir/seq2.fna",
                "--output-format",
                "sparse",
                "--trim-max",
                "0.01",
                "--trim-min",
                "0.009",
                "-p",
                "minimap2-sr",
            ])
            .succeeds()
            .stdout()
            .contains(
                "reads_for_seq1_and_seq2.1.fq.gz	seq1	0	1.4117647	0.669\n\
                 reads_for_seq1_and_seq2.1.fq.gz	seq2	0	1.2435294	0.849\n",
            )
            .unwrap();
    }

    #[test]
    fn test_single_genome_bug_dense() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--single-genome",
                "-r",
                "tests/data/dense_interleaved_single_genome_bug/ref.fna",
                "--interleaved",
                "tests/data/dense_interleaved_single_genome_bug/reads_interleaved.fna",
                "tests/data/dense_interleaved_single_genome_bug/reads_interleaved2.fna",
                "--output-format",
                "dense",
                "-p",
                "minimap2-sr",
            ])
            .succeeds()
            .stdout()
            .is(
                "Genome\tref.fna/reads_interleaved.fna Relative Abundance (%)\t\
                 ref.fna/reads_interleaved2.fna Relative Abundance (%)\n\
                 unmapped\t25\t33.333332\n\
                 genome1\t75\t66.66667\n",
            )
            .unwrap();
    }

    #[test]
    fn test_filter_unmapped_not_inverse() {
        let tf1: tempfile::NamedTempFile = tempfile::NamedTempFile::new().unwrap();
        let t1 = tf1.path().to_str().unwrap();
        let tf2: tempfile::NamedTempFile = tempfile::NamedTempFile::new().unwrap();
        let t2 = tf2.path().to_str().unwrap();
        Assert::main_binary()
            .with_args(&[
                "filter",
                "--min-read-aligned-length",
                "1",
                "-b",
                "tests/data/dense_interleaved_single_genome_bug/ref.fna.reads_interleaved.fna.bam",
                "tests/data/dense_interleaved_single_genome_bug/ref.fna.reads_interleaved2.fna.bam",
                "-o",
                t1,
                t2,
            ])
            .succeeds()
            .unwrap();
        Assert::command(&["samtools", "view", t1])
            .stdout()
            .contains("random_sequence_length_1000")
            .stdout()
            .doesnt_contain("random_sequence_length_100\t")
            .unwrap();
        Assert::command(&["samtools", "view", t2])
            .stdout()
            .contains("random_sequence_length_1000")
            .stdout()
            .doesnt_contain("random_sequence_length_100\t")
            .unwrap();
    }

    #[test]
    fn test_filter_unmapped_inverse() {
        let tf1: tempfile::NamedTempFile = tempfile::NamedTempFile::new().unwrap();
        let t1 = tf1.path().to_str().unwrap();
        Assert::main_binary()
            .with_args(&[
                "filter",
                "--inverse",
                "-b",
                "tests/data/dense_interleaved_single_genome_bug/ref.fna.r1.fna.bam",
                "-o",
                t1,
            ])
            .succeeds()
            .unwrap();
        Assert::command(&["samtools", "view", t1])
            .stdout()
            .doesnt_contain("random_sequence_length_1000")
            .stdout()
            .contains("seq4\t77")
            .stdout()
            .contains("seq4\t141")
            .unwrap();
    }

    #[test]
    fn test_filter_unmapped_inverse_improper_pairs() {
        let tf1: tempfile::NamedTempFile = tempfile::NamedTempFile::new().unwrap();
        let t1 = tf1.path().to_str().unwrap();
        let tf2: tempfile::NamedTempFile = tempfile::NamedTempFile::new().unwrap();
        let t2 = tf2.path().to_str().unwrap();
        Assert::main_binary()
            .with_args(&[
                "filter",
                "--inverse",
                "-b",
                // all mappings are improper pairs since too few reads were aligned
                "tests/data/dense_interleaved_single_genome_bug/ref.fna.reads_interleaved.fna.bam",
                "tests/data/dense_interleaved_single_genome_bug/ref.fna.reads_interleaved2.fna.bam",
                "-o",
                t1,
                t2,
            ])
            .succeeds()
            .unwrap();
        Assert::command(&["samtools", "view", t1])
            .stdout()
            .contains("random_sequence_length_1000")
            .stdout()
            .contains("random_sequence_length_100\t77")
            .stdout()
            .contains("random_sequence_length_100\t141")
            .unwrap();
        Assert::command(&["samtools", "view", t2])
            .stdout()
            .contains("random_sequence_length_1000")
            .stdout()
            .contains("random_sequence_length_100\t77")
            .stdout()
            .contains("random_sequence_length_100\t141")
            .unwrap();
    }

    #[test]
    fn test_dot_in_extension() {
        // https://github.com/wwood/CoverM/issues/49
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--coupled",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--genome-fasta-directory",
                "tests/data/genomes_dir/",
                "-x",
                ".fna",
                "-p",
                "minimap2-sr",
            ])
            .succeeds()
            .unwrap();
    }

    #[test]
    fn test_caches_when_reference_not_specified() {
        let td = tempfile::TempDir::new().unwrap();
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--coupled",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--genome-fasta-directory",
                "tests/data/genomes_dir/",
                "-p",
                "minimap2-sr",
                "--cache-unfiltered-bam-directory",
                td.path().to_str().unwrap(),
            ])
            .succeeds()
            .unwrap();
        assert!(td
            .path()
            .join("coverm-genome.reads_for_seq1_and_seq2.1.fq.gz.bam")
            .is_file());
    }

    #[test]
    fn test_caches_when_reference_not_specified_legacy_flag() {
        let td = tempfile::TempDir::new().unwrap();
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--coupled",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--genome-fasta-directory",
                "tests/data/genomes_dir/",
                "-p",
                "minimap2-sr",
                "--bam-file-cache-directory",
                td.path().to_str().unwrap(),
            ])
            .succeeds()
            .unwrap();
        assert!(td
            .path()
            .join("coverm-genome.reads_for_seq1_and_seq2.1.fq.gz.bam")
            .is_file());
    }

    #[test]
    fn test_sharding_no_exclusion_genome_separator() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--sharded",
                "-b",
                "tests/data/shard1.bam",
                "tests/data/shard2.bam",
                "-s",
                "~",
            ])
            .stdout()
            .is("Genome	shard1|shard2 Relative Abundance (%)
unmapped	0
genome3	25.024881
genome4	25.022575
genome5	0
genome6	25.020271
genome1	24.932274
genome2	0
")
            .succeeds()
            .unwrap()
    }

    #[test]
    fn test_sharding_no_exclusion_contig() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--sharded",
                "-b",
                "tests/data/shard1.bam",
                "tests/data/shard2.bam",
            ])
            .stdout()
            .is("Contig	shard1|shard2 Mean
genome3~random_sequence_length_11001	0.110588886
genome4~random_sequence_length_11002	0.11057869
genome5~seq2	0
genome6~random_sequence_length_11003	0.11056851
genome1~random_sequence_length_11000	0.109861754
genome1~random_sequence_length_11010	0.110497236
genome2~seq1	0
")
            .succeeds()
            .unwrap()
    }

    #[test]
    fn test_sharding_no_exclusion_bwa_contig() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "-p",
                "bwa-mem",
                "--sharded",
                "-b",
                "tests/data/shard1.bam",
                "tests/data/shard2.bam",
            ])
            .stdout()
            .is("Contig	shard1|shard2 Mean
genome3~random_sequence_length_11001	0.110588886
genome4~random_sequence_length_11002	0.11057869
genome5~seq2	0
genome6~random_sequence_length_11003	0.11056851
genome1~random_sequence_length_11000	0.109861754
genome1~random_sequence_length_11010	0.110497236
genome2~seq1	0
")
            .succeeds()
            .unwrap()
    }

    #[test]
    fn test_sharding_exclusion_genome_separator() {
        let mut tf1: tempfile::NamedTempFile = tempfile::NamedTempFile::new().unwrap();
        writeln!(tf1, "genome3").unwrap();
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--sharded",
                "-b",
                "tests/data/shard1.bam",
                "tests/data/shard2.bam",
                "-s",
                "~",
                "--exclude-genomes-from-deshard",
                tf1.path().to_str().unwrap(),
            ])
            .stdout()
            .is("Genome	shard1|shard2 Relative Abundance (%)
unmapped	19.999998
genome3	0
genome4	26.699606
genome5	0
genome6	26.697144
genome1	26.60325
genome2	0
")
            .succeeds()
            .unwrap()
    }

    #[test]
    fn test_sharding_exclusion_genomes_fasta_files_definition() {
        let mut tf1: tempfile::NamedTempFile = tempfile::NamedTempFile::new().unwrap();
        writeln!(tf1, "genome3").unwrap();
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--sharded",
                "-b",
                "tests/data/shard1.bam",
                "tests/data/shard2.bam",
                "--genome-fasta-files",
                "tests/data/genomes_dir_7seqs/genome1.fasta",
                "tests/data/genomes_dir_7seqs/genome2.fasta",
                "tests/data/genomes_dir_7seqs/genome3.fasta",
                "tests/data/genomes_dir_7seqs/genome4.fasta",
                "tests/data/genomes_dir_7seqs/genome5.fasta",
                "tests/data/genomes_dir_7seqs/genome6.fasta",
                "--exclude-genomes-from-deshard",
                tf1.path().to_str().unwrap(),
            ])
            .stdout()
            .is("Genome	shard1|shard2 Relative Abundance (%)
unmapped	19.999998
genome1	26.60325
genome2	0
genome3	0
genome4	26.699606
genome5	0
genome6	26.697144
")
            .succeeds()
            .unwrap()
    }

    #[test]
    fn test_correct_number_of_reads_total_with_filtering_paired() {
        let mut tf1: tempfile::NamedTempFile = tempfile::NamedTempFile::new().unwrap();
        writeln!(tf1, "genome3").unwrap();
        Assert::main_binary()
            .with_args(&[
                "contig",
                "-c",
                "tests/data/7seqs.reads_for_7_plus5random.1.fa",
                "tests/data/7seqs.reads_for_7_plus5random.2.fa",
                "-r",
                "tests/data/7seqs.fna",
                "--proper-pairs-only",
                "--min-read-aligned-length-pair",
                "50",
                "-p",
                "minimap2-sr",
            ])
            .stderr()
            .contains(
                "coverm::contig] In sample '7seqs.fna/7seqs.reads_for_7_plus5random.1.fa', \
                 found 40 reads mapped out of 50 total (80.00%)",
            )
            .succeeds()
            .unwrap()
    }

    #[test]
    fn test_correct_number_of_reads_total_with_filtering_single() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "-c",
                "tests/data/7seqs.reads_for_7_plus5random.1.fa",
                "tests/data/7seqs.reads_for_7_plus5random.2.fa",
                "-r",
                "tests/data/7seqs.fna",
                "--min-read-aligned-length",
                "50",
                "-p",
                "minimap2-sr",
            ])
            .stderr()
            .contains(
                "coverm::contig] In sample '7seqs.fna/7seqs.reads_for_7_plus5random.1.fa', \
                 found 40 reads mapped out of 50 total (80.00%)",
            )
            .succeeds()
            .unwrap()
    }

    #[test]
    fn test_sharded_contig_input_reads_strobealign() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "-c",
                "tests/data/7seqs.reads_for_7.1.fq",
                "tests/data/7seqs.reads_for_7.2.fq",
                "-r",
                "tests/data/shard1.fna",
                "tests/data/shard2.fna",
                "--sharded",
            ])
            .stdout()
            .satisfies(
                |observed| {
                    // strobealign >=0.18 gives slightly different results to
                    // earlier versions, so accept either.
                    let expected_before_0_18 =
                        "Contig	shard1.fna|shard2.fna/7seqs.reads_for_7.1.fq|7seqs.reads_for_7.1.fq Mean\n\
                         genome3~random_sequence_length_11001	0.11057869\n\
                         genome4~random_sequence_length_11002	0.11056851\n\
                         genome5~seq2	0\n\
                         genome6~random_sequence_length_11003	0.110558316\n\
                         genome1~random_sequence_length_11000	0.109943785\n\
                         genome1~random_sequence_length_11010	0.110487066\n\
                         genome2~seq1	0\n";
                    let expected_0_18 =
                        "Contig	shard1.fna|shard2.fna/7seqs.reads_for_7.1.fq|7seqs.reads_for_7.1.fq Mean\n\
                         genome3~random_sequence_length_11001	0.110588886\n\
                         genome4~random_sequence_length_11002	0.11057869\n\
                         genome5~seq2	0\n\
                         genome6~random_sequence_length_11003	0.11056851\n\
                         genome1~random_sequence_length_11000	0.109861754\n\
                         genome1~random_sequence_length_11010	0.110497236\n\
                         genome2~seq1	0\n";
                    observed == expected_before_0_18 || observed == expected_0_18
                },
                "output matched neither the strobealign <0.18 nor >=0.18 expected output",
            )
            .succeeds()
            .unwrap()
    }

    #[test]
    fn test_sharded_contig_input_reads_minimap2() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--mapper",
                "minimap2-sr",
                "-c",
                "tests/data/7seqs.reads_for_7.1.fq",
                "tests/data/7seqs.reads_for_7.2.fq",
                "-r",
                "tests/data/shard1.fna",
                "tests/data/shard2.fna",
                "--sharded",
            ])
            .stdout()
            .is(
                "Contig	shard1.fna|shard2.fna/7seqs.reads_for_7.1.fq|7seqs.reads_for_7.1.fq Mean\n\
                 genome3~random_sequence_length_11001	0.110588886\n\
                 genome4~random_sequence_length_11002	0.11057869\n\
                 genome5~seq2	0\n\
                 genome6~random_sequence_length_11003	0.11056851\n\
                 genome1~random_sequence_length_11000	0.109861754\n\
                 genome1~random_sequence_length_11010	0.110497236\n\
                 genome2~seq1	0\n",
            )
            .succeeds()
            .unwrap()
    }

    #[test]
    fn test_genome_definition_with_bam() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--genome-definition",
                "tests/data/7seqs.definition",
                "-b",
                "tests/data/7seqs.reads_for_seq1_and_seq2.bam",
            ])
            .succeeds()
            .stdout()
            .contains("Genome	7seqs.reads_for_seq1_and_seq2 Relative Abundance (%)\n")
            .stdout()
            .contains("genome2	53.167923\n")
            .stdout()
            .contains("genome5	46.832077\n")
            .unwrap();
    }

    #[test]
    fn test_genome_definition_with_reference() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--genome-definition",
                "tests/data/7seqs.definition",
                "-r",
                "tests/data/7seqs.fna",
                "--interleaved",
                "tests/data/reads_for_seq1_and_seq2.fna",
                "-p",
                "minimap2-sr",
            ])
            .succeeds()
            .stdout()
            .contains("Genome	7seqs.fna/reads_for_seq1_and_seq2.fna Relative Abundance (%)\n")
            .stdout()
            .contains("genome2	53.167923\n")
            .stdout()
            .contains("genome5	46.832077\n")
            .unwrap();
    }

    #[test]
    fn test_some_samples_zero_coverage_genome() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "-s",
                "~",
                "-r",
                "tests/data/7seqs.fna",
                "-1",
                "tests/data/7seqs.reads_for_7.1.fq",
                "tests/data/random.fq",
                "-2",
                "tests/data/7seqs.reads_for_7.2.fq",
                "tests/data/random.fq",
                "-p",
                "minimap2-sr",
            ])
            .succeeds()
            .stdout()
            .is(
                "Genome	7seqs.fna/7seqs.reads_for_7.1.fq Relative Abundance (%)\t\
                          7seqs.fna/random.fq Relative Abundance (%)\n\
                          unmapped	0	100\n\
                          genome1	24.932272	NaN\n\
                          genome2	0	NaN\n\
                          genome3	25.02488	NaN\n\
                          genome4	25.022572	NaN\n\
                          genome5	0	NaN\n\
                          genome6	25.02027	NaN\n",
            )
            .unwrap();
    }

    #[test]
    fn test_make_with_bwa() {
        let td = tempfile::TempDir::new().unwrap();
        Assert::main_binary()
            .with_args(&[
                "make",
                "--mapper",
                "bwa-mem",
                "--coupled",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--reference",
                "tests/data/7seqs.fna.bwa1",
                "--output-directory",
                td.path().to_str().unwrap(),
            ])
            .succeeds()
            .unwrap();
        let bam = td
            .path()
            .join("7seqs.fna.bwa1.reads_for_seq1_and_seq2.1.fq.gz.bam");
        assert!(bam.is_file());
        Assert::command(&["samtools", "view", "-H", bam.to_str().unwrap()])
            .stdout()
            .contains("PN:bwa")
            .unwrap();
    }

    #[test]
    fn test_make_with_bwa_mem2() {
        let td = tempfile::TempDir::new().unwrap();
        Assert::main_binary()
            .with_args(&[
                "make",
                "--mapper",
                "bwa-mem2",
                "--coupled",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--reference",
                "tests/data/7seqs.fna",
                "--output-directory",
                td.path().to_str().unwrap(),
            ])
            .succeeds()
            .unwrap();
        let bam = td
            .path()
            .join("7seqs.fna.reads_for_seq1_and_seq2.1.fq.gz.bam");
        assert!(bam.is_file());
        Assert::command(&["samtools", "view", "-H", bam.to_str().unwrap()])
            .stdout()
            .contains("PN:bwa")
            .unwrap();
    }

    #[test]
    fn test_reference_specified_as_directory_genome() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--mapper",
                "bwa-mem",
                "--coupled",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--reference",
                "tests/data",
                "-x",
                "fna",
                "-s",
                "=",
            ])
            .fails()
            .stderr()
            .contains("should be a file, not e.g. a directory")
            .unwrap();
    }
    #[test]
    fn test_reference_not_existing_contig() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--mapper",
                "bwa-mem",
                "--coupled",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--reference",
                "testsblah",
            ])
            .fails()
            .stderr()
            .contains("does not appear to exist")
            .unwrap();
    }

    #[test]
    fn test_make_with_minimap2() {
        let td = tempfile::TempDir::new().unwrap();
        Assert::main_binary()
            .with_args(&[
                "make",
                "--mapper",
                "minimap2-sr",
                "--coupled",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--reference",
                "tests/data/7seqs.fna",
                "--output-directory",
                td.path().to_str().unwrap(),
            ])
            .succeeds()
            .unwrap();
        let bam = td
            .path()
            .join("7seqs.fna.reads_for_seq1_and_seq2.1.fq.gz.bam");
        assert!(bam.is_file());
        Assert::command(&["samtools", "view", "-H", bam.to_str().unwrap()])
            .stdout()
            .contains("PN:minimap2")
            .unwrap();
    }

    #[test]
    fn test_contig_sparse_rpkm() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "-m",
                "rpkm",
                "reads_per_base",
                "length",
                "count",
                "-b",
                "tests/data/7seqs.fnaVbad_read.bam",
                "--output-format",
                "sparse",
            ])
            .succeeds()
            .stdout()
            .is("Sample	Contig	RPKM	Reads per base	Length	Read Count\n\
                7seqs.fnaVbad_read	genome1~random_sequence_length_11000	0	0	11000	0\n\
                7seqs.fnaVbad_read	genome1~random_sequence_length_11010	0	0	11010	0\n\
                7seqs.fnaVbad_read	genome2~seq1	500000	0.01	1000	10\n\
                7seqs.fnaVbad_read	genome3~random_sequence_length_11001	0	0	11001	0\n\
                7seqs.fnaVbad_read	genome4~random_sequence_length_11002	0	0	11002	0\n\
                7seqs.fnaVbad_read	genome5~seq2	500000	0.01	1000	10\n\
                7seqs.fnaVbad_read	genome6~random_sequence_length_11003	0	0	11003	0\n")
            .unwrap();
    }

    #[test]
    fn test_contig_dense_rpkm() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "-m",
                "rpkm",
                "reads_per_base",
                "length",
                "count",
                "-b",
                "tests/data/7seqs.fnaVbad_read.bam",
            ])
            .succeeds()
            .stdout().is(
                "Contig	7seqs.fnaVbad_read RPKM	7seqs.fnaVbad_read Reads per base	7seqs.fnaVbad_read Length	7seqs.fnaVbad_read Read Count\n\
                genome1~random_sequence_length_11000	0	0	11000	0\n\
                genome1~random_sequence_length_11010	0	0	11010	0\n\
                genome2~seq1	500000	0.01	1000	10\n\
                genome3~random_sequence_length_11001	0	0	11001	0\n\
                genome4~random_sequence_length_11002	0	0	11002	0\n\
                genome5~seq2	500000	0.01	1000	10\n\
                genome6~random_sequence_length_11003	0	0	11003	0\n")
            .unwrap();
    }

    #[test]
    fn test_single_genome_dense_rpkm() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--single-genome",
                "-m",
                "rpkm",
                "reads_per_base",
                "length",
                "count",
                "--min-covered-fraction",
                "0",
                "-b",
                "tests/data/7seqs.fnaVbad_read.bam",
            ])
            .succeeds()
            .stdout().is(
                "Genome	7seqs.fnaVbad_read RPKM	7seqs.fnaVbad_read Reads per base	7seqs.fnaVbad_read Length	7seqs.fnaVbad_read Read Count\n\
                genome1	17538.936	0.00035077872	57016	20\n")
            .unwrap();
    }

    #[test]
    fn test_single_genome_rpkm_min_covered_fraction() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--single-genome",
                "-m",
                "rpkm",
                "-b",
                "tests/data/7seqs.fnaVbad_read.bam",
            ])
            .succeeds()
            .stdout()
            .is("Genome	7seqs.fnaVbad_read RPKM\n\
                genome1	0\n")
            .unwrap();
    }

    #[test]
    fn test_ont_single_sample() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "-m",
                "rpkm",
                "mean",
                "count",
                "-p",
                "minimap2-ont",
                "--single",
                "tests/data/ont.reads.fq.gz",
                "-r",
                "tests/data/ont.ref.fna",
            ])
            .succeeds()
            .stdout().is(
                "Contig	ont.ref.fna/ont.reads.fq.gz RPKM	ont.ref.fna/ont.reads.fq.gz Mean	ont.ref.fna/ont.reads.fq.gz Read Count\n\
                ctg4	1747.7994	0.024660854	5\n\
                ctg5	796.9696	0.0041760243	3\n\
                ctg6	140.38486	0.0021053297	1\n")
            .unwrap();
    }

    #[test]
    fn test_ont_two_samples() {
        // Also tests that -t is being set when minimap2 indexing
        Assert::main_binary()
            .with_args(&[
                "contig",
                "-m",
                "rpkm",
                "mean",
                "count",
                "-p",
                "minimap2-ont",
                "--single",
                "tests/data/ont.reads.fq.gz",
                "tests/data/ont.reads.fq.gz",
                "-r",
                "tests/data/ont.ref.fna",
                "-t",
                "2",
                "-v",
            ])
            .succeeds()
            .stdout()
            .is(
                "Contig	ont.ref.fna/ont.reads.fq.gz RPKM	ont.ref.fna/ont.reads.fq.gz Mean	ont.ref.fna/ont.reads.fq.gz Read Count	ont.ref.fna/ont.reads.fq.gz RPKM	ont.ref.fna/ont.reads.fq.gz Mean	ont.ref.fna/ont.reads.fq.gz Read Count\n\
                ctg4	1747.7994	0.024660854	5	1747.7994	0.024660854	5\n\
                ctg5	796.9696	0.0041760243	3	796.9696	0.0041760243	3\n\
                ctg6	140.38486	0.0021053297	1	140.38486	0.0021053297	1\n")
            .stderr()
            .contains(
                    "Running DB indexing command: \"minimap2\" \"-x\" \"map-ont\" \"-t\" \"2\" \"-d\"")
            .unwrap();
    }

    #[test]
    fn test_pb_two_samples() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "-m",
                "rpkm",
                "mean",
                "count",
                "-p",
                "minimap2-pb",
                "--single",
                "tests/data/ont.reads.fq.gz",
                "tests/data/ont.reads.fq.gz",
                "-r",
                "tests/data/ont.ref.fna",
                "-v",
            ])
            .succeeds()
            .stdout()
            .is(
                "Contig	ont.ref.fna/ont.reads.fq.gz RPKM	ont.ref.fna/ont.reads.fq.gz Mean	ont.ref.fna/ont.reads.fq.gz Read Count	ont.ref.fna/ont.reads.fq.gz RPKM	ont.ref.fna/ont.reads.fq.gz Mean	ont.ref.fna/ont.reads.fq.gz Read Count\n\
                ctg4	1797.7366	0.02386453	4	1797.7366	0.02386453	4\n\
                ctg5	683.11676	0.0035182887	2	683.11676	0.0035182887	2\n\
                ctg6	180.49483	0.0021053297	1	180.49483	0.0021053297	1\n")
            .stderr()
            .contains(
                    "Running DB indexing command: \"minimap2\" \"-x\" \"map-pb\" \"-t\" \"1\" \"-d\"")
            .unwrap();
    }

    #[test]
    fn test_hifi_two_samples() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "-m",
                "rpkm",
                "mean",
                "count",
                "-p",
                "minimap2-hifi",
                "--single",
                "tests/data/ont.reads.fq.gz",
                "tests/data/ont.reads.fq.gz",
                "-r",
                "tests/data/ont.ref.fna",
                "-v",
            ])
            .succeeds()
            .stdout()
            .is(
                "Contig	ont.ref.fna/ont.reads.fq.gz RPKM	ont.ref.fna/ont.reads.fq.gz Mean	ont.ref.fna/ont.reads.fq.gz Read Count	ont.ref.fna/ont.reads.fq.gz RPKM	ont.ref.fna/ont.reads.fq.gz Mean	ont.ref.fna/ont.reads.fq.gz Read Count\n\
                ctg4	1887.6234	0.020537598	3	1887.6234	0.020537598	3\n\
                ctg5	478.18173	0.0026476856	1	478.18173	0.0026476856	1\n\
                ctg6	252.69275	0.002099011	1	252.69275	0.002099011	1\n")
            .stderr()
            .contains(
                    "Running DB indexing command: \"minimap2\" \"-x\" \"map-hifi\" \"-t\" \"1\" \"-d\"")
            .unwrap();
    }

    #[test]
    fn test_minimap2_no_preset_with_params() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "-m",
                "rpkm",
                "mean",
                "count",
                "-p",
                "minimap2-no-preset",
                "--single",
                "tests/data/ont.reads.fq.gz",
                "-r",
                "tests/data/ont.ref.fna",
                "-v",
                "--minimap2-parameters",
                "-A 20"
            ])
            .succeeds()
            .stdout()
            .is(
                "Contig	ont.ref.fna/ont.reads.fq.gz RPKM	ont.ref.fna/ont.reads.fq.gz Mean	ont.ref.fna/ont.reads.fq.gz Read Count\n\
                ctg4	2097.3594	0.067892104	6\n\
                ctg5	531.31305	0.010246328	2\n\
                ctg6	140.38486	0.0021596688	1\n")
            .stderr()
            .contains("-A 20 -t 1")
            .unwrap();
    }

    #[test]
    fn test_pregenerated_minimap2_index() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--mapper",
                "minimap2-sr",
                "-m",
                "rpkm",
                "mean",
                "count",
                "--coupled",
                "tests/data/bad_read.1.fq",
                "tests/data/bad_read.2.fq",
                "-r",
                "tests/data/7seqs.fna.mmi",
                "-v",
                "--minimap2-reference-is-index",
            ])
            .succeeds()
            .stdout()
            .is(
                "Contig	7seqs.fna.mmi/bad_read.1.fq RPKM	7seqs.fna.mmi/bad_read.1.fq Mean	7seqs.fna.mmi/bad_read.1.fq Read Count
genome1~random_sequence_length_11000	0	0	0
genome1~random_sequence_length_11010	0	0	0
genome2~seq1	500000	1.6764706	10
genome3~random_sequence_length_11001	0	0	0
genome4~random_sequence_length_11002	0	0	0
genome5~seq2	500000	1.6764706	10
genome6~random_sequence_length_11003	0	0	0
")
            .stderr()
            .contains(
                    "Minimap2 uses mapping parameters defined when the index was created, not parameters defined when mapping")
            .unwrap();
    }

    #[test]
    fn test_genome_narrowing_rochelles_bug() {
        // This was an issue where samtools sort was running out of memory, so
        // starting to read the BAM failed, but coverm failed ungracefully.
        // Fixed in 4d02762a8b9f830c0b081c86b44a642ce9617c48. Test commented out
        // for posterity.

        // Assert::main_binary()
        //     .with_args(&[
        //         "genome",
        //         "-v",
        //         "-t",
        //         "2000", // many threads means sort asks for too much mem
        //         "--coupled",
        //         "tests/data/bad_read.1.fq",
        //         "tests/data/bad_read.2.fq",
        //         "tests/data/bad_read.1.fq",
        //         "tests/data/bad_read.2.fq",
        //         "-s",
        //         "q",
        //         "--min-read-aligned-length",
        //         "70",
        //         "--min-read-percent-identity",
        //         "0.97",
        //         "--min-covered-fraction",
        //         "0",
        //         "-m",
        //         "count",
        //         "--bam-file-cache-directory",
        //         "/tmp/bam_files",
        //         "-r",
        //         "tests/data/2seqs.fasta",
        //     ]).succeeds().unwrap();
    }

    #[test]
    fn test_genome_all_methods() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--output-format",
                "sparse",
                "-b",
                "tests/data/7seqs.fnaVbad_read.bam",
                "--genome-fasta-directory",
                "tests/data/genomes_dir_7seqs/",
                "--genome-fasta-extension", "fasta",
                "-t", "5",
                "--methods", "covered_bases", "covered_fraction", "mean", "variance", "trimmed_mean", "rpkm", "relative_abundance", "length", 
                "--min-covered-fraction", "0"
            ])
            .succeeds()
            .stdout()
            .satisfies(|observed| assert_equal_table(
                "Sample	Genome	Covered Bases	Covered Fraction	Mean	Variance	Trimmed Mean	RPKM	Relative Abundance (%)	Length\n\
                7seqs.fnaVbad_read	unmapped	NA	NA	NA	NA	NA	NA	0	NA\n\
                7seqs.fnaVbad_read	genome2	899	0.899	1.6764706	0.51357985	1.6788511	500000	50	1000\n\
                7seqs.fnaVbad_read	genome6	0	0	0	0	0	0	0	11003\n\
                7seqs.fnaVbad_read	genome4	0	0	0	0	0	0	0	11002\n\
                7seqs.fnaVbad_read	genome3	0	0	0	0	0	0	0	11001\n\
                7seqs.fnaVbad_read	genome5	900	0.9	1.6764706	0.51357985	1.6788511	500000	50	1000\n\
                7seqs.fnaVbad_read	genome1	0	0	0	0	0	0	0	22010\n",
                observed
            ), "table incorrect")
            .unwrap();
    }

    #[test]
    fn test_dereplicate() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--genome-fasta-files",
                "tests/data/set1/1mbp.fna",
                "tests/data/set1/500kb.fna",
                "-t",
                "5",
                "--methods",
                "covered_fraction",
                "--min-covered-fraction",
                "0",
                "--dereplicate",
                "--single",
                "tests/data/set1/1read.actually_fasta.fq",
                "-p",
                "minimap2-sr",
            ])
            .succeeds()
            .stdout()
            .is("Genome	1read.actually_fasta.fq Covered Fraction\n\
                1mbp	0.00232\n")
            .unwrap();
    }

    #[test]
    fn test_dereplication_help_uses_prefixed_names() {
        // Galah's help text cross-references other arguments by name. These must
        // be CoverM's prefixed names, not galah's own.
        for subcommand in ["genome", "makedb"] {
            let output = std::process::Command::new(coverm_bin())
                .args([subcommand, "--full-help-roff"])
                .output()
                .unwrap();
            assert!(output.status.success());
            // ROFF escapes hyphens
            let help = String::from_utf8(output.stdout)
                .unwrap()
                .replace("\\-", "-");
            for galah_name in [
                "--small-contigs",
                "--large-contigs",
                "--min-aligned-fraction",
                "--reference-genomes",
                "--reference-genomes-list",
                "--cluster-contigs",
            ] {
                assert!(
                    !help.contains(galah_name),
                    "{} help refers to galah-style {}",
                    subcommand,
                    galah_name
                );
            }
            assert!(help
                .contains("either --dereplication-small-contigs or --dereplication-large-contigs"));
            assert!(help.contains("--dereplication-aligned-fraction"));
        }
    }

    #[test]
    fn test_dereplication_small_contigs_requires_cluster_contigs() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--genome-fasta-files",
                "tests/data/set1/1mbp.fna",
                "--single",
                "tests/data/set1/1read.actually_fasta.fq",
                "--dereplicate",
                "--dereplication-small-contigs",
            ])
            .fails()
            .stderr()
            .contains("--dereplication-cluster-contigs")
            .unwrap();
    }

    #[test]
    fn test_dereplicate_output_clusters() {
        let tf_clusters: tempfile::NamedTempFile = tempfile::NamedTempFile::new().unwrap();
        let t_clusters = tf_clusters.path().to_str().unwrap();

        let tf_reps: tempfile::NamedTempFile = tempfile::NamedTempFile::new().unwrap();
        let t_reps = tf_reps.path().to_str().unwrap();

        let td_symlink = tempfile::TempDir::new().unwrap();
        let td_copy = tempfile::TempDir::new().unwrap();

        Assert::main_binary()
            .with_args(&[
                "genome",
                "--genome-fasta-files",
                "tests/data/set1/1mbp.fna",
                "tests/data/set1/500kb.fna",
                "-t",
                "5",
                "--methods",
                "covered_fraction",
                "--min-covered-fraction",
                "0",
                "--dereplicate",
                "--single",
                "tests/data/set1/1read.actually_fasta.fq",
                "--dereplication-output-cluster-definition",
                t_clusters,
                "--dereplication-output-representative-fasta-directory",
                td_symlink.path().to_str().unwrap(),
                "--dereplication-output-representative-fasta-directory-copy",
                td_copy.path().to_str().unwrap(),
                "--dereplication-output-representative-list",
                t_reps,
                "-p",
                "minimap2-sr",
            ])
            .succeeds()
            .stdout()
            .is("Genome	1read.actually_fasta.fq Covered Fraction\n\
                1mbp	0.00232\n")
            .unwrap();

        let mut s: String = "".to_string();
        std::fs::File::open(t_clusters)
            .unwrap()
            .read_to_string(&mut s)
            .unwrap();
        assert_eq!(
            "tests/data/set1/1mbp.fna	tests/data/set1/1mbp.fna\n\
                tests/data/set1/1mbp.fna	tests/data/set1/500kb.fna\n",
            s
        );

        let mut s2: String = "".to_string();
        std::fs::File::open(t_reps)
            .unwrap()
            .read_to_string(&mut s2)
            .unwrap();
        assert_eq!("tests/data/set1/1mbp.fna\n", s2);

        let out = td_symlink.path().join("1mbp.fna");
        assert!(out.exists());
        assert!(std::fs::symlink_metadata(out)
            .unwrap()
            .file_type()
            .is_symlink());
        assert!(!td_symlink.path().join("500kbp.fna").exists());

        let out2 = td_copy.path().join("1mbp.fna");
        assert!(out2.exists());
        assert!(!std::fs::symlink_metadata(out2)
            .unwrap()
            .file_type()
            .is_symlink());
        assert!(!td_symlink.path().join("500kbp.fna").exists());
    }

    #[test]
    fn test_dereplicate_checkm_ordering() {
        // 500kb specified first, should show up
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--genome-fasta-files",
                "tests/data/set1/500kb.fna",
                "tests/data/set1/1mbp.fna",
                "-t",
                "5",
                "--methods",
                "covered_fraction",
                "--min-covered-fraction",
                "0",
                "--dereplicate",
                "--single",
                "tests/data/set1/1read.actually_fasta.fq",
                "-p",
                "minimap2-sr",
            ])
            .succeeds()
            .stdout()
            .is("Genome	1read.actually_fasta.fq Covered Fraction\n\
                500kb	0.00464\n")
            .unwrap();

        // 500kb specified first, but checkm specified so should be second
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--genome-fasta-files",
                "tests/data/set1/500kb.fna",
                "tests/data/set1/1mbp.fna",
                "-t",
                "5",
                "--methods",
                "covered_fraction",
                "--min-covered-fraction",
                "0",
                "--dereplicate",
                "--checkm-tab-table",
                "tests/data/set1/checkm.tsv",
                "--single",
                "tests/data/set1/1read.actually_fasta.fq",
                "-p",
                "minimap2-sr",
            ])
            .succeeds()
            .stdout()
            .is("Genome	1read.actually_fasta.fq Covered Fraction\n\
                1mbp	0.00232\n")
            .unwrap();
    }

    #[test]
    fn test_dereplicate_genome_info_ordering() {
        // 500kb specified first, should show up
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--genome-fasta-files",
                "tests/data/set1/500kb.fna",
                "tests/data/set1/1mbp.fna",
                "-t",
                "5",
                "--methods",
                "covered_fraction",
                "--min-covered-fraction",
                "0",
                "--dereplicate",
                "--single",
                "tests/data/set1/1read.actually_fasta.fq",
                "-p",
                "minimap2-sr",
            ])
            .succeeds()
            .stdout()
            .is("Genome	1read.actually_fasta.fq Covered Fraction\n\
                500kb	0.00464\n")
            .unwrap();

        // 500kb specified first, but checkm specified so should be second
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--genome-fasta-files",
                "tests/data/set1/500kb.fna",
                "tests/data/set1/1mbp.fna",
                "-t",
                "5",
                "--methods",
                "covered_fraction",
                "--min-covered-fraction",
                "0",
                "--dereplicate",
                "--genome-info",
                "tests/data/set1/genomeInfo.csv",
                "--single",
                "tests/data/set1/1read.actually_fasta.fq",
                "-p",
                "minimap2-sr",
            ])
            .succeeds()
            .stdout()
            .is("Genome	1read.actually_fasta.fq Covered Fraction\n\
                1mbp	0.00232\n")
            .unwrap();
    }

    #[test]
    fn test_genome_fasta_list() {
        let mut tf: tempfile::NamedTempFile = tempfile::NamedTempFile::new().unwrap();

        writeln!(tf, "tests/data/set1/500kb.fna").unwrap();
        writeln!(tf, "tests/data/set1/1mbp.fna").unwrap();
        tf.flush().unwrap();
        let t = tf.path().to_str().unwrap();

        Assert::main_binary()
            .with_args(&[
                "genome",
                "--genome-fasta-list",
                t,
                "-t",
                "5",
                "--methods",
                "covered_fraction",
                "--min-covered-fraction",
                "0",
                "--single",
                "tests/data/set1/1read.actually_fasta.fq",
                "-p",
                "minimap2-sr",
            ])
            .succeeds()
            .stdout()
            .satisfies(
                |observed| {
                    assert_equal_table(
                        "Genome	1read.actually_fasta.fq Covered Fraction\n\
                500kb	0\n\
                1mbp	0.00232\n",
                        observed,
                    )
                },
                "table incorrect",
            )
            .unwrap();
    }

    #[test]
    fn test_contig_unsorted_bam_file() {
        Assert::main_binary()
            .with_args(&["contig", "-b", "tests/data/2seqs.bad_read.1.unsorted.bam"])
            .fails()
            .stderr()
            .contains("BAM file appears to be unsorted")
            .unwrap();
    }

    #[test]
    fn test_genome_separator_mode_unsorted_bam_file() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "-s",
                "e",
                "-b",
                "tests/data/2seqs.bad_read.1.unsorted.bam",
            ])
            .fails()
            .stderr()
            .contains("BAM file appears to be unsorted")
            .unwrap();
    }

    #[test]
    fn test_genome_named_contigs_mode_unsorted_bam_file() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--genome-fasta-directory",
                "tests/data/genomes_dir",
                "-b",
                "tests/data/2seqs.bad_read.1.unsorted.bam",
            ])
            .fails()
            .stderr()
            .contains("BAM file appears to be unsorted")
            .unwrap();
    }

    #[test]
    fn test_no_zeros_bug1() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "-c",
                "tests/data/rhys_bug/20120700_S3D.head100000.1.fq.gz",
                "tests/data/rhys_bug/20120700_S3D.head100000.2.fq.gz",
                "--genome-fasta-files",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.10.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.12.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.15.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.16.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.34.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.3.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.5.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.7.fna",
                "-t",
                "8",
                "-m",
                "mean",
                "covered_fraction",
                "--min-covered-fraction",
                "0.05",
                "--exclude-supplementary",
                "-p",
                "minimap2-sr",
            ])
            .succeeds()
            .stdout()
            .satisfies(
                |observed| {
                    assert_equal_table_approx(
                        "Genome	20120700_S3D.head100000.1.fq.gz Mean	20120700_S3D.head100000.1.fq.gz Covered Fraction\n\
                        73.20120700_S3D.10\t0.071023874\t0.06777273\n73.20120700_S3D.12\t0\t0\n73.20120700_S3D.15\t0\t0\n73.20120700_S3D.16\t0\t0\n73.20120700_S3D.34\t0.06653676\t0.0630154\n73.20120700_S3D.3\t0\t0\n73.20120700_S3D.5\t0.1341526\t0.123165175\n73.20120700_S3D.7\t0.100108385\t0.093486056\n\
                        ",
                        observed,
                    )
                },
                "table incorrect",
            )
            .unwrap();
    }

    #[test]
    fn test_no_zeros_bug1_minimap2() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--mapper",
                "minimap2-sr",
                "-c",
                "tests/data/rhys_bug/20120700_S3D.head100000.1.fq.gz",
                "tests/data/rhys_bug/20120700_S3D.head100000.2.fq.gz",
                "--genome-fasta-files",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.10.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.12.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.15.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.16.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.34.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.3.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.5.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.7.fna",
                "-t",
                "8",
                "-m",
                "mean",
                "covered_fraction",
                "--min-covered-fraction",
                "0.05",
                "--exclude-supplementary",
            ])
            .succeeds()
            .stdout()
            .satisfies(
                |observed| {
                    assert_equal_table_approx(
                        "Genome	20120700_S3D.head100000.1.fq.gz Mean	20120700_S3D.head100000.1.fq.gz Covered Fraction\n\
                        73.20120700_S3D.10\t0.071023874\t0.06777273\n73.20120700_S3D.12\t0\t0\n73.20120700_S3D.15\t0\t0\n73.20120700_S3D.16\t0\t0\n73.20120700_S3D.3\t0\t0\n73.20120700_S3D.34\t0.06653676\t0.0630154\n73.20120700_S3D.5\t0.1341526\t0.123165175\n73.20120700_S3D.7\t0.100108385\t0.093486056\n\
                        ",
                        observed,
                    )
                },
                "table incorrect",
            )
            .unwrap();
    }

    #[test]
    fn test_no_zeros_bug2() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--mapper",
                "minimap2-sr",
                "-c",
                "tests/data/rhys_bug/20120700_S3D.head100000.1.fq.gz",
                "tests/data/rhys_bug/20120700_S3D.head100000.2.fq.gz",
                "--genome-fasta-files",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.10.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.12.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.15.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.16.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.34.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.3.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.5.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.7.fna",
                "-t",
                "8",
                "--no-zeros",
                "-m",
                "mean",
                "covered_fraction",
                "--min-covered-fraction",
                "0.05",
                "--exclude-supplementary",
            ])
            .succeeds()
            .stdout()
            .satisfies(
                |observed| {
                    assert_equal_table_approx(
                        "Genome	20120700_S3D.head100000.1.fq.gz Mean	20120700_S3D.head100000.1.fq.gz Covered Fraction\n\
                        73.20120700_S3D.10\t0.071023874\t0.06777273\n73.20120700_S3D.34\t0.06653676\t0.0630154\n73.20120700_S3D.5\t0.1341526\t0.123165175\n73.20120700_S3D.7\t0.100108385\t0.093486056\n",
                        observed,
                    )
                },
                "table incorrect",
            )
            .unwrap();
    }

    #[test]
    fn test_no_zeros_bug3() {
        Assert::main_binary()
        .with_args(&[
            "genome",
            "--mapper",
            "minimap2-sr",
            "-c",
            "tests/data/rhys_bug/20120700_S3D.head100000.1.fq.gz",
            "tests/data/rhys_bug/20120700_S3D.head100000.2.fq.gz",
            "--genome-fasta-files",
            "tests/data/rhys_bug/genomes/73.20120700_S3D.10.fna",
            "tests/data/rhys_bug/genomes/73.20120700_S3D.12.fna",
            "tests/data/rhys_bug/genomes/73.20120700_S3D.15.fna",
            "tests/data/rhys_bug/genomes/73.20120700_S3D.16.fna",
            "tests/data/rhys_bug/genomes/73.20120700_S3D.34.fna",
            "tests/data/rhys_bug/genomes/73.20120700_S3D.3.fna",
            "tests/data/rhys_bug/genomes/73.20120700_S3D.5.fna",
            "tests/data/rhys_bug/genomes/73.20120700_S3D.7.fna",
            "-t",
            "8",
            "--no-zeros",
            "-m",
            "mean",
            "covered_fraction",
            "--min-covered-fraction",
            "0.03",
            "--exclude-supplementary",
        ])
        .succeeds()
        .stdout()
        .satisfies(
            |observed| {
                assert_equal_table_approx(
                    "Genome	20120700_S3D.head100000.1.fq.gz Mean	20120700_S3D.head100000.1.fq.gz Covered Fraction\n\
                    73.20120700_S3D.10\t0.071023874\t0.06777273\n73.20120700_S3D.15\t0.03561887\t0.034370355\n73.20120700_S3D.16\t0.032864396\t0.031665392\n73.20120700_S3D.3\t0.036180563\t0.03499215\n73.20120700_S3D.34\t0.06653676\t0.0630154\n73.20120700_S3D.5\t0.1341526\t0.123165175\n73.20120700_S3D.7\t0.100108385\t0.093486056\n\
                    ",
                    observed,
                )
            },
            "table incorrect",
        )
        .unwrap();
    }

    #[test]
    fn test_no_zeros_bug4() {
        Assert::main_binary()
        .with_args(&[
            "genome",
            "--mapper",
            "minimap2-sr",
            "-c",
            "tests/data/rhys_bug/20120700_S3D.head100000.1.fq.gz",
            "tests/data/rhys_bug/20120700_S3D.head100000.2.fq.gz",
            "--genome-fasta-files",
            "tests/data/rhys_bug/genomes/73.20120700_S3D.10.fna",
            "tests/data/rhys_bug/genomes/73.20120700_S3D.12.fna",
            "tests/data/rhys_bug/genomes/73.20120700_S3D.15.fna",
            "tests/data/rhys_bug/genomes/73.20120700_S3D.16.fna",
            "tests/data/rhys_bug/genomes/73.20120700_S3D.34.fna",
            "tests/data/rhys_bug/genomes/73.20120700_S3D.3.fna",
            "tests/data/rhys_bug/genomes/73.20120700_S3D.5.fna",
            "tests/data/rhys_bug/genomes/73.20120700_S3D.7.fna",
            "-t",
            "8",
            //"--no-zeros",
            "-m",
            "mean",
            "covered_fraction",
            "--min-covered-fraction",
            "0.03",
            "--exclude-supplementary",
        ])
        .succeeds()
        .stdout()
        .satisfies(
            |observed| {
                assert_equal_table_approx(
                    "Genome	20120700_S3D.head100000.1.fq.gz Mean	20120700_S3D.head100000.1.fq.gz Covered Fraction\n\
                    73.20120700_S3D.10\t0.071023874\t0.06777273\n73.20120700_S3D.12\t0\t0\n73.20120700_S3D.15\t0.03561887\t0.034370355\n73.20120700_S3D.16\t0.032864396\t0.031665392\n73.20120700_S3D.3\t0.036180563\t0.03499215\n73.20120700_S3D.34\t0.06653676\t0.0630154\n73.20120700_S3D.5\t0.1341526\t0.123165175\n73.20120700_S3D.7\t0.100108385\t0.093486056\n\
                    ",
                    observed,
                )
            },
            "table incorrect",
        )
        .unwrap();
    }

    #[test]
    fn test_contig_output_file_strobealign() {
        let tf: tempfile::NamedTempFile = tempfile::NamedTempFile::new().unwrap();
        let t = tf.path().to_str().unwrap();

        Assert::main_binary()
            .with_args(&[
                "contig",
                "--contig-end-exclusion",
                "0",
                "-r",
                "tests/data/2seqs.fasta",
                "--output-format",
                "sparse",
                "--interleaved",
                "tests/data/bad_reads.interleaved.fq",
                "-o",
                t,
            ])
            .succeeds()
            .stdout()
            .is("")
            .unwrap();

        assert_eq!(
            "Sample\tContig\tMean\n\
            2seqs.fasta/bad_reads.interleaved.fq\tseq1\t0.895\n\
            2seqs.fasta/bad_reads.interleaved.fq\tseq2\t0\n",
            std::fs::read_to_string(tf.path()).unwrap()
        )
    }

    #[test]
    fn test_contig_output_file_minimap2() {
        let tf: tempfile::NamedTempFile = tempfile::NamedTempFile::new().unwrap();
        let t = tf.path().to_str().unwrap();

        Assert::main_binary()
            .with_args(&[
                "contig",
                "--contig-end-exclusion",
                "0",
                "--mapper",
                "minimap2-sr",
                "-r",
                "tests/data/2seqs.fasta",
                "--output-format",
                "sparse",
                "--interleaved",
                "tests/data/bad_reads.interleaved.fq",
                "-o",
                t,
            ])
            .succeeds()
            .stdout()
            .is("")
            .unwrap();

        assert_eq!(
            "Sample\tContig\tMean\n\
            2seqs.fasta/bad_reads.interleaved.fq\tseq1\t0.899\n\
            2seqs.fasta/bad_reads.interleaved.fq\tseq2\t0\n",
            std::fs::read_to_string(tf.path()).unwrap()
        )
    }

    #[test]
    fn test_autoconcatenation_with_clashing() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "-m",
                "mean",
                "--genome-fasta-files",
                "tests/data/contig_name_clashing/genome1.fna",
                "tests/data/contig_name_clashing/genome2.fna",
                "tests/data/contig_name_clashing/genome3.fna",
                "--coupled",
                "tests/data/contig_name_clashing/reads_for_genome2.1.fa",
                "tests/data/contig_name_clashing/reads_for_genome2.2.fa",
                "-p",
                "minimap2-sr",
            ])
            .succeeds()
            .stdout()
            .is("Genome	reads_for_genome2.1.fa Mean\n\
            genome1	0\n\
            genome2	4.8142858\n\
            genome3	0\n\
            ")
            .unwrap();
    }

    #[test]
    fn test_clashing_contig_names_with_reference_specified() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "-m",
                "mean",
                "--genome-fasta-files",
                "tests/data/contig_name_clashing/genome1.fna",
                "tests/data/contig_name_clashing/genome2.fna",
                "tests/data/contig_name_clashing/genome3.fna",
                "--reference",
                "tests/data/contig_name_clashing/bad_reference.fna",
                "--coupled",
                "tests/data/contig_name_clashing/reads_for_genome2.1.fa",
                "tests/data/contig_name_clashing/reads_for_genome2.2.fa",
                "-p",
                "minimap2-sr",
            ])
            .fails()
            .stderr()
            .contains(
                "The contig 'random_sequence_length_500_1' has been assigned to multiple genomes",
            )
            .unwrap();
    }

    #[test]
    fn test_tpm_contig_sparse() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--output-format",
                "sparse",
                "-m",
                "mean",
                "tpm",
                "-b",
                "tests/data/tpm_test.bam",
            ])
            .succeeds()
            .stdout()
            .is("Sample	Contig	Mean	TPM\n\
                tpm_test	genome1~random_sequence_length_11000	0	0\n\
                tpm_test	genome1~random_sequence_length_11010	0	0\n\
                tpm_test	genome2~seq1	1.5882353	900000.0357627869\n\
                tpm_test	genome3~random_sequence_length_11001	0	0\n\
                tpm_test	genome4~random_sequence_length_11002	0	0\n\
                tpm_test	genome5~seq2	0.14467005	99999.99403953552\n\
                tpm_test	genome6~random_sequence_length_11003	0	0\n")
            .unwrap();
    }

    #[test]
    fn test_tpm_contig_dense() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "-m",
                "mean",
                "tpm",
                "-b",
                "tests/data/tpm_test.bam",
            ])
            .succeeds()
            .stdout()
            .is("Contig	tpm_test Mean	tpm_test TPM\n\
                genome1~random_sequence_length_11000	0	0\n\
                genome1~random_sequence_length_11010	0	0\n\
                genome2~seq1	1.5882353	900000.06\n\
                genome3~random_sequence_length_11001	0	0\n\
                genome4~random_sequence_length_11002	0	0\n\
                genome5~seq2	0.14467005	99999.99\n\
                genome6~random_sequence_length_11003	0	0\n")
            .unwrap();
    }

    #[test]
    fn test_tpm_genome_sparse() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--output-format",
                "sparse",
                "-m",
                "mean",
                "tpm",
                "-b",
                "tests/data/tpm_test.bam",
                "-s",
                "~",
                "--min-covered-fraction",
                "0",
            ])
            .succeeds()
            .stdout()
            .is("Sample	Genome	Mean	TPM\n\
                tpm_test	genome1	0	0\n\
                tpm_test	genome2	1.5882353	900000.0357627869\n\
                tpm_test	genome3	0	0\n\
                tpm_test	genome4	0	0\n\
                tpm_test	genome5	0.14467005	99999.99403953552\n\
                tpm_test	genome6	0	0\n")
            .unwrap();
    }

    #[test]
    fn test_tpm_genome_dense() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "-m",
                "mean",
                "tpm",
                "-b",
                "tests/data/tpm_test.bam",
                "-s",
                "~",
                "--min-covered-fraction",
                "0",
            ])
            .succeeds()
            .stdout()
            .is("Genome	tpm_test Mean	tpm_test TPM\n\
            genome1	0	0\n\
            genome2	1.5882353	900000.06\n\
            genome3	0	0\n\
            genome4	0	0\n\
            genome5	0.14467005	99999.99\n\
            genome6	0	0\n")
            .unwrap();
    }

    #[test]
    fn test_mismatched_read_pairs() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--mapper",
                "minimap2-sr",
                "-m",
                "mean",
                "tpm",
                "-c",
                "tests/data/bad_read.1.fa",
                "tests/data/7seqs.fna",
                "-r",
                "tests/data/7seqs.fna",
                "--single-genome",
            ])
            .fails()
            .stderr()
            .contains("Not continuing since when input file pairs have unequal numbers of reads")
            .unwrap();
    }

    #[test]
    fn test_single_genome_no_exclude_supplementary() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "-m",
                "count",
                "-b",
                "tests/data/2seqs.bad_read.1.with_supplementary.bam",
                "--single-genome",
                "--min-covered-fraction",
                "0",
            ])
            .succeeds()
            .stdout()
            // We only count a supplementary alignment once in read count
            .is("Genome	2seqs.bad_read.1.with_supplementary Read Count\n\
            genome1	20\n")
            .unwrap();
    }

    #[test]
    fn test_genome_fasta_files_no_exclude_supplementary() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "-m",
                "relative_abundance",
                "count",
                "covered_bases",
                "-b",
                "tests/data/2seqs.bad_read.1.with_supplementary.bam",
                "--genome-fasta-files",
                "tests/data/2seqs.fasta",
                "--min-covered-fraction",
                "0",
            ])
            .succeeds()
            .stdout()
            // The supplementary alignment covers bases, but its read is counted
            // once
            .is("Genome\t2seqs.bad_read.1.with_supplementary Relative Abundance (%)\t2seqs.bad_read.1.with_supplementary Read Count\t2seqs.bad_read.1.with_supplementary Covered Bases\n\
            unmapped\t0\tNA\tNA\n\
            2seqs\t100\t20\t1799\n")
            .stderr()
            .contains("found 20 reads mapped out of 20 total (100.00%)")
            .unwrap();
    }

    #[test]
    fn test_genome_fasta_files_exclude_supplementary() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "-m",
                "relative_abundance",
                "count",
                "mean",
                "-b",
                "tests/data/2seqs.bad_read.1.with_supplementary.bam",
                "--genome-fasta-files",
                "tests/data/2seqs.fasta",
                "--exclude-supplementary",
                "--min-covered-fraction",
                "0",
            ])
            .succeeds()
            .stdout()
            // Same count as without the flag, but lower mean coverage (1.7205882 without)
            .is("Genome\t2seqs.bad_read.1.with_supplementary Relative Abundance (%)\t2seqs.bad_read.1.with_supplementary Read Count\t2seqs.bad_read.1.with_supplementary Mean\n\
            unmapped\t0\tNA\tNA\n\
            2seqs\t100\t20\t1.6764706\n")
            .unwrap();
    }

    #[test]
    fn test_genome_fasta_files_include_secondary() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "-m",
                "relative_abundance",
                "count",
                "mean",
                "anir",
                "-b",
                "tests/data/2seqs.bad_read.1.with_secondary.bam",
                "--genome-fasta-files",
                "tests/data/2seqs.fasta",
                "--include-secondary",
                "--min-covered-fraction",
                "0",
            ])
            .succeeds()
            .stdout()
            // The secondary alignment adds coverage, but not to read count or ANIr
            .is("Genome\t2seqs.bad_read.1.with_secondary Relative Abundance (%)\t2seqs.bad_read.1.with_secondary Read Count\t2seqs.bad_read.1.with_secondary Mean\t2seqs.bad_read.1.with_secondary ANIr\n\
            unmapped\t0\tNA\tNA\tNA\n\
            2seqs\t100\t20\t1.7205882\t0.999\n")
            .unwrap();
    }

    #[test]
    fn test_single_genome_include_secondary() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "-m",
                "relative_abundance",
                "count",
                "mean",
                "anir",
                "-b",
                "tests/data/2seqs.bad_read.1.with_secondary.bam",
                "--single-genome",
                "--include-secondary",
                "--min-covered-fraction",
                "0",
            ])
            .succeeds()
            .stdout()
            // The secondary alignment adds coverage, but not to read count or ANIr
            .is("Genome\t2seqs.bad_read.1.with_secondary Relative Abundance (%)\t2seqs.bad_read.1.with_secondary Read Count\t2seqs.bad_read.1.with_secondary Mean\t2seqs.bad_read.1.with_secondary ANIr\n\
            unmapped\t0\tNA\tNA\tNA\n\
            genome1\t100\t20\t1.7205882\t0.999\n")
            .unwrap();
    }

    #[test]
    fn test_genomes_and_contigs_with_supplementary_strobealign() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "-m",
                "mean",
                "covered_fraction",
                "count",
                "--genome-fasta-files",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.10.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.12.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.15.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.16.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.34.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.3.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.5.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.7.fna",
                "-c",
                "tests/data/rhys_bug/20120700_S3D.stray_read1.1.fq",
                "tests/data/rhys_bug/20120700_S3D.stray_read1.2.fq",
                "--min-covered-fraction",
                "0",
            ])
            .succeeds()
            .stdout()
            .satisfies(
                |observed| {
                    assert_equal_table(
                        "Genome	20120700_S3D.stray_read1.1.fq Mean	20120700_S3D.stray_read1.1.fq Covered Fraction	20120700_S3D.stray_read1.1.fq Read Count\n\
                        73.20120700_S3D.10	0.000008399416	0.000024585164	2\n\
                        73.20120700_S3D.12	0	0	0\n\
                        73.20120700_S3D.15	0	0	0\n\
                        73.20120700_S3D.16	0	0	0\n\
                        73.20120700_S3D.34	0	0	0\n\
                        73.20120700_S3D.3	0	0	0\n\
                        73.20120700_S3D.5	0.000043860742	0.000043714655	2\n\
                        73.20120700_S3D.7	0	0	0\n\
                        ",
                        observed,
                    )
                },
                "table incorrect",
            )
            .stderr()
            .contains("found 4 reads mapped out of 4 total (100.00%)")
            .unwrap();
    }

    #[test]
    fn test_genomes_and_contigs_with_supplementary_minimap2() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--mapper",
                "minimap2-sr",
                "-m",
                "mean",
                "covered_fraction",
                "count",
                "--genome-fasta-files",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.10.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.12.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.15.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.16.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.34.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.3.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.5.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.7.fna",
                "-c",
                "tests/data/rhys_bug/20120700_S3D.stray_read1.1.fq",
                "tests/data/rhys_bug/20120700_S3D.stray_read1.2.fq",
                "--min-covered-fraction",
                "0",
            ])
            .succeeds()
            .stdout()
            .satisfies(
                |observed| {
                    assert_equal_table(
                        "Genome	20120700_S3D.stray_read1.1.fq Mean	20120700_S3D.stray_read1.1.fq Covered Fraction	20120700_S3D.stray_read1.1.fq Read Count\n\
                        73.20120700_S3D.10	0.000022701126	0.00003879494	2\n\
                        73.20120700_S3D.12	0	0	0\n\
                        73.20120700_S3D.15	0	0	0\n\
                        73.20120700_S3D.16	0	0	0\n\
                        73.20120700_S3D.34	0	0	0\n\
                        73.20120700_S3D.3	0	0	0\n\
                        73.20120700_S3D.5	0.000043860742	0.000043714655	2\n\
                        73.20120700_S3D.7	0	0	0\n\
                        ",
                        observed,
                    )
                },
                "table incorrect",
            )
            .stderr()
            .contains("found 4 reads mapped out of 4 total (100.00%)")
            .unwrap();
    }

    #[test]
    fn test_genomes_and_contigs_without_supplementary() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "-m",
                "mean",
                "covered_fraction",
                "count",
                "--genome-fasta-files",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.10.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.12.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.15.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.16.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.34.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.3.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.5.fna",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.7.fna",
                "-c",
                "tests/data/rhys_bug/20120700_S3D.stray_read1.1.fq",
                "tests/data/rhys_bug/20120700_S3D.stray_read1.2.fq",
                "--min-covered-fraction",
                "0",
                "--exclude-supplementary",
                "-p",
                "minimap2-sr",
            ])
            .succeeds()
            .stdout()
            .satisfies(
                |observed| {
                    assert_equal_table(
                        "Genome	20120700_S3D.stray_read1.1.fq Mean	20120700_S3D.stray_read1.1.fq Covered Fraction	20120700_S3D.stray_read1.1.fq Read Count\n\
                        73.20120700_S3D.10	0.000008399416	0.000024585164	2\n\
                        73.20120700_S3D.12	0	0	0\n\
                        73.20120700_S3D.15	0	0	0\n\
                        73.20120700_S3D.16	0	0	0\n\
                        73.20120700_S3D.34	0	0	0\n\
                        73.20120700_S3D.3	0	0	0\n\
                        73.20120700_S3D.5	0.000043860742	0.000043714655	2\n\
                        73.20120700_S3D.7	0	0	0\n\
                        ",
                        observed,
                    )
                },
                "table incorrect",
            )
            .stderr()
            .contains("found 4 reads mapped out of 4 total (100.00%)")
            .unwrap();
    }

    #[test]
    fn test_genomes_separator_with_supplementary() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--mapper",
                "minimap2-sr",
                "-m",
                "mean",
                "covered_fraction",
                "count",
                "-r",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.10.fna",
                "-s",
                "_",
                "-c",
                "tests/data/rhys_bug/20120700_S3D.stray_read1.1.fq",
                "tests/data/rhys_bug/20120700_S3D.stray_read1.2.fq",
                "--min-covered-fraction",
                "0",
            ])
            .succeeds()
            .stdout()
            .satisfies(
                |observed| {
                    assert_equal_table(
                        "Genome	73.20120700_S3D.10.fna/20120700_S3D.stray_read1.1.fq Mean	73.20120700_S3D.10.fna/20120700_S3D.stray_read1.1.fq Covered Fraction	73.20120700_S3D.10.fna/20120700_S3D.stray_read1.1.fq Read Count\n\
                        73.20120700	0.000022701126	0.00003879494	2\n\
                        ",
                        observed,
                    )
                },
                "table incorrect",
            )
            .stderr()
            .contains("found 2 reads mapped out of 4 total (50.00%)")
            .unwrap();
    }

    #[test]
    fn test_genomes_separator_without_supplementary() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "-m",
                "mean",
                "covered_fraction",
                "count",
                "-r",
                "tests/data/rhys_bug/genomes/73.20120700_S3D.10.fna",
                "-s",
                "_",
                "-c",
                "tests/data/rhys_bug/20120700_S3D.stray_read1.1.fq",
                "tests/data/rhys_bug/20120700_S3D.stray_read1.2.fq",
                "--min-covered-fraction",
                "0",
                "--exclude-supplementary",
                "-p",
                "minimap2-sr",
            ])
            .succeeds()
            .stdout()
            .satisfies(
                |observed| {
                    assert_equal_table(
                        "Genome	73.20120700_S3D.10.fna/20120700_S3D.stray_read1.1.fq Mean	73.20120700_S3D.10.fna/20120700_S3D.stray_read1.1.fq Covered Fraction	73.20120700_S3D.10.fna/20120700_S3D.stray_read1.1.fq Read Count\n\
                        73.20120700	0.000008399416	0.000024585164	2\n\
                        ",
                        observed,
                    )
                },
                "table incorrect",
            )
            .stderr()
            .contains("found 2 reads mapped out of 4 total (50.00%)")
            .unwrap();
    }

    #[test]
    fn test_completion_generation() {
        Assert::main_binary()
            .with_args(&["shell-completion", "-o", "/dev/stdout", "--shell", "bash"])
            .succeeds()
            .stdout()
            .contains("genome")
            .unwrap()
    }

    #[test]
    fn test_contig_strobealign() {
        let tf: tempfile::NamedTempFile = tempfile::NamedTempFile::new().unwrap();
        let t_full = tf.path().to_str().unwrap();
        std::fs::copy("tests/data/7seqs.fna", t_full).unwrap();
        let t = tf.path().file_name().unwrap().to_str().unwrap();
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--mapper",
                "strobealign",
                "--output-format",
                "sparse",
                "--min-read-percent-identity-pair",
                "0.95",
                "--contig-end-exclusion",
                "0",
                "-r",
                t_full,
                "-1",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "-2",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--proper-pairs-only",
            ])
            .succeeds()
            .stdout()
            .contains(
                format!(
                    "{t}/reads_for_seq1_and_seq2.1.fq.gz\tgenome1~random_sequence_length_11000\t0
{t}/reads_for_seq1_and_seq2.1.fq.gz\tgenome1~random_sequence_length_11010\t0
{t}/reads_for_seq1_and_seq2.1.fq.gz\tgenome2~seq1\t1.2
{t}/reads_for_seq1_and_seq2.1.fq.gz\tgenome3~random_sequence_length_11001\t0
{t}/reads_for_seq1_and_seq2.1.fq.gz\tgenome4~random_sequence_length_11002\t0
{t}/reads_for_seq1_and_seq2.1.fq.gz\tgenome5~seq2\t1.2
{t}/reads_for_seq1_and_seq2.1.fq.gz\tgenome6~random_sequence_length_11003\t0"
                )
                .as_str(),
            )
            .unwrap();
    }

    #[test]
    fn test_genome_strobealign() {
        let tf: tempfile::NamedTempFile = tempfile::NamedTempFile::new().unwrap();
        let t_full = tf.path().to_str().unwrap();
        std::fs::copy("tests/data/7seqs.fna", t_full).unwrap();
        let t = tf.path().file_name().unwrap().to_str().unwrap();
        Assert::main_binary()
            .with_args(&[
                "genome",
                "--mapper",
                "strobealign",
                "-r",
                t_full,
                "-1",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "-2",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--single-genome",
                "--min-covered-fraction",
                "0",
                "-m",
                "mean",
                "covered_fraction",
            ])
            .succeeds()
            .stdout()
            .is(
                format!(
                    "Genome\t{t}/reads_for_seq1_and_seq2.1.fq.gz Mean\t{t}/reads_for_seq1_and_seq2.1.fq.gz Covered Fraction\n\
                    genome1\t0.040328056\t0.026624106\n"
                )
                .as_str(),
            )
            .unwrap();
    }

    #[test]
    fn test_make_strobealign() {
        let td = tempfile::TempDir::new().unwrap();
        Assert::main_binary()
            .with_args(&[
                "make",
                "--coupled",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--reference",
                "tests/data/7seqs.fna",
                "--mapper",
                "strobealign",
                "--output-directory",
                td.path().to_str().unwrap(),
            ])
            .succeeds()
            .unwrap();
        assert!(td
            .path()
            .join("7seqs.fna.reads_for_seq1_and_seq2.1.fq.gz.bam")
            .is_file());
    }

    #[test]
    fn test_make_rammap() {
        let td = tempfile::TempDir::new().unwrap();
        Assert::main_binary()
            .with_args(&[
                "make",
                "--coupled",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--reference",
                "tests/data/7seqs.fna",
                "--mapper",
                "rammap-sr",
                "--output-directory",
                td.path().to_str().unwrap(),
            ])
            .succeeds()
            .unwrap();
        assert!(td
            .path()
            .join("7seqs.fna.reads_for_seq1_and_seq2.1.fq.gz.bam")
            .is_file());
    }

    #[test]
    fn test_make_rammap_single() {
        // Single-end reads must not be consumed as interleaved pairs by
        // rammap's fragment mode, or adjacent reads would be incorrectly
        // paired and mapped as pseudo-fragments. Exercise the single-end path
        // end to end.
        let td = tempfile::TempDir::new().unwrap();
        Assert::main_binary()
            .with_args(&[
                "make",
                "--single",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "--reference",
                "tests/data/7seqs.fna",
                "--mapper",
                "rammap-sr",
                "--output-directory",
                td.path().to_str().unwrap(),
            ])
            .succeeds()
            .unwrap();
        assert!(td
            .path()
            .join("7seqs.fna.reads_for_seq1_and_seq2.1.fq.gz.bam")
            .is_file());
    }

    #[test]
    fn test_strobealign_pregenerated_index() {
        // Generate the index at runtime so the format always matches the installed strobealign version
        let out = std::process::Command::new("strobealign")
            .args([
                "-i",
                "tests/data/7seqs.fna",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
            ])
            .output()
            .expect("Failed to run strobealign index generation");
        assert!(
            out.status.success(),
            "strobealign index generation failed: {}",
            String::from_utf8_lossy(&out.stderr)
        );

        Assert::main_binary()
            .with_args(&[
                "genome",
                "--mapper",
                "strobealign",
                "-r",
                "tests/data/7seqs.fna",
                "-1",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "-2",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--single-genome",
                "--min-covered-fraction",
                "0",
                "-m",
                "mean",
                "covered_fraction",
                "--strobealign-use-index",
            ])
            .succeeds()
            .stdout()
            .is(
                "Genome\t7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz Mean\t7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz Covered Fraction\n\
                    genome1\t0.040328056\t0.026624106\n".to_string()
                .as_str(),
            )
            .unwrap();
    }

    #[test]
    fn test_strobealign_aemb_contig() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--coupled",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "--reference",
                "tests/data/7seqs.fna",
                "-m",
                "strobealign-aemb",
            ])
            .succeeds()
            .stdout()
            .is(
                "Contig\t7seqs.fna/reads_for_seq1_and_seq2.1.fq.gz Strobealign aemb\n\
                genome1~random_sequence_length_11000\t0\n\
                genome1~random_sequence_length_11010\t0\n\
                genome2~seq1\t1.2\n\
                genome3~random_sequence_length_11001\t0\n\
                genome4~random_sequence_length_11002\t0\n\
                genome5~seq2\t1.2\n\
                genome6~random_sequence_length_11003\t0\n",
            )
            .unwrap();
    }

    #[test]
    fn test_cmdline_mapq_filtering_all_out() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "-m",
                "mean",
                "covered_fraction",
                "-b",
                "tests/data/mapq_test.sam",
                "--single-genome",
                "--min-covered-fraction",
                "0",
                // "--min-mapq",
                // "10",
            ])
            .succeeds()
            .stdout()
            .is("Genome\tmapq_test Mean\tmapq_test Covered Fraction\n\
            genome1\t0.009380695\t0.00875193\n")
            .unwrap();

        Assert::main_binary()
            .with_args(&[
                "genome",
                "-m",
                "mean",
                "covered_fraction",
                "-b",
                "tests/data/mapq_test.sam",
                "--single-genome",
                "--min-covered-fraction",
                "0",
                "--min-mapq",
                "100",
            ])
            .succeeds()
            .stdout()
            .is("Genome\tmapq_test Mean\tmapq_test Covered Fraction\n\
            genome1\t0\t0\n")
            .unwrap();
    }

    // test mapq filter 51 with single read filtering
    #[test]
    fn test_cmdline_mapq_filtering_single_read() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "-m",
                "mean",
                "covered_fraction",
                "-b",
                "tests/data/mapq_test.sam",
                // "--min-mapq",
                // "51",
            ])
            .succeeds()
            .stdout()
            .is("Contig\tmapq_test Mean\tmapq_test Covered Fraction\n\
            genome1~random_sequence_length_11000\t0\t0\n\
            genome1~random_sequence_length_11010\t0\t0\n\
            genome2~seq1\t0.61764705\t0.499\n\
            genome3~random_sequence_length_11001\t0\t0\n\
            genome4~random_sequence_length_11002\t0\t0\n\
            genome5~seq2\t0\t0\n\
            genome6~random_sequence_length_11003\t0\t0\n")
            .unwrap();

        Assert::main_binary()
            .with_args(&[
                "contig",
                "-m",
                "mean",
                "covered_fraction",
                "-b",
                "tests/data/mapq_test.sam",
                "--min-mapq",
                "51",
            ])
            .succeeds()
            .stdout()
            .is("Contig\tmapq_test Mean\tmapq_test Covered Fraction\n\
            genome1~random_sequence_length_11000\t0\t0\n\
            genome1~random_sequence_length_11010\t0\t0\n\
            genome2~seq1\t0.5294118\t0.4\n\
            genome3~random_sequence_length_11001\t0\t0\n\
            genome4~random_sequence_length_11002\t0\t0\n\
            genome5~seq2\t0\t0\n\
            genome6~random_sequence_length_11003\t0\t0\n")
            .unwrap();
    }

    // test mapq filter 51 with paired read filtering
    #[test]
    fn test_cmdline_mapq_filtering_single_read_fail_proper_pairs() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "-m",
                "mean",
                "covered_fraction",
                "-b",
                "tests/data/mapq_test.sam",
                "--min-mapq",
                "51",
                "--proper-pairs-only",
            ])
            .succeeds()
            .stdout()
            .is("Contig\tmapq_test Mean\tmapq_test Covered Fraction\n\
            genome1~random_sequence_length_11000\t0\t0\n\
            genome1~random_sequence_length_11010\t0\t0\n\
            genome2~seq1\t0.3529412\t0.3\n\
            genome3~random_sequence_length_11001\t0\t0\n\
            genome4~random_sequence_length_11002\t0\t0\n\
            genome5~seq2\t0\t0\n\
            genome6~random_sequence_length_11003\t0\t0\n")
            .unwrap();
    }

    #[test]
    fn test_single_genome_anir() {
        Assert::main_binary()
            .with_args(&[
                "genome",
                "-m",
                "anir",
                "-b",
                "tests/data/2seqs.bad_read.1.with_supplementary.bam",
                "--single-genome",
                "--min-covered-fraction",
                "0",
            ])
            .succeeds()
            .stdout()
            .is("Genome\t2seqs.bad_read.1.with_supplementary ANIr\n\
            genome1\t0.999\n")
            .unwrap();
    }

    #[test]
    #[ignore]
    fn test_2p5_gb_bam_filter() {
        // Create a new BAM header
        let mut header = Header::new();

        // Add HD (header) line
        let mut hd_record = HeaderRecord::new(b"HD");
        hd_record.push_tag(b"VN", "1.6");
        hd_record.push_tag(b"SO", "coordinate");
        header.push_record(&hd_record);

        // Add a reference sequence
        let mut sq_record = HeaderRecord::new(b"SQ");
        sq_record.push_tag(b"SN", "chr1");
        sq_record.push_tag(b"LN", "248956422");
        header.push_record(&sq_record);

        // Calculate target size for header (2.5GB = 2.5 * 1024^3 bytes)
        let target_header_size = 2_684_354_560u64; // 2.5GB in bytes

        // Create a large comment to inflate the header size
        // We'll add multiple CO (comment) records with large strings
        let base_header_size = header.to_bytes().len() as u64;
        let remaining_size = target_header_size.saturating_sub(base_header_size);

        // Each CO record has some overhead (about 20 bytes), so we need to account for that
        let chunk_size = 1024 * 1024; // 1MB chunks
        let overhead_per_chunk = 20; // Approximate overhead for CO record
        let content_per_chunk = chunk_size - overhead_per_chunk;

        let num_chunks = (remaining_size / chunk_size) as usize;
        let last_chunk_size = remaining_size % chunk_size;

        println!(
            "Creating header with {} chunks of {}MB each",
            num_chunks,
            chunk_size / (1024 * 1024)
        );

        // Add large comment records
        for i in 0..num_chunks {
            let mut co_record = HeaderRecord::new(b"CO");
            let comment = "X".repeat(content_per_chunk as usize);
            co_record.push_tag(b"", &comment); // Empty tag name for comment content
            header.push_record(&co_record);

            if i % 100 == 0 {
                println!("Added chunk {i}/{num_chunks}");
            }
        }

        // Add final chunk if needed
        if last_chunk_size > overhead_per_chunk {
            let mut co_record = HeaderRecord::new(b"CO");
            let comment = "X".repeat((last_chunk_size - overhead_per_chunk) as usize);
            co_record.push_tag(b"", &comment);
            header.push_record(&co_record);
        }

        println!(
            "Header creation complete. Estimated size: {} bytes",
            header.to_bytes().len()
        );

        // Create output BAM file
        let output_path = "large_header.bam";
        let mut writer = bam::Writer::from_path(output_path, &header, bam::Format::Bam)
            .expect("Failed to create BAM writer");

        println!("Writing BAM file with large header...");

        // Create a single read mapping
        let mut record = Record::new();

        // Set read properties
        let seq = b"ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG"; // 40bp read
        let qual = vec![30u8; seq.len()]; // Quality scores (Phred+33)
        let cigar = bam::record::CigarString(vec![bam::record::Cigar::Match(40)]);
        record.set(b"read_001", Some(&cigar), seq, &qual);
        record.set_pos(1000); // Position (1-based in SAM, 0-based in BAM)
        record.set_tid(0); // Reference ID (0 for first/only reference)
        record.set_mapq(60); // Mapping quality
        record.set_flags(99); // Flags: paired, properly paired, first in pair
        record.set_mpos(1100); // Mate position
        record.set_mtid(0); // Mate reference ID
        record.set_insert_size(200); // Insert size

        // Add some auxiliary tags
        record
            .push_aux(b"NM", bam::record::Aux::U8(0))
            .expect("push_aux"); // Edit distance
        record
            .push_aux(b"MD", bam::record::Aux::String("40"))
            .expect("push_aux 2"); // Mismatch string
        record
            .push_aux(b"AS", bam::record::Aux::U16(40))
            .expect("push_aux 3"); // Alignment score

        // Write the record
        writer.write(&record).expect("write record issue");

        println!("BAM file '{output_path}' created successfully!");
        println!("File contains:");
        println!(
            "- Header size: ~{:.2} GB",
            header.to_bytes().len() as f64 / (1024.0 * 1024.0 * 1024.0)
        );
        println!("- One mapped read at position chr1:1001");

        // run filter, expect a single line
        let filtered_output_path = "filtered_large_header.bam";
        Assert::main_binary()
            .with_args(&[
                "filter",
                "--min-read-aligned-length",
                "30",
                "-b",
                output_path,
                "-o",
                filtered_output_path,
            ])
            .succeeds()
            .unwrap();
        // Assert that the filtered output BAM file exists and contains 1 read
        let mut filtered_reader =
            bam::Reader::from_path(filtered_output_path).expect("Failed to create BAM reader");
        let mut filtered_count = 0;
        for _ in filtered_reader.records() {
            filtered_count += 1;
        }
        assert_eq!(filtered_count, 1);

        // Now filter out the read
        let filtered_output_path = "filtered_large_header_no_reads.bam";
        Assert::main_binary()
            .with_args(&[
                "filter",
                "--min-read-aligned-length",
                "41",
                "-b",
                output_path,
                "-o",
                filtered_output_path,
            ])
            .succeeds()
            .unwrap();
        // Assert that the filtered output BAM file exists and contains 0 reads
        let mut filtered_reader =
            bam::Reader::from_path(filtered_output_path).expect("Failed to create BAM reader");
        let mut filtered_count = 0;
        for _ in filtered_reader.records() {
            filtered_count += 1;
        }
        assert_eq!(filtered_count, 0);
    }

    #[test]
    #[ignore]
    fn test_4p5_gb_bam_filter() {
        // Create a new BAM header
        let mut header = Header::new();

        // Add HD (header) line
        let mut hd_record = HeaderRecord::new(b"HD");
        hd_record.push_tag(b"VN", "1.6");
        hd_record.push_tag(b"SO", "coordinate");
        header.push_record(&hd_record);

        // Add a reference sequence
        let mut sq_record = HeaderRecord::new(b"SQ");
        sq_record.push_tag(b"SN", "chr1");
        sq_record.push_tag(b"LN", "248956422");
        header.push_record(&sq_record);

        // Calculate target size for header (4.5GB = 4.5 * 1024^3 bytes)
        let target_header_size = 4_828_809_728u64; // 4.5GB in bytes

        // Create a large comment to inflate the header size
        // We'll add multiple CO (comment) records with large strings
        let base_header_size = header.to_bytes().len() as u64;
        let remaining_size = target_header_size.saturating_sub(base_header_size);

        // Each CO record has some overhead (about 20 bytes), so we need to account for that
        let chunk_size = 1024 * 1024; // 1MB chunks
        let overhead_per_chunk = 20; // Approximate overhead for CO record
        let content_per_chunk = chunk_size - overhead_per_chunk;

        let num_chunks = (remaining_size / chunk_size) as usize;
        let last_chunk_size = remaining_size % chunk_size;

        println!(
            "Creating header with {} chunks of {}MB each",
            num_chunks,
            chunk_size / (1024 * 1024)
        );

        // Add large comment records
        for i in 0..num_chunks {
            let mut co_record = HeaderRecord::new(b"CO");
            let comment = "X".repeat(content_per_chunk as usize);
            co_record.push_tag(b"", &comment); // Empty tag name for comment content
            header.push_record(&co_record);

            if i % 100 == 0 {
                println!("Added chunk {i}/{num_chunks}");
            }
        }

        // Add final chunk if needed
        if last_chunk_size > overhead_per_chunk {
            let mut co_record = HeaderRecord::new(b"CO");
            let comment = "X".repeat((last_chunk_size - overhead_per_chunk) as usize);
            co_record.push_tag(b"", &comment);
            header.push_record(&co_record);
        }

        println!(
            "Header creation complete. Estimated size: {} bytes",
            header.to_bytes().len()
        );

        // Create output BAM file
        let output_path = "large_header.4p5.bam";
        let mut writer = bam::Writer::from_path(output_path, &header, bam::Format::Bam)
            .expect("Failed to create BAM writer");

        println!("Writing BAM file with large header...");

        // Create a single read mapping
        let mut record = Record::new();

        // Set read properties
        let seq = b"ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG"; // 40bp read
        let qual = vec![30u8; seq.len()]; // Quality scores (Phred+33)
        let cigar = bam::record::CigarString(vec![bam::record::Cigar::Match(40)]);
        record.set(b"read_001", Some(&cigar), seq, &qual);
        record.set_pos(1000); // Position (1-based in SAM, 0-based in BAM)
        record.set_tid(0); // Reference ID (0 for first/only reference)
        record.set_mapq(60); // Mapping quality
        record.set_flags(99); // Flags: paired, properly paired, first in pair
        record.set_mpos(1100); // Mate position
        record.set_mtid(0); // Mate reference ID
        record.set_insert_size(200); // Insert size

        // Add some auxiliary tags
        record
            .push_aux(b"NM", bam::record::Aux::U8(0))
            .expect("push_aux"); // Edit distance
        record
            .push_aux(b"MD", bam::record::Aux::String("40"))
            .expect("push_aux 2"); // Mismatch string
        record
            .push_aux(b"AS", bam::record::Aux::U16(40))
            .expect("push_aux 3"); // Alignment score

        // Write the record
        writer.write(&record).expect("write record issue");

        println!("BAM file '{output_path}' created successfully!");
        println!("File contains:");
        println!(
            "- Header size: ~{:.2} GB",
            header.to_bytes().len() as f64 / (1024.0 * 1024.0 * 1024.0)
        );
        println!("- One mapped read at position chr1:1001");

        // run filter, expect a single line
        let filtered_output_path = "filtered_large_header.bam";
        Assert::main_binary()
            .with_args(&[
                "filter",
                "--min-read-aligned-length",
                "30",
                "-b",
                output_path,
                "-o",
                filtered_output_path,
            ])
            .succeeds()
            .unwrap();
        // Assert that the filtered output BAM file exists and contains 1 read
        let mut filtered_reader =
            bam::Reader::from_path(filtered_output_path).expect("Failed to create BAM reader");
        let mut filtered_count = 0;
        for _ in filtered_reader.records() {
            filtered_count += 1;
        }
        assert_eq!(filtered_count, 1);

        // Now filter out the read
        let filtered_output_path = "filtered_large_header_no_reads.bam";
        Assert::main_binary()
            .with_args(&[
                "filter",
                "--min-read-aligned-length",
                "41",
                "-b",
                output_path,
                "-o",
                filtered_output_path,
            ])
            .succeeds()
            .unwrap();
        // Assert that the filtered output BAM file exists and contains 0 reads
        let mut filtered_reader =
            bam::Reader::from_path(filtered_output_path).expect("Failed to create BAM reader");
        let mut filtered_count = 0;
        for _ in filtered_reader.records() {
            filtered_count += 1;
        }
        assert_eq!(filtered_count, 0);
    }

    const READS_BAM_MEAN_OUTPUT: &str =
        "Contig\t7seqs.fna/reads_for_seq1_and_seq2.name_sorted.bam Mean
genome1~random_sequence_length_11000\t0
genome1~random_sequence_length_11010\t0
genome2~seq1\t1.4117647
genome3~random_sequence_length_11001\t0
genome4~random_sequence_length_11002\t0
genome5~seq2\t1.2435294
genome6~random_sequence_length_11003\t0
";

    fn paired_input_reads_bam_test(mapper: &str) {
        // Reads from a name-sorted BAM file give the same coverage as mapping
        // the original FASTA reads.
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--paired-input-reads-bam",
                "tests/data/reads_for_seq1_and_seq2.name_sorted.bam",
                "-r",
                "tests/data/7seqs.fna",
                "-p",
                mapper,
                "-m",
                "mean",
            ])
            .succeeds()
            .stdout()
            .is(READS_BAM_MEAN_OUTPUT)
            .unwrap();
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--coupled",
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                "tests/data/reads_for_seq1_and_seq2.2.fq.gz",
                "-r",
                "tests/data/7seqs.fna",
                "-p",
                mapper,
                "-m",
                "mean",
            ])
            .succeeds()
            .stdout()
            .is(READS_BAM_MEAN_OUTPUT
                .replace(
                    "reads_for_seq1_and_seq2.name_sorted.bam",
                    "reads_for_seq1_and_seq2.1.fq.gz",
                )
                .as_str())
            .unwrap();
    }

    #[test]
    fn test_paired_input_reads_bam_minimap2() {
        // minimap2 is run with --split-prefix, so it reads the reads twice.
        paired_input_reads_bam_test("minimap2-sr");
    }

    #[test]
    fn test_paired_input_reads_bam_strobealign() {
        // strobealign opens its reads input more than once.
        paired_input_reads_bam_test("strobealign");
    }

    #[test]
    fn test_single_input_reads_bam() {
        // Single reads need not be in any particular order.
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--single-input-reads-bam",
                "tests/data/7seqs.reads_for_seq1_and_seq2.bam",
                "-r",
                "tests/data/7seqs.fna",
                "-p",
                "minimap2-sr",
                "-m",
                "mean",
            ])
            .succeeds()
            .stdout()
            .is(READS_BAM_MEAN_OUTPUT
                .replace(
                    "reads_for_seq1_and_seq2.name_sorted.bam",
                    "7seqs.reads_for_seq1_and_seq2.bam",
                )
                .as_str())
            .unwrap();
    }

    #[test]
    fn test_input_reads_bam_lists() {
        let td = tempfile::TempDir::new().unwrap();
        let paired_list = td.path().join("paired.txt");
        std::fs::write(
            &paired_list,
            "tests/data/reads_for_seq1_and_seq2.name_sorted.bam\n",
        )
        .unwrap();
        let single_list = td.path().join("single.txt");
        std::fs::write(
            &single_list,
            "tests/data/7seqs.reads_for_seq1_and_seq2.bam\n",
        )
        .unwrap();
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--paired-input-reads-bam-list",
                paired_list.to_str().unwrap(),
                "--single-input-reads-bam-list",
                single_list.to_str().unwrap(),
                "-r",
                "tests/data/7seqs.fna",
                "-p",
                "minimap2-sr",
                "-m",
                "mean",
            ])
            .succeeds()
            .stdout()
            .is("Contig\t7seqs.fna/reads_for_seq1_and_seq2.name_sorted.bam Mean\t7seqs.fna/7seqs.reads_for_seq1_and_seq2.bam Mean
genome1~random_sequence_length_11000\t0\t0
genome1~random_sequence_length_11010\t0\t0
genome2~seq1\t1.4117647\t1.4117647
genome3~random_sequence_length_11001\t0\t0
genome4~random_sequence_length_11002\t0\t0
genome5~seq2\t1.2435294\t1.2435294
genome6~random_sequence_length_11003\t0\t0
")
            .unwrap();
    }

    #[test]
    fn test_paired_input_reads_bam_strobealign_aemb() {
        // strobealign-aemb runs strobealign itself rather than via the usual
        // mapping pipeline, so must also convert the reads.
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--paired-input-reads-bam",
                "tests/data/reads_for_seq1_and_seq2.name_sorted.bam",
                "-r",
                "tests/data/7seqs.fna",
                "-m",
                "strobealign-aemb",
            ])
            .succeeds()
            .stdout()
            .contains("genome2~seq1\t1.2\n")
            .stdout()
            .contains("genome5~seq2\t1.2\n")
            .unwrap();
    }

    #[test]
    fn test_input_reads_bam_not_regular_file_fails() {
        // The BAM file may be read more than once, so e.g. pipes are rejected.
        // A directory fails the same check. The mapper is specified since the
        // default, strobealign, is not installed in macOS CI.
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--paired-input-reads-bam",
                "tests/data",
                "-r",
                "tests/data/7seqs.fna",
                "-p",
                "minimap2-sr",
            ])
            .fails()
            .stderr()
            .contains("is not a regular file")
            .unwrap();
    }

    #[test]
    fn test_paired_input_reads_bam_not_interleaved_fails() {
        // A coordinate-sorted BAM file does not have mates adjacent.
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--paired-input-reads-bam",
                "tests/data/7seqs.reads_for_seq1_and_seq2.bam",
                "-r",
                "tests/data/7seqs.fna",
                "-p",
                "minimap2-sr",
            ])
            .fails()
            .stderr()
            .contains("must be interleaved")
            .stdout()
            .is("")
            .unwrap();
    }

    #[test]
    fn test_paired_input_reads_bam_long_read_preset_fails() {
        Assert::main_binary()
            .with_args(&[
                "contig",
                "--paired-input-reads-bam",
                "tests/data/reads_for_seq1_and_seq2.name_sorted.bam",
                "-r",
                "tests/data/7seqs.fna",
                "-p",
                "minimap2-hifi",
            ])
            .fails()
            .stderr()
            .contains("Paired-end read input specified to be mapped with a long-read preset")
            .unwrap();
    }
}

// TODO: Add mismatching bases test
// TODO: Filter fails when reference sequences are duplicated?
// TODO: Filter should spit things out if no thresholds are specified.
