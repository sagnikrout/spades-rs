use spades_rs::binspreader::{run_binspreader, AssignStrategy, BinSpreadConfig, RefinerMode};
use std::fs;
use std::path::PathBuf;

fn temp_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("spades_bs_int_{name}_{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

#[test]
fn test_binspreader_multi_bin_repeat_and_paths() {
    let dir = temp_dir("multi_paths");
    let gfa = dir.join("graph.gfa");
    let paths = dir.join("scaffolds.paths");
    let bins = dir.join("init.tsv");
    let out = dir.join("out");

    // Two distinct genomes sharing a central repeat segment (rep), plus an unbinned short tip (tipA).
    fs::write(
        &gfa,
        "H\tVN:Z:1.1\n\
         S\tu1\t*\tLN:i:6000\tdp:f:25.0\n\
         S\tu2\t*\tLN:i:6000\tdp:f:25.0\n\
         S\trep\t*\tLN:i:500\tdp:f:55.0\n\
         S\tv1\t*\tLN:i:5000\tdp:f:30.0\n\
         S\tv2\t*\tLN:i:5000\tdp:f:30.0\n\
         S\ttipA\t*\tLN:i:120\tdp:f:24.0\n\
         L\tu1\t+\trep\t+\t30M\n\
         L\trep\t+\tu2\t+\t30M\n\
         L\tv1\t+\trep\t+\t30M\n\
         L\trep\t+\tv2\t+\t30M\n\
         L\tu1\t+\ttipA\t+\t30M\n",
    )
    .unwrap();

    fs::write(
        &paths,
        "scaf_A\n\
         u1+,rep+,u2+\n\
         scaf_B\n\
         v1+,rep+,v2+\n\
         scaf_tipA\n\
         tipA+\n\
         scaf_rep\n\
         rep+\n",
    )
    .unwrap();

    fs::write(&bins, "scaf_A\tbinA\nscaf_B\tbinB\n").unwrap();

    let cfg = BinSpreadConfig {
        paths_file: Some(paths),
        allow_multiple: true,
        bin_dist: true,
        tall_multi: true,
        ..Default::default()
    };
    let summary = run_binspreader(&gfa, &bins, &out, &cfg).unwrap();
    assert!(summary.converged);
    assert_eq!(summary.final_binned_scaffolds, 4);

    let binning = fs::read_to_string(out.join("binning.tsv")).unwrap();
    assert!(binning.contains("scaf_tipA\tbinA"));
    assert!(binning.contains("scaf_rep\tbinA"));
    assert!(binning.contains("scaf_rep\tbinB"));
    assert!(out.join("bin_dist.tsv").exists());
    assert!(out.join("bin_stats.tsv").exists());
    assert!(out.join("bin_weights.tsv").exists());
    assert!(out.join("edge_weights.tsv").exists());

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_binspreader_sparse_propagation_distance_bound_and_cami() {
    let dir = temp_dir("sparse_cami");
    let gfa = dir.join("graph.gfa");
    let bins = dir.join("init.cami.tsv");
    let out = dir.join("out");

    // Chain: seed (binA) -> near (200bp) -> mid (200bp) -> far_unbinned (6000bp > length_threshold)
    fs::write(
        &gfa,
        "H\tVN:Z:1.1\n\
         S\tseed\t*\tLN:i:8000\tdp:f:30.0\n\
         S\tnear\t*\tLN:i:200\tdp:f:29.0\n\
         S\tfar\t*\tLN:i:6000\tdp:f:10.0\n\
         L\tseed\t+\tnear\t+\t30M\n\
         L\tnear\t+\tfar\t+\t30M\n",
    )
    .unwrap();

    fs::write(
        &bins,
        "@Version:0.9.0\n\
         @SampleID:test_sample\n\
         @@SEQUENCEID\tBINID\n\
         seed\tbinA\n",
    )
    .unwrap();

    let cfg = BinSpreadConfig {
        sparse_propagation: true,
        cami: true,
        zero_bin: true,
        length_threshold: 5000,
        distance_bound: 1000,
        ..Default::default()
    };
    let summary = run_binspreader(&gfa, &bins, &out, &cfg).unwrap();
    assert!(summary.converged);
    assert!(out.join("alpha_stats.tsv").exists());

    let binning = fs::read_to_string(out.join("binning.tsv")).unwrap();
    assert!(binning.starts_with("@Version:0.9.0\n@SampleID:test_sample\n@@SEQUENCEID\tBINID\n"));
    assert!(binning.contains("near\tbinA"));
    assert!(binning.contains("far\t0"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_binspreader_paired_end_links_and_majority_propagation_mode() {
    let dir = temp_dir("pe_links");
    let gfa = dir.join("graph.gfa");
    let bins = dir.join("init.tsv");
    let r1 = dir.join("r1.fq");
    let r2 = dir.join("r2.fq");
    let out = dir.join("out");

    // Two disconnected GFA components linked solely by paired-end reads!
    let seq_a = "AACCGGTTACACGTACGTACGTACGTACGTACGTACGTACGTACGT";
    let seq_b = "TTGGCCAATTGCATGCATGCATGCATGCATGCATGCATGCATGCAT";
    fs::write(
        &gfa,
        format!(
            "H\tVN:Z:1.1\n\
             S\tc1\t{seq_a}\tdp:f:20.0\n\
             S\tc2\t{seq_b}\tdp:f:20.0\n"
        ),
    )
    .unwrap();
    fs::write(&bins, "c1\tbinX\n").unwrap();
    fs::write(
        &r1,
        format!(
            "@p1/1\n{seq_a}\n+\n{}\n@p2/1\n{seq_a}\n+\n{}\n@p3/1\n{seq_a}\n+\n{}\n",
            "I".repeat(seq_a.len()),
            "I".repeat(seq_a.len()),
            "I".repeat(seq_a.len()),
        ),
    )
    .unwrap();
    fs::write(
        &r2,
        format!(
            "@p1/2\n{seq_b}\n+\n{}\n@p2/2\n{seq_b}\n+\n{}\n@p3/2\n{seq_b}\n+\n{}\n",
            "I".repeat(seq_b.len()),
            "I".repeat(seq_b.len()),
            "I".repeat(seq_b.len()),
        ),
    )
    .unwrap();

    let cfg = BinSpreadConfig {
        strategy: AssignStrategy::MajorityLength,
        refiner: RefinerMode::Propagation,
        paired_reads: Some((r1, r2)),
        ..Default::default()
    };
    let summary = run_binspreader(&gfa, &bins, &out, &cfg).unwrap();
    assert!(summary.converged);
    assert_eq!(summary.final_binned_scaffolds, 2);
    let binning = fs::read_to_string(out.join("binning.tsv")).unwrap();
    assert!(binning.contains("c2\tbinX"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_binspreader_dataset_yaml_read_splitting_and_debug_links() {
    let dir = temp_dir("yaml_split_debug");
    let gfa = dir.join("graph.gfa");
    let bins = dir.join("init.tsv");
    let yaml = dir.join("dataset.yaml");
    let r1 = dir.join("reads_1.fq");
    let r2 = dir.join("reads_2.fq");
    let r1_gz = dir.join("hic_1.fq.gz");
    let r2_gz = dir.join("hic_2.fq.gz");
    let out = dir.join("out");

    let seq1 = "AAACCCGGGTTTATACGTACGTACGTACGTACGTACGTACGTACGTACGT";
    let seq2 = "TTTGGGCCCAAATGCATGCATGCATGCATGCATGCATGCATGCATGCATG";
    let seq_other = "CCCCCCCCCCGGGGGGGGGGATATATATATATATATATATATATATATAT";

    fs::write(
        &gfa,
        format!(
            "H\tVN:Z:1.1\n\
             S\te1\t{seq1}\tdp:f:30.0\n\
             S\te2\t{seq2}\tdp:f:30.0\n\
             P\tNODE_1_length_50_cov_30.0_0\te1+\n\
             P\tNODE_1_length_50_cov_30.0_1\te2+\n"
        ),
    )
    .unwrap();
    fs::write(&bins, "NODE_1_length_50_cov_30.0\tbinAlpha\n").unwrap();

    // Library 0 is dummy; library 1 uses paired gzipped Hi-C/PE reads with one unmapped pair.
    fs::write(
        &r1,
        format!("@d1/1\n{seq1}\n+\n{}\n", "I".repeat(seq1.len())),
    )
    .unwrap();
    fs::write(
        &r2,
        format!("@d1/2\n{seq2}\n+\n{}\n", "I".repeat(seq2.len())),
    )
    .unwrap();

    {
        use flate2::write::GzEncoder;
        use flate2::Compression;
        use std::io::Write;
        let q1 = "H".repeat(seq1.len());
        let q2 = "F".repeat(seq2.len());
        let qo = "G".repeat(seq_other.len());
        let mut g1 = GzEncoder::new(fs::File::create(&r1_gz).unwrap(), Compression::fast());
        let mut g2 = GzEncoder::new(fs::File::create(&r2_gz).unwrap(), Compression::fast());
        write!(
            g1,
            "@read_bin_1/1\n{seq1}\n+\n{q1}\n@read_bin_2/1\n{seq1}\n+\n{q1}\n@read_unb/1\n{seq_other}\n+\n{qo}\n"
        )
        .unwrap();
        write!(
            g2,
            "@read_bin_1/2\n{seq2}\n+\n{q2}\n@read_bin_2/2\n{seq2}\n+\n{q2}\n@read_unb/2\n{seq_other}\n+\n{qo}\n"
        )
        .unwrap();
        g1.finish().unwrap();
        g2.finish().unwrap();
    }

    fs::write(
        &yaml,
        format!(
            "[\n\
               {{\n\
                 orientation: \"fr\",\n\
                 type: \"paired-end\",\n\
                 left reads: [ \"reads_1.fq\" ],\n\
                 right reads: [ \"reads_2.fq\" ]\n\
               }},\n\
               {{\n\
                 orientation: \"fr\",\n\
                 type: \"paired-end\",\n\
                 left reads: [ \"{}\" ],\n\
                 right reads: [ \"{}\" ]\n\
               }}\n\
             ]\n",
            r1_gz.file_name().unwrap().to_str().unwrap(),
            r2_gz.file_name().unwrap().to_str().unwrap()
        ),
    )
    .unwrap();

    let cfg = BinSpreadConfig {
        dataset: Some(yaml),
        lib_index: Some(1),
        split_reads: true,
        bin_weight_threshold: 0.1,
        debug: true,
        ..Default::default()
    };

    let summary = run_binspreader(&gfa, &bins, &out, &cfg).unwrap();
    assert_eq!(summary.pe_links_added, 1);
    assert_eq!(summary.split_reads_binned, 2);
    assert_eq!(summary.split_reads_unbinned, 1);

    let bin1 = fs::read_to_string(out.join("binAlpha_1.fastq")).unwrap();
    let bin2 = fs::read_to_string(out.join("binAlpha_2.fastq")).unwrap();
    let unb1 = fs::read_to_string(out.join("unbinned_1.fastq")).unwrap();
    assert!(bin1.contains("@read_bin_1/1"));
    assert!(bin1.contains(&"H".repeat(seq1.len())));
    assert!(bin2.contains("@read_bin_2/2"));
    assert!(bin2.contains(&"F".repeat(seq2.len())));
    assert!(unb1.contains("@read_unb/1"));

    let pe_links = fs::read_to_string(out.join("pe_links.tsv")).unwrap();
    let graph_links = fs::read_to_string(out.join("graph_links.tsv")).unwrap();
    assert!(pe_links.starts_with("FirstId\tSecondId\tWeight"));
    assert!(pe_links.contains("e1\te2\t1.000000"));
    assert!(graph_links.contains("e1\te2\t2.000000"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_binspreader_interleaved_fasta_and_sanitized_bin_filenames() {
    let dir = temp_dir("interleaved_fa");
    let gfa = dir.join("graph.gfa");
    let bins = dir.join("init.tsv");
    let yaml = dir.join("dataset.yaml");
    let inter = dir.join("interleaved.fa");
    let out = dir.join("out");

    let s1 = "ACGTACGTAAAACCCCGGGGTTTTACGTACGTAAAACCCCGGGGTTTT";
    let s2 = "TGCATGCATTTTGGGGCCCCAAAATGCATGCATTTTGGGGCCCCAAAA";
    fs::write(
        &gfa,
        format!(
            "H\tVN:Z:1.1\n\
             S\te1\t{s1}\tdp:f:25.0\n\
             S\te2\t{s2}\tdp:f:25.0\n"
        ),
    )
    .unwrap();
    fs::write(&bins, "e1\t../../evil/bin\n").unwrap();
    fs::write(
        &inter,
        format!(
            ">p1/1\n{s1}\n>p1/2\n{s2}\n>p2/1\n{s1}\n>p2/2\n{s2}\n>p3/1\n{}\n>p3/2\n{}\n",
            "G".repeat(48),
            "C".repeat(48)
        ),
    )
    .unwrap();
    fs::write(
        &yaml,
        "- type: hic\n  interlaced reads:\n    - interleaved.fa\n",
    )
    .unwrap();

    let cfg = BinSpreadConfig {
        dataset: Some(yaml),
        split_reads: true,
        bin_weight_threshold: 0.5,
        ..Default::default()
    };
    let summary = run_binspreader(&gfa, &bins, &out, &cfg).unwrap();
    assert_eq!(summary.pe_links_added, 1);
    assert_eq!(summary.split_reads_binned, 2);
    assert_eq!(summary.split_reads_unbinned, 1);

    // Must write strictly inside `out` using sanitized filename (not traversing outside `out`).
    assert!(out.join("bin_1.fastq").exists());
    assert!(out.join("bin_2.fastq").exists());
    assert!(out.join("unbinned_1.fastq").exists());
    assert!(!dir.join("evil").exists());

    let _ = fs::remove_dir_all(&dir);
}
