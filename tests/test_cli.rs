//! CLI integration tests for `spades-rs`, `spades-qc`, and `spades-eval` binaries.

use std::fs;
use std::path::PathBuf;
use std::process::Command;

fn temp_test_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("spades_cli_test_{name}_{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("create temp test dir");
    dir
}

#[test]
fn test_polish_requires_reads() {
    let dir = temp_test_dir("polish_req");
    let contigs = dir.join("c.fasta");
    fs::write(&contigs, ">c1\nACGTACGTACGTACGTACGTACGTACGT\n").unwrap();

    let out = Command::new(env!("CARGO_BIN_EXE_spades-rs"))
        .args(["polish", contigs.to_str().unwrap()])
        .output()
        .expect("run spades-rs polish");

    assert!(
        !out.status.success(),
        "spades-rs polish without --reads must fail"
    );
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_qc_rejects_zero_window_size_and_zero_threads() {
    let dir = temp_test_dir("qc_bounds");
    let fq = dir.join("r.fq");
    fs::write(
        &fq,
        "@r1\nACGTACGTACGTACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n",
    )
    .unwrap();

    for bin in [
        env!("CARGO_BIN_EXE_spades-qc"),
        env!("CARGO_BIN_EXE_spades-rs"),
    ] {
        let mut args = Vec::new();
        if bin == env!("CARGO_BIN_EXE_spades-rs") {
            args.push("qc");
        }
        args.extend(["-s", fq.to_str().unwrap(), "--window-size", "0"]);
        let out = Command::new(bin).args(&args).output().unwrap();
        assert!(!out.status.success(), "{bin} must reject --window-size 0");
    }

    let out_t0 = Command::new(env!("CARGO_BIN_EXE_spades-qc"))
        .args(["-s", fq.to_str().unwrap(), "-t", "0"])
        .output()
        .unwrap();
    assert!(!out_t0.status.success(), "spades-qc must reject -t 0");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_qc_and_eval_json_output_and_error_paths() {
    let dir = temp_test_dir("qc_eval_json");
    let fq = dir.join("reads.fq");
    let clean = dir.join("clean.fq");
    let qc_json = dir.join("qc.json");
    fs::write(
        &fq,
        "@r1\nACGTACGTACGTACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n",
    )
    .unwrap();

    let qc_out = Command::new(env!("CARGO_BIN_EXE_spades-qc"))
        .args([
            "-s",
            fq.to_str().unwrap(),
            "-o",
            clean.to_str().unwrap(),
            "--json",
            qc_json.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        qc_out.status.success(),
        "spades-qc failed: {}",
        String::from_utf8_lossy(&qc_out.stderr)
    );
    let qc_str = fs::read_to_string(&qc_json).unwrap();
    assert!(qc_str.contains("\"clean\""));

    let contigs = dir.join("contigs.fasta");
    let eval_json = dir.join("eval.json");
    fs::write(&contigs, ">c1\nACGTACGTACGTACGTACGTACGTACGTACGT\n").unwrap();

    let eval_out = Command::new(env!("CARGO_BIN_EXE_spades-eval"))
        .args([
            contigs.to_str().unwrap(),
            "-l",
            "10",
            "--json",
            eval_json.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        eval_out.status.success(),
        "spades-eval failed: {}",
        String::from_utf8_lossy(&eval_out.stderr)
    );
    let eval_str = fs::read_to_string(&eval_json).unwrap();
    assert!(eval_str.contains("\"total_contigs\": 1"));

    // Invalid k and missing file on spades-eval
    let bad_k = Command::new(env!("CARGO_BIN_EXE_spades-eval"))
        .args([contigs.to_str().unwrap(), "-k", "32"])
        .output()
        .unwrap();
    assert!(!bad_k.status.success(), "spades-eval must reject even -k");

    let missing = Command::new(env!("CARGO_BIN_EXE_spades-eval"))
        .arg(dir.join("does_not_exist.fasta"))
        .output()
        .unwrap();
    assert!(
        !missing.status.success(),
        "spades-eval must fail on missing file"
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_assemble_custom_output_stem_scaffolds_and_bounds() {
    let dir = temp_test_dir("assemble_out");
    let fasta_in = dir.join("input_1x.fasta");
    let mut state: u64 = 0x1234_5678_9abc_def0;
    let mut seq = String::with_capacity(320);
    for _ in 0..320 {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1);
        seq.push(match (state >> 32) % 4 {
            0 => 'A',
            1 => 'C',
            2 => 'G',
            _ => 'T',
        });
    }
    fs::write(&fasta_in, format!(">seq1\n{seq}\n")).unwrap();

    let out_file = dir.join("custom_run.fasta");
    let out = Command::new(env!("CARGO_BIN_EXE_spades-rs"))
        .args([
            "assemble",
            "-i",
            fasta_in.to_str().unwrap(),
            "-o",
            out_file.to_str().unwrap(),
            "-c",
            "1",
            "-k",
            "31",
            "--no-polish",
        ])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "assemble -c 1 failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );

    assert!(out_file.exists(), "custom contigs output missing");
    assert!(
        dir.join("custom_run_scaffolds.fasta").exists(),
        "derived <stem>_scaffolds.fasta missing"
    );
    assert!(
        !dir.join("scaffolds.fasta").exists(),
        "hardcoded scaffolds.fasta must not be written for custom output file"
    );
    assert!(dir.join("custom_run.gfa").exists(), "GFA output missing");
    assert!(
        fs::read_to_string(&out_file).unwrap().contains(">contig_1"),
        "1x FASTA input with -c 1 should produce at least 1 contig"
    );

    // Negative coverage and --threads 0 must be rejected
    let neg_cov = Command::new(env!("CARGO_BIN_EXE_spades-rs"))
        .args(["assemble", "-i", fasta_in.to_str().unwrap(), "-c", "-1.0"])
        .output()
        .unwrap();
    assert!(!neg_cov.status.success(), "must reject negative --coverage");

    let zero_threads = Command::new(env!("CARGO_BIN_EXE_spades-rs"))
        .args(["assemble", "-i", fasta_in.to_str().unwrap(), "-t", "0"])
        .output()
        .unwrap();
    assert!(!zero_threads.status.success(), "must reject --threads 0");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_binspreader_cli_and_standalone_binary() {
    let dir = temp_test_dir("binspread_cli");
    let gfa = dir.join("graph.gfa");
    let bins = dir.join("bins.tsv");
    let out1 = dir.join("out_sub");
    let out2 = dir.join("out_bin");

    fs::write(
        &gfa,
        "H\tVN:Z:1.1\n\
         S\tc1\t*\tLN:i:5000\tdp:f:20.0\n\
         S\tc2\t*\tLN:i:200\tdp:f:19.0\n\
         L\tc1\t+\tc2\t+\t30M\n",
    )
    .unwrap();
    fs::write(&bins, "c1\tbin1\n").unwrap();

    let sub = Command::new(env!("CARGO_BIN_EXE_spades-rs"))
        .args([
            "binspread",
            gfa.to_str().unwrap(),
            bins.to_str().unwrap(),
            out1.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        sub.status.success(),
        "spades-rs binspread failed: {}",
        String::from_utf8_lossy(&sub.stderr)
    );
    assert!(fs::read_to_string(out1.join("binning.tsv"))
        .unwrap()
        .contains("c2\tbin1"));

    let standalone = Command::new(env!("CARGO_BIN_EXE_spades-binspreader"))
        .args([
            gfa.to_str().unwrap(),
            bins.to_str().unwrap(),
            out2.to_str().unwrap(),
            "--bin-dist",
        ])
        .output()
        .unwrap();
    assert!(
        standalone.status.success(),
        "spades-binspreader failed: {}",
        String::from_utf8_lossy(&standalone.stderr)
    );
    assert!(out2.join("bin_dist.tsv").exists());

    // Invalid bounds must fail cleanly
    let bad_alpha = Command::new(env!("CARGO_BIN_EXE_spades-binspreader"))
        .args([
            gfa.to_str().unwrap(),
            bins.to_str().unwrap(),
            out2.to_str().unwrap(),
            "--labeled-alpha",
            "1.5",
        ])
        .output()
        .unwrap();
    assert!(!bad_alpha.status.success(), "must reject alpha > 1.0");

    let bad_eps = Command::new(env!("CARGO_BIN_EXE_spades-binspreader"))
        .args([
            gfa.to_str().unwrap(),
            bins.to_str().unwrap(),
            out2.to_str().unwrap(),
            "-e",
            "0",
        ])
        .output()
        .unwrap();
    assert!(!bad_eps.status.success(), "must reject eps <= 0");

    let missing_dataset = Command::new(env!("CARGO_BIN_EXE_spades-binspreader"))
        .args([
            gfa.to_str().unwrap(),
            bins.to_str().unwrap(),
            out2.to_str().unwrap(),
            "-l",
            "0",
        ])
        .output()
        .unwrap();
    assert!(
        !missing_dataset.status.success(),
        "must reject -l without --dataset"
    );

    let reads_no_pe = Command::new(env!("CARGO_BIN_EXE_spades-binspreader"))
        .args([
            gfa.to_str().unwrap(),
            bins.to_str().unwrap(),
            out2.to_str().unwrap(),
            "--reads",
        ])
        .output()
        .unwrap();
    assert!(
        !reads_no_pe.status.success(),
        "must reject --reads without --dataset or -1/-2"
    );

    let bad_bw = Command::new(env!("CARGO_BIN_EXE_spades-binspreader"))
        .args([
            gfa.to_str().unwrap(),
            bins.to_str().unwrap(),
            out2.to_str().unwrap(),
            "-b",
            "1.5",
        ])
        .output()
        .unwrap();
    assert!(!bad_bw.status.success(), "must reject --bin-weight > 1.0");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_spaligner_cli_and_standalone_binary() {
    let dir = temp_test_dir("spalign_cli");
    let gfa = dir.join("graph.gfa");
    let reads = dir.join("reads.fa");
    let out1 = dir.join("out_sub");
    let out2 = dir.join("out_bin");

    let s1 = "AAACCCGGGTTTATACGTACGTACGTACGTACGTACGTACGT";
    let s2 = "ACGTACGTACGTTTTAAACCCGGGCCCAAATTTTGGGCCCAA";
    let mut read_seq = s1[..s1.len() - 12].to_string();
    read_seq.push_str(s2);
    fs::write(
        &gfa,
        format!("H\tVN:Z:1.1\nS\ts1\t{s1}\nS\ts2\t{s2}\nL\ts1\t+\ts2\t+\t12M\n"),
    )
    .unwrap();
    fs::write(&reads, format!(">long1\n{read_seq}\n")).unwrap();

    let sub = Command::new(env!("CARGO_BIN_EXE_spades-rs"))
        .args([
            "align",
            "-g",
            gfa.to_str().unwrap(),
            "-s",
            reads.to_str().unwrap(),
            "-o",
            out1.to_str().unwrap(),
            "--min-len",
            "20",
        ])
        .output()
        .unwrap();
    assert!(
        sub.status.success(),
        "spades-rs align failed: {}",
        String::from_utf8_lossy(&sub.stderr)
    );
    assert!(fs::read_to_string(out1.join("alignment.tsv"))
        .unwrap()
        .contains("s1+,s2+"));

    let standalone = Command::new(env!("CARGO_BIN_EXE_spades-spaligner"))
        .args([
            "-d",
            "nanopore",
            "-g",
            gfa.to_str().unwrap(),
            "-s",
            reads.to_str().unwrap(),
            "-o",
            out2.to_str().unwrap(),
            "-f",
            "tsv,gaf,gpa,fasta",
            "--min-len",
            "20",
        ])
        .output()
        .unwrap();
    assert!(
        standalone.status.success(),
        "spades-spaligner failed: {}",
        String::from_utf8_lossy(&standalone.stderr)
    );
    assert!(out2.join("alignment.gaf").exists());
    assert!(out2.join("alignment.gpa").exists());
    assert!(out2.join("alignment.fasta").exists());

    let bad_threads = Command::new(env!("CARGO_BIN_EXE_spades-spaligner"))
        .args([
            "-g",
            gfa.to_str().unwrap(),
            "-s",
            reads.to_str().unwrap(),
            "-t",
            "0",
        ])
        .output()
        .unwrap();
    assert!(!bad_threads.status.success(), "must reject --threads 0");

    let bad_preset = Command::new(env!("CARGO_BIN_EXE_spades-spaligner"))
        .args([
            "-d",
            "illumina",
            "-g",
            gfa.to_str().unwrap(),
            "-s",
            reads.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        !bad_preset.status.success(),
        "must reject invalid datatype preset"
    );

    let _ = fs::remove_dir_all(&dir);
}
