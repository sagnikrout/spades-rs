//! Shared CLI argument definitions, validators, and subcommand runners for `spades-rs`, `spades-qc`, and `spades-eval`.

use crate::eval::{evaluate_assembly, polish_assembly_file};
use crate::fastq::PhredEncoding;
use crate::qc::{process_paired_reads, process_single_reads, QcConfig};
use clap::Args;
use std::path::{Path, PathBuf};

/// Validates the $k$-mer size: must be an odd integer between 11 and 127 (inclusive).
///
/// ```
/// use spades_rs::cli::validate_k;
/// assert_eq!(validate_k("31"), Ok(31));
/// assert!(validate_k("32").is_err());
/// assert!(validate_k("9").is_err());
/// ```
///
/// # Errors
/// Returns an error string if `s` is not an integer, is outside `11..=127`, or is even.
pub fn validate_k(s: &str) -> Result<usize, String> {
    let k: usize = s
        .parse()
        .map_err(|_| format!("'{s}' is not a valid integer"))?;
    if k < 11 {
        return Err(format!("k={k} is too small; minimum is 11"));
    }
    if k > 127 {
        return Err(format!("k={k} exceeds maximum of 127 (Kmer256 limit)"));
    }
    if k.is_multiple_of(2) {
        return Err(format!("k={k} is even; SPAdes requires an odd k-mer size"));
    }
    Ok(k)
}

/// Validates a strictly positive integer (`>= 1`).
///
/// # Errors
/// Returns an error string if `s` is not a valid integer or is `0`.
pub fn validate_positive_usize(s: &str) -> Result<usize, String> {
    let v: usize = s
        .parse()
        .map_err(|_| format!("'{s}' is not a valid integer"))?;
    if v == 0 {
        return Err("value must be >= 1".to_string());
    }
    Ok(v)
}

/// Validates a non-negative finite floating-point parameter (e.g. coverage cutoff).
///
/// # Errors
/// Returns an error string if `s` is not finite or is negative.
pub fn validate_non_negative_f64(s: &str) -> Result<f64, String> {
    let v: f64 = s
        .parse()
        .map_err(|_| format!("'{s}' is not a valid number"))?;
    if !v.is_finite() || v < 0.0 {
        return Err(format!(
            "value must be a non-negative finite number (got {s})"
        ));
    }
    Ok(v)
}

/// Validates a strictly positive finite floating-point parameter (e.g. memory budget in GB).
///
/// # Errors
/// Returns an error string if `s` is not finite or is `<= 0.0`.
pub fn validate_positive_f64(s: &str) -> Result<f64, String> {
    let v: f64 = s
        .parse()
        .map_err(|_| format!("'{s}' is not a valid number"))?;
    if !v.is_finite() || v <= 0.0 {
        return Err(format!("value must be a positive finite number (got {s})"));
    }
    Ok(v)
}

/// Shared CLI arguments for FASTQ quality control, adapter trimming, and preprocessing.
#[derive(Args, Debug, Clone)]
pub struct QcArgs {
    /// Forward paired-end reads file (FASTQ / FASTQ.GZ)
    #[arg(short = '1', long = "pe1-1", value_name = "FILE")]
    pub pe1_1: Option<PathBuf>,

    /// Reverse paired-end reads file (FASTQ / FASTQ.GZ)
    #[arg(short = '2', long = "pe1-2", value_name = "FILE")]
    pub pe1_2: Option<PathBuf>,

    /// Single-end reads file (FASTQ / FASTQ.GZ)
    #[arg(short = 's', long = "single", value_name = "FILE", conflicts_with_all = ["pe1_1", "pe1_2"])]
    pub single: Option<PathBuf>,

    /// Clean output file for forward reads (or single reads)
    #[arg(short = 'o', long = "out1", value_name = "FILE")]
    pub out1: Option<PathBuf>,

    /// Clean output file for reverse reads
    #[arg(
        short = 'O',
        long = "out2",
        value_name = "FILE",
        conflicts_with = "single"
    )]
    pub out2: Option<PathBuf>,

    /// Output file for surviving unpaired / singleton reads from filtered pairs
    #[arg(long = "unpaired", value_name = "FILE", conflicts_with = "single")]
    pub unpaired: Option<PathBuf>,

    /// Minimum Phred quality threshold for sliding-window trimming
    #[arg(long, default_value_t = 15)]
    pub min_quality: u8,

    /// Sliding window size for quality trimming (must be >= 1)
    #[arg(long, default_value_t = 4, value_parser = validate_positive_usize)]
    pub window_size: usize,

    /// Minimum read length to keep after trimming
    #[arg(short = 'l', long = "min-len", default_value_t = 30)]
    pub min_len: usize,

    /// Maximum allowed uncalled 'N' bases per read
    #[arg(long, default_value_t = 3)]
    pub max_ns: usize,

    /// Minimum trailing poly-G length to trim (two-color NextSeq/NovaSeq artifact; 0 to disable)
    #[arg(long, default_value_t = 5)]
    pub trim_poly_g: usize,

    /// Minimum adapter overlap length for 3' adapter clipping
    #[arg(long, default_value_t = 10)]
    pub min_adapter_overlap: usize,

    /// Additional custom adapter sequence(s) to trim
    #[arg(long = "adapter", num_args = 1..)]
    pub adapters: Option<Vec<String>>,

    /// Force Phred+64 encoding format
    #[arg(long, conflicts_with = "phred33")]
    pub phred64: bool,

    /// Force Phred+33 encoding format
    #[arg(long, conflicts_with = "phred64")]
    pub phred33: bool,

    /// Number of worker threads (defaults to system logical threads)
    #[arg(short = 't', long = "threads", value_parser = validate_positive_usize)]
    pub threads: Option<usize>,

    /// Save machine-readable QC report to JSON file
    #[arg(long = "json", value_name = "FILE")]
    pub json: Option<PathBuf>,
}

/// Shared CLI arguments for QUAST-style assembly evaluation.
#[derive(Args, Debug, Clone)]
pub struct EvalArgs {
    /// Assembly contigs or scaffolds FASTA file (plain text or .gz)
    #[arg(value_name = "CONTIGS")]
    pub contigs: PathBuf,

    /// Reference genome FASTA file for genome fraction and mismatch scoring
    #[arg(short = 'r', long = "reference", value_name = "FILE")]
    pub reference: Option<PathBuf>,

    /// Minimum contig length cutoff (bp)
    #[arg(short = 'l', long = "min-len", default_value_t = 200)]
    pub min_len: usize,

    /// Save machine-readable evaluation report to JSON file
    #[arg(long = "json", value_name = "FILE")]
    pub json: Option<PathBuf>,
}

/// Shared polishing tuning options (`k`, `min_coverage`, `careful`).
#[derive(Args, Debug, Clone)]
pub struct PolishTuningArgs {
    /// K-mer size for polishing alignment anchors (odd integer between 11 and 127)
    #[arg(short = 'k', default_value_t = 21, value_parser = validate_k)]
    pub k: usize,

    /// Minimum coverage threshold required to alter a consensus base
    #[arg(long = "min-coverage", default_value_t = 5)]
    pub min_coverage: u32,

    /// Enable careful polishing mode
    #[arg(long)]
    pub careful: bool,
}

/// Shared CLI arguments for standalone consensus base polishing (`spades-rs polish`).
#[derive(Args, Debug, Clone)]
pub struct PolishArgs {
    /// Assembly contigs or scaffolds FASTA file to polish
    #[arg(value_name = "CONTIGS")]
    pub contigs: PathBuf,

    /// Read files for polishing (comma-separated or multiple flags)
    #[arg(short = 'i', long = "reads", value_delimiter = ',', num_args = 1.., required = true)]
    pub reads: Vec<PathBuf>,

    /// Output path for polished contigs FASTA
    #[arg(short = 'o', long = "output", default_value = "polished_contigs.fasta")]
    pub output: PathBuf,

    /// Shared polishing tuning flags
    #[command(flatten)]
    pub tuning: PolishTuningArgs,
}

/// Executes the read QC and preprocessing workflow for both `spades-rs qc` and `spades-qc`.
///
/// # Errors
/// Returns an error if thread pool initialization fails, inputs are missing/inconsistent, or I/O fails.
pub fn run_qc_cmd(args: QcArgs) -> anyhow::Result<()> {
    if let Some(t) = args.threads {
        rayon::ThreadPoolBuilder::new()
            .num_threads(t)
            .build_global()?;
    }

    let mut cfg = QcConfig {
        min_quality: args.min_quality,
        window_size: args.window_size,
        min_length: args.min_len,
        max_ns: args.max_ns,
        trim_poly_g: args.trim_poly_g,
        min_adapter_overlap: args.min_adapter_overlap,
        threads: args.threads,
        ..Default::default()
    };

    if args.phred64 {
        cfg.phred_override = Some(PhredEncoding::Phred64);
    } else if args.phred33 {
        cfg.phred_override = Some(PhredEncoding::Phred33);
    }

    if let Some(user_adapters) = args.adapters {
        for ad in user_adapters {
            let bytes = ad.into_bytes();
            cfg.adapters_r1.push(bytes.clone());
            cfg.adapters_r2.push(bytes);
        }
    }

    let report = match (args.pe1_1, args.pe1_2, args.single) {
        (Some(r1), Some(r2), None) => {
            let o1 = args
                .out1
                .unwrap_or_else(|| PathBuf::from("clean_1.fastq.gz"));
            let o2 = args
                .out2
                .unwrap_or_else(|| PathBuf::from("clean_2.fastq.gz"));
            process_paired_reads(&r1, &r2, &o1, &o2, args.unpaired.as_deref(), &cfg)?
        }
        (None, None, Some(s)) => {
            let o = args
                .out1
                .unwrap_or_else(|| PathBuf::from("clean_single.fastq.gz"));
            process_single_reads(&s, &o, &cfg)?
        }
        (Some(_), None, _) | (None, Some(_), _) => {
            anyhow::bail!("Paired-end processing requires both -1/--pe1-1 and -2/--pe1-2.");
        }
        (None, None, None) => {
            anyhow::bail!(
                "No input reads provided. Specify -1 and -2 for paired reads, or -s for single reads."
            );
        }
        (Some(_), Some(_), Some(_)) => {
            anyhow::bail!("Cannot mix paired reads (-1/-2) and single reads (-s) in one run.");
        }
    };

    report.print_summary();

    if let Some(json_path) = args.json {
        std::fs::write(&json_path, report.to_json())?;
        println!("  QC JSON report saved to: {}", json_path.display());
    }

    Ok(())
}

/// Evaluates an assembly FASTA file and prints/writes the QUAST-style report.
///
/// # Errors
/// Returns an error if input files cannot be read or JSON output cannot be written.
pub fn run_eval_cmd(args: &EvalArgs) -> anyhow::Result<()> {
    run_eval_on_target(
        &args.contigs,
        args.reference.as_deref(),
        args.min_len,
        args.json.as_deref(),
    )
}

/// Evaluates an explicit contigs target path with optional reference and JSON export.
///
/// # Errors
/// Returns an error if evaluation or JSON export fails.
pub fn run_eval_on_target(
    contigs: &Path,
    reference: Option<&Path>,
    min_len: usize,
    json: Option<&Path>,
) -> anyhow::Result<()> {
    let metrics = evaluate_assembly(contigs, reference, min_len)?;
    metrics.print_summary();
    if let Some(json_path) = json {
        std::fs::write(json_path, metrics.to_json())?;
        println!("  Evaluation JSON report saved to: {}", json_path.display());
    }
    Ok(())
}

/// Executes standalone consensus base polishing.
///
/// # Errors
/// Returns an error if `reads` is empty, `output == contigs`, or polishing/I/O fails.
pub fn run_polish_cmd(args: &PolishArgs) -> anyhow::Result<()> {
    println!("Running Stage 5 standalone consensus base polishing...");
    let corrected = polish_assembly_file(
        &args.contigs,
        &args.reads,
        &args.output,
        args.tuning.k,
        args.tuning.min_coverage,
        args.tuning.careful,
    )?;
    println!(
        "Consensus polishing completed: {corrected} bases modified. Output saved to: {}",
        args.output.display()
    );
    Ok(())
}
