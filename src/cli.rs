use crate::binspreader::{run_binspreader, AssignStrategy, BinSpreadConfig, RefinerMode};
use crate::eval::{evaluate_assembly, polish_assembly_file};
use crate::fastq::PhredEncoding;
use crate::qc::{process_paired_reads, process_single_reads, QcConfig};
use crate::spaligner::{align_long_reads_to_gfa, SpalignConfig, SpalignFormat, SpalignPreset};
use clap::{Args, ValueEnum};
use std::path::{Path, PathBuf};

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

#[cfg(test)]
mod tests {
    use super::validate_k;

    #[test]
    fn test_validate_k() {
        assert_eq!(validate_k("21"), Ok(21));
        assert_eq!(validate_k("127"), Ok(127));
        assert!(validate_k("20").is_err());
        assert!(validate_k("12").is_err());
        assert!(validate_k("129").is_err());
        assert!(validate_k("abc").is_err());
    }
}

pub fn validate_positive_usize(s: &str) -> Result<usize, String> {
    let v: usize = s
        .parse()
        .map_err(|_| format!("'{s}' is not a valid integer"))?;
    if v == 0 {
        return Err("value must be >= 1".to_string());
    }
    Ok(v)
}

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

pub fn validate_positive_f64(s: &str) -> Result<f64, String> {
    let v: f64 = s
        .parse()
        .map_err(|_| format!("'{s}' is not a valid number"))?;
    if !v.is_finite() || v <= 0.0 {
        return Err(format!("value must be a positive finite number (got {s})"));
    }
    Ok(v)
}

pub fn validate_unit_interval_f64(s: &str) -> Result<f64, String> {
    let v: f64 = s
        .parse()
        .map_err(|_| format!("'{s}' is not a valid number"))?;
    if !v.is_finite() || !(0.0..=1.0).contains(&v) {
        return Err(format!("value must be in [0.0, 1.0] (got {s})"));
    }
    Ok(v)
}

#[derive(Args, Debug, Clone)]
pub struct QcArgs {
    #[arg(short = '1', long = "pe1-1", value_name = "FILE")]
    pub pe1_1: Option<PathBuf>,

    #[arg(short = '2', long = "pe1-2", value_name = "FILE")]
    pub pe1_2: Option<PathBuf>,

    #[arg(short = 's', long = "single", value_name = "FILE", conflicts_with_all = ["pe1_1", "pe1_2"])]
    pub single: Option<PathBuf>,

    #[arg(short = 'o', long = "out1", value_name = "FILE")]
    pub out1: Option<PathBuf>,

    #[arg(
        short = 'O',
        long = "out2",
        value_name = "FILE",
        conflicts_with = "single"
    )]
    pub out2: Option<PathBuf>,

    #[arg(long = "unpaired", value_name = "FILE", conflicts_with = "single")]
    pub unpaired: Option<PathBuf>,

    #[arg(long, default_value_t = 15)]
    pub min_quality: u8,

    #[arg(long, default_value_t = 4, value_parser = validate_positive_usize)]
    pub window_size: usize,

    #[arg(short = 'l', long = "min-len", default_value_t = 30)]
    pub min_len: usize,

    #[arg(long, default_value_t = 3)]
    pub max_ns: usize,

    #[arg(long, default_value_t = 5)]
    pub trim_poly_g: usize,

    #[arg(long, default_value_t = 10)]
    pub min_adapter_overlap: usize,

    #[arg(long = "adapter", num_args = 1..)]
    pub adapters: Option<Vec<String>>,

    #[arg(long, conflicts_with = "phred33")]
    pub phred64: bool,

    #[arg(long, conflicts_with = "phred64")]
    pub phred33: bool,

    #[arg(short = 't', long = "threads", value_parser = validate_positive_usize)]
    pub threads: Option<usize>,

    #[arg(long = "json", value_name = "FILE")]
    pub json: Option<PathBuf>,
}

#[derive(Args, Debug, Clone)]
pub struct EvalArgs {
    #[arg(value_name = "CONTIGS")]
    pub contigs: PathBuf,

    #[arg(short = 'r', long = "reference", value_name = "FILE")]
    pub reference: Option<PathBuf>,

    #[arg(short = 'l', long = "min-len", default_value_t = 200)]
    pub min_len: usize,

    #[arg(long = "json", value_name = "FILE")]
    pub json: Option<PathBuf>,
}

#[derive(Args, Debug, Clone)]
pub struct PolishTuningArgs {
    #[arg(short = 'k', default_value_t = 21, value_parser = validate_k)]
    pub k: usize,

    #[arg(long = "min-coverage", default_value_t = 5)]
    pub min_coverage: u32,

    #[arg(long)]
    pub careful: bool,
}

#[derive(Args, Debug, Clone)]
pub struct PolishArgs {
    #[arg(value_name = "CONTIGS")]
    pub contigs: PathBuf,

    #[arg(short = 'i', long = "reads", value_delimiter = ',', num_args = 1.., required = true)]
    pub reads: Vec<PathBuf>,

    #[arg(short = 'o', long = "output", default_value = "polished_contigs.fasta")]
    pub output: PathBuf,

    #[command(flatten)]
    pub tuning: PolishTuningArgs,
}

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

pub fn run_eval_cmd(args: &EvalArgs) -> anyhow::Result<()> {
    run_eval_on_target(
        &args.contigs,
        args.reference.as_deref(),
        args.min_len,
        args.json.as_deref(),
    )
}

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

#[derive(Copy, Clone, Debug, ValueEnum)]
pub enum BinAssignCli {
    Mle,
    Max,
}

#[derive(Copy, Clone, Debug, ValueEnum)]
pub enum BinRefinerCli {
    Corr,
    Prop,
}

#[derive(Args, Debug, Clone)]
pub struct BinSpreadArgs {
    #[arg(value_name = "GFA")]
    pub gfa: PathBuf,

    #[arg(value_name = "BINNING_TSV")]
    pub binning: PathBuf,

    #[arg(value_name = "OUT_DIR")]
    pub output_dir: PathBuf,

    #[arg(long = "paths", value_name = "FILE")]
    pub paths: Option<PathBuf>,

    #[arg(long = "dataset", value_name = "YAML", conflicts_with_all = ["pe1_1", "pe1_2"])]
    pub dataset: Option<PathBuf>,

    #[arg(
        short = 'l',
        long = "lib-index",
        value_name = "IDX",
        requires = "dataset"
    )]
    pub lib_index: Option<usize>,

    #[arg(short = '1', long = "pe1-1", value_name = "FILE", requires = "pe1_2")]
    pub pe1_1: Option<PathBuf>,

    #[arg(short = '2', long = "pe1-2", value_name = "FILE", requires = "pe1_1")]
    pub pe1_2: Option<PathBuf>,

    #[arg(short = 't', long = "threads", value_parser = validate_positive_usize)]
    pub threads: Option<usize>,

    #[arg(short = 'e', long = "eps", default_value_t = 1e-5, value_parser = validate_positive_f64)]
    pub eps: f64,

    #[arg(short = 'n', long = "max-iter", default_value_t = 5000, value_parser = validate_positive_usize)]
    pub max_iter: usize,

    #[arg(short = 'm', long = "allow-multiple")]
    pub allow_multiple: bool,

    #[arg(short = 'S', long = "strategy", value_enum, default_value_t = BinAssignCli::Mle)]
    pub strategy: BinAssignCli,

    #[arg(short = 'R', long = "refiner", value_enum, default_value_t = BinRefinerCli::Corr)]
    pub refiner: BinRefinerCli,

    #[arg(long = "labeled-alpha", default_value_t = 0.6, value_parser = validate_unit_interval_f64)]
    pub labeled_alpha: f64,

    #[arg(long = "sparse-propagation")]
    pub sparse_propagation: bool,

    #[arg(long = "no-unbinned-bin")]
    pub no_unbinned_bin: bool,

    #[arg(long = "metaalpha", default_value_t = 0.6, value_parser = validate_unit_interval_f64)]
    pub metaalpha: f64,

    #[arg(long = "length-threshold", default_value_t = 5000, value_parser = validate_positive_usize)]
    pub length_threshold: usize,

    #[arg(long = "distance-bound", default_value_t = 10_000)]
    pub distance_bound: usize,

    #[arg(long = "cami")]
    pub cami: bool,

    #[arg(long = "zero-bin")]
    pub zero_bin: bool,

    #[arg(long = "tall-multi")]
    pub tall_multi: bool,

    #[arg(long = "bin-dist")]
    pub bin_dist: bool,

    #[arg(short = 'r', long = "reads")]
    pub split_reads: bool,

    #[arg(short = 'b', long = "bin-weight", default_value_t = 0.1, value_parser = validate_unit_interval_f64)]
    pub bin_weight: f64,

    #[arg(long = "debug")]
    pub debug: bool,
}

pub fn run_binspread_cmd(args: BinSpreadArgs) -> anyhow::Result<()> {
    if let Some(t) = args.threads {
        rayon::ThreadPoolBuilder::new()
            .num_threads(t)
            .build_global()?;
    }

    let paired_reads = match (args.pe1_1, args.pe1_2) {
        (Some(r1), Some(r2)) => Some((r1, r2)),
        _ => None,
    };

    let cfg = BinSpreadConfig {
        strategy: match args.strategy {
            BinAssignCli::Mle => AssignStrategy::MaxLikelihood,
            BinAssignCli::Max => AssignStrategy::MajorityLength,
        },
        refiner: match args.refiner {
            BinRefinerCli::Corr => RefinerMode::Correction,
            BinRefinerCli::Prop => RefinerMode::Propagation,
        },
        allow_multiple: args.allow_multiple,
        eps: args.eps,
        max_iter: args.max_iter,
        labeled_alpha: args.labeled_alpha,
        sparse_propagation: args.sparse_propagation,
        no_unbinned_bin: args.no_unbinned_bin,
        metaalpha: args.metaalpha,
        length_threshold: args.length_threshold,
        distance_bound: args.distance_bound,
        cami: args.cami,
        zero_bin: args.zero_bin,
        tall_multi: args.tall_multi,
        bin_dist: args.bin_dist,
        paths_file: args.paths,
        paired_reads,
        dataset: args.dataset,
        lib_index: args.lib_index,
        split_reads: args.split_reads,
        bin_weight_threshold: args.bin_weight,
        debug: args.debug,
        ..Default::default()
    };

    let summary = run_binspreader(&args.gfa, &args.binning, &args.output_dir, &cfg)?;
    println!("===========================================================");
    println!("        BINSPREADER: GRAPH BIN REFINEMENT SUMMARY          ");
    println!("===========================================================");
    println!("  GFA Segments:           {}", summary.total_segments);
    println!("  Scaffolds / Contigs:    {}", summary.total_scaffolds);
    println!("  Active Bins:            {}", summary.total_bins);
    println!(
        "  Initially Binned:       {}",
        summary.initial_binned_scaffolds
    );
    println!(
        "  Refined Binned:         {}",
        summary.final_binned_scaffolds
    );
    if summary.pe_links_added > 0 {
        println!("  PE / Hi-C Links Added:  {}", summary.pe_links_added);
    }
    if cfg.split_reads {
        println!("  Split Read Pairs (Bin): {}", summary.split_reads_binned);
        println!("  Split Read Pairs (Unb): {}", summary.split_reads_unbinned);
    }
    println!(
        "  Propagation Steps:      {} ({})",
        summary.iterations,
        if summary.converged {
            "converged"
        } else {
            "max_iter reached"
        }
    );
    println!("  Output Directory:       {}", summary.output_dir.display());
    println!("===========================================================");
    Ok(())
}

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

#[derive(Copy, Clone, Debug, ValueEnum)]
pub enum SpalignPresetCli {
    Nanopore,
    Pacbio,
    Hifi,
}

#[derive(Copy, Clone, Debug, ValueEnum)]
pub enum SpalignFormatCli {
    Tsv,
    Fasta,
    Gpa,
    Gaf,
}

#[derive(Args, Debug, Clone)]
pub struct AlignArgs {
    #[arg(short = 'd', long = "datatype", value_enum, default_value_t = SpalignPresetCli::Nanopore)]
    pub datatype: SpalignPresetCli,

    #[arg(short = 's', long = "sequences", value_name = "FILE", required = true)]
    pub sequences: PathBuf,

    #[arg(short = 'g', long = "graph", value_name = "GFA", required = true)]
    pub graph: PathBuf,

    #[arg(
        short = 'o',
        long = "outdir",
        value_name = "DIR",
        default_value = "spaligner_result"
    )]
    pub outdir: PathBuf,

    #[arg(short = 'k', long = "kmer", value_parser = validate_k)]
    pub kmer: Option<usize>,

    #[arg(long = "seed-k")]
    pub seed_k: Option<usize>,

    #[arg(long = "max-seed-occ", default_value_t = 12, value_parser = validate_positive_usize)]
    pub max_seed_occ: usize,

    #[arg(long = "min-len", default_value_t = 200, value_parser = validate_positive_usize)]
    pub min_len: usize,

    #[arg(
        short = 'f',
        long = "format",
        value_enum,
        value_delimiter = ',',
        default_values_t = [SpalignFormatCli::Tsv]
    )]
    pub format: Vec<SpalignFormatCli>,

    #[arg(short = 't', long = "threads", value_parser = validate_positive_usize)]
    pub threads: Option<usize>,
}

pub fn run_align_cmd(args: AlignArgs) -> anyhow::Result<()> {
    if let Some(t) = args.threads {
        rayon::ThreadPoolBuilder::new()
            .num_threads(t)
            .build_global()?;
    }

    let formats = args
        .format
        .into_iter()
        .map(|f| match f {
            SpalignFormatCli::Tsv => SpalignFormat::Tsv,
            SpalignFormatCli::Fasta => SpalignFormat::Fasta,
            SpalignFormatCli::Gpa => SpalignFormat::Gpa,
            SpalignFormatCli::Gaf => SpalignFormat::Gaf,
        })
        .collect();

    let cfg = SpalignConfig {
        preset: match args.datatype {
            SpalignPresetCli::Nanopore => SpalignPreset::Nanopore,
            SpalignPresetCli::Pacbio => SpalignPreset::PacBio,
            SpalignPresetCli::Hifi => SpalignPreset::HiFi,
        },
        kmer_size: args.kmer,
        seed_k: args.seed_k,
        max_seed_occ: args.max_seed_occ,
        min_chain_len: args.min_len,
        formats,
        ..Default::default()
    };

    let summary = align_long_reads_to_gfa(&args.graph, &args.sequences, &args.outdir, &cfg)?;
    println!("===========================================================");
    println!("        SPALIGNER: LONG READ TO GFA ALIGNMENT SUMMARY      ");
    println!("===========================================================");
    println!(
        "  GFA Segments / Links:   {} / {}",
        summary.total_segments, summary.total_links
    );
    println!("  Inferred Graph k:       {}", summary.inferred_k);
    println!("  Input Long Reads:       {}", summary.total_reads);
    println!(
        "  Aligned Reads / Paths:  {} / {}",
        summary.aligned_reads, summary.aligned_paths
    );
    println!(
        "  Aligned Read Bases:     {} bp",
        summary.total_aligned_bases
    );
    println!("  Output Directory:       {}", summary.output_dir.display());
    println!("===========================================================");
    Ok(())
}
