//! Primary CLI entry point for `spades-rs` (`assemble`, `qc`, `eval`, `polish`, and `benchmark`).

use clap::{Args, Parser, Subcommand};
use spades_rs::assemble::{
    run_assembly, write_contigs_fasta, AssemblerConfig, AssemblyMode, PolishMode,
};
use spades_rs::cli::{
    run_eval_cmd, run_eval_on_target, run_polish_cmd, run_qc_cmd, validate_k,
    validate_non_negative_f64, validate_positive_f64, validate_positive_usize, EvalArgs,
    PolishArgs, QcArgs,
};
use spades_rs::multik::{run_multik_assembly, MultiKConfig};
use spades_rs::scaffold::write_scaffolds_fasta;
use std::path::{Path, PathBuf};
use std::time::Instant;

#[derive(Parser, Debug)]
#[command(name = "spades-rs")]
#[command(version)]
#[command(about = "A Rust-based de novo genome assembler designed for low-memory environments")]
#[command(
    after_help = "Citations:\n  SPAdes: Bankevich et al. (2012) J Comput Biol 19(5):455-477\n  Protocol: Prjibelski et al. (2020) Curr Protoc Bioinformatics 70(1):e102\n  SpLitteR: Tolstoganov et al. (2024) PeerJ 12:e18050\n  See README.md for full citations & BibTeX entries."
)]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

#[derive(Args, Debug)]
#[allow(clippy::struct_excessive_bools)]
struct AssembleArgs {
    /// Input FASTQ / FASTA files (can specify multiple or gzipped .fq.gz)
    #[arg(short, long, num_args = 0..)]
    inputs: Vec<PathBuf>,

    /// File with forward paired-end reads (SPAdes -1 option)
    #[arg(short = '1', long = "pe1-1", value_name = "FILE")]
    pe1_1: Option<PathBuf>,

    /// File with reverse paired-end reads (SPAdes -2 option)
    #[arg(short = '2', long = "pe1-2", value_name = "FILE")]
    pe1_2: Option<PathBuf>,

    /// File with unpaired / single reads (SPAdes -s option)
    #[arg(short = 's', long = "pe1-s", value_name = "FILE")]
    pe1_s: Option<PathBuf>,

    /// File with interleaved paired-end reads (SPAdes --12 option)
    #[arg(long = "12", value_name = "FILE", conflicts_with_all = ["pe1_1", "pe1_2", "pe1_s"])]
    pe1_12: Option<PathBuf>,

    /// Output contigs FASTA file or output directory
    #[arg(short, long, default_value = "contigs.fasta")]
    output: PathBuf,

    /// K-mer size (must be odd, between 11 and 127)
    #[arg(short, long, default_value_t = 31, value_parser = validate_k)]
    k: usize,

    /// Minimum average coverage threshold for contigs
    #[arg(short, long, default_value_t = 5.0, value_parser = validate_non_negative_f64)]
    coverage: f64,

    /// Minimum contig length to output (bp)
    #[arg(short, long, default_value_t = 200)]
    min_len: usize,

    /// Number of worker threads (defaults to system logical threads)
    #[arg(short, long, value_parser = validate_positive_usize)]
    threads: Option<usize>,

    /// Run BayesHammer read error correction before assembling
    #[arg(long)]
    error_correct: bool,

    /// Run careful mode (tries to reduce number of mismatches and short indels)
    #[arg(long)]
    careful: bool,

    /// Enable metaSPAdes metagenomics mode for uneven coverage datasets
    #[arg(long, conflicts_with_all = ["plasmid", "rna", "sc", "diploid"])]
    meta: bool,

    /// Enable plasmidSPAdes mode to extract plasmids into a separate FASTA
    #[arg(long, conflicts_with_all = ["meta", "rna", "sc", "diploid"])]
    plasmid: bool,

    /// Enable rnaSPAdes mode for transcriptome and alternative splicing isoforms
    #[arg(long, conflicts_with_all = ["meta", "plasmid", "sc", "diploid"])]
    rna: bool,

    /// Enable scSPAdes mode for single-cell MDA coverage normalization
    #[arg(long, conflicts_with_all = ["meta", "plasmid", "rna", "diploid"])]
    sc: bool,

    /// Enable dipSPAdes mode separating heterozygous polymorphic bubbles into haplotigs.fasta
    #[arg(long, conflicts_with_all = ["meta", "plasmid", "rna", "sc"])]
    diploid: bool,

    /// Forward mate-pair reads (jumping library, 3-8 kb insert)
    #[arg(long = "mp1-1", requires = "mp1_2")]
    mp1_1: Option<PathBuf>,

    /// Reverse mate-pair reads (jumping library, 3-8 kb insert)
    #[arg(long = "mp1-2", requires = "mp1_1")]
    mp1_2: Option<PathBuf>,

    /// Disable consensus base polishing
    #[arg(long)]
    no_polish: bool,

    /// Oxford Nanopore reads for hybrid long-read repeat bridging
    #[arg(long)]
    nanopore: Option<PathBuf>,

    /// PacBio HiFi reads for hybrid long-read repeat bridging
    #[arg(long)]
    pacbio: Option<PathBuf>,

    /// Path to trusted contigs / prior high-confidence backbones
    #[arg(long, value_delimiter = ',', num_args = 1..)]
    trusted_contigs: Option<Vec<PathBuf>>,

    /// File with barcoded linked reads for SpLitteR repeat resolution (TELL-Seq or 10x)
    #[arg(long = "splitter", aliases = ["linked-reads"], value_delimiter = ',', num_args = 1..)]
    splitter: Option<Vec<PathBuf>>,

    /// Optional list of k-mers for multi-k iterative assembly (e.g. 21,33,55)
    #[arg(long, value_delimiter = ',', num_args = 1.., value_parser = validate_k)]
    multik: Option<Vec<usize>>,

    /// Maximum physical memory budget in GB (defaults to Available System RAM - 20%)
    #[arg(long, value_parser = validate_positive_f64)]
    max_memory: Option<f64>,
}

#[derive(Subcommand, Debug)]
#[allow(clippy::large_enum_variant)]
enum Commands {
    /// Assemble reads from FASTQ / FASTA files into contigs and scaffolds
    Assemble(AssembleArgs),

    /// Stage 2: Quality control, adapter clipping, and read preprocessing
    #[command(name = "qc", aliases = ["preprocess"])]
    Qc(QcArgs),

    /// Stage 5: QUAST-equivalent assembly evaluation
    #[command(name = "eval")]
    Eval(EvalArgs),

    /// Stage 5: Standalone consensus base polishing for draft contigs
    #[command(name = "polish")]
    Polish(PolishArgs),

    /// Run automatic benchmark on SPAdes reference test dataset
    Benchmark {
        /// Path to SPAdes test dataset directory (defaults to data/)
        #[arg(long)]
        test_dir: Option<PathBuf>,

        /// K-mer size
        #[arg(short, long, default_value_t = 31, value_parser = validate_k)]
        k: usize,
    },
}

struct OutputPaths {
    contigs: PathBuf,
    scaffolds: PathBuf,
    gfa: PathBuf,
    plasmids: PathBuf,
    haplotigs: PathBuf,
}

fn derive_output_paths(output: &Path) -> anyhow::Result<OutputPaths> {
    if output.is_dir() || output.extension().is_none() {
        std::fs::create_dir_all(output)?;
        return Ok(OutputPaths {
            contigs: output.join("contigs.fasta"),
            scaffolds: output.join("scaffolds.fasta"),
            gfa: output.join("assembly_graph.gfa"),
            plasmids: output.join("plasmids.fasta"),
            haplotigs: output.join("haplotigs.fasta"),
        });
    }

    if let Some(parent) = output.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }

    let file_name = output.file_name().and_then(|s| s.to_str()).unwrap_or("");
    if file_name == "contigs.fasta" {
        return Ok(OutputPaths {
            contigs: output.to_path_buf(),
            scaffolds: output.with_file_name("scaffolds.fasta"),
            gfa: output.with_extension("gfa"),
            plasmids: output.with_file_name("plasmids.fasta"),
            haplotigs: output.with_file_name("haplotigs.fasta"),
        });
    }

    let stem = output
        .file_stem()
        .and_then(|s| s.to_str())
        .filter(|s| !s.is_empty())
        .unwrap_or("assembly");

    Ok(OutputPaths {
        contigs: output.to_path_buf(),
        scaffolds: output.with_file_name(format!("{stem}_scaffolds.fasta")),
        gfa: output.with_extension("gfa"),
        plasmids: output.with_file_name(format!("{stem}_plasmids.fasta")),
        haplotigs: output.with_file_name(format!("{stem}_haplotigs.fasta")),
    })
}

fn collect_assemble_inputs(args: &AssembleArgs) -> anyhow::Result<Vec<PathBuf>> {
    let mut all_inputs = Vec::new();
    match (&args.pe1_1, &args.pe1_2) {
        (Some(r1), Some(r2)) => {
            if r1 == r2 {
                anyhow::bail!(
                    "Forward (-1 / --pe1-1) and reverse (-2 / --pe1-2) files cannot be identical: {}",
                    r1.display()
                );
            }
            all_inputs.push(r1.clone());
            all_inputs.push(r2.clone());
        }
        (Some(_), None) => {
            anyhow::bail!(
                "Forward mate read (-1 / --pe1-1) provided without reverse mate (-2 / --pe1-2). Use -s / --pe1-s for single-end reads."
            );
        }
        (None, Some(_)) => {
            anyhow::bail!(
                "Reverse mate read (-2 / --pe1-2) provided without forward mate (-1 / --pe1-1)."
            );
        }
        (None, None) => {}
    }

    if let Some(ref interleaved) = args.pe1_12 {
        all_inputs.push(interleaved.clone());
    }
    if let Some(ref s) = args.pe1_s {
        all_inputs.push(s.clone());
    }
    all_inputs.extend(args.inputs.iter().cloned());

    if all_inputs.is_empty() {
        anyhow::bail!(
            "No input reads provided. Specify reads via -1 / -2, -s, --12, or -i / --inputs."
        );
    }

    Ok(all_inputs)
}

fn resolve_mode(args: &AssembleArgs) -> AssemblyMode {
    if args.meta {
        AssemblyMode::Meta
    } else if args.plasmid {
        AssemblyMode::Plasmid
    } else if args.rna {
        AssemblyMode::Rna
    } else if args.sc {
        AssemblyMode::SingleCell
    } else if args.diploid {
        AssemblyMode::Diploid
    } else {
        AssemblyMode::Standard
    }
}

fn print_assemble_banner(
    args: &AssembleArgs,
    memory_limits: &spades_rs::memory::MemoryLimits,
    mode: AssemblyMode,
    polish_mode: PolishMode,
    effective_error_correct: bool,
    mate_pairs: Option<&(PathBuf, PathBuf)>,
) {
    println!("===========================================================");
    println!("            SPADES-RS: DE NOVO GENOME ASSEMBLER            ");
    println!("===========================================================");
    println!(
        "  Hardware Concurrency: {} threads active",
        rayon::current_num_threads()
    );
    println!(
        "  Memory Governor:      {:.2} GB budget ({}) [System: {:.2} GB avail / {:.2} GB total]",
        memory_limits.budget_gb(),
        if memory_limits.is_user_specified {
            "User Specified: --max-memory"
        } else {
            "Auto: 80% of available RAM, 20% reserved for OS"
        },
        memory_limits.available_gb(),
        memory_limits.total_gb(),
    );
    println!("  K-mer size: {}", args.k);
    println!("  Min Coverage: {:.1}x", args.coverage);
    println!("  Min Contig Length: {} bp", args.min_len);
    println!(
        "  Error Correction: {}",
        if effective_error_correct {
            "ENABLED (BayesHammer)"
        } else {
            "DISABLED"
        }
    );
    println!(
        "  Careful Mode:     {}",
        if args.careful {
            "ENABLED (Mismatch Corrections Active)"
        } else {
            "DISABLED"
        }
    );
    println!("  Assembly Mode:    {mode:?}");
    println!(
        "  Consensus Polishing: {}",
        if polish_mode == PolishMode::Disabled {
            "DISABLED"
        } else {
            "ENABLED"
        }
    );
    if let Some((mp1, mp2)) = mate_pairs {
        println!(
            "  Mate-Pair Library:    Pass-2 ({} & {})",
            mp1.display(),
            mp2.display()
        );
    }
    if let Some(ref trusted) = args.trusted_contigs {
        println!("  Trusted Contigs:      {} file(s)", trusted.len());
    }
    if let Some(ref sp) = args.splitter {
        println!("  SpLitteR Barcoded:    {} file(s)", sp.len());
    }
    if let Some(ref kms) = args.multik {
        println!("  Multi-K Iteration: {kms:?}");
    }
    println!("  Output path: {}", args.output.display());
    println!("-----------------------------------------------------------");
}

fn run_assemble_cmd(args: AssembleArgs) -> anyhow::Result<()> {
    if let Some(t) = args.threads {
        rayon::ThreadPoolBuilder::new()
            .num_threads(t)
            .build_global()?;
    }

    let mate_pairs = match (&args.mp1_1, &args.mp1_2) {
        (Some(m1), Some(m2)) => {
            if m1 == m2 {
                anyhow::bail!(
                    "Forward (--mp1-1) and reverse (--mp1-2) mate-pair files cannot be identical: {}",
                    m1.display()
                );
            }
            Some((m1.clone(), m2.clone()))
        }
        _ => None,
    };

    let all_inputs = collect_assemble_inputs(&args)?;

    if let Some(ref kms) = args.multik {
        if kms.is_empty() {
            anyhow::bail!("--multik specified but no k-mer values provided");
        }
        for window in kms.windows(2) {
            if window[0] >= window[1] {
                anyhow::bail!(
                    "Multi-k k-mer list must be strictly increasing: found {} followed by {}",
                    window[0],
                    window[1]
                );
            }
        }
    }

    let mode = resolve_mode(&args);
    let effective_error_correct = args.error_correct || args.careful;
    let polish_mode = if args.no_polish {
        PolishMode::Disabled
    } else if args.careful {
        PolishMode::Careful
    } else {
        PolishMode::Standard
    };
    let memory_limits = spades_rs::memory::MemoryLimits::determine(args.max_memory);

    let mut long_reads = Vec::new();
    if let Some(np) = args.nanopore.clone() {
        long_reads.push(np);
    }
    if let Some(pb) = args.pacbio.clone() {
        long_reads.push(pb);
    }
    let long_reads_opt = (!long_reads.is_empty()).then_some(long_reads);
    let is_interleaved = args.pe1_12.is_some();

    print_assemble_banner(
        &args,
        &memory_limits,
        mode,
        polish_mode,
        effective_error_correct,
        mate_pairs.as_ref(),
    );

    let result = if let Some(ref kms) = args.multik {
        let mk_config = MultiKConfig {
            kmers: kms.clone(),
            min_coverage: args.coverage,
            min_contig_len: args.min_len,
            bloom_bits: memory_limits.optimal_bloom_bits(),
            error_correct: effective_error_correct,
            mode,
            mate_pairs,
            polish: polish_mode,
            interleaved: is_interleaved,
            long_reads: long_reads_opt,
            linked_reads: args.splitter,
            trusted_contigs: args.trusted_contigs,
            memory_limits: Some(memory_limits),
        };
        run_multik_assembly(&all_inputs, &mk_config)?
    } else {
        let config = AssemblerConfig {
            k: args.k,
            min_coverage: args.coverage,
            min_contig_len: args.min_len,
            bloom_bits: memory_limits.optimal_bloom_bits(),
            error_correct: effective_error_correct,
            mode,
            mate_pairs,
            polish: polish_mode,
            interleaved: is_interleaved,
            long_reads: long_reads_opt,
            linked_reads: args.splitter,
            trusted_contigs: args.trusted_contigs,
            prior_contigs: None,
            skip_repeat_resolution: false,
            memory_limits: Some(memory_limits),
        };
        run_assembly(&all_inputs, &config)?
    };

    println!("-----------------------------------------------------------");
    println!("               ASSEMBLY QUALITY SUMMARY                    ");
    println!("-----------------------------------------------------------");
    println!("  Total Contigs:        {}", result.stats.total_contigs);
    println!("  Total Scaffolds:      {}", result.scaffolds.len());
    println!("  Total Assembled bp:   {} bp", result.stats.total_length);
    println!(
        "  Max Contig Length:    {} bp",
        result.stats.max_contig_length
    );
    println!("  N50:                  {} bp", result.stats.n50);
    println!("  L50:                  {}", result.stats.l50);
    println!("  GC Content:           {:.2}%", result.stats.gc_content);
    println!("  Total Wall-Clock:     {:.4} seconds", result.elapsed_secs);
    println!("-----------------------------------------------------------");

    let paths = derive_output_paths(&args.output)?;
    write_contigs_fasta(&result.contigs, &paths.contigs)?;
    println!(
        "  Contigs successfully exported to: {}",
        paths.contigs.display()
    );

    write_scaffolds_fasta(&result.scaffolds, &paths.scaffolds)?;
    println!(
        "  Scaffolds successfully exported to: {}",
        paths.scaffolds.display()
    );

    let effective_final_k = args
        .multik
        .as_ref()
        .and_then(|kms| kms.last().copied())
        .unwrap_or(args.k);

    spades_rs::gfa::write_graph_gfa(effective_final_k, &result.contigs, &paths.gfa)?;
    println!(
        "  Assembly graph (GFA v1.1) exported to: {}",
        paths.gfa.display()
    );

    if mode == AssemblyMode::Plasmid && !result.plasmids.is_empty() {
        write_contigs_fasta(&result.plasmids, &paths.plasmids)?;
        println!(
            "  Plasmids successfully exported to: {}",
            paths.plasmids.display()
        );
    }

    if mode == AssemblyMode::Diploid && !result.haplotigs.is_empty() {
        write_contigs_fasta(&result.haplotigs, &paths.haplotigs)?;
        println!(
            "  Haplotigs (phased alleles) exported to: {}",
            paths.haplotigs.display()
        );
    }

    if let Err(e) = run_eval_on_target(&paths.contigs, None, args.min_len, None) {
        eprintln!("  [Notice] Assembly evaluation could not be completed: {e}");
    }

    Ok(())
}

fn run_benchmark_cmd(test_dir: Option<PathBuf>, k: usize) -> anyhow::Result<()> {
    let dir = test_dir.unwrap_or_else(|| PathBuf::from("data"));
    let r1 = dir.join("ecoli_1K_1.fq.gz");
    let r2 = dir.join("ecoli_1K_2.fq.gz");

    if !r1.exists() || !r2.exists() {
        anyhow::bail!("Test files not found in {}.", dir.display());
    }

    println!("===========================================================");
    println!("   RUNNING BENCHMARK ON E. COLI 1K TEST DATASET            ");
    println!("===========================================================");
    println!("  Read 1: {}", r1.display());
    println!("  Read 2: {}", r2.display());
    println!("  Active Threads: {}", rayon::current_num_threads());

    let config = AssemblerConfig {
        k,
        min_coverage: 5.0,
        min_contig_len: 200,
        bloom_bits: 16 * 1024 * 1024,
        error_correct: true,
        ..AssemblerConfig::default()
    };

    let t0 = Instant::now();
    let result = run_assembly(&[r1, r2], &config)?;
    let total_wall = t0.elapsed().as_secs_f64();

    println!("-----------------------------------------------------------");
    println!("               BENCHMARK RESULTS                           ");
    println!("-----------------------------------------------------------");
    println!("  Total Assembled Contigs: {}", result.stats.total_contigs);
    println!(
        "  Max Contig Length:       {} bp",
        result.stats.max_contig_length
    );
    println!("  Total Wall-Clock Time:   {total_wall:.4} seconds");
    println!("===========================================================");
    Ok(())
}

fn main() -> anyhow::Result<()> {
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    unsafe {
        extern "C" {
            fn mallopt(param: i32, value: i32) -> i32;
        }
        const M_ARENA_MAX: i32 = -8;
        mallopt(M_ARENA_MAX, 2);
    }

    let mut args: Vec<String> = std::env::args().collect();
    if args.len() > 1 {
        let first = args[1].as_str();
        if !matches!(
            first,
            "assemble"
                | "benchmark"
                | "qc"
                | "preprocess"
                | "eval"
                | "polish"
                | "help"
                | "-h"
                | "--help"
                | "-V"
                | "--version"
        ) {
            args.insert(1, "assemble".to_string());
        }
    }

    match Cli::parse_from(args).command {
        Commands::Assemble(assemble_args) => run_assemble_cmd(assemble_args),
        Commands::Qc(qc_args) => run_qc_cmd(qc_args),
        Commands::Eval(eval_args) => run_eval_cmd(&eval_args),
        Commands::Polish(polish_args) => run_polish_cmd(&polish_args),
        Commands::Benchmark { test_dir, k } => run_benchmark_cmd(test_dir, k),
    }
}
