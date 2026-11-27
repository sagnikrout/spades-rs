//! Standalone CLI binary (`spades-eval`) for QUAST-style assembly evaluation and consensus polishing.

use clap::Parser;
use spades_rs::cli::{run_eval_on_target, EvalArgs, PolishTuningArgs};
use spades_rs::eval::polish_assembly_file;
use std::path::PathBuf;

#[derive(Parser, Debug)]
#[command(name = "spades-eval")]
#[command(version)]
#[command(about = "Stage 5: QUAST-equivalent Assembly Evaluation & Standalone Polishing")]
#[command(
    after_help = "Examples:\n  spades-eval contigs.fasta\n  spades-eval contigs.fasta -r reference.fasta --json report.json\n  spades-eval contigs.fasta --polish --reads r1.fq.gz,r2.fq.gz -o polished.fasta"
)]
struct Cli {
    #[command(flatten)]
    eval: EvalArgs,

    /// Enable read-based consensus base polishing before evaluation
    #[arg(long, requires = "reads")]
    polish: bool,

    /// Read files for polishing (comma-separated or multiple flags)
    #[arg(long = "reads", value_delimiter = ',', num_args = 1.., requires = "polish")]
    reads: Option<Vec<PathBuf>>,

    /// Output path for polished contigs FASTA (used when --polish is set)
    #[arg(short = 'o', long = "output", value_name = "FILE", requires = "polish")]
    output: Option<PathBuf>,

    #[command(flatten)]
    tuning: PolishTuningArgs,
}

fn main() -> anyhow::Result<()> {
    let cli = Cli::parse();

    let target_eval_file = if cli.polish {
        let reads = cli.reads.ok_or_else(|| {
            anyhow::anyhow!("Polishing requires read files via --reads <FILE1,FILE2>.")
        })?;
        let out_contigs = cli
            .output
            .unwrap_or_else(|| PathBuf::from("polished_contigs.fasta"));
        if out_contigs == cli.eval.contigs {
            anyhow::bail!(
                "Output path {} cannot be identical to input contigs path to prevent data loss",
                out_contigs.display()
            );
        }

        println!("Running Stage 5 standalone consensus base polishing...");
        let corrected = polish_assembly_file(
            &cli.eval.contigs,
            &reads,
            &out_contigs,
            cli.tuning.k,
            cli.tuning.min_coverage,
            cli.tuning.careful,
        )?;
        println!(
            "Consensus polishing completed: {corrected} bases modified. Output saved to: {}",
            out_contigs.display()
        );
        out_contigs
    } else {
        cli.eval.contigs
    };

    run_eval_on_target(
        &target_eval_file,
        cli.eval.reference.as_deref(),
        cli.eval.min_len,
        cli.eval.json.as_deref(),
    )
}
