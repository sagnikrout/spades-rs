use clap::Parser;
use spades_rs::cli::{run_binspread_cmd, BinSpreadArgs};

#[derive(Parser, Debug)]
#[command(name = "spades-binspreader")]
#[command(version)]
#[command(about = "Refine metagenomic bins using assembly graph label propagation")]
struct Cli {
    #[command(flatten)]
    args: BinSpreadArgs,
}

fn main() -> anyhow::Result<()> {
    run_binspread_cmd(Cli::parse().args)
}
