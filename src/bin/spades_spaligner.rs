use clap::Parser;
use spades_rs::cli::{run_align_cmd, AlignArgs};

#[derive(Parser, Debug)]
#[command(name = "spades-spaligner")]
#[command(version)]
#[command(about = "Align long reads or contigs to a GFA assembly graph")]
struct Cli {
    #[command(flatten)]
    args: AlignArgs,
}

fn main() -> anyhow::Result<()> {
    run_align_cmd(Cli::parse().args)
}
