#[cfg(not(target_pointer_width = "64"))]
compile_error!("spades-rs requires a 64-bit architecture (x86_64, aarch64, riscv64). 32-bit systems are not supported due to the 4 GB address space barrier and 64-bit atomic requirements for de novo genome assembly.");

pub mod assemble;
pub mod binspreader;
pub mod bloom;
pub mod cli;
pub mod dna;
pub mod eval;
pub mod expander;
pub mod fastq;
pub mod gfa;
pub mod graph;
pub mod hammer;
pub mod memory;
pub mod modes;
pub mod multik;
pub mod packed_reads;
pub mod paired_info;
pub mod polisher;
pub mod qc;
pub mod scaffold;
pub mod simplify;
pub mod spaligner;
pub mod splitter;

pub use assemble::{
    run_assembly, AssemblerConfig, AssemblyMode, AssemblyResult, AssemblyStats, PolishMode,
};
pub use binspreader::{
    run_binspreader, AssignStrategy, BinSpreadConfig, BinSpreadSummary, RefinerMode,
};
pub use bloom::TwoTierFilter;
pub use dna::Kmer256;
pub use graph::Unitig;
pub use modes::{
    apply_meta_filter, DiploidPhaser, PlasmidDetector, RnaEngine, SingleCellNormalizer,
};
pub use multik::{run_multik_assembly, MultiKConfig};
pub use packed_reads::PackedReads;
pub use spaligner::{
    align_long_reads_to_gfa, SpalignConfig, SpalignFormat, SpalignPreset, SpalignSummary,
};
