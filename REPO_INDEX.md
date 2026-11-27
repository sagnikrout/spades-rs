# Repository Index: spades-rs

This index lists every tracked file in `spades-rs` (commit `79ef0cb` on `master`), its role, and the documentation set that must be updated on each release.

## Release Documentation Checklist

Update these files on every release:
1. `Cargo.toml`: Bump `version` and verify dependency versions.
2. `CITATION.cff`: Update `version` and `date-released`.
3. `README.md`: Update version badges, CLI flags, benchmark tables, and supported modes.
4. `CONTRIBUTING.md`: Update test counts (currently 113 unit and integration tests) and toolchain requirements.
5. `TECHNICAL_REPORT_AND_ROADMAP.md`: Update architecture status, completed milestones, and known limitations.
6. `REPO_INDEX.md`: Update file list, line counts, and audit status if modules are added or removed.

## Root and Configuration Files

| File | Role |
| :--- | :--- |
| `.gitattributes` | Git line-ending normalization rules |
| `.gitignore` | Ignores `target/`, temporary outputs, and downloaded test assets |
| `.github/workflows/ci.yml` | CI workflow running `cargo test`, `cargo clippy`, and `cargo fmt --check` |
| `.github/workflows/release.yml` | Release workflow building binaries and publishing artifacts |
| `Cargo.toml` | Crate manifest (`spades-rs` v1.1.0, 64-bit target, dependencies, binary targets) |
| `Cargo.lock` | Locked dependency graph |
| `CITATION.cff` | Citation metadata for academic use |
| `CONTRIBUTING.md` | Build, test, lint, and architectural conventions |
| `README.md` | Project overview, installation, CLI usage, and benchmarks |
| `TECHNICAL_REPORT_AND_ROADMAP.md` | Architecture report, benchmarks, and development roadmap |
| `install.sh` | Shell installer script |
| `REPO_INDEX.md` | This file: full repository index and release-doc tracker |

## Core Library (`src/`)

| File | Role |
| :--- | :--- |
| `src/lib.rs` | Crate root, 64-bit compile-time guard, public module exports |
| `src/main.rs` | Main `spades-rs` CLI binary entry point and pipeline orchestration |
| `src/assemble.rs` | High-level assembly driver (`AssemblyStats`, `AssemblyMode`, contig/scaffold output) |
| `src/binspreader.rs` | Graph-based metagenomic bin refinement via assembly graph label propagation (`BinSPreader`) |
| `src/bloom.rs` | Two-tier Bloom filter for k-mer counting and solid k-mer filtering |
| `src/cli.rs` | CLI argument parsing (`clap`) and k-mer/parameter validation (`validate_k`) |
| `src/dna.rs` | 2-bit DNA encoding, `Kmer256`, canonical k-mers, reverse complement |
| `src/eval.rs` | Assembly evaluation metrics (N50, L50, GC%, genome fraction, misassemblies) |
| `src/expander.rs` | Paired-end / mate-pair path expander for repeat resolution |
| `src/fastq.rs` | FASTQ/FASTA streaming parser (plain and `.gz`), Phred auto-detection, quality trimming |
| `src/gfa.rs` | GFA v1 graph export |
| `src/graph.rs` | Bidirected de Bruijn graph with port-involution topology |
| `src/hammer.rs` | BayesHammer-style 2-bit k-mer error correction (`hamming_distance_2bit`) |
| `src/memory.rs` | Dynamic memory governor and hardware budget calculation |
| `src/modes.rs` | Specialized assembly modes (Meta, Plasmid, RNA, SingleCell, Diploid) |
| `src/multik.rs` | Iterative multi-k de Bruijn graph construction (`run_multik_assembly`, `MultiKConfig`) |
| `src/packed_reads.rs` | Contiguous 2-bit packed read store with three-gate N-base handling and sidecar |
| `src/paired_info.rs` | Insert size estimation and paired-end/mate-pair distance histograms |
| `src/polisher.rs` | Post-assembly consensus polishing |
| `src/qc.rs` | Read quality control (adapter trimming, sliding-window, poly-G/poly-N trimming) |
| `src/scaffold.rs` | Contig scaffolding and local gap closing |
| `src/simplify.rs` | Graph simplification (tip clipping, bubble popping, unitig stitching) |
| `src/spaligner.rs` | Long-read / hybrid sequence-to-graph aligner, standalone GFA alignment, and repeat unrolling |
| `src/splitter.rs` | Linked-read (10x Genomics) barcode-aware path splitting |

## Auxiliary Binaries (`src/bin/`)

| File | Role |
| :--- | :--- |
| `src/bin/spades_binspreader.rs` | Standalone `spades-binspreader` binary for graph-based metagenomic bin refinement |
| `src/bin/spades_eval.rs` | Standalone `spades-eval` binary for assembly evaluation |
| `src/bin/spades_qc.rs` | Standalone `spades-qc` binary for read quality control |
| `src/bin/spades_spaligner.rs` | Standalone `spades-spaligner` binary for long-read to GFA graph alignment |

## Integration Tests (`tests/`)

| File | Coverage |
| :--- | :--- |
| `tests/test_binspreader.rs` | GFA/paths parsing, sparse propagation, CAMI output, paired-end links, multi-bin repeats |
| `tests/test_cli.rs` | CLI argument validation, JSON output, error paths, custom output stems |
| `tests/test_dna_kmer.rs` | Base encoding, `Kmer256` extend/prepend, reverse complement, canonicalization |
| `tests/test_gfa_and_fastq.rs` | FASTQ/FASTA parsing, Phred auto-detection, barcode extraction, GFA export |
| `tests/test_graph_simplify.rs` | Tip clipping, bubble popping, unitig stitching, end-to-end simplification |
| `tests/test_hammer_and_bloom.rs` | Hamming distance, two-tier Bloom filter, single-base error correction |
| `tests/test_modules.rs` | Diploid phaser, gap closer, meta filter, plasmid, RNA, single-cell, scaffolder, polisher, spaligner |
| `tests/test_packed_reads.rs` | Packed read store, N-base splitting/trimming, sidecar memory, paired synchronization |
| `tests/test_phix_assembly.rs` | End-to-end PhiX174 WGS assembly |
| `tests/test_pipeline.rs` | DNA primitives, Hamming distance, synthetic 100% accuracy assembly |
| `tests/test_repeat_resolution.rs` | Mate-pair scaffolding, expander, splitter, spaligner repeat unrolling |
| `tests/test_spaligner.rs` | Standalone GFA alignment, Dijkstra gap closing, inverted links, TSV/FASTA/GPA/GAF formats |

## Evaluation and Validation Tools (`tools/`)

| File | Role |
| :--- | :--- |
| `tools/README.md` | Documentation for evaluation harnesses and biological audit scripts |
| `tools/run_realworld_validation.py` | Automated runner for 19 operational scenarios (`--quick` and full) |
| `tools/run_full_e2e.py` | Full end-to-end validation suite |
| `tools/run_benchmark.py` | CPU, wall-time, and peak RSS benchmarking |
| `tools/fetch_test_assets.py` | Downloads and generates test datasets |
| `tools/eval_assembly.py` | Standalone assembly evaluation script |
| `tools/status_server.py` | Local status server for validation runs |
| `tools/audit_pa_genes.py` | *Pseudomonas aeruginosa* PAO1 gene audit |
| `tools/audit_pf_genes.py` | *Plasmodium falciparum* 3D7 chromosome audit |
| `tools/audit_plasmid_kpn.py` | *Klebsiella pneumoniae* plasmid recovery audit |
| `tools/audit_pombe_loci.py` | *Schizosaccharomyces pombe* loci audit |
| `tools/audit_rrna_synteny.py` | *E. coli* rRNA operon synteny audit |
| `tools/audit_single_cell_ecoli.py` | Single-cell *E. coli* MDA audit |
| `tools/audit_tb_genes.py` | *Mycobacterium tuberculosis* H37Rv drug-resistance and PE/PPE audit |
| `tools/audit_transcriptome_yeast.py` | *S. cerevisiae* transcriptome isoform audit |
| `tools/audit_yeast_chromosomes.py` | *S. cerevisiae* 16-chromosome synteny audit |
| `tools/audit_zymo_community.py` | ZymoBIOMICS 10-species community audit |
| `tools/check_zymo_chimeras.py` | Inter-species chimera check for ZymoBIOMICS |
| `tools/find_pombe_genes.py` | Helper to locate *S. pombe* genes |
| `tools/pombe_chr_stats.py` | *S. pombe* chromosome statistics |
| `tools/prepare_zymo_ref.py` | ZymoBIOMICS reference preparation |
| `tools/verify_pombe_identity.py` | *S. pombe* identity verification |
| `tools/verify_zymo_species.py` | ZymoBIOMICS species verification |
| `tools/zymo_per_species_quast.py` | Per-species QUAST metrics for ZymoBIOMICS |

## Bundled Test Data (`data/`)

| File | Role |
| :--- | :--- |
| `data/ecoli_1K_1.fq.gz` | Paired-end *E. coli* 1K forward reads |
| `data/ecoli_1K_2.fq.gz` | Paired-end *E. coli* 1K reverse reads |
| `data/genes_1K.gff` | Gene annotations for *E. coli* 1K |
| `data/genes_1K.txt` | Gene list for *E. coli* 1K |
| `data/operons_1K.gff` | Operon annotations for *E. coli* 1K |
| `data/operons_1K.txt` | Operon list for *E. coli* 1K |
| `data/reference_1K.fa.gz` | Reference genome for *E. coli* 1K |
