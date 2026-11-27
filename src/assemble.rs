use crate::bloom::TwoTierFilter;
use crate::dna::Kmer256;
use crate::fastq::parse_reads_from_file;
use crate::graph::CompactedGraph;
use crate::simplify::Simplifier;
use anyhow::Result;
use hashbrown::HashMap;
use rayon::prelude::*;
use std::fs::File;
use std::io::Write;
use std::path::Path;
use std::time::Instant;

#[derive(Debug, Clone, Default)]
pub struct AssemblyStats {
    pub total_contigs: usize,

    pub total_length: usize,

    pub max_contig_length: usize,

    pub n50: usize,

    pub l50: usize,

    pub gc_content: f64,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum AssemblyMode {
    #[default]
    Standard,

    Meta,

    Plasmid,

    Rna,

    SingleCell,

    Diploid,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum PolishMode {
    Disabled,

    #[default]
    Standard,

    Careful,
}

#[derive(Clone, Debug)]
pub struct AssemblerConfig {
    pub k: usize,

    pub min_coverage: f64,

    pub min_contig_len: usize,

    pub bloom_bits: usize,

    pub error_correct: bool,

    pub mode: AssemblyMode,

    pub mate_pairs: Option<(std::path::PathBuf, std::path::PathBuf)>,

    pub polish: PolishMode,

    pub interleaved: bool,

    pub long_reads: Option<Vec<std::path::PathBuf>>,

    pub linked_reads: Option<Vec<std::path::PathBuf>>,

    pub trusted_contigs: Option<Vec<std::path::PathBuf>>,

    pub prior_contigs: Option<Vec<Vec<u8>>>,

    pub skip_repeat_resolution: bool,

    pub memory_limits: Option<crate::memory::MemoryLimits>,
}

impl Default for AssemblerConfig {
    fn default() -> Self {
        Self {
            k: 31,
            min_coverage: 5.0,
            min_contig_len: 200,
            bloom_bits: 512 * 1024 * 1024,
            error_correct: false,
            mode: AssemblyMode::Standard,
            mate_pairs: None,
            polish: PolishMode::Standard,
            interleaved: false,
            long_reads: None,
            linked_reads: None,
            trusted_contigs: None,
            prior_contigs: None,
            skip_repeat_resolution: false,
            memory_limits: None,
        }
    }
}

pub struct AssemblyResult {
    pub contigs: Vec<crate::graph::Unitig>,

    pub scaffolds: Vec<crate::graph::Unitig>,

    pub plasmids: Vec<crate::graph::Unitig>,

    pub haplotigs: Vec<crate::graph::Unitig>,

    pub stats: AssemblyStats,

    pub elapsed_secs: f64,
}

struct ShardedKmerCounter {
    shards: Vec<std::sync::Mutex<HashMap<Kmer256, u32>>>,
    shard_mask: usize,
    per_shard_key_cap: Option<usize>,
}

impl ShardedKmerCounter {
    fn new(num_shards: usize, initial_cap: usize, per_shard_key_cap: Option<usize>) -> Self {
        let shards = (0..num_shards)
            .map(|_| std::sync::Mutex::new(HashMap::with_capacity(initial_cap)))
            .collect();
        Self {
            shards,
            shard_mask: num_shards - 1,
            per_shard_key_cap,
        }
    }

    fn new_buffers(&self) -> Vec<Vec<Kmer256>> {
        (0..self.shards.len())
            .map(|_| Vec::with_capacity(256))
            .collect()
    }

    fn flush_shard(&self, shard_idx: usize, buf: &mut Vec<Kmer256>) -> Result<()> {
        if buf.is_empty() {
            return Ok(());
        }
        let mut guard = self.shards[shard_idx]
            .lock()
            .map_err(|_| anyhow::anyhow!("k-mer shard mutex poisoned"))?;
        for km in buf.drain(..) {
            if let Some(cap) = self.per_shard_key_cap {
                if let Some(cnt) = guard.get_mut(&km) {
                    *cnt = cnt.saturating_add(1);
                } else if guard.len() < cap {
                    guard.insert(km, 1);
                }
            } else {
                *guard.entry(km).or_insert(0) += 1;
            }
        }
        Ok(())
    }

    #[inline]
    fn push(&self, bufs: &mut [Vec<Kmer256>], kmer: Kmer256) -> Result<()> {
        let shard_idx = (kmer.0 as usize) & self.shard_mask;
        bufs[shard_idx].push(kmer);
        if bufs[shard_idx].len() >= 256 {
            self.flush_shard(shard_idx, &mut bufs[shard_idx])?;
        }
        Ok(())
    }

    fn flush_all(&self, bufs: &mut [Vec<Kmer256>]) -> Result<()> {
        for (shard_idx, buf) in bufs.iter_mut().enumerate() {
            self.flush_shard(shard_idx, buf)?;
        }
        Ok(())
    }

    fn for_each_entry(self, mut f: impl FnMut(Kmer256, u32)) -> Result<()> {
        for shard in self.shards {
            let mut map = shard
                .into_inner()
                .map_err(|_| anyhow::anyhow!("k-mer shard mutex poisoned"))?;
            for (km, cnt) in map.drain() {
                f(km, cnt);
            }
        }
        Ok(())
    }
}

pub fn run_assembly_with_packed_reads(
    packed: &crate::packed_reads::PackedReads,
    config: &AssemblerConfig,
) -> Result<AssemblyResult> {
    let start_time = Instant::now();
    let k = config.k;
    let allow_singletons = config.min_coverage <= 1.5;

    let num_reads = packed.len();
    let num_threads = rayon::current_num_threads().max(1);
    let chunk_size = (num_reads / num_threads).max(1000);
    let num_chunks = num_reads.div_ceil(chunk_size);

    let filter = if allow_singletons {
        println!("─── [Stage 2] Low-coverage mode (<= 1.5x): retaining singleton k-mers ───");
        None
    } else {
        let mut bloom_bits = config.bloom_bits;

        if packed.data.len() > 256 * 1024 * 1024 {
            if let Some(ref limits) = config.memory_limits {
                let target_bits = (packed.data.len().saturating_mul(16)).max(bloom_bits);
                let max_budget_bits = (limits.max_budget_bytes / 2).max(bloom_bits);
                bloom_bits = target_bits.min(max_budget_bits);
            }
        }
        println!("─── [Stage 2] Streaming reads into Two-Tier Bloom Filter (Memory Shield) ───");
        let f = TwoTierFilter::new(bloom_bits);
        println!(
            "  Bloom filter memory: {:.2} MB",
            f.memory_usage_bytes() as f64 / 1_048_576.0
        );

        (0..num_chunks).into_par_iter().for_each(|c_idx| {
            let start = c_idx * chunk_size;
            let end = (start + chunk_size).min(num_reads);
            let mut buf = Vec::with_capacity(512);
            for idx in start..end {
                packed.get_read(idx, &mut buf);
                if buf.len() < k {
                    continue;
                }
                for i in 0..=(buf.len() - k) {
                    if let Some(kmer) = Kmer256::from_bytes(&buf[i..i + k], k) {
                        let (can, _) = kmer.canonical(k);
                        f.insert_kmer256(can);
                    }
                }
            }
        });
        println!(
            "  Bloom filter populated. (Elapsed: {:.3}s)",
            start_time.elapsed().as_secs_f64()
        );
        Some(f)
    };

    println!("─── [Stage 3] Building Solid K-mer Index ───");
    let num_shards = (num_threads * 4).next_power_of_two().clamp(8, 64);
    let stage3_counter = ShardedKmerCounter::new(num_shards, 75_000, None);

    (0..num_chunks)
        .into_par_iter()
        .try_for_each(|c_idx| -> Result<()> {
            let start = c_idx * chunk_size;
            let end = (start + chunk_size).min(num_reads);
            let mut thread_buffers = stage3_counter.new_buffers();
            let mut buf = Vec::with_capacity(512);

            for idx in start..end {
                packed.get_read(idx, &mut buf);
                if buf.len() < k {
                    continue;
                }
                for i in 0..=(buf.len() - k) {
                    if let Some(kmer) = Kmer256::from_bytes(&buf[i..i + k], k) {
                        let (can, _) = kmer.canonical(k);
                        let keep = match filter {
                            Some(ref f) => f.is_solid_kmer256(can),
                            None => true,
                        };
                        if keep {
                            stage3_counter.push(&mut thread_buffers, can)?;
                        }
                    }
                }
            }

            stage3_counter.flush_all(&mut thread_buffers)?;
            Ok(())
        })?;

    drop(filter);
    crate::memory::trim_memory();
    if let Some(ref limits) = config.memory_limits {
        if let Err(e) = limits.check_headroom() {
            eprintln!("  [Memory Governor Warning] {e}");
        }
    }

    let mut global_counts: HashMap<Kmer256, u32> = HashMap::with_capacity(5_000_000);
    stage3_counter.for_each_entry(|km, cnt| {
        global_counts.insert(km, cnt);
    })?;

    let mut all_priors: Vec<Vec<u8>> = config.prior_contigs.clone().unwrap_or_default();
    if let Some(ref trusted) = config.trusted_contigs {
        for tp in trusted {
            match parse_reads_from_file(tp) {
                Ok(seqs) => {
                    println!(
                        "  [Trusted Contigs] Loaded {} high-confidence backbone priors from {}",
                        seqs.len(),
                        tp.display()
                    );
                    all_priors.extend(seqs);
                }
                Err(e) => {
                    eprintln!(
                        "  [Warning] Failed to parse trusted contigs from {}: {e}",
                        tp.display()
                    );
                }
            }
        }
    }

    if !all_priors.is_empty() {
        println!(
            "  [Multi-K] Injecting {} prior unitigs as high-confidence backbone paths...",
            all_priors.len()
        );
        let prior_boost = (config.min_coverage as u32 * 4).max(50);
        for seq in &all_priors {
            if seq.len() < k {
                continue;
            }
            for i in 0..=(seq.len() - k) {
                if let Some(kmer) = Kmer256::from_bytes(&seq[i..i + k], k) {
                    let (can, _) = kmer.canonical(k);
                    *global_counts.entry(can).or_insert(0) += prior_boost;
                }
            }
        }
    }

    let min_kmer_cov =
        determine_solid_kmer_cutoff(&global_counts, config.min_coverage, config.mode);

    let mut solid_kmers: hashbrown::HashSet<Kmer256> = global_counts
        .iter()
        .filter(|(_, &cov)| cov >= min_kmer_cov)
        .map(|(&kmer, _)| kmer)
        .collect();

    if config.error_correct && !solid_kmers.is_empty() {
        println!("─── [Stage 3.5] BayesHammer Single-Base Solid K-mer Error Correction ───");
        let corrector = crate::hammer::ErrorCorrector::new(k);
        let corrected_reads_count = std::sync::atomic::AtomicUsize::new(0);
        let per_shard_cap = config.memory_limits.map(|limits| {
            let rss = crate::memory::MemoryLimits::current_rss_bytes();
            let headroom = if rss > 0 {
                limits.max_budget_bytes.saturating_sub(rss)
            } else {
                limits.max_budget_bytes / 4
            };
            let total_cap = (headroom / 64).clamp(250_000, 16_000_000);
            (total_cap / num_shards).max(4_096)
        });
        let rescued_counter = ShardedKmerCounter::new(num_shards, 1_024, per_shard_cap);

        (0..num_chunks)
            .into_par_iter()
            .try_for_each(|c_idx| -> Result<()> {
                let start = c_idx * chunk_size;
                let end = (start + chunk_size).min(num_reads);
                let mut buf = Vec::with_capacity(512);
                let mut scratch = Vec::with_capacity(512);
                let mut thread_buffers = rescued_counter.new_buffers();

                for idx in start..end {
                    packed.get_read(idx, &mut buf);
                    if buf.len() < k {
                        continue;
                    }
                    if corrector.correct_read_with_solid_set(&mut buf, &mut scratch, &solid_kmers) {
                        corrected_reads_count.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        for i in 0..=(buf.len() - k) {
                            if let Some(kmer) = Kmer256::from_bytes(&buf[i..i + k], k) {
                                let (can, _) = kmer.canonical(k);
                                if !solid_kmers.contains(&can) {
                                    rescued_counter.push(&mut thread_buffers, can)?;
                                }
                            }
                        }
                    }
                }
                rescued_counter.flush_all(&mut thread_buffers)?;
                Ok(())
            })?;

        rescued_counter.for_each_entry(|can, rescued_cnt| {
            let count = global_counts.entry(can).or_insert(0);
            *count = count.saturating_add(rescued_cnt);
            if *count >= min_kmer_cov {
                solid_kmers.insert(can);
            }
        })?;
        crate::memory::trim_memory();
        println!(
            "  [BayesHammer] Corrected single-nucleotide errors in {} reads",
            corrected_reads_count.load(std::sync::atomic::Ordering::Relaxed)
        );
    }

    println!(
        "  Total solid k-mers retained: {} (Elapsed: {:.3}s)",
        solid_kmers.len(),
        start_time.elapsed().as_secs_f64()
    );

    println!("─── [Stage 4] Compacting de Bruijn Graph into Unitigs ───");
    let cdbg = CompactedGraph::build(k, &solid_kmers, &global_counts);
    drop(solid_kmers);
    drop(global_counts);
    crate::memory::trim_memory();
    println!(
        "  Raw unitigs constructed: {} (Elapsed: {:.3}s)",
        cdbg.unitigs.len(),
        start_time.elapsed().as_secs_f64()
    );
    if let Some(ref limits) = config.memory_limits {
        if let Err(e) = limits.check_headroom() {
            eprintln!("  [Memory Governor Warning] {}", e);
        }
    }

    let raw_unitigs = if config.mode == AssemblyMode::SingleCell {
        println!("─── [Single-Cell Mode] Normalizing MDA Coverage Discrepancies ───");
        crate::modes::SingleCellNormalizer::default().normalize_coverage(cdbg.unitigs)
    } else {
        cdbg.unitigs
    };

    println!("─── [Stage 5] Simplification (Tip Clipping & Artifact Cleaning) ───");
    let mut simplifier = Simplifier::new(k, config.min_coverage, config.min_contig_len);
    simplifier.is_rna = config.mode == AssemblyMode::Rna;
    simplifier.preserve_low_abundance =
        matches!(config.mode, AssemblyMode::Meta | AssemblyMode::SingleCell);
    let simplified_contigs = simplifier.simplify(raw_unitigs);
    println!(
        "  Assembled contigs after simplification: {} (Elapsed: {:.3}s)",
        simplified_contigs.len(),
        start_time.elapsed().as_secs_f64()
    );

    println!("─── [Stage 6] ExSPAnder Repeat Resolution (Paired-End Linkages) ───");
    let contigs = if !config.skip_repeat_resolution && packed.is_paired() {
        let paired_info =
            crate::paired_info::PairedInfoIndex::build_from_packed(k, &simplified_contigs, packed);
        println!(
            "  Paired library estimated insert size: {:.1} ± {:.1} bp",
            paired_info.mean_insert_size, paired_info.insert_size_stdev
        );
        let expander = crate::expander::ExSPAnder::default();
        let resolved = expander.resolve_repeats(k, simplified_contigs, &paired_info);
        println!(
            "  Contigs after repeat resolution: {} (Elapsed: {:.3}s)",
            resolved.len(),
            start_time.elapsed().as_secs_f64()
        );
        resolved
    } else {
        simplified_contigs
    };

    let contigs = if !config.skip_repeat_resolution {
        if let Some(ref lr_paths) = config.long_reads {
            if !lr_paths.is_empty() {
                println!("─── [Stage 6.5] Spaligner Hybrid Long-Read Bridging ───");
                let mut lr_seqs = Vec::new();
                for p in lr_paths {
                    match parse_reads_from_file(p) {
                        Ok(reads) => lr_seqs.extend(reads),
                        Err(e) => eprintln!("  Warning: Failed to read long reads {:?}: {}", p, e),
                    }
                }
                let bridged = crate::spaligner::LongReadResolver {
                    k,
                    min_seed_matches: 3,
                }
                .bridge_with_long_reads(contigs, &lr_seqs);
                println!(
                    "  Contigs after long-read bridging: {} (Elapsed: {:.3}s)",
                    bridged.len(),
                    start_time.elapsed().as_secs_f64()
                );
                bridged
            } else {
                contigs
            }
        } else {
            contigs
        }
    } else {
        contigs
    };

    let contigs = if !config.skip_repeat_resolution {
        if let Some(ref lr_paths) = config.linked_reads {
            if !lr_paths.is_empty() {
                println!("─── [Stage 6.6] SpLitteR Linked-Read Barcode Repeat Resolution ───");
                let mut all_linked = Vec::new();
                for p in lr_paths {
                    match crate::fastq::parse_linked_reads_from_file(p) {
                        Ok(records) => all_linked.extend(records),
                        Err(e) => {
                            eprintln!("  Warning: Failed to read linked reads {:?}: {}", p, e)
                        }
                    }
                }
                let bridged = crate::splitter::LinkedReadResolver::new(k)
                    .bridge_with_linked_reads(contigs, &all_linked);
                println!(
                    "  Contigs after linked-read repeat resolution: {} (Elapsed: {:.3}s)",
                    bridged.len(),
                    start_time.elapsed().as_secs_f64()
                );
                bridged
            } else {
                contigs
            }
        } else {
            contigs
        }
    } else {
        contigs
    };

    let contigs = if config.mode == AssemblyMode::Rna {
        println!("─── [RNA Mode] Preserving Alternative Splicing Isoforms ───");
        crate::modes::RnaEngine::default().process_transcripts(contigs)
    } else {
        contigs
    };

    let (contigs, haplotigs) = if config.mode == AssemblyMode::Diploid {
        println!("─── [dipSPAdes] Phasing Heterozygous Bubbles & Extracting Haplotigs ───");
        let phaser = crate::modes::DiploidPhaser::default();
        let (prim, haps) = phaser.phase_haplotigs(config.k, contigs);
        println!(
            "  [dipSPAdes] Phased {} heterozygous haplotigs and {} primary contigs",
            haps.len(),
            prim.len()
        );
        (prim, haps)
    } else {
        (contigs, Vec::new())
    };

    println!("─── [Stage 7] Scaffolding Across Unresolved Gaps ───");
    let scaffolds = if !config.skip_repeat_resolution && packed.is_paired() {
        let paired_info =
            crate::paired_info::PairedInfoIndex::build_from_packed(k, &contigs, packed);
        crate::scaffold::Scaffolder::default().build_scaffolds_with_reads(
            &contigs,
            &paired_info,
            Some(packed),
        )
    } else {
        contigs.clone()
    };
    println!(
        "  Scaffolds generated: {} (Elapsed: {:.3}s)",
        scaffolds.len(),
        start_time.elapsed().as_secs_f64()
    );

    let mut scaffolds = scaffolds;
    if let Some((mp1, mp2)) = &config.mate_pairs {
        println!("─── [Stage 7.5] Long-Range Mate-Pair Scaffolding (Pass 2) ───");
        match crate::packed_reads::PackedReads::from_paired_files(mp1, mp2) {
            Ok(mp_reads) => {
                let mp_info = crate::paired_info::PairedInfoIndex::build_from_packed(
                    config.k, &scaffolds, &mp_reads,
                );
                println!(
                    "  [Mate-Pair Pass 2] Estimated insert size: {:.1} bp (std: {:.1} bp), {} links",
                    mp_info.mean_insert_size,
                    mp_info.insert_size_stdev,
                    mp_info.links.len()
                );
                let scaffolder = crate::scaffold::Scaffolder::default();
                scaffolds = scaffolder.build_scaffolds(&scaffolds, &mp_info);
                println!(
                    "  Mate-pair scaffolds generated: {} (Elapsed: {:.3}s)",
                    scaffolds.len(),
                    start_time.elapsed().as_secs_f64()
                );
            }
            Err(e) => {
                eprintln!("  [Warning] Failed to load mate-pair reads: {}", e);
            }
        }
    }

    let (contigs, scaffolds, haplotigs) =
        if config.polish != PolishMode::Disabled && !config.skip_repeat_resolution {
            let is_careful = config.polish == PolishMode::Careful;
            println!(
                "─── [Stage 8] Consensus Base Polishing{} ───",
                if is_careful {
                    " (Careful Mode: Active)"
                } else {
                    ""
                }
            );
            let polisher = crate::polisher::Polisher {
                k: 21,
                min_coverage_support: if is_careful { 8 } else { 5 },
                careful: is_careful,
            };
            let (polished_c, fixes_c) = polisher.polish_contigs_packed(contigs, packed);
            let (polished_s, fixes_s) = if packed.is_paired() {
                polisher.polish_contigs_packed(scaffolds, packed)
            } else {
                (polished_c.clone(), 0)
            };
            let (polished_h, fixes_h) = if !haplotigs.is_empty() {
                polisher.polish_contigs_packed(haplotigs, packed)
            } else {
                (haplotigs, 0)
            };
            println!(
                "  Polished {} base discrepancies across contigs and scaffolds (Elapsed: {:.3}s)",
                fixes_c + fixes_s + fixes_h,
                start_time.elapsed().as_secs_f64()
            );
            (polished_c, polished_s, polished_h)
        } else {
            (contigs, scaffolds, haplotigs)
        };

    let (contigs, plasmids) = if config.mode == AssemblyMode::Plasmid {
        let (chrom, plas) = crate::modes::PlasmidDetector {
            k: config.k,
            ..Default::default()
        }
        .extract_plasmids(contigs);
        println!(
            "  [Plasmid Mode] Separated {} circular/high-copy plasmids and {} chromosomal contigs",
            plas.len(),
            chrom.len()
        );
        (chrom, plas)
    } else {
        (contigs, Vec::new())
    };

    let mut contigs = if config.mode == AssemblyMode::Meta {
        let meta_contigs = crate::modes::apply_meta_filter(contigs, config.min_contig_len);
        println!(
            "  [Meta Mode] Retained {} contigs across uneven coverage depths",
            meta_contigs.len()
        );
        meta_contigs
    } else {
        contigs
    };

    let mut scaffolds = if config.mode == AssemblyMode::Meta {
        crate::modes::apply_meta_filter(scaffolds, config.min_contig_len)
    } else {
        scaffolds
    };

    let mut plasmids = plasmids;
    for (idx, u) in contigs.iter_mut().enumerate() {
        u.id = idx;
    }
    for (idx, u) in scaffolds.iter_mut().enumerate() {
        u.id = idx;
    }
    for (idx, u) in plasmids.iter_mut().enumerate() {
        u.id = idx;
    }
    let mut haplotigs = haplotigs;
    for (idx, u) in haplotigs.iter_mut().enumerate() {
        u.id = idx;
    }

    let stats = calculate_stats(&contigs);
    let elapsed = start_time.elapsed().as_secs_f64();

    Ok(AssemblyResult {
        contigs,
        scaffolds,
        plasmids,
        haplotigs,
        stats,
        elapsed_secs: elapsed,
    })
}

pub fn run_assembly<P: AsRef<Path> + Sync>(
    input_files: &[P],
    config: &AssemblerConfig,
) -> Result<AssemblyResult> {
    println!(
        "─── [Stage 1] Ingesting and packing reads from {} input file(s) ───",
        input_files.len()
    );
    let packed = if config.interleaved {
        crate::packed_reads::PackedReads::from_interleaved_files(input_files)?
    } else {
        crate::packed_reads::PackedReads::from_files(input_files)?
    };
    println!(
        "  Total reads packed: {} ({:.2} MB in RAM)",
        packed.len(),
        packed.memory_usage_bytes() as f64 / 1_048_576.0
    );

    run_assembly_with_packed_reads(&packed, config)
}

pub fn calculate_stats(contigs: &[crate::graph::Unitig]) -> AssemblyStats {
    if contigs.is_empty() {
        return AssemblyStats::default();
    }

    let mut lengths: Vec<usize> = contigs.iter().map(|c| c.sequence.len()).collect();
    lengths.sort_unstable_by(|a, b| b.cmp(a));

    let total_length: usize = lengths.iter().sum();
    if total_length == 0 {
        return AssemblyStats::default();
    }
    let max_contig_length = lengths[0];

    let half_total = total_length.div_ceil(2);
    let mut cumulative = 0;
    let mut n50 = 0;
    let mut l50 = 0;

    for (i, &len) in lengths.iter().enumerate() {
        cumulative += len;
        if cumulative >= half_total {
            n50 = len;
            l50 = i + 1;
            break;
        }
    }

    let mut gc_count = 0usize;
    let mut atgc_count = 0usize;
    for c in contigs {
        for &b in &c.sequence {
            match b {
                b'G' | b'g' | b'C' | b'c' => {
                    gc_count += 1;
                    atgc_count += 1;
                }
                b'A' | b'a' | b'T' | b't' => {
                    atgc_count += 1;
                }
                _ => {}
            }
        }
    }
    let gc_content = if atgc_count > 0 {
        (gc_count as f64 / atgc_count as f64) * 100.0
    } else {
        0.0
    };

    AssemblyStats {
        total_contigs: contigs.len(),
        total_length,
        max_contig_length,
        n50,
        l50,
        gc_content,
    }
}

pub fn write_contigs_fasta<P: AsRef<Path>>(
    contigs: &[crate::graph::Unitig],
    out_path: P,
) -> Result<()> {
    let file = File::create(out_path)?;
    let mut writer = std::io::BufWriter::with_capacity(1024 * 1024, file);
    for (i, c) in contigs.iter().enumerate() {
        writeln!(
            writer,
            ">contig_{}_len_{}_cov_{:.1}",
            i + 1,
            c.sequence.len(),
            c.mean_coverage
        )?;
        if c.sequence.is_empty() {
            writer.write_all(b"\n")?;
        } else {
            for chunk in c.sequence.chunks(80) {
                writer.write_all(chunk)?;
                writer.write_all(b"\n")?;
            }
        }
    }
    writer.flush()?;
    Ok(())
}

fn determine_solid_kmer_cutoff(
    global_counts: &HashMap<Kmer256, u32>,
    min_coverage: f64,
    mode: AssemblyMode,
) -> u32 {
    if min_coverage <= 1.5 {
        return 1;
    }
    if min_coverage > 5.0 {
        return (min_coverage * 0.35).max(2.0) as u32;
    }
    if matches!(
        mode,
        AssemblyMode::Meta | AssemblyMode::SingleCell | AssemblyMode::Rna
    ) {
        return 2;
    }

    let mut sample_covs: Vec<u32> = global_counts.values().copied().collect();
    if sample_covs.len() < 2000 {
        return 2;
    }

    sample_covs.sort_unstable();
    let top_cov = sample_covs[sample_covs.len() * 95 / 100];
    if top_cov < 30 {
        return 2;
    }

    let max_valley_search = (top_cov / 3).clamp(15, 120) as usize;
    let mut hist = vec![0usize; max_valley_search + 1];
    for &c in &sample_covs {
        if (c as usize) <= max_valley_search {
            hist[c as usize] += 1;
        }
    }

    let min_rise = (sample_covs.len() / 250).max(20);
    let mut valley = 2u32;
    let mut min_smooth = usize::MAX;
    let mut found_valley = false;
    for c in 3..max_valley_search {
        let smooth = hist[c - 1] + hist[c] + hist[c + 1];
        if smooth <= min_smooth {
            min_smooth = smooth;
            valley = c as u32;
        } else if smooth > min_smooth * 2 && smooth >= min_rise && c > valley as usize + 2 {
            found_valley = true;
            break;
        }
    }

    let cutoff = if found_valley {
        valley
    } else if top_cov >= 100 {
        (top_cov / 50).clamp(2, 12)
    } else {
        2u32
    };
    if cutoff > 2 {
        println!("  [Auto-Cutoff] Robust noise valley detected at {cutoff}x (Top: {top_cov}x)");
    }
    cutoff
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::packed_reads::PackedReads;

    #[test]
    fn test_sharded_kmer_counter_deduplicates_and_enforces_cap() {
        let counter = ShardedKmerCounter::new(8, 16, Some(2));
        let mut bufs = counter.new_buffers();
        let km1 = Kmer256(8, 0);
        let km2 = Kmer256(16, 0);
        let km3 = Kmer256(24, 0);

        // All three map to shard 0 (low bits == 0)
        for _ in 0..5 {
            counter.push(&mut bufs, km1).unwrap();
        }
        counter.push(&mut bufs, km2).unwrap();
        counter.push(&mut bufs, km3).unwrap();
        counter.flush_all(&mut bufs).unwrap();

        // Increment existing key after hitting cap (2) must succeed, new key km3 dropped.
        counter.push(&mut bufs, km1).unwrap();
        counter.flush_all(&mut bufs).unwrap();

        let mut entries = HashMap::new();
        counter
            .for_each_entry(|k, v| {
                entries.insert(k, v);
            })
            .unwrap();
        assert_eq!(entries.len(), 2);
        assert_eq!(entries.get(&km1), Some(&6));
        assert_eq!(entries.get(&km2), Some(&1));
        assert!(!entries.contains_key(&km3));
    }

    #[test]
    fn test_stage35_error_correct_sharded_rescue() {
        let mut ref_seq = Vec::with_capacity(60);
        let bases = *b"ACGT";
        let mut s = 0x9E37_79B9_7F4A_7C15_u64;
        for _ in 0..60 {
            s = s.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            ref_seq.push(bases[((s >> 33) & 3) as usize]);
        }

        let rotate = |b: u8, step: u8| match (b, step) {
            (b'A', 1) | (b'T', 2) => b'C',
            (b'A', _) | (b'C', 1) => b'G',
            (b'C', _) | (b'G', 1) => b'T',
            _ => b'A',
        };
        let mut noisy1 = ref_seq.clone();
        noisy1[24] = rotate(noisy1[24], 1);
        let mut noisy2 = ref_seq.clone();
        noisy2[24] = rotate(noisy2[24], 2);

        let mut reads = Vec::new();
        // Left flank stops before pos 25, right flank starts at pos 12: k-mer [11..26]
        // only occurs as an uncorrected singleton unless Stage 3.5 fixes both noisy reads -> cov >= 2.
        for _ in 0..5 {
            reads.push(ref_seq[..25].to_vec());
            reads.push(ref_seq[12..].to_vec());
        }
        reads.push(noisy1);
        reads.push(noisy2);

        let packed = PackedReads::from_interleaved_slices(&reads);
        let cfg = AssemblerConfig {
            k: 15,
            min_coverage: 2.0,
            min_contig_len: 30,
            bloom_bits: 1024 * 1024,
            error_correct: true,
            polish: PolishMode::Disabled,
            memory_limits: Some(crate::memory::MemoryLimits::determine(Some(1.0))),
            ..Default::default()
        };
        let res = run_assembly_with_packed_reads(&packed, &cfg).unwrap();
        assert_eq!(res.contigs.len(), 1);
        assert_eq!(res.contigs[0].sequence.len(), ref_seq.len());
    }
}
