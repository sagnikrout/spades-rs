use crate::dna::{canonical_kmer_u64, string_to_kmer};
use crate::fastq::parse_reads_from_file;
use crate::graph::Unitig;
use crate::polisher::Polisher;
use anyhow::{Context, Result};
use flate2::read::MultiGzDecoder;
use hashbrown::HashSet;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Write};
use std::path::{Path, PathBuf};

#[derive(Default, Clone, Debug)]
pub struct LengthBinStats {
    pub min_len: usize,

    pub count: usize,

    pub total_bp: usize,
}

#[derive(Default, Clone, Debug)]
pub struct AssemblyMetrics {
    pub contigs_file: String,

    pub total_contigs: usize,

    pub total_length: usize,

    pub max_contig_length: usize,

    pub gc_content_pct: f64,

    pub total_ns: usize,

    pub ns_per_100kbp: f64,

    pub n50: usize,

    pub l50: usize,

    pub n75: usize,

    pub l75: usize,

    pub n90: usize,

    pub l90: usize,

    pub bins: Vec<LengthBinStats>,

    pub reference_file: Option<String>,

    pub reference_length: Option<usize>,

    pub genome_fraction_pct: Option<f64>,

    pub duplication_ratio: Option<f64>,

    pub mismatches_per_100kbp: Option<f64>,

    pub ng50: Option<usize>,

    pub lg50: Option<usize>,
}

impl AssemblyMetrics {
    pub fn to_json(&self) -> String {
        let bins_json: Vec<String> = self
            .bins
            .iter()
            .map(|b| {
                format!(
                    "      {{\"min_length\": {}, \"contigs\": {}, \"total_bp\": {}}}",
                    b.min_len, b.count, b.total_bp
                )
            })
            .collect();

        let escape_json = |s: &str| s.replace('\\', "\\\\").replace('"', "\\\"");
        let ref_json = if let Some(ref_file) = &self.reference_file {
            let ng_str = if let (Some(ng50), Some(lg50)) = (self.ng50, self.lg50) {
                format!(",\n    \"ng50\": {ng50},\n    \"lg50\": {lg50}")
            } else {
                String::new()
            };
            format!(
                ",\n  \"reference\": {{\n    \
                   \"file\": \"{}\",\n    \
                   \"length\": {},\n    \
                   \"genome_fraction_pct\": {:.2},\n    \
                   \"duplication_ratio\": {:.3},\n    \
                   \"mismatches_per_100kbp\": {:.2}{}\n  \
                 }}",
                escape_json(ref_file),
                self.reference_length.unwrap_or(0),
                self.genome_fraction_pct.unwrap_or(0.0),
                self.duplication_ratio.unwrap_or(1.0),
                self.mismatches_per_100kbp.unwrap_or(0.0),
                ng_str
            )
        } else {
            String::new()
        };

        format!(
            "{{\n  \
              \"contigs_file\": \"{}\",\n  \
              \"metrics\": {{\n    \
                \"total_contigs\": {},\n    \
                \"total_length\": {},\n    \
                \"max_contig_length\": {},\n    \
                \"gc_pct\": {:.2},\n    \
                \"total_ns\": {},\n    \
                \"ns_per_100kbp\": {:.2},\n    \
                \"n50\": {},\n    \
                \"l50\": {},\n    \
                \"n75\": {},\n    \
                \"l75\": {},\n    \
                \"n90\": {},\n    \
                \"l90\": {}\n  \
              }},\n  \
              \"length_bins\": [\n{}\n  ]{}\n\
            }}",
            escape_json(&self.contigs_file),
            self.total_contigs,
            self.total_length,
            self.max_contig_length,
            self.gc_content_pct,
            self.total_ns,
            self.ns_per_100kbp,
            self.n50,
            self.l50,
            self.n75,
            self.l75,
            self.n90,
            self.l90,
            bins_json.join(",\n"),
            ref_json
        )
    }

    pub fn print_summary(&self) {
        println!("============================================================");
        println!("           STAGE 5: ASSEMBLY EVALUATION SUMMARY             ");
        println!("============================================================");
        println!("  Assembly Target:            {}", self.contigs_file);
        println!("  Total Contigs:              {:>12}", self.total_contigs);
        println!("  Total Assembled Length:     {:>12} bp", self.total_length);
        println!(
            "  Largest Contig:             {:>12} bp",
            self.max_contig_length
        );
        println!(
            "  GC Content:                 {:>10.2}%",
            self.gc_content_pct
        );
        println!("  N's per 100 kbp:            {:>10.2}", self.ns_per_100kbp);
        println!("------------------------------------------------------------");
        println!("  Contiguity Metrics:");
        println!(
            "    N50 / L50:                {:>10} bp  /  L50: {}",
            self.n50, self.l50
        );
        println!(
            "    N75 / L75:                {:>10} bp  /  L75: {}",
            self.n75, self.l75
        );
        println!(
            "    N90 / L90:                {:>10} bp  /  L90: {}",
            self.n90, self.l90
        );
        println!("------------------------------------------------------------");
        println!("  Contig Size Breakdown:");
        for b in &self.bins {
            println!(
                "    >= {:<6} bp:             {:>6} contigs  ({:>10} bp)",
                b.min_len, b.count, b.total_bp
            );
        }

        if let Some(ref ref_file) = self.reference_file {
            println!("------------------------------------------------------------");
            println!("  Reference Comparison:       {}", ref_file);
            println!(
                "  Reference Genome Size:      {:>12} bp",
                self.reference_length.unwrap_or(0)
            );
            if let (Some(ng50), Some(lg50)) = (self.ng50, self.lg50) {
                println!(
                    "  NG50 / LG50:                {:>10} bp  /  LG50: {}",
                    ng50, lg50
                );
            }
            println!(
                "  Genome Fraction Covered:    {:>10.2}%",
                self.genome_fraction_pct.unwrap_or(0.0)
            );
            println!(
                "  Duplication Ratio:          {:>10.3}",
                self.duplication_ratio.unwrap_or(1.0)
            );
            println!(
                "  Mismatches per 100 kbp:     {:>10.2}",
                self.mismatches_per_100kbp.unwrap_or(0.0)
            );
        }
        println!("============================================================");
    }
}

pub fn read_fasta_sequences<P: AsRef<Path>>(path: P) -> Result<Vec<Vec<u8>>> {
    let path = path.as_ref();
    let file = File::open(path).with_context(|| format!("Failed to open file: {:?}", path))?;
    let is_gz = path
        .extension()
        .is_some_and(|ext| ext.eq_ignore_ascii_case("gz"));

    let reader: Box<dyn Read + Send> = if is_gz {
        Box::new(MultiGzDecoder::new(file))
    } else {
        Box::new(file)
    };

    let mut buf = BufReader::with_capacity(512 * 1024, reader);
    let mut entries = Vec::new();
    let mut in_record = false;
    let mut cur_seq = Vec::new();

    let mut line = String::with_capacity(1024);
    while buf.read_line(&mut line)? > 0 {
        let trimmed = line.trim_end();
        if trimmed.starts_with('>') {
            if in_record {
                entries.push(std::mem::take(&mut cur_seq));
            }
            in_record = true;
        } else if in_record {
            for &b in trimmed.as_bytes() {
                if b.is_ascii_alphabetic() {
                    cur_seq.push(b.to_ascii_uppercase());
                }
            }
        }
        line.clear();
    }

    if in_record {
        entries.push(cur_seq);
    }

    Ok(entries)
}

pub fn compute_nx(lengths_desc: &[usize], total_length: usize, fraction: f64) -> (usize, usize) {
    if lengths_desc.is_empty() || total_length == 0 {
        return (0, 0);
    }
    let threshold = (total_length as f64 * fraction).round() as usize;
    let mut cum_len = 0;
    for (idx, &l) in lengths_desc.iter().enumerate() {
        cum_len += l;
        if cum_len >= threshold {
            return (l, idx + 1);
        }
    }
    (*lengths_desc.last().unwrap_or(&0), lengths_desc.len())
}

pub fn evaluate_assembly(
    contigs_path: &Path,
    reference_path: Option<&Path>,
    min_contig_len: usize,
) -> Result<AssemblyMetrics> {
    let contigs = read_fasta_sequences(contigs_path)?;
    let mut lengths: Vec<usize> = Vec::with_capacity(contigs.len());
    let mut total_gc = 0usize;
    let mut total_ns = 0usize;
    let mut total_len = 0usize;

    let standard_cutoffs = [500, 1000, 5000, 10000, 50000];
    let mut bin_counts = [0usize; 5];
    let mut bin_totals = [0usize; 5];

    for seq in &contigs {
        let len = seq.len();
        if len < min_contig_len {
            continue;
        }
        lengths.push(len);
        total_len += len;

        for &b in seq {
            match b {
                b'G' | b'C' => total_gc += 1,
                b'N' => total_ns += 1,
                _ => {}
            }
        }

        for (idx, &cutoff) in standard_cutoffs.iter().enumerate() {
            if len >= cutoff {
                bin_counts[idx] += 1;
                bin_totals[idx] += len;
            }
        }
    }

    lengths.sort_unstable_by(|a, b| b.cmp(a));

    let (n50, l50) = compute_nx(&lengths, total_len, 0.50);
    let (n75, l75) = compute_nx(&lengths, total_len, 0.75);
    let (n90, l90) = compute_nx(&lengths, total_len, 0.90);

    let max_len = *lengths.first().unwrap_or(&0);
    let gc_pct = if total_len == 0 {
        0.0
    } else {
        (total_gc as f64 / total_len as f64) * 100.0
    };
    let ns_per_100kbp = if total_len == 0 {
        0.0
    } else {
        (total_ns as f64 / total_len as f64) * 100_000.0
    };

    let bins = standard_cutoffs
        .iter()
        .zip(bin_counts.iter())
        .zip(bin_totals.iter())
        .map(|((&min_len, &count), &total_bp)| LengthBinStats {
            min_len,
            count,
            total_bp,
        })
        .collect();

    let mut metrics = AssemblyMetrics {
        contigs_file: contigs_path.to_string_lossy().to_string(),
        total_contigs: lengths.len(),
        total_length: total_len,
        max_contig_length: max_len,
        gc_content_pct: gc_pct,
        total_ns,
        ns_per_100kbp,
        n50,
        l50,
        n75,
        l75,
        n90,
        l90,
        bins,
        reference_file: None,
        reference_length: None,
        genome_fraction_pct: None,
        duplication_ratio: None,
        mismatches_per_100kbp: None,
        ng50: None,
        lg50: None,
    };

    if let Some(ref_path) = reference_path {
        metrics.reference_file = Some(ref_path.to_string_lossy().to_string());
        let ref_entries = read_fasta_sequences(ref_path)?;
        let k = 31;
        let mut ref_kmers = HashSet::new();
        let mut ref_len = 0usize;

        for r_seq in ref_entries {
            ref_len += r_seq.len();
            if r_seq.len() >= k {
                for i in 0..=(r_seq.len() - k) {
                    if let Some(km) = string_to_kmer(&r_seq[i..i + k], k) {
                        let (can, _) = canonical_kmer_u64(km, k);
                        ref_kmers.insert(can);
                    }
                }
            }
        }
        metrics.reference_length = Some(ref_len);

        if ref_len > 0 {
            let ng_target = ref_len.div_ceil(2);
            let mut cum_ng = 0usize;
            let mut calc_ng50 = 0usize;
            let mut calc_lg50 = 0usize;
            for (idx, &len) in lengths.iter().enumerate() {
                cum_ng += len;
                if cum_ng >= ng_target {
                    calc_ng50 = len;
                    calc_lg50 = idx + 1;
                    break;
                }
            }
            metrics.ng50 = Some(calc_ng50);
            metrics.lg50 = Some(calc_lg50);
        }

        if ref_len >= k {
            if !lengths.is_empty() {
                let mut covered_ref_kmers = HashSet::new();
                let mut total_contig_kmers = 0usize;
                let mut total_matching_contig_kmers = 0usize;

                for c_seq in &contigs {
                    if c_seq.len() < min_contig_len || c_seq.len() < k {
                        continue;
                    }
                    for i in 0..=(c_seq.len() - k) {
                        if let Some(km) = string_to_kmer(&c_seq[i..i + k], k) {
                            let (can, _) = canonical_kmer_u64(km, k);
                            total_contig_kmers += 1;
                            if ref_kmers.contains(&can) {
                                covered_ref_kmers.insert(can);
                                total_matching_contig_kmers += 1;
                            }
                        }
                    }
                }

                let genome_frac = if ref_kmers.is_empty() {
                    0.0
                } else {
                    (covered_ref_kmers.len() as f64 / ref_kmers.len() as f64) * 100.0
                };

                let dup_ratio = if covered_ref_kmers.is_empty() {
                    1.0
                } else {
                    total_matching_contig_kmers as f64 / covered_ref_kmers.len() as f64
                };

                metrics.genome_fraction_pct = Some(genome_frac);
                metrics.duplication_ratio = Some(dup_ratio);

                let novel_contig_kmers =
                    total_contig_kmers.saturating_sub(total_matching_contig_kmers);
                let est_mismatches = novel_contig_kmers / k;
                let mismatches_per_100k = if total_len == 0 {
                    0.0
                } else {
                    (est_mismatches as f64 / total_len as f64) * 100_000.0
                };
                metrics.mismatches_per_100kbp = Some(mismatches_per_100k);
            } else {
                metrics.genome_fraction_pct = Some(0.0);
                metrics.duplication_ratio = Some(1.0);
                metrics.mismatches_per_100kbp = Some(0.0);
            }
        }
    }

    Ok(metrics)
}

pub fn polish_assembly_file(
    contigs_in: &Path,
    reads_paths: &[PathBuf],
    contigs_out: &Path,
    k: usize,
    min_cov: u32,
    careful: bool,
) -> Result<usize> {
    if !(11..=127).contains(&k) || k.is_multiple_of(2) {
        anyhow::bail!(
            "Polishing k-mer size must be an odd integer between 11 and 127 (got k={})",
            k
        );
    }
    if contigs_in == contigs_out {
        anyhow::bail!(
            "Output path {:?} cannot be identical to input contigs path to prevent data loss",
            contigs_out
        );
    }
    if reads_paths.is_empty() {
        anyhow::bail!("Polishing requires at least one read file");
    }
    let fasta_entries = read_fasta_sequences(contigs_in)?;
    let unitigs: Vec<Unitig> = fasta_entries
        .into_iter()
        .enumerate()
        .map(|(id, seq)| {
            let seq_len = seq.len();
            Unitig {
                id,
                sequence: seq,
                mean_coverage: 10.0,
                kmers_count: seq_len.saturating_sub(k.saturating_sub(1)).max(1),
            }
        })
        .collect();

    let mut all_reads = Vec::new();
    for p in reads_paths {
        let reads = parse_reads_from_file(p)?;
        all_reads.extend(reads);
    }

    let polisher = Polisher {
        k,
        min_coverage_support: min_cov,
        careful,
    };

    let (polished_unitigs, corrected_bases) = polisher.polish_contigs(unitigs, &all_reads);

    if let Some(parent) = contigs_out.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }

    let out_file = File::create(contigs_out)
        .with_context(|| format!("Failed to create polished output: {:?}", contigs_out))?;
    let mut writer = std::io::BufWriter::new(out_file);

    for (idx, u) in polished_unitigs.iter().enumerate() {
        writeln!(
            writer,
            ">NODE_{}_length_{}_cov_{:.1}",
            idx + 1,
            u.sequence.len(),
            u.mean_coverage
        )?;
        writer.write_all(&u.sequence)?;
        writeln!(writer)?;
    }
    writer.flush()?;

    Ok(corrected_bases)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_compute_nx() {
        let lengths = vec![500, 300, 200];
        let (n50, l50) = compute_nx(&lengths, 1000, 0.50);
        assert_eq!(n50, 500);
        assert_eq!(l50, 1);

        let (n75, l75) = compute_nx(&lengths, 1000, 0.75);
        assert_eq!(n75, 300);
        assert_eq!(l75, 2);
    }

    #[test]
    fn test_evaluate_synthetic_contigs() {
        let dir = std::env::temp_dir().join("spades_test_eval");
        let _ = std::fs::create_dir_all(&dir);
        let contigs_file = dir.join("test_contigs.fa");

        let fasta_content =
            ">c1\nACGTACGTACGTACGTACGTACGTACGTACGT\n>c2\nGGGGCCCCGGGGCCCCGGGGCCCCGGGGCCCC\n";
        std::fs::write(&contigs_file, fasta_content).unwrap();

        let metrics = evaluate_assembly(&contigs_file, None, 10).unwrap();
        assert_eq!(metrics.total_contigs, 2);
        assert_eq!(metrics.total_length, 64);
        assert_eq!(metrics.max_contig_length, 32);
        assert_eq!(metrics.n50, 32);
        assert_eq!(metrics.l50, 1);

        let _ = std::fs::remove_dir_all(&dir);
    }
}
