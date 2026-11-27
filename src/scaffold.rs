//! Late Gap Closer & Scaffolder (Module 4.1).
//!
//! Orders and orients contigs into scaffolds across unresolved gaps using
//! paired-end insert distance estimates, inserting estimated 'N' runs.

use crate::graph::Unitig;
use crate::paired_info::PairedInfoIndex;
use anyhow::Result;
use std::fs::File;
use std::io::Write;
use std::path::Path;

use crate::dna::{revcomp_bytes, string_to_kmer};
use hashbrown::HashMap;

/// Bounded local de Bruijn graph gap closer for bridging contig ends.
pub struct LocalGapCloser {
    /// $k$-mer size ($k \le 32$) used to build the local micro-assembly graph across a scaffold gap.
    pub k: usize,
    /// Maximum number of bases to walk when attempting to bridge two contig ends.
    pub max_gap_len: usize,
}

impl Default for LocalGapCloser {
    fn default() -> Self {
        Self {
            k: 21,
            max_gap_len: 2000,
        }
    }
}

impl LocalGapCloser {
    /// Attempts to close the gap between left_seq and right_seq.
    /// Returns Some(joined_sequence) if closed, or None if unclosed.
    pub fn close_gap(
        &self,
        left_seq: &[u8],
        right_seq: &[u8],
        candidate_reads: &[&[u8]],
    ) -> Option<Vec<u8>> {
        // 1. Check direct prefix/suffix overlap: require at least k - 1 bp overlap
        let min_ov = (self.k.saturating_sub(1)).max(1);
        let max_ov = self.k.max(31).min(left_seq.len()).min(right_seq.len());
        if max_ov >= min_ov {
            for ov in (min_ov..=max_ov).rev() {
                if left_seq[left_seq.len() - ov..] == right_seq[..ov] {
                    let mut merged = left_seq.to_vec();
                    merged.extend_from_slice(&right_seq[ov..]);
                    return Some(merged);
                }
            }
        }

        if candidate_reads.is_empty() {
            return None;
        }

        let k = self.k;
        if k == 0 || k > 32 || left_seq.len() < k || right_seq.len() < k {
            return None;
        }
        let start_kmer = string_to_kmer(&left_seq[left_seq.len() - k..], k)?;
        let end_kmer = string_to_kmer(&right_seq[..k], k)?;
        let rc_start = crate::dna::revcomp_kmer_u64(start_kmer, k);
        let rc_end = crate::dna::revcomp_kmer_u64(end_kmer, k);

        // 2. Build local directed k-mer count table from oriented candidate reads
        let mut kmer_counts: HashMap<u64, u32> = HashMap::with_capacity(candidate_reads.len() * 50);
        for read in candidate_reads {
            if read.len() < k {
                continue;
            }
            let mut is_rc = false;
            let mut has_fwd = false;
            for i in 0..=(read.len() - k) {
                if let Some(km) = string_to_kmer(&read[i..i + k], k) {
                    if km == rc_start || km == rc_end {
                        is_rc = true;
                    }
                    if km == start_kmer || km == end_kmer {
                        has_fwd = true;
                    }
                }
            }

            let rc_buf;
            let oriented_seq: &[u8] = if is_rc && !has_fwd {
                rc_buf = revcomp_bytes(read);
                &rc_buf
            } else {
                read
            };

            for i in 0..=(oriented_seq.len() - k) {
                if let Some(km) = string_to_kmer(&oriented_seq[i..i + k], k) {
                    *kmer_counts.entry(km).or_insert(0) += 1;
                }
            }
        }

        let mut cur = start_kmer;
        let mut walked = Vec::new();
        let mut visited = hashbrown::HashSet::new();
        visited.insert(cur);

        let mask = if k >= 32 {
            !0u64
        } else {
            (1u64 << (2 * (k - 1))) - 1
        };

        for _ in 0..=self.max_gap_len {
            if cur == end_kmer {
                if walked.len() >= k {
                    let insert_len = walked.len() - k;
                    let mut merged = left_seq.to_vec();
                    merged.extend_from_slice(&walked[..insert_len]);
                    merged.extend_from_slice(right_seq);
                    return Some(merged);
                } else {
                    let overlap = k - walked.len();
                    let mut merged = left_seq.to_vec();
                    if right_seq.len() > overlap {
                        merged.extend_from_slice(&right_seq[overlap..]);
                    }
                    return Some(merged);
                }
            }

            if walked.len() == self.max_gap_len {
                break;
            }

            let prefix = (cur & mask) << 2;
            let mut candidates: Vec<(u64, u32, u8)> = Vec::with_capacity(4);

            for &(code, byte) in [(0u64, b'A'), (1u64, b'C'), (2u64, b'G'), (3u64, b'T')].iter() {
                let nxt = prefix | code;
                if let Some(&cnt) = kmer_counts.get(&nxt) {
                    if cnt >= 2 {
                        candidates.push((nxt, cnt, byte));
                    }
                }
            }

            if candidates.is_empty() {
                break;
            }

            candidates.sort_by_key(|c| std::cmp::Reverse(c.1));
            let (best_nxt, best_cnt, best_byte) = candidates[0];

            if candidates.len() > 1 && candidates[1].1 * 2 > best_cnt {
                break; // Ambiguous branch
            }

            if visited.contains(&best_nxt) {
                break; // Cycle
            }

            visited.insert(best_nxt);
            walked.push(best_byte);
            cur = best_nxt;
        }

        None
    }
}

/// Paired-end scaffolder that orders contigs across gaps and attempts local gap closure.
pub struct Scaffolder {
    /// Minimum number of paired-end read links required to join two contigs into a scaffold.
    pub min_links: u32,
    /// Fallback number of `N` bases inserted when an estimated gap distance is non-positive and local closure fails.
    pub default_gap_len: usize,
}

impl Default for Scaffolder {
    fn default() -> Self {
        Self {
            min_links: 3,
            default_gap_len: 50,
        }
    }
}

impl Scaffolder {
    /// Connects contigs into scaffolds across unresolved gaps, attempting local gap closure.
    pub fn build_scaffolds(
        &self,
        contigs: &[Unitig],
        paired_info: &PairedInfoIndex,
    ) -> Vec<Unitig> {
        self.build_scaffolds_with_reads(contigs, paired_info, None)
    }

    /// Connects contigs into scaffolds across unresolved gaps, using `packed` reads for local gap closure.
    pub fn build_scaffolds_with_reads(
        &self,
        contigs: &[Unitig],
        paired_info: &PairedInfoIndex,
        packed: Option<&crate::packed_reads::PackedReads>,
    ) -> Vec<Unitig> {
        if contigs.len() <= 1 {
            let mut out = contigs.to_vec();
            for (idx, u) in out.iter_mut().enumerate() {
                u.id = idx;
            }
            return out;
        }

        let n = contigs.len();
        let mut visited = vec![false; n];
        let mut scaffolds = Vec::new();
        let mut scaffold_id = 0;
        let gap_closer = LocalGapCloser::default();

        // Decode a bounded pool of candidate reads and pre-index by canonical k-mer
        // so each scaffold gap only builds a local graph over matching reads.
        let mut decoded_pool: Vec<Vec<u8>> = Vec::new();
        let mut read_kmer_index: HashMap<u64, Vec<usize>> = HashMap::new();
        let index_k = gap_closer.k;
        if let Some(p_store) = packed {
            let total_reads = p_store.len();
            if total_reads > 0 {
                let max_sample = total_reads.min(8192);
                let step = (total_reads / max_sample).max(1);
                decoded_pool.reserve(max_sample);
                for idx in (0..total_reads).step_by(step).take(max_sample) {
                    let mut buf = Vec::new();
                    p_store.get_read(idx, &mut buf);
                    let r_idx = decoded_pool.len();
                    if index_k > 0 && index_k <= 32 && buf.len() >= index_k {
                        let k_step = (index_k / 2).max(1);
                        for pos in (0..=(buf.len() - index_k)).step_by(k_step) {
                            if let Some(km) = string_to_kmer(&buf[pos..pos + index_k], index_k) {
                                let (can, _) = crate::dna::canonical_kmer_u64(km, index_k);
                                read_kmer_index.entry(can).or_default().push(r_idx);
                            }
                        }
                    }
                    decoded_pool.push(buf);
                }
            }
        }
        let mut selected_indices: Vec<usize> = Vec::new();
        let mut candidate_refs: Vec<&[u8]> = Vec::new();

        for i in 0..n {
            if visited[i] {
                continue;
            }

            let mut current_seq = contigs[i].sequence.clone();
            let mut current_cov = contigs[i].mean_coverage * contigs[i].sequence.len() as f64;
            let mut cov_weight_len = contigs[i].sequence.len();
            let mut total_kmers = contigs[i].kmers_count;
            visited[i] = true;
            let mut curr = i;

            // Greedily find best forward link
            while let Some((next_idx, support)) =
                Self::find_best_forward_link(curr, &visited, paired_info)
            {
                if support < self.min_links {
                    break;
                }

                let next_seq = &contigs[next_idx].sequence;
                selected_indices.clear();
                candidate_refs.clear();
                if index_k > 0 && index_k <= 32 && !read_kmer_index.is_empty() {
                    let left_tail = &current_seq[current_seq.len().saturating_sub(250)..];
                    let right_head = &next_seq[..next_seq.len().min(250)];
                    for flank in [left_tail, right_head] {
                        if flank.len() >= index_k {
                            for pos in 0..=(flank.len() - index_k) {
                                if let Some(km) =
                                    string_to_kmer(&flank[pos..pos + index_k], index_k)
                                {
                                    let (can, _) = crate::dna::canonical_kmer_u64(km, index_k);
                                    if let Some(indices) = read_kmer_index.get(&can) {
                                        selected_indices.extend_from_slice(indices);
                                    }
                                }
                            }
                        }
                    }
                    selected_indices.sort_unstable();
                    selected_indices.dedup();
                    for &r_idx in &selected_indices {
                        candidate_refs.push(decoded_pool[r_idx].as_slice());
                    }
                }
                if let Some(merged) = gap_closer.close_gap(&current_seq, next_seq, &candidate_refs)
                {
                    current_seq = merged;
                } else {
                    // Insert gap
                    current_seq.extend(std::iter::repeat_n(b'N', self.default_gap_len));
                    current_seq.extend_from_slice(next_seq);
                }
                current_cov +=
                    contigs[next_idx].mean_coverage * contigs[next_idx].sequence.len() as f64;
                cov_weight_len += contigs[next_idx].sequence.len();
                total_kmers += contigs[next_idx].kmers_count;

                visited[next_idx] = true;
                curr = next_idx;
            }

            scaffolds.push(Unitig {
                id: scaffold_id,
                sequence: current_seq,
                mean_coverage: if cov_weight_len > 0 {
                    current_cov / cov_weight_len as f64
                } else {
                    10.0
                },
                kmers_count: total_kmers,
            });
            scaffold_id += 1;
        }

        scaffolds.sort_by_key(|a| std::cmp::Reverse(a.sequence.len()));
        for (idx, s) in scaffolds.iter_mut().enumerate() {
            s.id = idx;
        }
        scaffolds
    }

    fn find_best_forward_link(
        curr: usize,
        visited: &[bool],
        paired_info: &PairedInfoIndex,
    ) -> Option<(usize, u32)> {
        let mut candidates: Vec<(usize, u32)> = Vec::new();

        if let Some(targets) = paired_info.links.get(&curr) {
            for (&target, link) in targets {
                if target < visited.len() && !visited[target] && link.support_count > 0 {
                    candidates.push((target, link.support_count));
                }
            }
        }

        if candidates.is_empty() {
            return None;
        }

        // Sort descending by support count, breaking ties deterministically by lowest target index
        candidates.sort_unstable_by_key(|&(target, support)| (std::cmp::Reverse(support), target));

        // Bifurcation safety: if top 2 candidates have nearly identical support (ratio < 1.25),
        // do not guess blindly into an ambiguous repeat branch
        if candidates.len() > 1 {
            let (top_target, top_sup) = candidates[0];
            let (_, second_sup) = candidates[1];
            if second_sup > 0 && (top_sup as f64 / second_sup as f64) < 1.25 {
                return None; // Ambiguous fork
            }
            return Some((top_target, top_sup));
        }

        Some(candidates[0])
    }
}

/// Writes scaffolds to a FASTA file.
pub fn write_scaffolds_fasta<P: AsRef<Path>>(scaffolds: &[Unitig], out_path: P) -> Result<()> {
    let file = File::create(out_path)?;
    let mut writer = std::io::BufWriter::with_capacity(1024 * 1024, file);
    for (i, scaf) in scaffolds.iter().enumerate() {
        writeln!(
            writer,
            ">scaffold_{}_len_{}_cov_{:.1}",
            i + 1,
            scaf.sequence.len(),
            scaf.mean_coverage
        )?;
        if scaf.sequence.is_empty() {
            writer.write_all(b"\n")?;
        } else {
            for chunk in scaf.sequence.chunks(80) {
                writer.write_all(chunk)?;
                writer.write_all(b"\n")?;
            }
        }
    }
    writer.flush()?;
    Ok(())
}
