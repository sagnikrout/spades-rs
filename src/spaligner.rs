use crate::dna::{base_to_2bit, canonical_kmer_u64, revcomp_bytes, string_to_kmer};
use crate::fastq::{clean_read_name, open_text_reader, SeqStream};
use crate::graph::Unitig;
use anyhow::{Context, Result};
use hashbrown::{HashMap, HashSet};
use rayon::prelude::*;
use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::fs::File;
use std::io::{BufRead, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::Mutex;

pub struct LongReadResolver {
    pub k: usize,

    pub min_seed_matches: usize,
}

impl Default for LongReadResolver {
    fn default() -> Self {
        Self {
            k: 31,
            min_seed_matches: 3,
        }
    }
}

type BridgePair = (usize, usize);

type BridgeConfig = (bool, Vec<(usize, bool)>, bool);

#[derive(Clone, Debug)]
struct ReadAnchor {
    u_idx: usize,
    is_rev: bool,
    start: usize,
    end: usize,
    hits: usize,
}

struct DisjointSet {
    parent: Vec<usize>,
}

impl DisjointSet {
    fn new(n: usize) -> Self {
        Self {
            parent: (0..n).collect(),
        }
    }

    fn find(&mut self, i: usize) -> usize {
        let mut root = i;
        while root != self.parent[root] {
            root = self.parent[root];
        }
        let mut curr = i;
        while curr != root {
            let nxt = self.parent[curr];
            self.parent[curr] = root;
            curr = nxt;
        }
        root
    }

    fn union(&mut self, i: usize, j: usize) -> bool {
        let root_i = self.find(i);
        let root_j = self.find(j);
        if root_i == root_j {
            false
        } else {
            self.parent[root_i] = root_j;
            true
        }
    }
}

impl LongReadResolver {
    pub fn bridge_with_long_reads(
        &self,
        unitigs: Vec<Unitig>,
        long_reads: &[Vec<u8>],
    ) -> Vec<Unitig> {
        if long_reads.is_empty() || unitigs.len() <= 1 {
            return unitigs;
        }

        let k = self.k;
        let seed_k = 15.min(k).max(4);
        let step = 5.min((seed_k / 3).max(1));
        let k1 = k.saturating_sub(1);
        let min_ov = if unitigs.len() <= 3 {
            (k1 / 2).max(1)
        } else {
            10.min(k1).max(1)
        };
        let min_read_len = if unitigs.len() <= 3 {
            seed_k * 2
        } else {
            500.max(seed_k * 2)
        };
        let min_span = if unitigs.len() <= 3 {
            seed_k
        } else {
            150.max(seed_k * 2)
        };
        let n_unitigs = unitigs.len();

        let mut covs: Vec<f64> = unitigs
            .iter()
            .filter(|u| u.sequence.len() >= 500)
            .map(|u| u.mean_coverage)
            .collect();
        if covs.is_empty() {
            covs = unitigs.iter().map(|u| u.mean_coverage).collect();
        }
        covs.sort_by(|a, b| a.total_cmp(b));
        let median_cov = if !covs.is_empty() {
            covs[covs.len() / 2]
        } else {
            10.0
        };

        let repeat_threshold = median_cov * 1.8;
        let is_unique_flank: Vec<bool> = if unitigs.len() <= 3 {
            vec![true; unitigs.len()]
        } else {
            unitigs
                .iter()
                .map(|u| u.sequence.len() >= 500 && u.mean_coverage < repeat_threshold)
                .collect()
        };
        let is_repeat: Vec<bool> = is_unique_flank.iter().map(|&u| !u).collect();

        println!(
            "  [Spaligner] Median coverage: {:.1}x, Repeat cutoff (>=1.8x): {:.1}x (Detected {} repeat unitigs, {} unique flanks)",
            median_cov,
            repeat_threshold,
            is_repeat.iter().filter(|&&r| r).count(),
            is_unique_flank.iter().filter(|&&u| u).count()
        );

        let mut seed_to_unitig: HashMap<u64, Vec<(u32, bool)>> =
            HashMap::with_capacity(unitigs.len() * 50);

        for (idx, u) in unitigs.iter().enumerate() {
            if u.sequence.len() < seed_k {
                continue;
            }
            for i in (0..=(u.sequence.len() - seed_k)).step_by(step) {
                if let Some(km) = string_to_kmer(&u.sequence[i..i + seed_k], seed_k) {
                    let (can, is_rc) = canonical_kmer_u64(km, seed_k);
                    seed_to_unitig
                        .entry(can)
                        .or_default()
                        .push((idx as u32, is_rc));
                }
            }
        }

        if unitigs.len() > 10 {
            let initial_seeds = seed_to_unitig.len();
            seed_to_unitig.retain(|_, matches| matches.len() <= 5);
            let kept = seed_to_unitig.len();
            if initial_seeds > 0 {
                println!(
                    "  [Spaligner] Filtered repeat seeds: retained {} / {} ({:.1}%)",
                    kept,
                    initial_seeds,
                    (kept as f64 / initial_seeds as f64) * 100.0
                );
            }
        }

        let min_support = self.min_seed_matches;
        let bridge_lists: Vec<HashMap<BridgePair, Vec<BridgeConfig>>> = long_reads
            .par_chunks(256)
            .map(|chunk| {
                let mut local_bridges: HashMap<BridgePair, Vec<BridgeConfig>> = HashMap::new();

                for read in chunk {
                    if read.len() < min_read_len {
                        continue;
                    }

                    let mut hits: Vec<(usize, bool, usize)> = Vec::new();
                    for i in (0..=(read.len() - seed_k)).step_by(step) {
                        if let Some(km) = string_to_kmer(&read[i..i + seed_k], seed_k) {
                            let (can, r_is_rc) = canonical_kmer_u64(km, seed_k);
                            if let Some(matches) = seed_to_unitig.get(&can) {
                                for &(u_idx, u_is_rc) in matches {
                                    hits.push((u_idx as usize, r_is_rc != u_is_rc, i));
                                }
                            }
                        }
                    }

                    if hits.is_empty() {
                        continue;
                    }

                    hits.sort_unstable_by_key(|h| (h.0, h.1, h.2));
                    hits.dedup();
                    let mut raw_anchors: Vec<ReadAnchor> = Vec::new();

                    let mut cur_u = hits[0].0;
                    let mut cur_rev = hits[0].1;
                    let mut min_pos = hits[0].2;
                    let mut max_pos = hits[0].2;
                    let mut h_count = 1;

                    for &(u, rev, pos) in &hits[1..] {
                        if u == cur_u && rev == cur_rev && pos.saturating_sub(max_pos) <= 1500 {
                            max_pos = pos;
                            h_count += 1;
                        } else {
                            let span = max_pos - min_pos + seed_k;
                            let required_span = if is_unique_flank[cur_u] {
                                min_span
                            } else {
                                (min_span / 2).max(seed_k)
                            };
                            if h_count >= min_support.min(3) && span >= required_span {
                                raw_anchors.push(ReadAnchor {
                                    u_idx: cur_u,
                                    is_rev: cur_rev,
                                    start: min_pos,
                                    end: max_pos,
                                    hits: h_count,
                                });
                            }

                            cur_u = u;
                            cur_rev = rev;
                            min_pos = pos;
                            max_pos = pos;
                            h_count = 1;
                        }
                    }

                    let span = max_pos - min_pos + seed_k;
                    let required_span = if is_unique_flank[cur_u] {
                        min_span
                    } else {
                        (min_span / 2).max(seed_k)
                    };
                    if h_count >= min_support.min(3) && span >= required_span {
                        raw_anchors.push(ReadAnchor {
                            u_idx: cur_u,
                            is_rev: cur_rev,
                            start: min_pos,
                            end: max_pos,
                            hits: h_count,
                        });
                    }

                    if raw_anchors.len() < 2 {
                        continue;
                    }

                    raw_anchors.sort_by_key(|a| a.start);

                    let mut ordered_anchors: Vec<ReadAnchor> =
                        Vec::with_capacity(raw_anchors.len());
                    for a in raw_anchors {
                        if let Some(last) = ordered_anchors.last_mut() {
                            if last.u_idx == a.u_idx && a.start.saturating_sub(last.end) <= 1500 {
                                if a.hits > last.hits {
                                    last.is_rev = a.is_rev;
                                }
                                last.end = a.end.max(last.end);
                                last.hits += a.hits;
                                continue;
                            }
                        }
                        ordered_anchors.push(a);
                    }

                    let n_anchors = ordered_anchors.len();
                    for i in 0..n_anchors {
                        let left_anchor = &ordered_anchors[i];
                        if !is_unique_flank[left_anchor.u_idx] {
                            continue;
                        }

                        let mut reps_list = Vec::new();
                        #[allow(clippy::needless_range_loop)]
                        for j in (i + 1)..n_anchors {
                            let cand = &ordered_anchors[j];
                            if cand.u_idx == left_anchor.u_idx {
                                break;
                            }
                            if is_repeat[cand.u_idx] {
                                if reps_list.last().map(|&(u, _)| u) != Some(cand.u_idx) {
                                    reps_list.push((cand.u_idx, cand.is_rev));
                                }
                            } else {
                                let u_l = left_anchor.u_idx;
                                let u_r = cand.u_idx;
                                let rc_l = left_anchor.is_rev;
                                let rc_r = cand.is_rev;

                                if u_l <= u_r {
                                    let pair_key = (u_l, u_r);
                                    let config_val = (rc_l, reps_list, rc_r);
                                    local_bridges.entry(pair_key).or_default().push(config_val);
                                } else {
                                    let pair_key = (u_r, u_l);
                                    let reps_rc: Vec<(usize, bool)> = reps_list
                                        .into_iter()
                                        .rev()
                                        .map(|(u, rev)| (u, !rev))
                                        .collect();
                                    let config_val = (!rc_r, reps_rc, !rc_l);
                                    local_bridges.entry(pair_key).or_default().push(config_val);
                                }
                                break;
                            }
                        }
                    }
                }

                local_bridges
            })
            .collect();

        let mut all_bridges: HashMap<BridgePair, Vec<BridgeConfig>> = HashMap::new();
        for l_bridges in bridge_lists {
            for (pair, configs) in l_bridges {
                all_bridges.entry(pair).or_default().extend(configs);
            }
        }

        println!(
            "  [Spaligner] Evaluated {} long reads, identified {} unique flank bridge pairs",
            long_reads.len(),
            all_bridges.len()
        );

        let mut sorted_bridges: Vec<((usize, usize), Vec<BridgeConfig>)> = all_bridges
            .into_iter()
            .filter(|(_, obs)| obs.len() >= min_support)
            .collect();

        sorted_bridges.sort_by_key(|a| std::cmp::Reverse(a.1.len()));

        let total_ports = 2 * n_unitigs;
        #[allow(clippy::type_complexity)]
        let mut partner: Vec<Option<(usize, Vec<(usize, bool)>, usize)>> = vec![None; total_ports];
        let mut dsu = DisjointSet::new(n_unitigs);
        let mut chained_bridges = 0;

        for ((u_l, u_r), obs) in &sorted_bridges {
            let mut counts: HashMap<&BridgeConfig, usize> = HashMap::new();
            for cfg in obs {
                *counts.entry(cfg).or_insert(0) += 1;
            }
            let Some((best_cfg, sup)) = counts.into_iter().max_by_key(|&(_, c)| c) else {
                continue;
            };

            if unitigs.len() > 10 && (sup as f64) / (obs.len() as f64) < 0.70 {
                continue;
            }

            let &(rc_l, ref reps, rc_r) = best_cfg;

            let p_l = if rc_l { 2 * u_l } else { 2 * u_l + 1 };
            let p_r = if rc_r { 2 * u_r + 1 } else { 2 * u_r };

            if partner[p_l].is_some() || partner[p_r].is_some() {
                continue;
            }

            if !dsu.union(*u_l, *u_r) {
                continue;
            }

            partner[p_l] = Some((p_r, reps.clone(), sup));
            let reps_rc: Vec<(usize, bool)> =
                reps.iter().rev().map(|&(u, rev)| (u, !rev)).collect();
            partner[p_r] = Some((p_l, reps_rc, sup));
            chained_bridges += 1;
        }

        println!(
            "  [Spaligner] Successfully connected {} bridges into scaffolds",
            chained_bridges
        );

        let mut visited_unitigs = vec![false; n_unitigs];
        let mut stitched_contigs: Vec<Unitig> = Vec::new();

        for port in 0..total_ports {
            let start_u = port / 2;
            if visited_unitigs[start_u] {
                continue;
            }

            if partner[port].is_some() {
                continue;
            }

            let opposite_port = port ^ 1;
            if partner[opposite_port].is_none() {
                continue;
            }

            let mut cur_u = start_u;
            let mut cur_is_rev = port % 2 == 1;

            let mut path_unitigs: Vec<(usize, bool)> = Vec::new();
            let mut path_reps: Vec<Vec<(usize, bool)>> = Vec::new();

            loop {
                visited_unitigs[cur_u] = true;
                path_unitigs.push((cur_u, cur_is_rev));

                let out_port = if cur_is_rev { 2 * cur_u } else { 2 * cur_u + 1 };

                if let Some((next_port, ref reps, _)) = partner[out_port] {
                    let next_u = next_port / 2;
                    if visited_unitigs[next_u] {
                        break;
                    }
                    path_reps.push(reps.clone());
                    let next_is_rev = next_port % 2 == 1;
                    cur_u = next_u;
                    cur_is_rev = next_is_rev;
                } else {
                    break;
                }
            }

            if path_unitigs.len() >= 2 {
                let first_u = path_unitigs[0].0;
                let first_rev = path_unitigs[0].1;
                let mut seq = if first_rev {
                    revcomp_bytes(&unitigs[first_u].sequence)
                } else {
                    unitigs[first_u].sequence.clone()
                };

                let mut cov_sum =
                    unitigs[first_u].mean_coverage * unitigs[first_u].sequence.len() as f64;
                let mut total_bp = unitigs[first_u].sequence.len();
                let mut total_kmers = unitigs[first_u].kmers_count;

                for step_idx in 0..path_reps.len() {
                    for &(rep_u, rep_rev) in &path_reps[step_idx] {
                        visited_unitigs[rep_u] = true;
                        let r_rc;
                        let r_seq: &[u8] = if rep_rev {
                            r_rc = revcomp_bytes(&unitigs[rep_u].sequence);
                            &r_rc
                        } else {
                            &unitigs[rep_u].sequence
                        };
                        let max_ov = k1.min(seq.len()).min(r_seq.len());
                        let mut ov_found = 0;
                        if max_ov >= min_ov {
                            for ov in (min_ov..=max_ov).rev() {
                                if seq[seq.len() - ov..] == r_seq[..ov] {
                                    ov_found = ov;
                                    break;
                                }
                            }
                        }
                        if ov_found >= min_ov {
                            seq.extend_from_slice(&r_seq[ov_found..]);
                        } else {
                            seq.extend_from_slice(b"NNNNNNNNNNNNNNNNNNNN");
                            seq.extend_from_slice(r_seq);
                        }
                        total_bp += r_seq.len();
                        cov_sum += unitigs[rep_u].mean_coverage * r_seq.len() as f64;
                        total_kmers += unitigs[rep_u].kmers_count;
                    }

                    let (nxt_u, nxt_rev) = path_unitigs[step_idx + 1];
                    let n_rc;
                    let n_seq: &[u8] = if nxt_rev {
                        n_rc = revcomp_bytes(&unitigs[nxt_u].sequence);
                        &n_rc
                    } else {
                        &unitigs[nxt_u].sequence
                    };

                    let max_ov = k1.min(seq.len()).min(n_seq.len());
                    let mut ov_found = 0;
                    if max_ov >= min_ov {
                        for ov in (min_ov..=max_ov).rev() {
                            if seq[seq.len() - ov..] == n_seq[..ov] {
                                ov_found = ov;
                                break;
                            }
                        }
                    }

                    if ov_found >= min_ov {
                        seq.extend_from_slice(&n_seq[ov_found..]);
                    } else {
                        seq.extend_from_slice(b"NNNNNNNNNNNNNNNNNNNN");
                        seq.extend_from_slice(n_seq);
                    }
                    total_bp += n_seq.len();
                    cov_sum += unitigs[nxt_u].mean_coverage * n_seq.len() as f64;
                    total_kmers += unitigs[nxt_u].kmers_count;
                }

                stitched_contigs.push(Unitig {
                    id: stitched_contigs.len(),
                    sequence: seq,
                    mean_coverage: if total_bp > 0 {
                        cov_sum / total_bp as f64
                    } else {
                        median_cov
                    },
                    kmers_count: total_kmers,
                });
            }
        }

        let mut final_unitigs = stitched_contigs;
        for (i, u) in unitigs.into_iter().enumerate() {
            if !visited_unitigs[i] {
                final_unitigs.push(u);
            }
        }

        final_unitigs.sort_by_key(|u| std::cmp::Reverse(u.sequence.len()));
        for (idx, u) in final_unitigs.iter_mut().enumerate() {
            u.id = idx;
        }
        final_unitigs
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum SpalignPreset {
    #[default]
    Nanopore,
    PacBio,
    HiFi,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SpalignFormat {
    Tsv,
    Fasta,
    Gpa,
    Gaf,
}

#[derive(Clone, Debug)]
pub struct SpalignConfig {
    pub preset: SpalignPreset,
    pub kmer_size: Option<usize>,
    pub seed_k: Option<usize>,
    pub max_seed_occ: usize,
    pub min_chain_len: usize,
    pub max_gap_vertices: usize,
    pub path_stretch: Option<f64>,
    pub path_press: Option<f64>,
    pub formats: Vec<SpalignFormat>,
}

impl Default for SpalignConfig {
    fn default() -> Self {
        Self {
            preset: SpalignPreset::Nanopore,
            kmer_size: None,
            seed_k: None,
            max_seed_occ: 12,
            min_chain_len: 200,
            max_gap_vertices: 5000,
            path_stretch: None,
            path_press: None,
            formats: vec![SpalignFormat::Tsv],
        }
    }
}

impl SpalignConfig {
    fn preset_params(&self) -> (usize, usize, f64, f64) {
        let (def_seed_k, step, def_stretch, def_press) = match self.preset {
            SpalignPreset::Nanopore | SpalignPreset::PacBio => (14, 3, 1.3, 0.6),
            SpalignPreset::HiFi => (19, 4, 1.15, 0.85),
        };
        (
            self.seed_k.unwrap_or(def_seed_k),
            step,
            self.path_stretch.unwrap_or(def_stretch),
            self.path_press.unwrap_or(def_press),
        )
    }

    pub fn validate(&self) -> Result<()> {
        if let Some(k) = self.kmer_size {
            if k < 3 || k % 2 == 0 {
                anyhow::bail!("k-mer size must be an odd integer >= 3 (got {k})");
            }
        }
        if let Some(sk) = self.seed_k {
            if !(4..=31).contains(&sk) {
                anyhow::bail!("seed_k must be in 4..=31 (got {sk})");
            }
        }
        if self.max_seed_occ == 0 {
            anyhow::bail!("max_seed_occ must be >= 1");
        }
        if self.min_chain_len == 0 {
            anyhow::bail!("min_chain_len must be >= 1");
        }
        let (_, _, stretch, press) = self.preset_params();
        if !press.is_finite() || press <= 0.0 || !stretch.is_finite() || stretch < press {
            anyhow::bail!(
                "Invalid path bounds: press ({press}) must be > 0 and <= stretch ({stretch})"
            );
        }
        if self.formats.is_empty() {
            anyhow::bail!("At least one output format must be selected");
        }
        Ok(())
    }
}

#[derive(Clone, Debug)]
pub struct SpalignSummary {
    pub total_segments: usize,
    pub total_links: usize,
    pub inferred_k: usize,
    pub total_reads: usize,
    pub aligned_reads: usize,
    pub aligned_paths: usize,
    pub total_aligned_bases: usize,
    pub output_dir: PathBuf,
}

struct GfaSegmentData {
    name: String,
    fwd: Vec<u8>,
    rev: Vec<u8>,
    len: usize,
}

struct BidirectedGfa {
    segments: Vec<GfaSegmentData>,
    adj: Vec<Vec<(usize, usize)>>,
    inferred_k: usize,
    total_links: usize,
}

impl BidirectedGfa {
    #[inline]
    fn node_seq(&self, node: usize) -> &[u8] {
        let seg = &self.segments[node / 2];
        if node.is_multiple_of(2) {
            &seg.fwd
        } else {
            &seg.rev
        }
    }

    #[inline]
    fn node_len(&self, node: usize) -> usize {
        self.segments[node / 2].len
    }

    fn node_id_str(&self, node: usize) -> String {
        let sign = if node.is_multiple_of(2) { '+' } else { '-' };
        format!("{}{sign}", self.segments[node / 2].name)
    }

    fn node_gaf_step(&self, node: usize) -> String {
        let dir = if node.is_multiple_of(2) { '>' } else { '<' };
        format!("{dir}{}", self.segments[node / 2].name)
    }
}

fn parse_cigar_overlap(cigar: &str) -> usize {
    let trimmed = cigar.trim();
    if trimmed.is_empty() || trimmed == "*" {
        return 0;
    }
    let mut num = 0usize;
    let mut total_ov = 0usize;
    for b in trimmed.bytes() {
        if b.is_ascii_digit() {
            num = num.saturating_mul(10).saturating_add((b - b'0') as usize);
        } else {
            if matches!(b, b'M' | b'=' | b'X' | b'D') {
                total_ov = total_ov.saturating_add(num);
            }
            num = 0;
        }
    }
    total_ov
}

fn parse_segment_len_tag(tags: &[&str]) -> Option<usize> {
    tags.iter()
        .find_map(|t| t.strip_prefix("LN:i:")?.parse::<usize>().ok())
}

fn parse_bidirected_gfa(gfa_path: &Path, k_override: Option<usize>) -> Result<BidirectedGfa> {
    let mut reader = open_text_reader(gfa_path)?;
    let mut segments = Vec::new();
    let mut name_to_idx: HashMap<String, usize> = HashMap::new();
    let mut raw_links: Vec<(String, bool, String, bool, usize)> = Vec::new();
    let mut ov_counts: HashMap<usize, usize> = HashMap::new();
    let mut line = String::new();

    while reader.read_line(&mut line)? > 0 {
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() {
            line.clear();
            continue;
        }
        let fields: Vec<&str> = trimmed.split('\t').collect();
        match fields.first().copied() {
            Some("S") if fields.len() >= 3 => {
                let name = fields[1].to_string();
                let seq_field = fields[2];
                let (fwd, rev, len) = if seq_field == "*" {
                    let len = parse_segment_len_tag(&fields[3..]).unwrap_or(0);
                    (Vec::new(), Vec::new(), len)
                } else {
                    let fwd: Vec<u8> = seq_field
                        .as_bytes()
                        .iter()
                        .map(|b| b.to_ascii_uppercase())
                        .collect();
                    let rev = revcomp_bytes(&fwd);
                    let len = fwd.len();
                    (fwd, rev, len)
                };
                let idx = segments.len();
                if name_to_idx.insert(name.clone(), idx).is_some() {
                    anyhow::bail!("Duplicate GFA segment ID: {name}");
                }
                segments.push(GfaSegmentData {
                    name,
                    fwd,
                    rev,
                    len,
                });
            }
            Some("L") if fields.len() >= 5 => {
                let u_rc = fields[2] == "-";
                let v_rc = fields[4] == "-";
                let ov = fields.get(5).map_or(0, |c| parse_cigar_overlap(c));
                if ov > 0 {
                    *ov_counts.entry(ov).or_insert(0) += 1;
                }
                raw_links.push((fields[1].to_string(), u_rc, fields[3].to_string(), v_rc, ov));
            }
            _ => {}
        }
        line.clear();
    }

    if segments.is_empty() {
        anyhow::bail!("GFA file {} contains no S segments", gfa_path.display());
    }
    if segments.iter().all(|s| s.fwd.is_empty()) {
        anyhow::bail!(
            "GFA file {} has no DNA sequences on S segments (all '*')",
            gfa_path.display()
        );
    }

    let mut adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); segments.len() * 2];
    let mut seen_edges: HashSet<(usize, usize)> = HashSet::new();
    let mut unique_links = 0usize;

    for (u_name, u_rc, v_name, v_rc, ov) in raw_links {
        let (Some(&u_idx), Some(&v_idx)) = (name_to_idx.get(&u_name), name_to_idx.get(&v_name))
        else {
            continue;
        };
        let u = u_idx * 2 + usize::from(u_rc);
        let v = v_idx * 2 + usize::from(v_rc);
        if seen_edges.insert((u, v)) {
            adj[u].push((v, ov));
            unique_links += 1;
        }
        let rv = v ^ 1;
        let ru = u ^ 1;
        if seen_edges.insert((rv, ru)) {
            adj[rv].push((ru, ov));
        }
    }

    for list in &mut adj {
        list.sort_unstable_by_key(|&(to, _)| to);
    }

    let dominant_ov = ov_counts
        .into_iter()
        .max_by_key(|&(ov, cnt)| (cnt, ov))
        .map(|(ov, _)| ov);
    let inferred_k = k_override.unwrap_or_else(|| dominant_ov.map_or(55, |ov| ov + 1));

    Ok(BidirectedGfa {
        segments,
        adj,
        inferred_k,
        total_links: unique_links,
    })
}

const SPALIGN_SHARDS: usize = 64;

#[derive(Clone, Copy)]
struct RawSeedHit {
    seg: u32,
    pos: u32,
    is_rc: bool,
}

struct SeedIndex {
    k: usize,
    shards: Vec<HashMap<u64, Vec<RawSeedHit>>>,
}

#[inline(always)]
fn spalign_shard(kmer: u64) -> usize {
    ((kmer ^ (kmer >> 32) ^ (kmer >> 17)) as usize) & (SPALIGN_SHARDS - 1)
}

fn build_seed_index(gfa: &BidirectedGfa, seed_k: usize, max_occ: usize) -> Option<SeedIndex> {
    let mask = if seed_k == 32 {
        u64::MAX
    } else {
        (1u64 << (2 * seed_k)) - 1
    };
    let rc_shift = 2 * (seed_k - 1);
    let shards: Vec<Mutex<HashMap<u64, Option<Vec<RawSeedHit>>>>> = (0..SPALIGN_SHARDS)
        .map(|_| Mutex::new(HashMap::new()))
        .collect();

    gfa.segments
        .par_chunks(64)
        .enumerate()
        .for_each(|(c_idx, chunk)| {
            let base = c_idx * 64;
            let mut local_bufs: [Vec<(u64, RawSeedHit)>; SPALIGN_SHARDS] =
                std::array::from_fn(|_| Vec::new());

            for (off, seg) in chunk.iter().enumerate() {
                if seg.fwd.len() < seed_k {
                    continue;
                }
                let seg_id = (base + off) as u32;
                let mut fwd = 0u64;
                let mut rc = 0u64;
                let mut valid = 0usize;
                for (i, &b) in seg.fwd.iter().enumerate() {
                    if let Some(code) = base_to_2bit(b) {
                        let c = u64::from(code);
                        fwd = ((fwd << 2) | c) & mask;
                        rc = (rc >> 2) | ((3 - c) << rc_shift);
                        valid += 1;
                        if valid >= seed_k {
                            let is_rc = rc < fwd;
                            let can = if is_rc { rc } else { fwd };
                            let start_pos = (i + 1 - seed_k) as u32;
                            local_bufs[spalign_shard(can)].push((
                                can,
                                RawSeedHit {
                                    seg: seg_id,
                                    pos: start_pos,
                                    is_rc,
                                },
                            ));
                        }
                    } else {
                        fwd = 0;
                        rc = 0;
                        valid = 0;
                    }
                }
            }

            for (s_idx, buf) in local_bufs.into_iter().enumerate() {
                if buf.is_empty() {
                    continue;
                }
                let mut guard = shards[s_idx].lock().expect("seed shard mutex poisoned");
                for (can, hit) in buf {
                    guard
                        .entry(can)
                        .and_modify(|slot| {
                            if let Some(vec) = slot {
                                if vec.len() >= max_occ {
                                    *slot = None;
                                } else {
                                    vec.push(hit);
                                }
                            }
                        })
                        .or_insert_with(|| Some(vec![hit]));
                }
            }
        });

    let finalized: Vec<HashMap<u64, Vec<RawSeedHit>>> = shards
        .into_iter()
        .map(|m| {
            m.into_inner()
                .expect("seed shard mutex poisoned")
                .into_iter()
                .filter_map(|(k, opt)| opt.map(|v| (k, v)))
                .collect()
        })
        .collect();

    if finalized.iter().all(HashMap::is_empty) {
        None
    } else {
        Some(SeedIndex {
            k: seed_k,
            shards: finalized,
        })
    }
}

#[derive(Clone, Copy)]
struct LocalAnchor {
    node: usize,
    r_start: usize,
    r_end: usize,
    e_start: usize,
    e_end: usize,
    hits: usize,
}

#[allow(clippy::too_many_arguments)]
fn build_local_anchors(
    seq: &[u8],
    gfa: &BidirectedGfa,
    idx: &SeedIndex,
    step: usize,
    press: f64,
    stretch: f64,
) -> Vec<LocalAnchor> {
    let sk = idx.k;
    if seq.len() < sk {
        return Vec::new();
    }
    let last = seq.len() - sk;
    let query_step = if seq.len() < 400 { 1 } else { step };
    let mut hits: Vec<(usize, usize, usize)> = Vec::new();

    let mut probe = |pos: usize| {
        if let Some(km) = string_to_kmer(&seq[pos..pos + sk], sk) {
            let (can, r_is_rc) = canonical_kmer_u64(km, sk);
            if let Some(matches) = idx.shards[spalign_shard(can)].get(&can) {
                for &m in matches {
                    let seg_idx = m.seg as usize;
                    let seg_len = gfa.segments[seg_idx].len;
                    let node_rc = r_is_rc != m.is_rc;
                    let node = seg_idx * 2 + usize::from(node_rc);
                    let e_pos = if node_rc {
                        seg_len - m.pos as usize - sk
                    } else {
                        m.pos as usize
                    };
                    hits.push((node, pos, e_pos));
                }
            }
        }
    };

    for i in (0..=last).step_by(query_step) {
        probe(i);
    }
    if !last.is_multiple_of(query_step) {
        probe(last);
    }

    if hits.is_empty() {
        return Vec::new();
    }

    hits.sort_unstable();
    hits.dedup();

    let min_hits = if seq.len() >= sk * 2 && gfa.segments.len() > 2 {
        2
    } else {
        1
    };

    let mut anchors = Vec::new();
    let mut start_idx = 0usize;
    while start_idx < hits.len() {
        let node = hits[start_idx].0;
        let mut end_idx = start_idx + 1;
        while end_idx < hits.len() && hits[end_idx].0 == node {
            end_idx += 1;
        }
        let node_len = gfa.node_len(node);
        let mut chains: Vec<LocalAnchor> = Vec::new();
        for &(_, r_pos, e_pos) in &hits[start_idx..end_idx] {
            let mut best_chain: Option<usize> = None;
            let mut best_diag_err = isize::MAX;
            for (c_i, ch) in chains.iter().enumerate() {
                let prev_r = ch.r_end - sk;
                let prev_e = ch.e_end.saturating_sub(sk);
                if r_pos <= prev_r || e_pos < prev_e {
                    continue;
                }
                let dr = r_pos - prev_r;
                if dr > 1500 {
                    continue;
                }
                let de = e_pos - prev_e;
                let lo = ((dr as f64) * press - 35.0).max(0.0);
                let hi = (dr as f64) * stretch + 35.0;
                if (de as f64) >= lo && (de as f64) <= hi {
                    let err = (dr as isize - de as isize).abs();
                    if err < best_diag_err {
                        best_diag_err = err;
                        best_chain = Some(c_i);
                    }
                }
            }
            if let Some(c_i) = best_chain {
                let ch = &mut chains[c_i];
                ch.r_end = r_pos + sk;
                ch.e_end = (e_pos + sk).min(node_len);
                ch.hits += 1;
            } else {
                chains.push(LocalAnchor {
                    node,
                    r_start: r_pos,
                    r_end: r_pos + sk,
                    e_start: e_pos,
                    e_end: (e_pos + sk).min(node_len),
                    hits: 1,
                });
            }
        }
        for ch in chains {
            if ch.hits >= min_hits && (ch.r_end - ch.r_start) >= sk {
                anchors.push(ch);
            }
        }
        start_idx = end_idx;
    }
    anchors
}

fn chain_top_anchors(mut anchors: Vec<LocalAnchor>, max_ov: usize) -> Vec<Vec<LocalAnchor>> {
    if anchors.is_empty() {
        return Vec::new();
    }
    anchors.sort_unstable_by(|a, b| {
        a.r_start
            .cmp(&b.r_start)
            .then_with(|| b.r_end.cmp(&a.r_end))
    });
    if anchors.len() > 256 {
        anchors.sort_unstable_by_key(|a| std::cmp::Reverse(a.r_end - a.r_start));
        anchors.truncate(256);
        anchors.sort_unstable_by_key(|a| a.r_start);
    }

    let n = anchors.len();
    let mut used = vec![false; n];
    let mut chains = Vec::new();
    let ov_tol = max_ov + 200;

    loop {
        let active: Vec<usize> = (0..n).filter(|&i| !used[i]).collect();
        if active.is_empty() {
            break;
        }
        let m = active.len();
        let mut dp = vec![0_i64; m];
        let mut prev = vec![None::<usize>; m];
        for (ii, &gi) in active.iter().enumerate() {
            let ai = &anchors[gi];
            let base = (ai.r_end - ai.r_start) as i64;
            dp[ii] = base;
            for (jj, &gj) in active[..ii].iter().enumerate() {
                let aj = &anchors[gj];
                if aj.r_start >= ai.r_start || ai.r_start + ov_tol < aj.r_end {
                    continue;
                }
                if aj.node == ai.node && ai.e_start + 150 < aj.e_end {
                    continue;
                }
                let overlap = aj.r_end.saturating_sub(ai.r_start) as i64;
                let switch_pen = if aj.node == ai.node { 0 } else { 15 };
                let cand = dp[jj] + base - overlap - switch_pen;
                if cand > dp[ii] {
                    dp[ii] = cand;
                    prev[ii] = Some(jj);
                }
            }
        }

        let Some((mut cur, _)) = dp.iter().enumerate().max_by_key(|&(_, s)| s) else {
            break;
        };
        let mut indices = Vec::new();
        while let Some(c) = Some(cur) {
            indices.push(active[c]);
            match prev[c] {
                Some(p) => cur = p,
                None => break,
            }
        }
        indices.reverse();
        let chain_start = anchors[indices[0]].r_start;
        let chain_end = anchors[*indices.last().expect("nonempty chain")].r_end;
        for (i, a) in anchors.iter().enumerate() {
            let mid = (a.r_start + a.r_end) / 2;
            if mid >= chain_start && mid <= chain_end {
                used[i] = true;
            }
        }
        chains.push(indices.into_iter().map(|i| anchors[i]).collect());
    }
    chains
}

enum GapConnection {
    SameSegment,
    Path {
        mids: Vec<(usize, usize)>,
        last_ov: usize,
    },
}

fn connect_anchor_pair(
    gfa: &BidirectedGfa,
    a: &LocalAnchor,
    b: &LocalAnchor,
    press: f64,
    stretch: f64,
    max_vertices: usize,
) -> Option<GapConnection> {
    let r_gap = b.r_start.saturating_sub(a.r_end);
    let min_gap = ((r_gap as f64) * press - (gfa.inferred_k as f64) - 50.0).max(0.0) as usize;
    let max_gap = ((r_gap as f64) * stretch + (gfa.inferred_k as f64) * 2.0 + 150.0) as usize;

    if a.node == b.node {
        if b.e_start + 150 < a.e_end {
            return None;
        }
        let g_gap = b.e_start.saturating_sub(a.e_end);
        return (g_gap >= min_gap && g_gap <= max_gap).then_some(GapConnection::SameSegment);
    }

    let u_len = gfa.node_len(a.node) as isize;
    for &(nbr, ov) in &gfa.adj[a.node] {
        if nbr == b.node {
            let gap_est =
                (u_len - ov as isize - a.e_end as isize + b.e_start as isize).max(0) as usize;
            if gap_est >= min_gap && gap_est <= max_gap {
                return Some(GapConnection::Path {
                    mids: Vec::new(),
                    last_ov: ov,
                });
            }
        }
    }

    let mut dist: HashMap<usize, isize> = HashMap::new();
    let mut parent: HashMap<usize, (usize, usize)> = HashMap::new();
    let mut heap: BinaryHeap<Reverse<(isize, usize)>> = BinaryHeap::new();

    for &(nbr, ov) in &gfa.adj[a.node] {
        let d0 = u_len - ov as isize - a.e_end as isize;
        if d0 > max_gap as isize {
            continue;
        }
        if dist.get(&nbr).is_none_or(|&prev| d0 < prev) {
            dist.insert(nbr, d0);
            parent.insert(nbr, (a.node, ov));
            heap.push(Reverse((d0, nbr)));
        }
    }

    let mut visited = 0usize;
    while let Some(Reverse((d, u))) = heap.pop() {
        if dist.get(&u).is_some_and(|&best| d > best) {
            continue;
        }
        if u == b.node {
            let total_gap = (d + b.e_start as isize).max(0) as usize;
            if total_gap >= min_gap && total_gap <= max_gap {
                let mut rev_steps = Vec::new();
                let mut cur = b.node;
                while cur != a.node {
                    let &(p, ov) = parent.get(&cur)?;
                    rev_steps.push((cur, ov));
                    cur = p;
                }
                rev_steps.reverse();
                let last_ov = rev_steps.last()?.1;
                let mids = rev_steps[..rev_steps.len() - 1].to_vec();
                return Some(GapConnection::Path { mids, last_ov });
            }
            continue;
        }
        visited += 1;
        if visited >= max_vertices {
            break;
        }
        let cur_len = gfa.node_len(u) as isize;
        for &(v, ov) in &gfa.adj[u] {
            let nd = d + cur_len - ov as isize;
            if nd <= max_gap as isize && dist.get(&v).is_none_or(|&best| nd < best) {
                dist.insert(v, nd);
                parent.insert(v, (u, ov));
                heap.push(Reverse((nd, v)));
            }
        }
    }
    None
}

struct SubPathMapping {
    nodes: Vec<usize>,
    overlaps: Vec<usize>,
    r_start: usize,
    r_end: usize,
    e_start: usize,
    e_end: usize,
}

fn split_chains_to_subpaths(
    gfa: &BidirectedGfa,
    chains: Vec<Vec<LocalAnchor>>,
    press: f64,
    stretch: f64,
    max_gap_vertices: usize,
    min_chain_len: usize,
) -> Vec<SubPathMapping> {
    let mut subpaths = Vec::new();

    for chain in chains {
        let mut cur_nodes = vec![chain[0].node];
        let mut cur_ovs: Vec<usize> = Vec::new();
        let mut r_start = chain[0].r_start;
        let mut r_end = chain[0].r_end;
        let mut e_start = chain[0].e_start;
        let mut e_end = chain[0].e_end;
        let mut prev_anchor = chain[0];

        for anchor in chain.into_iter().skip(1) {
            if let Some(conn) =
                connect_anchor_pair(gfa, &prev_anchor, &anchor, press, stretch, max_gap_vertices)
            {
                match conn {
                    GapConnection::SameSegment => {}
                    GapConnection::Path { mids, last_ov } => {
                        for (mid_node, ov) in mids {
                            cur_ovs.push(ov);
                            cur_nodes.push(mid_node);
                        }
                        cur_ovs.push(last_ov);
                        cur_nodes.push(anchor.node);
                    }
                }
                r_end = anchor.r_end.max(r_end);
                e_end = anchor.e_end;
                prev_anchor = anchor;
            } else {
                if r_end.saturating_sub(r_start) >= min_chain_len {
                    subpaths.push(SubPathMapping {
                        nodes: std::mem::take(&mut cur_nodes),
                        overlaps: std::mem::take(&mut cur_ovs),
                        r_start,
                        r_end,
                        e_start,
                        e_end,
                    });
                }
                cur_nodes = vec![anchor.node];
                cur_ovs = Vec::new();
                r_start = anchor.r_start;
                r_end = anchor.r_end;
                e_start = anchor.e_start;
                e_end = anchor.e_end;
                prev_anchor = anchor;
            }
        }
        if r_end.saturating_sub(r_start) >= min_chain_len {
            subpaths.push(SubPathMapping {
                nodes: cur_nodes,
                overlaps: cur_ovs,
                r_start,
                r_end,
                e_start,
                e_end,
            });
        }
    }

    subpaths.sort_unstable_by_key(|p| p.r_start);
    subpaths
}

struct RealizedPath {
    nodes: Vec<usize>,
    edge_ranges: Vec<(usize, usize)>,
    edge_blocks: Vec<usize>,
    path_seq: Vec<u8>,
    path_total_len: usize,
    r_start: usize,
    r_end: usize,
    e_start: usize,
    e_end: usize,
}

fn realize_subpath(gfa: &BidirectedGfa, sp: SubPathMapping) -> Option<RealizedPath> {
    if sp.nodes.is_empty() {
        return None;
    }
    let m = sp.nodes.len();
    let mut nodes = Vec::with_capacity(m);
    let mut edge_ranges = Vec::with_capacity(m);
    let mut edge_blocks = Vec::with_capacity(m);
    let mut path_seq = Vec::new();
    let mut eff_e_start = sp.e_start;

    if m == 1 {
        let len = gfa.node_len(sp.nodes[0]);
        let start = sp.e_start.min(len);
        let end = sp.e_end.clamp(start, len);
        if end == start {
            return None;
        }
        nodes.push(sp.nodes[0]);
        edge_ranges.push((start, end));
        path_seq.extend_from_slice(&gfa.node_seq(sp.nodes[0])[start..end]);
        edge_blocks.push(path_seq.len());
        return Some(RealizedPath {
            nodes,
            edge_ranges,
            edge_blocks,
            path_seq,
            path_total_len: len,
            r_start: sp.r_start,
            r_end: sp.r_end,
            e_start: start,
            e_end: end,
        });
    }

    let mut path_total_len = 0usize;
    let mut cur_start_offset = sp.e_start;
    for i in 0..m {
        let node = sp.nodes[i];
        let full_len = gfa.node_len(node);
        let ov = if i + 1 < m { sp.overlaps[i] } else { 0 };
        let non_ov_len = full_len.saturating_sub(ov);
        let slice_end = if i + 1 < m {
            non_ov_len
        } else {
            sp.e_end.min(full_len)
        };
        if i + 1 < m && cur_start_offset >= slice_end {
            cur_start_offset -= slice_end;
            continue;
        }
        let s = if nodes.is_empty() {
            eff_e_start = cur_start_offset.min(slice_end);
            eff_e_start
        } else {
            0
        };
        let e = slice_end.max(s);
        if e > s {
            path_total_len += if i + 1 < m { non_ov_len } else { full_len };
            nodes.push(node);
            edge_ranges.push((s, e));
            path_seq.extend_from_slice(&gfa.node_seq(node)[s..e]);
            edge_blocks.push(path_seq.len());
        }
    }

    let last_end = edge_ranges.last()?.1;
    Some(RealizedPath {
        nodes,
        edge_ranges,
        edge_blocks,
        path_seq,
        path_total_len,
        r_start: sp.r_start,
        r_end: sp.r_end,
        e_start: eff_e_start,
        e_end: last_end,
    })
}

fn push_cigar_op(ops: &mut Vec<(u8, usize)>, op: u8) {
    if let Some(last) = ops.last_mut() {
        if last.0 == op {
            last.1 += 1;
            return;
        }
    }
    ops.push((op, 1));
}

fn compute_banded_cigar(query: &[u8], reference: &[u8]) -> (Vec<(u8, usize)>, usize, usize) {
    let n = query.len();
    let m = reference.len();
    if n == 0 || m == 0 {
        return (Vec::new(), 0, n.max(m));
    }
    if n.max(m) > 16_000 {
        let mut eq = 0usize;
        let common = n.min(m);
        for i in 0..common {
            if query[i].eq_ignore_ascii_case(&reference[i]) {
                eq += 1;
            }
        }
        let mut ops = vec![(b'M', common)];
        if n > common {
            ops.push((b'I', n - common));
        } else if m > common {
            ops.push((b'D', m - common));
        }
        return (ops, eq, n.max(m));
    }

    let diff = n.abs_diff(m);
    let band = (diff + (n.max(m) / 5).max(32)).min(512);
    let width = 2 * band + 1;
    let inf = u32::MAX / 4;
    let mut prev = vec![inf; width];
    let mut curr = vec![inf; width];
    let mut trace = vec![0u8; (n + 1) * width];

    let center_j = |i: usize| -> isize { ((i as f64) * (m as f64) / (n as f64)).round() as isize };

    let c0 = center_j(0);
    for (k, cell) in prev.iter_mut().enumerate() {
        let j = c0 + k as isize - band as isize;
        if j >= 0 && j as usize <= m {
            *cell = j as u32;
            trace[k] = 2; // D along row 0
        }
    }

    for i in 1..=n {
        curr.fill(inf);
        let ci = center_j(i);
        let ci_prev = center_j(i - 1);
        let qb = query[i - 1].to_ascii_uppercase();
        let row_off = i * width;

        for k in 0..width {
            let j_signed = ci + k as isize - band as isize;
            if j_signed < 0 || j_signed as usize > m {
                continue;
            }
            let j = j_signed as usize;
            let mut best = inf;
            let mut op = 0u8;

            if j > 0 {
                let diag_k = (j as isize - 1) - ci_prev + band as isize;
                if diag_k >= 0 && (diag_k as usize) < width {
                    let sub_cost = u32::from(qb != reference[j - 1].to_ascii_uppercase());
                    let c = prev[diag_k as usize] + sub_cost;
                    if c < best {
                        best = c;
                        op = if sub_cost == 0 { 0 } else { 1 };
                    }
                }
            }

            let ins_k = j as isize - ci_prev + band as isize;
            if ins_k >= 0 && (ins_k as usize) < width {
                let c = prev[ins_k as usize] + 1;
                if c < best {
                    best = c;
                    op = 3; // I (advance query)
                }
            }

            if k > 0 && j > 0 {
                let c = curr[k - 1] + 1;
                if c < best {
                    best = c;
                    op = 2; // D (advance ref)
                }
            }

            curr[k] = best;
            trace[row_off + k] = op;
        }
        std::mem::swap(&mut prev, &mut curr);
    }

    let mut ops_rev: Vec<(u8, usize)> = Vec::new();
    let mut i = n;
    let mut j = m;
    let mut eq_matches = 0usize;
    let mut aln_len = 0usize;

    while i > 0 || j > 0 {
        let ci = center_j(i);
        let k_isize = j as isize - ci + band as isize;
        let code = if k_isize >= 0 && (k_isize as usize) < width {
            trace[i * width + k_isize as usize]
        } else if j > i {
            2
        } else {
            3
        };

        if i > 0 && j > 0 && (code == 0 || code == 1) {
            let sym = if query[i - 1].eq_ignore_ascii_case(&reference[j - 1]) {
                eq_matches += 1;
                b'='
            } else {
                b'X'
            };
            push_cigar_op(&mut ops_rev, sym);
            aln_len += 1;
            i -= 1;
            j -= 1;
        } else if j > 0 && (i == 0 || code == 2) {
            push_cigar_op(&mut ops_rev, b'D');
            aln_len += 1;
            j -= 1;
        } else if i > 0 {
            push_cigar_op(&mut ops_rev, b'I');
            aln_len += 1;
            i -= 1;
        } else {
            break;
        }
    }

    ops_rev.reverse();
    (ops_rev, eq_matches, aln_len)
}

fn format_cigar_ops(ops: &[(u8, usize)]) -> String {
    use std::fmt::Write as _;
    let mut s = String::new();
    for &(op, cnt) in ops {
        let _ = write!(s, "{cnt}{}", op as char);
    }
    s
}

fn split_cigar_by_blocks(
    ops: &[(u8, usize)],
    edge_blocks: &[usize],
) -> Vec<(String, (usize, usize))> {
    use std::fmt::Write as _;
    let num_blocks = edge_blocks.len();
    let mut edge_cigars = vec![String::new(); num_blocks];
    let mut edge_read_ranges = vec![(0usize, 0usize); num_blocks];
    if num_blocks == 0 {
        return Vec::new();
    }

    let mut block_idx = 0usize;
    let mut ref_pos = 0usize;
    let mut read_pos = 0usize;
    let mut block_read_start = 0usize;

    for &(op, mut cnt) in ops {
        let consumes_ref = matches!(op, b'=' | b'X' | b'D' | b'M');
        let consumes_read = matches!(op, b'=' | b'X' | b'I' | b'M');

        if !consumes_ref {
            while block_idx + 1 < num_blocks && ref_pos >= edge_blocks[block_idx] {
                edge_read_ranges[block_idx] = (block_read_start, read_pos);
                block_idx += 1;
                block_read_start = read_pos;
            }
            let _ = write!(edge_cigars[block_idx], "{cnt}{}", op as char);
            if consumes_read {
                read_pos += cnt;
            }
            continue;
        }

        while cnt > 0 && block_idx < num_blocks {
            let block_end = edge_blocks[block_idx];
            let rem_block = block_end.saturating_sub(ref_pos);
            if rem_block == 0 {
                if block_idx + 1 < num_blocks {
                    edge_read_ranges[block_idx] = (block_read_start, read_pos);
                    block_idx += 1;
                    block_read_start = read_pos;
                    continue;
                }
                break;
            }
            let take = cnt.min(rem_block);
            let _ = write!(edge_cigars[block_idx], "{take}{}", op as char);
            ref_pos += take;
            if consumes_read {
                read_pos += take;
            }
            cnt -= take;
            if ref_pos == block_end && block_idx + 1 < num_blocks {
                edge_read_ranges[block_idx] = (block_read_start, read_pos);
                block_idx += 1;
                block_read_start = read_pos;
            }
        }
    }
    edge_read_ranges[block_idx] = (block_read_start, read_pos);

    edge_cigars.into_iter().zip(edge_read_ranges).collect()
}

pub fn align_long_reads_to_gfa(
    gfa_path: &Path,
    reads_path: &Path,
    out_dir: &Path,
    cfg: &SpalignConfig,
) -> Result<SpalignSummary> {
    cfg.validate()?;
    std::fs::create_dir_all(out_dir)
        .with_context(|| format!("Failed to create output dir {}", out_dir.display()))?;

    let gfa = parse_bidirected_gfa(gfa_path, cfg.kmer_size)?;
    let (cfg_seed_k, step, stretch, press) = cfg.preset_params();
    let max_seg_len = gfa.segments.iter().map(|s| s.len).max().unwrap_or(0);
    let seed_k = if cfg.seed_k.is_some() {
        cfg_seed_k
    } else {
        cfg_seed_k.min(max_seg_len).clamp(4, 31)
    };
    let seed_idx = build_seed_index(&gfa, seed_k, cfg.max_seed_occ);
    let max_ov = gfa
        .adj
        .iter()
        .flat_map(|v| v.iter().map(|&(_, ov)| ov))
        .max()
        .unwrap_or(0);

    let need_tsv = cfg.formats.contains(&SpalignFormat::Tsv);
    let need_fasta = cfg.formats.contains(&SpalignFormat::Fasta);
    let need_gpa = cfg.formats.contains(&SpalignFormat::Gpa);
    let need_gaf = cfg.formats.contains(&SpalignFormat::Gaf);
    let need_cigar = need_gpa || need_gaf;

    let mut out_tsv = need_tsv
        .then(|| File::create(out_dir.join("alignment.tsv")).map(BufWriter::new))
        .transpose()?;
    let mut out_fasta = need_fasta
        .then(|| File::create(out_dir.join("alignment.fasta")).map(BufWriter::new))
        .transpose()?;
    let mut out_gpa = if need_gpa {
        let mut w = BufWriter::new(File::create(out_dir.join("alignment.gpa"))?);
        writeln!(w, "H")?;
        Some(w)
    } else {
        None
    };
    let mut out_gaf = need_gaf
        .then(|| File::create(out_dir.join("alignment.gaf")).map(BufWriter::new))
        .transpose()?;

    let mut stream = SeqStream::open(reads_path)?;
    let mut total_reads = 0usize;
    let mut aligned_reads = 0usize;
    let mut aligned_paths = 0usize;
    let mut total_aligned_bases = 0usize;
    const BATCH: usize = 512;

    loop {
        let mut batch = Vec::with_capacity(BATCH);
        for _ in 0..BATCH {
            match stream.next_record()? {
                Some(rec) => batch.push(rec),
                None => break,
            }
        }
        if batch.is_empty() {
            break;
        }
        total_reads += batch.len();

        #[allow(clippy::type_complexity)]
        let mapped: Vec<(
            String,
            usize,
            Vec<(RealizedPath, Vec<(u8, usize)>, usize, usize)>,
        )> = batch
            .par_iter()
            .map(|rec| {
                let rname = clean_read_name(&rec.id);
                let rlen = rec.seq.len();
                let Some(ref idx) = seed_idx else {
                    return (rname, rlen, Vec::new());
                };
                let anchors = build_local_anchors(&rec.seq, &gfa, idx, step, press, stretch);
                let chains = chain_top_anchors(anchors, max_ov);
                let subpaths = split_chains_to_subpaths(
                    &gfa,
                    chains,
                    press,
                    stretch,
                    cfg.max_gap_vertices,
                    cfg.min_chain_len,
                );
                let mut realized = Vec::with_capacity(subpaths.len());
                for sp in subpaths {
                    if let Some(rp) = realize_subpath(&gfa, sp) {
                        let (ops, eq_m, aln_l) = if need_cigar {
                            compute_banded_cigar(&rec.seq[rp.r_start..rp.r_end], &rp.path_seq)
                        } else {
                            (Vec::new(), 0, 0)
                        };
                        realized.push((rp, ops, eq_m, aln_l));
                    }
                }
                (rname, rlen, realized)
            })
            .collect();

        for (rname, rlen, paths) in mapped {
            if paths.is_empty() {
                continue;
            }
            aligned_reads += 1;
            aligned_paths += paths.len();
            for (rp, _, _, _) in &paths {
                total_aligned_bases += rp.r_end - rp.r_start;
            }

            if let Some(ref mut w) = out_tsv {
                let r_starts: Vec<String> =
                    paths.iter().map(|(p, ..)| p.r_start.to_string()).collect();
                let r_ends: Vec<String> = paths.iter().map(|(p, ..)| p.r_end.to_string()).collect();
                let e_starts: Vec<String> =
                    paths.iter().map(|(p, ..)| p.e_start.to_string()).collect();
                let e_ends: Vec<String> = paths.iter().map(|(p, ..)| p.e_end.to_string()).collect();
                let p_ids: Vec<String> = paths
                    .iter()
                    .map(|(p, ..)| {
                        p.nodes
                            .iter()
                            .map(|&n| gfa.node_id_str(n))
                            .collect::<Vec<_>>()
                            .join(",")
                    })
                    .collect();
                let p_lens: Vec<String> = paths
                    .iter()
                    .map(|(p, ..)| {
                        p.edge_ranges
                            .iter()
                            .map(|&(s, e)| (e - s).to_string())
                            .collect::<Vec<_>>()
                            .join(",")
                    })
                    .collect();
                let p_seqs: Vec<String> = paths
                    .iter()
                    .map(|(p, ..)| String::from_utf8_lossy(&p.path_seq).into_owned())
                    .collect();
                writeln!(
                    w,
                    "{rname}\t{}\t{}\t{}\t{}\t{rlen}\t{}\t{}\t{}",
                    r_starts.join(","),
                    r_ends.join(","),
                    e_starts.join(","),
                    e_ends.join(","),
                    p_ids.join(";"),
                    p_lens.join(";"),
                    p_seqs.join(";")
                )?;
            }

            if let Some(ref mut w) = out_fasta {
                for (rp, ..) in &paths {
                    let edge_str: String = rp
                        .nodes
                        .iter()
                        .map(|&n| gfa.node_id_str(n))
                        .collect::<Vec<_>>()
                        .join("_");
                    writeln!(
                        w,
                        ">{rname}|Edges={edge_str}|start_g={}|end_g={}|start_s={}|end_s={}",
                        rp.e_start, rp.e_end, rp.r_start, rp.r_end
                    )?;
                    w.write_all(&rp.path_seq)?;
                    writeln!(w)?;
                }
            }

            if let Some(ref mut w) = out_gpa {
                let mut name_idx = 0usize;
                for (rp, ops, ..) in &paths {
                    let sliced = split_cigar_by_blocks(ops, &rp.edge_blocks);
                    let m = rp.nodes.len();
                    for (i, ((&node, &(es, ee)), (cig, (rs_rel, re_rel)))) in rp
                        .nodes
                        .iter()
                        .zip(&rp.edge_ranges)
                        .zip(&sliced)
                        .enumerate()
                    {
                        let seg_id = gfa.node_id_str(node);
                        let prev_name = if i == 0 {
                            "-".to_string()
                        } else {
                            format!("{rname}_{}", name_idx - 1)
                        };
                        let next_name = if i + 1 == m {
                            "-".to_string()
                        } else {
                            format!("{rname}_{}", name_idx + 1)
                        };
                        let cig_out = if cig.is_empty() {
                            format!("{}M", ee - es)
                        } else {
                            cig.clone()
                        };
                        writeln!(
                            w,
                            "A\t{rname}_{name_idx}\t{rname}\t{}\t{}\t+\t{seg_id}\t{es}\t{}\t+\t{cig_out}\t{prev_name}\t{next_name}",
                            rp.r_start + rs_rel,
                            re_rel - rs_rel,
                            ee - es
                        )?;
                        name_idx += 1;
                    }
                }
            }

            if let Some(ref mut w) = out_gaf {
                for (rp, ops, eq_m, aln_l) in &paths {
                    let plen = rp.path_total_len;
                    let p_str: String = rp.nodes.iter().map(|&n| gfa.node_gaf_step(n)).collect();
                    let pend = rp.e_start + rp.path_seq.len();
                    let cg = format_cigar_ops(ops);
                    writeln!(
                        w,
                        "{rname}\t{rlen}\t{}\t{}\t+\t{p_str}\t{plen}\t{}\t{pend}\t{eq_m}\t{}\t60\tcg:Z:{cg}",
                        rp.r_start,
                        rp.r_end,
                        rp.e_start,
                        (*aln_l).max(1)
                    )?;
                }
            }
        }
    }

    if let Some(mut w) = out_tsv {
        w.flush()?;
    }
    if let Some(mut w) = out_fasta {
        w.flush()?;
    }
    if let Some(mut w) = out_gpa {
        w.flush()?;
    }
    if let Some(mut w) = out_gaf {
        w.flush()?;
    }

    Ok(SpalignSummary {
        total_segments: gfa.segments.len(),
        total_links: gfa.total_links,
        inferred_k: gfa.inferred_k,
        total_reads,
        aligned_reads,
        aligned_paths,
        total_aligned_bases,
        output_dir: out_dir.to_path_buf(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn temp_dir(tag: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!("spades_spalign_{tag}_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        dir
    }

    #[test]
    fn test_spalign_config_validation_and_cigar_blocks() {
        assert!(SpalignConfig {
            kmer_size: Some(32),
            ..Default::default()
        }
        .validate()
        .is_err());

        assert!(SpalignConfig {
            max_seed_occ: 0,
            ..Default::default()
        }
        .validate()
        .is_err());

        assert!(SpalignConfig {
            formats: Vec::new(),
            ..Default::default()
        }
        .validate()
        .is_err());

        let (ops, eq_m, aln_l) = compute_banded_cigar(b"ACGTACGT", b"ACGAACGT");
        assert_eq!(eq_m, 7);
        assert_eq!(aln_l, 8);
        let sliced = split_cigar_by_blocks(&ops, &[4, 8]);
        assert_eq!(sliced[0].0, "3=1X");
        assert_eq!(sliced[1].0, "4=");

        let trailing = split_cigar_by_blocks(&[(b'=', 4), (b'I', 3)], &[4]);
        assert_eq!(trailing[0].0, "4=3I");
        assert_eq!(trailing[0].1, (0, 7));
    }

    #[test]
    fn test_spalign_bidirected_gfa_mirror_and_simple_alignment() {
        let dir = temp_dir("unit_gfa");
        let gfa = dir.join("graph.gfa");
        let reads = dir.join("reads.fa");
        let out = dir.join("out");

        let s1 = b"AACCGGTTAACCGGTTAACCGGTTAACCGGTTAACCGGTT".to_vec();
        let s2 = b"GGTTAACCTAGCATGCATGCATGCATGCATGCATGCATGC".to_vec();
        let ov = 8usize;
        let mut full_seq = s1[..s1.len() - ov].to_vec();
        full_seq.extend_from_slice(&s2);
        // Double check overlap bases match for a clean path test
        let s2_matched = [
            s1[s1.len() - ov..].to_vec(),
            b"AGCATGCATGCATGCATGCATGCAT".to_vec(),
        ]
        .concat();
        let mut expected = s1[..s1.len() - ov].to_vec();
        expected.extend_from_slice(&s2_matched);

        std::fs::write(
            &gfa,
            format!(
                "H\tVN:Z:1.1\n\
                 S\tu1\t{}\n\
                 S\tu2\t{}\n\
                 L\tu1\t+\tu2\t+\t{ov}M\n",
                String::from_utf8_lossy(&s1),
                String::from_utf8_lossy(&s2_matched),
            ),
        )
        .unwrap();
        let rc_expected = revcomp_bytes(&expected);
        std::fs::write(
            &reads,
            format!(
                ">r_fwd\n{}\n>r_rc\n{}\n",
                String::from_utf8_lossy(&expected),
                String::from_utf8_lossy(&rc_expected),
            ),
        )
        .unwrap();

        let cfg = SpalignConfig {
            preset: SpalignPreset::Nanopore,
            seed_k: Some(11),
            min_chain_len: 20,
            formats: vec![
                SpalignFormat::Tsv,
                SpalignFormat::Fasta,
                SpalignFormat::Gpa,
                SpalignFormat::Gaf,
            ],
            ..Default::default()
        };
        let summary = align_long_reads_to_gfa(&gfa, &reads, &out, &cfg).unwrap();
        assert_eq!(summary.inferred_k, ov + 1);
        assert_eq!(summary.aligned_reads, 2);

        let tsv = std::fs::read_to_string(out.join("alignment.tsv")).unwrap();
        assert!(tsv.contains("r_fwd\t"));
        assert!(tsv.contains("u1+,u2+"));
        assert!(tsv.contains("r_rc\t"));
        assert!(tsv.contains("u2-,u1-"));
        assert!(out.join("alignment.gaf").exists());
        assert!(out.join("alignment.gpa").exists());
        assert!(out.join("alignment.fasta").exists());

        let _ = std::fs::remove_dir_all(&dir);
    }
}
