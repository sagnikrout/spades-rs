use crate::graph::Unitig;

pub struct Simplifier {
    pub k: usize,

    pub min_coverage: f64,

    pub min_length: usize,

    pub is_rna: bool,

    pub preserve_low_abundance: bool,
}

impl Simplifier {
    pub fn new(k: usize, min_coverage: f64, min_length: usize) -> Self {
        Self {
            k,
            min_coverage,
            min_length,
            is_rna: false,
            preserve_low_abundance: false,
        }
    }

    fn weighted_median_coverage(&self, unitigs: &[Unitig]) -> f64 {
        let long_cutoff = (3 * self.k).max(self.min_length);
        let mut samples: Vec<(f64, usize)> = unitigs
            .iter()
            .filter(|u| u.sequence.len() >= long_cutoff)
            .map(|u| (u.mean_coverage, u.sequence.len()))
            .collect();

        if samples.is_empty() {
            samples = unitigs
                .iter()
                .filter(|u| u.sequence.len() >= self.k)
                .map(|u| (u.mean_coverage, u.sequence.len()))
                .collect();
        }
        if samples.is_empty() {
            return self.min_coverage;
        }

        samples.sort_by(|a, b| a.0.total_cmp(&b.0));
        let total_len: usize = samples.iter().map(|&(_, len)| len).sum();
        let half = total_len.div_ceil(2);
        let mut cum = 0usize;
        for (cov, len) in samples {
            cum += len;
            if cum >= half {
                return cov;
            }
        }
        self.min_coverage
    }

    pub fn simplify(&self, mut unitigs: Vec<Unitig>) -> Vec<Unitig> {
        if unitigs.is_empty() {
            return unitigs;
        }

        let median_cov = self.weighted_median_coverage(&unitigs);

        let dynamic_tip_threshold = if self.is_rna || self.preserve_low_abundance {
            self.min_coverage.min(2.0)
        } else {
            (median_cov * 0.15).max(self.min_coverage)
        };

        let mut iteration = 0;
        let max_iterations = 8;

        while iteration < max_iterations {
            iteration += 1;
            let count_before = unitigs.len();

            unitigs = self.clip_tips(unitigs, dynamic_tip_threshold);

            unitigs = self.pop_bubbles(unitigs);

            unitigs = self.stitch_unitigs(unitigs);

            if unitigs.len() == count_before {
                break;
            }
        }

        let mut final_contigs: Vec<Unitig> = unitigs
            .into_iter()
            .filter(|u| u.sequence.len() >= self.min_length)
            .collect();

        final_contigs.sort_by_key(|a| std::cmp::Reverse(a.sequence.len()));
        for (idx, u) in final_contigs.iter_mut().enumerate() {
            u.id = idx;
        }

        final_contigs
    }

    pub fn clip_tips(&self, unitigs: Vec<Unitig>, dynamic_tip_threshold: f64) -> Vec<Unitig> {
        let tip_max_len = 2 * self.k;
        unitigs
            .into_iter()
            .filter(|u| u.sequence.len() >= tip_max_len || u.mean_coverage >= dynamic_tip_threshold)
            .collect()
    }

    pub fn pop_bubbles(&self, unitigs: Vec<Unitig>) -> Vec<Unitig> {
        let k1 = self.k.saturating_sub(1);
        if k1 == 0 || unitigs.len() <= 1 {
            return unitigs;
        }

        let mut bubble_groups: hashbrown::HashMap<(Vec<u8>, Vec<u8>), Vec<usize>> =
            hashbrown::HashMap::new();

        for (idx, u) in unitigs.iter().enumerate() {
            if u.sequence.len() < k1 {
                continue;
            }
            let p = u.sequence[..k1].to_vec();
            let q = u.sequence[u.sequence.len() - k1..].to_vec();
            let rc_p = crate::dna::revcomp_bytes(&p);
            let rc_q = crate::dna::revcomp_bytes(&q);

            let key_fwd = (p, q);
            let key_rev = (rc_q, rc_p);

            let canonical_key = if key_fwd <= key_rev { key_fwd } else { key_rev };

            bubble_groups.entry(canonical_key).or_default().push(idx);
        }

        let mut to_remove = hashbrown::HashSet::new();

        for members in bubble_groups.into_values() {
            if members.len() <= 1 {
                continue;
            }

            let mut best_idx = members[0];
            let mut best_cov = unitigs[best_idx].mean_coverage;
            let mut best_len = unitigs[best_idx].sequence.len();

            for &idx in &members[1..] {
                let cov = unitigs[idx].mean_coverage;
                let len = unitigs[idx].sequence.len();
                if cov > best_cov || (cov == best_cov && len > best_len) {
                    best_idx = idx;
                    best_cov = cov;
                    best_len = len;
                }
            }

            for &idx in &members {
                if idx == best_idx {
                    continue;
                }
                let len = unitigs[idx].sequence.len();
                let len_diff = (len as isize - best_len as isize).unsigned_abs();

                if self.is_rna {
                    if unitigs[idx].mean_coverage < 1.5 && len_diff <= 1 {
                        to_remove.insert(idx);
                    }
                    continue;
                }

                if len_diff <= 2 * self.k || (best_cov / unitigs[idx].mean_coverage.max(0.1)) >= 2.0
                {
                    to_remove.insert(idx);
                }
            }
        }

        if to_remove.is_empty() {
            return unitigs;
        }

        unitigs
            .into_iter()
            .enumerate()
            .filter(|(idx, _)| !to_remove.contains(idx))
            .map(|(_, u)| u)
            .collect()
    }

    pub fn stitch_unitigs(&self, mut unitigs: Vec<Unitig>) -> Vec<Unitig> {
        let k1 = self.k.saturating_sub(1);
        if k1 == 0 || unitigs.len() <= 1 {
            return unitigs;
        }

        let mut changed = true;
        let max_rounds = 32;
        let mut round = 0;

        while changed && round < max_rounds {
            changed = false;
            round += 1;
            let n = unitigs.len();

            let mut prefix_map: hashbrown::HashMap<Vec<u8>, Vec<(usize, bool)>> =
                hashbrown::HashMap::with_capacity(n * 2);
            let mut suffix_map: hashbrown::HashMap<Vec<u8>, Vec<(usize, bool)>> =
                hashbrown::HashMap::with_capacity(n * 2);

            for (i, u_i) in unitigs.iter().enumerate().take(n) {
                if u_i.sequence.len() < k1 {
                    continue;
                }
                let seq = &u_i.sequence;
                let prefix = seq[..k1].to_vec();
                let suffix = seq[seq.len() - k1..].to_vec();
                let rc_prefix = crate::dna::revcomp_bytes(&prefix);
                let rc_suffix = crate::dna::revcomp_bytes(&suffix);

                prefix_map.entry(prefix).or_default().push((i, false));
                suffix_map.entry(suffix).or_default().push((i, false));

                prefix_map.entry(rc_suffix).or_default().push((i, true));
                suffix_map.entry(rc_prefix).or_default().push((i, true));
            }

            let mut merge_pairs: Vec<(usize, bool, usize, bool)> = Vec::new();
            let mut used_as_source: hashbrown::HashSet<usize> = hashbrown::HashSet::new();
            let mut used_as_target: hashbrown::HashSet<usize> = hashbrown::HashSet::new();

            for (i, u_i) in unitigs.iter().enumerate().take(n) {
                if u_i.sequence.len() < k1
                    || used_as_source.contains(&i)
                    || used_as_target.contains(&i)
                {
                    continue;
                }

                for is_rc_i in [false, true] {
                    if used_as_source.contains(&i) || used_as_target.contains(&i) {
                        break;
                    }
                    let out_kmer = if !is_rc_i {
                        u_i.sequence[u_i.sequence.len() - k1..].to_vec()
                    } else {
                        crate::dna::revcomp_bytes(&u_i.sequence[..k1])
                    };

                    if let Some(matches) = prefix_map.get(&out_kmer) {
                        if matches.contains(&(i, is_rc_i)) {
                            continue;
                        }

                        let other_matches: Vec<(usize, bool)> =
                            matches.iter().copied().filter(|m| m.0 != i).collect();
                        if other_matches.len() == 1 {
                            let (j, is_rc_j) = other_matches[0];
                            if used_as_source.contains(&j) || used_as_target.contains(&j) {
                                continue;
                            }

                            let j_prefix = if !is_rc_j {
                                unitigs[j].sequence[..k1].to_vec()
                            } else {
                                crate::dna::revcomp_bytes(
                                    &unitigs[j].sequence[unitigs[j].sequence.len() - k1..],
                                )
                            };

                            if let Some(in_matches) = suffix_map.get(&j_prefix) {
                                if in_matches.contains(&(j, is_rc_j)) {
                                    continue;
                                }

                                let other_in_matches: Vec<(usize, bool)> =
                                    in_matches.iter().copied().filter(|m| m.0 != j).collect();
                                if other_in_matches.len() == 1
                                    && other_in_matches[0] == (i, is_rc_i)
                                {
                                    merge_pairs.push((i, is_rc_i, j, is_rc_j));
                                    used_as_source.insert(i);
                                    used_as_target.insert(j);
                                    break;
                                }
                            }
                        }
                    }
                }
            }

            if merge_pairs.is_empty() {
                break;
            }

            let mut consumed: hashbrown::HashSet<usize> =
                hashbrown::HashSet::with_capacity(merge_pairs.len());
            for (i, is_rc_i, j, is_rc_j) in merge_pairs {
                if is_rc_i {
                    unitigs[i].sequence = crate::dna::revcomp_bytes(&unitigs[i].sequence);
                }
                if is_rc_j {
                    unitigs[j].sequence = crate::dna::revcomp_bytes(&unitigs[j].sequence);
                }

                let seq_j = unitigs[j].sequence[k1..].to_vec();
                let len_i = unitigs[i].sequence.len();
                let len_j = unitigs[j].sequence.len();
                let cov_i = unitigs[i].mean_coverage;
                let cov_j = unitigs[j].mean_coverage;

                let merged_kmers = unitigs[i].kmers_count + unitigs[j].kmers_count;
                unitigs[i].mean_coverage = if merged_kmers > 0 {
                    (cov_i * unitigs[i].kmers_count as f64 + cov_j * unitigs[j].kmers_count as f64)
                        / merged_kmers as f64
                } else if len_i + len_j > 0 {
                    (cov_i * len_i as f64 + cov_j * len_j as f64) / (len_i + len_j) as f64
                } else {
                    0.0
                };
                unitigs[i].sequence.extend_from_slice(&seq_j);
                unitigs[i].kmers_count = merged_kmers;

                consumed.insert(j);
                changed = true;
            }

            unitigs = unitigs
                .into_iter()
                .enumerate()
                .filter(|(idx, _)| !consumed.contains(idx))
                .map(|(_, u)| u)
                .collect();
        }

        unitigs
    }
}
