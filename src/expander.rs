use crate::graph::Unitig;
use crate::paired_info::PairedInfoIndex;

pub struct ExSPAnder {
    pub min_support: u32,

    pub confidence_ratio: f64,
}

impl Default for ExSPAnder {
    fn default() -> Self {
        Self {
            min_support: 3,
            confidence_ratio: 2.5,
        }
    }
}

impl ExSPAnder {
    pub fn resolve_repeats(
        &self,
        k: usize,
        unitigs: Vec<Unitig>,
        paired_info: &PairedInfoIndex,
    ) -> Vec<Unitig> {
        let k1 = k.saturating_sub(1);
        if k1 == 0 || unitigs.len() <= 1 {
            return unitigs;
        }

        let n = unitigs.len();

        let mut prefix_map: hashbrown::HashMap<Vec<u8>, Vec<(usize, bool)>> =
            hashbrown::HashMap::with_capacity(n * 2);

        for (j, u_j) in unitigs.iter().enumerate() {
            if u_j.sequence.len() < k1 {
                continue;
            }

            let p_fwd = u_j.sequence[..k1].to_vec();
            prefix_map.entry(p_fwd).or_default().push((j, false));

            let p_rc = crate::dna::revcomp_bytes(&u_j.sequence[u_j.sequence.len() - k1..]);
            prefix_map.entry(p_rc).or_default().push((j, true));
        }

        let mut adj: Vec<Vec<(usize, bool)>> = vec![Vec::new(); n];

        for i in 0..n {
            if unitigs[i].sequence.len() < k1 {
                continue;
            }
            let suffix_i = unitigs[i].sequence[unitigs[i].sequence.len() - k1..].to_vec();

            if let Some(candidates) = prefix_map.get(&suffix_i) {
                for &(j, is_rc) in candidates {
                    if i != j {
                        adj[i].push((j, is_rc));
                    }
                }
            }
        }

        let has_branches = adj.iter().any(|succs| succs.len() > 1);
        if !has_branches {
            return unitigs;
        }

        println!("  [ExSPAnder] Resolving bidirected repeat junctions with paired-end support...");

        let mut resolved_adj: Vec<Option<(usize, bool)>> = vec![None; n];
        let mut resolved_branches = 0usize;

        let mut graph_in_degree = vec![0usize; n];
        for succs in &adj {
            for &(target, _) in succs {
                graph_in_degree[target] += 1;
            }
        }

        for i in 0..n {
            if adj[i].len() == 1 {
                let (target, is_rc) = adj[i][0];
                if graph_in_degree[target] == 1 {
                    resolved_adj[i] = Some((target, is_rc));
                } else {
                    let support = paired_info.get_support(i, target);
                    if support >= self.min_support {
                        resolved_adj[i] = Some((target, is_rc));
                        resolved_branches += 1;
                    }
                }
            } else if adj[i].len() > 1 {
                let mut best_target = None;
                let mut best_is_rc = false;
                let mut best_support = 0u32;
                let mut second_best_support = 0u32;

                for &(target, is_rc) in &adj[i] {
                    let support = paired_info.get_support(i, target);
                    if support > best_support {
                        second_best_support = best_support;
                        best_support = support;
                        best_target = Some(target);
                        best_is_rc = is_rc;
                    } else if support > second_best_support {
                        second_best_support = support;
                    }
                }

                if best_support >= self.min_support {
                    let ratio = if second_best_support > 0 {
                        best_support as f64 / second_best_support as f64
                    } else {
                        best_support as f64
                    };

                    if ratio >= self.confidence_ratio {
                        resolved_adj[i] = best_target.map(|t| (t, best_is_rc));
                        resolved_branches += 1;
                    }
                }
            }
        }

        if resolved_branches > 0 {
            println!(
                "    Resolved {} repeat junction(s) via paired-end support",
                resolved_branches
            );
        }

        let mut in_candidates: Vec<Vec<(usize, bool)>> = vec![Vec::new(); n];
        for (i, &adj) in resolved_adj.iter().enumerate() {
            if let Some((next_node, is_rc)) = adj {
                in_candidates[next_node].push((i, is_rc));
            }
        }

        for (target, candidates) in in_candidates.iter().enumerate() {
            if candidates.len() > 1 {
                let mut best_src = None;
                let mut best_sup = 0u32;
                let mut second_sup = 0u32;

                for &(src, _) in candidates {
                    let sup = paired_info.get_support(src, target);
                    if sup > best_sup {
                        second_sup = best_sup;
                        best_sup = sup;
                        best_src = Some(src);
                    } else if sup > second_sup {
                        second_sup = sup;
                    }
                }

                let winner = if best_sup >= self.min_support
                    && (second_sup == 0
                        || best_sup as f64 / second_sup as f64 >= self.confidence_ratio)
                {
                    best_src
                } else {
                    None
                };

                for &(src, _) in candidates {
                    if Some(src) != winner {
                        resolved_adj[src] = None;
                    }
                }
            }
        }

        let rc_targets: hashbrown::HashSet<usize> = resolved_adj
            .iter()
            .filter_map(|&adj| match adj {
                Some((t, true)) => Some(t),
                _ => None,
            })
            .collect();

        for t in rc_targets {
            resolved_adj[t] = None;
        }

        let mut final_in_degree = vec![0usize; n];
        for &adj in &resolved_adj {
            if let Some((next_node, _)) = adj {
                final_in_degree[next_node] += 1;
            }
        }

        let mut start_order: Vec<usize> = (0..n).collect();
        start_order.sort_unstable_by_key(|&idx| final_in_degree[idx]);

        let mut visited = vec![false; n];
        let mut extended_contigs = Vec::new();
        let mut new_id = 0;

        for start_node in start_order {
            if visited[start_node] {
                continue;
            }

            let mut path: Vec<(usize, bool)> = vec![(start_node, false)];
            visited[start_node] = true;
            let mut curr = start_node;

            while let Some((next_node, is_rc)) = resolved_adj[curr] {
                if visited[next_node] {
                    break;
                }
                visited[next_node] = true;
                path.push((next_node, is_rc));
                if is_rc {
                    break;
                }
                curr = next_node;
            }

            let mut seq = unitigs[path[0].0].sequence.clone();
            let mut total_cov =
                unitigs[path[0].0].mean_coverage * unitigs[path[0].0].sequence.len() as f64;
            let mut total_len = unitigs[path[0].0].sequence.len();

            for &(node, is_rc) in &path[1..] {
                let node_len = unitigs[node].sequence.len();
                if node_len > k1 {
                    if !is_rc {
                        seq.extend_from_slice(&unitigs[node].sequence[k1..]);
                    } else {
                        let rc_seq = crate::dna::revcomp_bytes(&unitigs[node].sequence);
                        seq.extend_from_slice(&rc_seq[k1..]);
                    }
                    total_cov += unitigs[node].mean_coverage * (node_len - k1) as f64;
                    total_len += node_len - k1;
                }
            }

            extended_contigs.push(Unitig {
                id: new_id,
                sequence: seq,
                mean_coverage: if total_len > 0 {
                    total_cov / total_len as f64
                } else {
                    unitigs[path[0].0].mean_coverage
                },
                kmers_count: total_len.saturating_sub(k1),
            });
            new_id += 1;
        }

        extended_contigs.sort_by_key(|a| std::cmp::Reverse(a.sequence.len()));
        for (idx, u) in extended_contigs.iter_mut().enumerate() {
            u.id = idx;
        }

        extended_contigs
    }
}
