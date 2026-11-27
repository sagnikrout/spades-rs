//! BayesHammer-inspired Fast SIMD Read Error Corrector (Module 1.3).
//!
//! Identifies sequencing errors in reads by comparing against the solid k-mer spectrum
//! and corrects isolated single-nucleotide errors using 2-bit constant-time Hamming distance.

use crate::bloom::TwoTierFilter;
use crate::dna::Kmer256;
use hashbrown::HashSet;
use rayon::prelude::*;

/// Predicate over canonical $k$-mers defining the solid $k$-mer spectrum.
pub trait KmerSolidCheck: Sync {
    /// Returns `true` if the canonical $k$-mer belongs to the solid spectrum.
    fn is_solid(&self, canonical: Kmer256) -> bool;
}

impl KmerSolidCheck for TwoTierFilter {
    #[inline]
    fn is_solid(&self, canonical: Kmer256) -> bool {
        self.is_solid_kmer256(canonical)
    }
}

impl KmerSolidCheck for HashSet<Kmer256> {
    #[inline]
    fn is_solid(&self, canonical: Kmer256) -> bool {
        self.contains(&canonical)
    }
}

/// Computes the number of nucleotide mismatches between two 2-bit packed sequences.
/// Executes in 4 CPU cycles using bitwise OR and POPCNT instructions.
///
/// ```
/// use spades_rs::hammer::hamming_distance_2bit;
/// assert_eq!(hamming_distance_2bit(0b0001_1011, 0b0001_1011), 0);
/// assert_eq!(hamming_distance_2bit(0b0001_1011, 0b0001_1000), 1);
/// ```
#[inline(always)]
pub fn hamming_distance_2bit(a: u64, b: u64) -> u32 {
    let diff = a ^ b;
    // In 2-bit DNA encoding, a mismatch occurs if either or both bits of a pair differ.
    let base_diffs = (diff | (diff >> 1)) & 0x5555_5555_5555_5555;
    base_diffs.count_ones()
}

/// BayesHammer-inspired single-nucleotide read error corrector operating against a solid $k$-mer filter.
pub struct ErrorCorrector {
    /// $k$-mer size used to test candidate base substitutions against the solid $k$-mer spectrum.
    pub k: usize,
}

impl ErrorCorrector {
    /// Creates a new [`ErrorCorrector`] for the given $k$-mer length.
    pub fn new(k: usize) -> Self {
        Self { k }
    }

    /// Corrects a single read in-place using a reusable scratch buffer against the solid k-mer filter.
    /// Returns `true` if at least one single-nucleotide error was corrected.
    pub fn correct_read_in_place(
        &self,
        seq: &mut [u8],
        scratch: &mut Vec<u8>,
        filter: &TwoTierFilter,
    ) -> bool {
        self.correct_read_with_check(seq, scratch, filter)
    }

    /// Corrects a single read in-place against an exact solid $k$-mer set (zero Bloom false positives).
    /// Returns `true` if at least one single-nucleotide error was corrected.
    pub fn correct_read_with_solid_set(
        &self,
        seq: &mut [u8],
        scratch: &mut Vec<u8>,
        solid_kmers: &HashSet<Kmer256>,
    ) -> bool {
        self.correct_read_with_check(seq, scratch, solid_kmers)
    }

    /// Corrects a single read in-place against any [`KmerSolidCheck`] spectrum oracle.
    /// Requires an unambiguous best substitution (`tie_count == 1`) and `gain >= 2` when
    /// at least 3 $k$-mers overlap the candidate position.
    pub fn correct_read_with_check<S: KmerSolidCheck>(
        &self,
        seq: &mut [u8],
        scratch: &mut Vec<u8>,
        spectrum: &S,
    ) -> bool {
        let k = self.k;
        if k == 0 || k > 128 || seq.len() < k {
            return false;
        }

        scratch.clear();
        scratch.extend_from_slice(seq);
        let num_kmers = scratch.len() - k + 1;
        let mut kmer_solid = Vec::with_capacity(num_kmers);
        let mut any_solid = false;
        let mut all_solid = true;

        for i in 0..num_kmers {
            let is_sol = Kmer256::from_bytes(&scratch[i..i + k], k)
                .is_some_and(|km| spectrum.is_solid(km.canonical(k).0));
            kmer_solid.push(is_sol);
            any_solid |= is_sol;
            all_solid &= is_sol;
        }

        if all_solid {
            return false;
        }

        let mut candidates = Vec::with_capacity(8);
        if any_solid {
            for i in 0..num_kmers {
                if !kmer_solid[i] {
                    if i > 0 && kmer_solid[i - 1] {
                        candidates.push(i + k - 1);
                    }
                    if i + 1 < num_kmers && kmer_solid[i + 1] {
                        candidates.push(i);
                    }
                }
            }
            candidates.sort_unstable();
            candidates.dedup();
        } else if scratch.len() <= 2 * k {
            candidates.extend(0..scratch.len());
        } else {
            return false;
        }

        let mut modified = false;
        for pos in candidates {
            let orig_base = scratch[pos];
            let orig_upper = orig_base.to_ascii_uppercase();
            let start_scan = pos.saturating_sub(k - 1);
            let end_scan = pos.min(num_kmers - 1);
            let overlap_span = end_scan - start_scan + 1;
            let min_required_gain = if overlap_span >= 3 { 2 } else { 1 };
            let base_solid = kmer_solid[start_scan..=end_scan]
                .iter()
                .filter(|&&b| b)
                .count();
            let target_solid = base_solid + min_required_gain;
            if target_solid > overlap_span {
                continue;
            }

            let mut best_base: Option<u8> = None;
            let mut max_solid_gain = 0usize;
            let mut tie_count = 0usize;

            for &cand_base in b"ACGT" {
                if cand_base == orig_upper {
                    continue;
                }
                scratch[pos] = cand_base;
                let mut solid_count = 0usize;
                for (offset_idx, s) in (start_scan..=end_scan).enumerate() {
                    if Kmer256::from_bytes(&scratch[s..s + k], k)
                        .is_some_and(|km| spectrum.is_solid(km.canonical(k).0))
                    {
                        solid_count += 1;
                    }
                    let remaining = overlap_span - offset_idx - 1;
                    if solid_count + remaining < target_solid {
                        break;
                    }
                }

                let gain = solid_count.saturating_sub(base_solid);
                if gain >= min_required_gain {
                    if gain > max_solid_gain {
                        max_solid_gain = gain;
                        best_base = Some(cand_base);
                        tie_count = 1;
                    } else if gain == max_solid_gain {
                        tie_count += 1;
                    }
                }
                scratch[pos] = orig_base;
            }

            if tie_count == 1 {
                if let Some(cand_base) = best_base {
                    seq[pos] = cand_base;
                    scratch[pos] = cand_base;
                    for s in start_scan..=end_scan {
                        kmer_solid[s] = Kmer256::from_bytes(&scratch[s..s + k], k)
                            .is_some_and(|km| spectrum.is_solid(km.canonical(k).0));
                    }
                    modified = true;
                }
            }
        }

        modified
    }

    /// Corrects reads in parallel using the TwoTierFilter solid k-mer index.
    pub fn correct_reads(
        &self,
        reads: Vec<Vec<u8>>,
        filter: &TwoTierFilter,
    ) -> (Vec<Vec<u8>>, usize) {
        let corrected_count = std::sync::atomic::AtomicUsize::new(0);

        let corrected_reads: Vec<Vec<u8>> = reads
            .into_par_iter()
            .map(|mut seq| {
                let mut scratch = Vec::with_capacity(seq.len());
                if self.correct_read_in_place(&mut seq, &mut scratch, filter) {
                    corrected_count.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                }
                seq
            })
            .collect();

        let total_corrected = corrected_count.load(std::sync::atomic::Ordering::Relaxed);
        (corrected_reads, total_corrected)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_hamming_distance_2bit() {
        // 0 mismatches
        assert_eq!(hamming_distance_2bit(0b0001_1011, 0b0001_1011), 0);
        // 1 mismatch in last base
        assert_eq!(hamming_distance_2bit(0b0001_1011, 0b0001_1000), 1);
        // 4 mismatches across 4 bases
        assert_eq!(hamming_distance_2bit(0b0000_0000, 0b0101_0101), 4);
    }

    #[test]
    fn test_correct_read_single_substitution() {
        let k = 5;
        let corrector = ErrorCorrector::new(k);
        let filter = TwoTierFilter::new(1024 * 1024);

        // Populate a clean reference sequence into filter as solid (seen twice)
        let ref_seq = b"ACGTACGTACGT";
        for _ in 0..2 {
            for i in 0..=(ref_seq.len() - k) {
                if let Some(km) = Kmer256::from_bytes(&ref_seq[i..i + k], k) {
                    filter.insert_kmer256(km.canonical(k).0);
                }
            }
        }

        // Mutate single base in the middle: 'T' (pos 3) -> 'G'
        let mut mutated = b"ACGGACGTACGT".to_vec();
        let mut scratch = Vec::new();

        let corrected = corrector.correct_read_in_place(&mut mutated, &mut scratch, &filter);
        assert!(corrected, "ErrorCorrector should correct single mismatch");
        assert_eq!(mutated, ref_seq, "Corrected sequence must match reference");
    }

    #[test]
    fn test_short_read_bypass() {
        let corrector = ErrorCorrector::new(15);
        let filter = TwoTierFilter::new(1024);
        let mut short = b"ACGT".to_vec();
        let mut scratch = Vec::new();
        assert!(!corrector.correct_read_in_place(&mut short, &mut scratch, &filter));
    }
}
