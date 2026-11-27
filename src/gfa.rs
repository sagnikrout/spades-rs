use crate::graph::Unitig;
use anyhow::Result;
use std::fs::File;
use std::io::Write;
use std::path::Path;

pub fn write_graph_gfa<P: AsRef<Path>>(k: usize, unitigs: &[Unitig], out_path: P) -> Result<()> {
    if k < 2 {
        anyhow::bail!("k must be at least 2 for GFA link generation, got {}", k);
    }
    let k1 = k - 1;
    let file = File::create(out_path)?;
    let mut writer = std::io::BufWriter::with_capacity(1024 * 1024, file);

    writeln!(writer, "H\tVN:Z:1.1")?;

    for u in unitigs {
        let seq_str = String::from_utf8_lossy(&u.sequence);
        writeln!(
            writer,
            "S\t{}\t{}\tLN:i:{}\tcv:f:{:.1}\tRC:f:{:.1}",
            u.id,
            seq_str,
            u.sequence.len(),
            u.mean_coverage,
            u.mean_coverage
        )?;
    }

    let mut prefix_map: hashbrown::HashMap<Vec<u8>, Vec<(usize, char)>> = hashbrown::HashMap::new();
    for u in unitigs {
        if u.sequence.len() >= k1 {
            prefix_map
                .entry(u.sequence[..k1].to_vec())
                .or_default()
                .push((u.id, '+'));

            let rc_prefix = crate::dna::revcomp_bytes(&u.sequence[u.sequence.len() - k1..]);
            prefix_map.entry(rc_prefix).or_default().push((u.id, '-'));
        }
    }

    let inv_strand = |s: char| -> char {
        if s == '+' {
            '-'
        } else {
            '+'
        }
    };

    let mut emitted_links = hashbrown::HashSet::new();

    for u_i in unitigs {
        if u_i.sequence.len() < k1 {
            continue;
        }

        let suffix_fwd = &u_i.sequence[u_i.sequence.len() - k1..];
        if let Some(targets) = prefix_map.get(suffix_fwd) {
            for &(target_id, target_strand) in targets {
                let link = (u_i.id, '+', target_id, target_strand);
                let mirror = (target_id, inv_strand(target_strand), u_i.id, '-');
                if emitted_links.insert(link) {
                    emitted_links.insert(mirror);
                    writeln!(
                        writer,
                        "L\t{}\t+\t{}\t{}\t{}M",
                        u_i.id, target_id, target_strand, k1
                    )?;
                }
            }
        }

        let suffix_rev = crate::dna::revcomp_bytes(&u_i.sequence[..k1]);
        if let Some(targets) = prefix_map.get(&suffix_rev) {
            for &(target_id, target_strand) in targets {
                let link = (u_i.id, '-', target_id, target_strand);
                let mirror = (target_id, inv_strand(target_strand), u_i.id, '+');
                if emitted_links.insert(link) {
                    emitted_links.insert(mirror);
                    writeln!(
                        writer,
                        "L\t{}\t-\t{}\t{}\t{}M",
                        u_i.id, target_id, target_strand, k1
                    )?;
                }
            }
        }
    }

    writer.flush()?;
    Ok(())
}
