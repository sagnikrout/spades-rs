use flate2::write::GzEncoder;
use flate2::Compression;
use spades_rs::dna::revcomp_bytes;
use spades_rs::spaligner::{align_long_reads_to_gfa, SpalignConfig, SpalignFormat, SpalignPreset};
use std::fs;
use std::io::Write;
use std::path::PathBuf;

fn temp_dir(name: &str) -> PathBuf {
    let dir =
        std::env::temp_dir().join(format!("spades_spalign_int_{name}_{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

fn deterministic_dna(len: usize, mut seed: u64) -> Vec<u8> {
    let bases = *b"ACGT";
    let mut out = Vec::with_capacity(len);
    for _ in 0..len {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        out.push(bases[((seed >> 33) & 3) as usize]);
    }
    out
}

#[test]
fn test_spaligner_dijkstra_gap_closing_and_all_formats() {
    let dir = temp_dir("dijkstra_all");
    let gfa = dir.join("graph.gfa");
    let reads = dir.join("reads.fq");
    let out = dir.join("out");

    let ov = 31usize;
    let s_left = deterministic_dna(400, 101);
    let mut s_mid = s_left[s_left.len() - ov..].to_vec();
    s_mid.extend_from_slice(&deterministic_dna(180, 202));
    let mut s_right = s_mid[s_mid.len() - ov..].to_vec();
    s_right.extend_from_slice(&deterministic_dna(400, 303));
    let mut s_decoy = s_mid[s_mid.len() - ov..].to_vec();
    s_decoy.extend_from_slice(&deterministic_dna(400, 404));

    fs::write(
        &gfa,
        format!(
            "H\tVN:Z:1.1\n\
             S\tleft\t{}\n\
             S\tmid\t{}\n\
             S\tright\t{}\n\
             S\tdecoy\t{}\n\
             L\tleft\t+\tmid\t+\t{ov}M\n\
             L\tmid\t+\tright\t+\t{ov}M\n\
             L\tmid\t+\tdecoy\t+\t{ov}M\n",
            String::from_utf8_lossy(&s_left),
            String::from_utf8_lossy(&s_mid),
            String::from_utf8_lossy(&s_right),
            String::from_utf8_lossy(&s_decoy),
        ),
    )
    .unwrap();

    // True full traversal: left -> mid -> right, with heavy noise injected in `mid` so seed anchors
    // form on `left` and `right` and Dijkstra must traverse `mid` inside the GFA to connect them.
    let mut true_seq = s_left[..s_left.len() - ov].to_vec();
    true_seq.extend_from_slice(&s_mid[..s_mid.len() - ov]);
    true_seq.extend_from_slice(&s_right);

    let mut noisy_read = Vec::with_capacity(true_seq.len());
    let mid_start = s_left.len() - ov;
    let mid_end = mid_start + s_mid.len() - ov;
    for (i, &b) in true_seq.iter().enumerate() {
        if i >= mid_start + 15 && i < mid_end - 15 && i % 9 == 0 {
            noisy_read.push(match b {
                b'A' => b'C',
                b'C' => b'G',
                b'G' => b'T',
                _ => b'A',
            });
            continue;
        }
        noisy_read.push(b);
    }

    fs::write(
        &reads,
        format!(
            "@ont_bridge\n{}\n+\n{}\n",
            String::from_utf8_lossy(&noisy_read),
            "I".repeat(noisy_read.len())
        ),
    )
    .unwrap();

    let cfg = SpalignConfig {
        preset: SpalignPreset::Nanopore,
        min_chain_len: 100,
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
    assert_eq!(summary.total_reads, 1);
    assert_eq!(summary.aligned_reads, 1);
    assert_eq!(summary.aligned_paths, 1);

    let tsv = fs::read_to_string(out.join("alignment.tsv")).unwrap();
    assert!(tsv.contains("left+,mid+,right+"), "TSV: {tsv}");

    let fasta = fs::read_to_string(out.join("alignment.fasta")).unwrap();
    assert!(fasta.contains(">ont_bridge|Edges=left+_mid+_right+"));

    let gpa = fs::read_to_string(out.join("alignment.gpa")).unwrap();
    assert!(gpa.starts_with("H\n"));
    assert!(gpa.contains("\tleft+\t"));
    assert!(gpa.contains("\tmid+\t"));
    assert!(gpa.contains("\tright+\t"));

    let gaf = fs::read_to_string(out.join("alignment.gaf")).unwrap();
    assert!(gaf.contains(">left>mid>right\t"));
    assert!(gaf.contains("cg:Z:"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_spaligner_inverted_link_gz_and_disjoint_chimera_paths() {
    let dir = temp_dir("inv_split");
    let gfa = dir.join("graph.gfa");
    let reads = dir.join("reads.fq.gz");
    let out = dir.join("out");

    let ov = 21usize;
    let seg_a = deterministic_dna(300, 11);
    // Construct seg_b whose reverse complement begins with seg_a's last `ov` bases (`L a + b - ovM`)
    let seg_a_tail_rc = revcomp_bytes(&seg_a[seg_a.len() - ov..]);
    let mut seg_b = deterministic_dna(260, 22);
    seg_b.extend_from_slice(&seg_a_tail_rc);
    let seg_b_rc = revcomp_bytes(&seg_b);

    let seg_iso = deterministic_dna(300, 33);

    fs::write(
        &gfa,
        format!(
            "H\tVN:Z:1.1\n\
             S\ta\t{}\n\
             S\tb\t{}\n\
             S\tiso\t{}\n\
             L\ta\t+\tb\t-\t{ov}M\n",
            String::from_utf8_lossy(&seg_a),
            String::from_utf8_lossy(&seg_b),
            String::from_utf8_lossy(&seg_iso),
        ),
    )
    .unwrap();

    // Read 1 crosses `a+ -> b-` cleanly; Read 2 is chimeric (`a+` + `iso+`) across disconnected components.
    let mut r1 = seg_a[..seg_a.len() - ov].to_vec();
    r1.extend_from_slice(&seg_b_rc);
    let mut r2 = seg_a.clone();
    r2.extend_from_slice(&deterministic_dna(40, 99));
    r2.extend_from_slice(&seg_iso);

    {
        let mut gz = GzEncoder::new(fs::File::create(&reads).unwrap(), Compression::fast());
        writeln!(
            gz,
            "@r_inv\n{}\n+\n{}\n@r_chim\n{}\n+\n{}",
            String::from_utf8_lossy(&r1),
            "I".repeat(r1.len()),
            String::from_utf8_lossy(&r2),
            "I".repeat(r2.len())
        )
        .unwrap();
        gz.finish().unwrap();
    }

    let cfg = SpalignConfig {
        preset: SpalignPreset::HiFi,
        min_chain_len: 150,
        formats: vec![SpalignFormat::Tsv, SpalignFormat::Gaf],
        ..Default::default()
    };
    let summary = align_long_reads_to_gfa(&gfa, &reads, &out, &cfg).unwrap();
    assert_eq!(summary.aligned_reads, 2);
    assert_eq!(summary.aligned_paths, 3);

    let tsv = fs::read_to_string(out.join("alignment.tsv")).unwrap();
    assert!(
        tsv.contains("r_inv\t") && tsv.contains("a+,b-"),
        "TSV: {tsv}"
    );
    assert!(
        tsv.contains("r_chim\t") && tsv.contains("a+;iso+"),
        "TSV disjoint chimera: {tsv}"
    );

    let gaf = fs::read_to_string(out.join("alignment.gaf")).unwrap();
    assert!(gaf.contains(">a<b\t"));

    // Reject GFA containing no segment sequences
    let star_gfa = dir.join("star.gfa");
    fs::write(&star_gfa, "S\ts1\t*\tLN:i:100\n").unwrap();
    assert!(align_long_reads_to_gfa(&star_gfa, &reads, &out, &cfg).is_err());

    let _ = fs::remove_dir_all(&dir);
}
