use crate::dna::{base_to_2bit, canonical_kmer_u64, string_to_kmer};
use crate::packed_reads::PackedReads;
use crate::qc::{open_fastq_writer, write_fastq_record, FastqRecord};
use anyhow::{Context, Result};
use flate2::read::MultiGzDecoder;
use hashbrown::{HashMap, HashSet};
use rayon::prelude::*;
use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::fs::{File, OpenOptions};
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::Mutex;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum AssignStrategy {
    #[default]
    MaxLikelihood,
    MajorityLength,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum RefinerMode {
    #[default]
    Correction,
    Propagation,
}

#[derive(Clone, Debug)]
pub struct BinSpreadConfig {
    pub strategy: AssignStrategy,
    pub refiner: RefinerMode,
    pub allow_multiple: bool,
    pub eps: f64,
    pub max_iter: usize,
    pub labeled_alpha: f64,
    pub sparse_propagation: bool,
    pub no_unbinned_bin: bool,
    pub metaalpha: f64,
    pub length_threshold: usize,
    pub distance_bound: usize,
    pub cami: bool,
    pub zero_bin: bool,
    pub tall_multi: bool,
    pub bin_dist: bool,
    pub paths_file: Option<PathBuf>,
    pub paired_reads: Option<(PathBuf, PathBuf)>,
    pub dataset: Option<PathBuf>,
    pub lib_index: Option<usize>,
    pub split_reads: bool,
    pub bin_weight_threshold: f64,
    pub debug: bool,
    pub mle_threshold: f64,
}

impl Default for BinSpreadConfig {
    fn default() -> Self {
        Self {
            strategy: AssignStrategy::MaxLikelihood,
            refiner: RefinerMode::Correction,
            allow_multiple: false,
            eps: 1e-5,
            max_iter: 5000,
            labeled_alpha: 0.6,
            sparse_propagation: false,
            no_unbinned_bin: false,
            metaalpha: 0.6,
            length_threshold: 5000,
            distance_bound: 10_000,
            cami: false,
            zero_bin: false,
            tall_multi: false,
            bin_dist: false,
            paths_file: None,
            paired_reads: None,
            dataset: None,
            lib_index: None,
            split_reads: false,
            bin_weight_threshold: 0.1,
            debug: false,
            mle_threshold: 1e-6,
        }
    }
}

impl BinSpreadConfig {
    pub fn validate(&self) -> Result<()> {
        if !self.eps.is_finite() || self.eps <= 0.0 {
            anyhow::bail!("eps must be a positive finite number (got {})", self.eps);
        }
        if self.max_iter == 0 {
            anyhow::bail!("max_iter must be >= 1");
        }
        if !self.labeled_alpha.is_finite() || !(0.0..=1.0).contains(&self.labeled_alpha) {
            anyhow::bail!(
                "labeled_alpha must be in [0.0, 1.0] (got {})",
                self.labeled_alpha
            );
        }
        if !self.metaalpha.is_finite() || !(0.0..=1.0).contains(&self.metaalpha) {
            anyhow::bail!("metaalpha must be in [0.0, 1.0] (got {})", self.metaalpha);
        }
        if !self.bin_weight_threshold.is_finite()
            || !(0.0..=1.0).contains(&self.bin_weight_threshold)
        {
            anyhow::bail!(
                "bin_weight_threshold must be in [0.0, 1.0] (got {})",
                self.bin_weight_threshold
            );
        }
        if !self.mle_threshold.is_finite() || self.mle_threshold < 0.0 {
            anyhow::bail!(
                "mle_threshold must be a non-negative finite number (got {})",
                self.mle_threshold
            );
        }
        if let Some((ref r1, ref r2)) = self.paired_reads {
            if r1 == r2 {
                anyhow::bail!("Paired-end files must be distinct: {}", r1.display());
            }
        }
        if self.dataset.is_some() && self.paired_reads.is_some() {
            anyhow::bail!("Cannot specify both --dataset YAML and direct -1/-2 paired reads");
        }
        if self.lib_index.is_some() && self.dataset.is_none() {
            anyhow::bail!("-l/--lib-index requires --dataset YAML");
        }
        if self.split_reads && self.dataset.is_none() && self.paired_reads.is_none() {
            anyhow::bail!("-r/--reads requires paired reads via --dataset YAML or -1/-2");
        }
        Ok(())
    }
}

#[derive(Clone, Debug, Default)]
pub struct BinCovStats {
    pub label: String,
    pub mean_cov: f64,
    pub sd_cov: f64,
    pub total_len: usize,
    pub m2_cov: f64,
    pub contig_count: usize,
}

#[derive(Clone, Debug)]
pub struct BinSpreadSummary {
    pub total_segments: usize,
    pub total_scaffolds: usize,
    pub total_bins: usize,
    pub initial_binned_scaffolds: usize,
    pub final_binned_scaffolds: usize,
    pub pe_links_added: usize,
    pub split_reads_binned: usize,
    pub split_reads_unbinned: usize,
    pub iterations: usize,
    pub converged: bool,
    pub output_dir: PathBuf,
}

#[derive(Clone, Debug)]
struct Segment {
    name: String,
    len: usize,
    cov: f64,
    seq: Option<Vec<u8>>,
}

type ProbRow = Vec<(usize, f64)>;

struct GfaGraph {
    segments: Vec<Segment>,
    links: Vec<ProbRow>,
    scaffold_names: Vec<String>,
    scaffold_paths: Vec<Vec<usize>>,
}

fn open_text_reader(path: &Path) -> Result<BufReader<Box<dyn Read + Send>>> {
    let file = File::open(path).with_context(|| format!("Failed to open {}", path.display()))?;
    let is_gz = path
        .extension()
        .is_some_and(|ext| ext.eq_ignore_ascii_case("gz"));
    let reader: Box<dyn Read + Send> = if is_gz {
        Box::new(MultiGzDecoder::new(file))
    } else {
        Box::new(file)
    };
    Ok(BufReader::with_capacity(512 * 1024, reader))
}

fn parse_segment_tags(tags: &[&str], seq_len: usize) -> (usize, f64) {
    let mut len = seq_len;
    let mut cov = 1.0_f64;
    let mut kc: Option<f64> = None;

    for tag in tags {
        if let Some(val) = tag.strip_prefix("LN:i:") {
            if let Ok(parsed) = val.parse::<usize>() {
                if len == 0 {
                    len = parsed;
                }
            }
        } else if let Some(val) = tag
            .strip_prefix("dp:f:")
            .or_else(|| tag.strip_prefix("cv:f:"))
            .or_else(|| tag.strip_prefix("RC:f:"))
        {
            if let Ok(parsed) = val.parse::<f64>() {
                if parsed.is_finite() && parsed >= 0.0 {
                    cov = parsed;
                }
            }
        } else if let Some(val) = tag.strip_prefix("KC:i:") {
            if let Ok(parsed) = val.parse::<f64>() {
                if parsed.is_finite() && parsed >= 0.0 {
                    kc = Some(parsed);
                }
            }
        }
    }

    if cov == 1.0 {
        if let Some(kmer_count) = kc {
            cov = kmer_count / len.max(1) as f64;
        }
    }
    (len.max(1), cov)
}

fn parse_oriented_seg(token: &str) -> (&str, bool) {
    if let Some(name) = token.strip_suffix('+') {
        (name, false)
    } else if let Some(name) = token.strip_suffix('-') {
        (name, true)
    } else {
        (token, false)
    }
}

fn parse_bandage_paths(
    paths_file: &Path,
    name_to_idx: &HashMap<String, usize>,
) -> Result<(Vec<String>, Vec<Vec<usize>>)> {
    let mut reader = open_text_reader(paths_file)?;
    let mut names = Vec::new();
    let mut paths = Vec::new();
    let mut line = String::new();

    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        let header = line.trim();
        if header.is_empty() || header.starts_with('#') {
            continue;
        }
        let skip_rc = header.ends_with('\'');
        let scaf_name = header.to_string();
        let mut combined_segs = Vec::new();

        loop {
            line.clear();
            if reader.read_line(&mut line)? == 0 {
                break;
            }
            let part_line = line.trim();
            let continues = part_line.ends_with(';');
            if !skip_rc {
                for tok in part_line.trim_end_matches(';').split(',') {
                    let tok = tok.trim();
                    if tok.is_empty() {
                        continue;
                    }
                    let (seg_name, _) = parse_oriented_seg(tok);
                    if let Some(&idx) = name_to_idx.get(seg_name) {
                        combined_segs.push(idx);
                    }
                }
            }
            if !continues {
                break;
            }
        }

        if !skip_rc && !combined_segs.is_empty() {
            names.push(scaf_name);
            paths.push(combined_segs);
        }
    }
    Ok((names, paths))
}

fn canonical_gfa_path_scaffold(name: &str) -> &str {
    if name.starts_with("NODE_") {
        if let (Some(dpos), Some(upos)) = (name.rfind('.'), name.rfind('_')) {
            if dpos < upos {
                return &name[..upos];
            }
        }
    }
    name
}

fn parse_gfa_and_paths(gfa_path: &Path, paths_file: Option<&Path>) -> Result<GfaGraph> {
    let mut reader = open_text_reader(gfa_path)?;
    let mut segments = Vec::new();
    let mut name_to_idx: HashMap<String, usize> = HashMap::new();
    let mut raw_links: Vec<(String, bool, String, bool)> = Vec::new();
    let mut raw_jumps: Vec<(String, String)> = Vec::new();
    let mut gfa_paths: Vec<(String, Vec<String>)> = Vec::new();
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
                let (seq_opt, seq_len) = if seq_field == "*" {
                    (None, 0)
                } else {
                    (Some(seq_field.as_bytes().to_vec()), seq_field.len())
                };
                let (len, cov) = parse_segment_tags(&fields[3..], seq_len);
                let idx = segments.len();
                if name_to_idx.insert(name.clone(), idx).is_some() {
                    anyhow::bail!("Duplicate GFA segment ID: {name}");
                }
                segments.push(Segment {
                    name,
                    len,
                    cov,
                    seq: seq_opt,
                });
            }
            Some("L") if fields.len() >= 5 => {
                let u_rc = fields[2] == "-";
                let v_rc = fields[4] == "-";
                raw_links.push((fields[1].to_string(), u_rc, fields[3].to_string(), v_rc));
            }
            Some("J") if fields.len() >= 4 => {
                raw_jumps.push((fields[1].to_string(), fields[3].to_string()));
            }
            Some("P") if fields.len() >= 3 => {
                let path_segs: Vec<String> = fields[2]
                    .split(',')
                    .filter(|s| !s.is_empty())
                    .map(|s| parse_oriented_seg(s).0.to_string())
                    .collect();
                if !path_segs.is_empty() {
                    gfa_paths.push((fields[1].to_string(), path_segs));
                }
            }
            _ => {}
        }
        line.clear();
    }

    if segments.is_empty() {
        anyhow::bail!("GFA file {} contains no S segments", gfa_path.display());
    }

    let mut seen_oriented: HashSet<(usize, bool, usize, bool)> = HashSet::new();
    let mut link_maps: Vec<HashMap<usize, f64>> = vec![HashMap::new(); segments.len()];
    let mut add_struct_link = |u: usize, v: usize| {
        if u != v {
            link_maps[u].entry(v).or_insert(1.0);
            link_maps[v].entry(u).or_insert(1.0);
        }
    };

    for (u_name, u_rc, v_name, v_rc) in raw_links {
        let (Some(&u), Some(&v)) = (name_to_idx.get(&u_name), name_to_idx.get(&v_name)) else {
            continue;
        };
        let fwd = (u, u_rc, v, v_rc);
        let rev = (v, !v_rc, u, !u_rc);
        if seen_oriented.insert(fwd) {
            seen_oriented.insert(rev);
            add_struct_link(u, v);
        }
    }

    for (u_name, v_name) in raw_jumps {
        if let (Some(&u), Some(&v)) = (name_to_idx.get(&u_name), name_to_idx.get(&v_name)) {
            add_struct_link(u, v);
        }
    }

    let (scaffold_names, scaffold_paths) = if let Some(pf) = paths_file {
        parse_bandage_paths(pf, &name_to_idx)?
    } else if !gfa_paths.is_empty() {
        let mut names: Vec<String> = Vec::new();
        let mut paths: Vec<Vec<usize>> = Vec::new();
        let mut scaf_idx: HashMap<String, usize> = HashMap::new();
        for (pname, seg_names) in gfa_paths {
            let mut segs = Vec::with_capacity(seg_names.len());
            for sname in seg_names {
                if let Some(&idx) = name_to_idx.get(&sname) {
                    segs.push(idx);
                }
            }
            if segs.is_empty() {
                continue;
            }
            let cname = canonical_gfa_path_scaffold(&pname).to_string();
            if let Some(&pos) = scaf_idx.get(&cname) {
                paths[pos].extend(segs);
            } else {
                scaf_idx.insert(cname.clone(), names.len());
                names.push(cname);
                paths.push(segs);
            }
        }
        (names, paths)
    } else {
        let names = segments.iter().map(|s| s.name.clone()).collect();
        let paths = (0..segments.len()).map(|i| vec![i]).collect();
        (names, paths)
    };

    for path in &scaffold_paths {
        for win in path.windows(2) {
            add_struct_link(win[0], win[1]);
        }
    }

    let links = link_maps
        .into_iter()
        .map(|m| {
            let mut entries: Vec<(usize, f64)> = m.into_iter().collect();
            entries.sort_unstable_by_key(|&(id, _)| id);
            entries
        })
        .collect();

    Ok(GfaGraph {
        segments,
        links,
        scaffold_names,
        scaffold_paths,
    })
}

#[derive(Clone, Debug, PartialEq, Eq)]
enum PairedSource {
    Separate(PathBuf, PathBuf),
    Interleaved(PathBuf),
}

#[derive(Clone, Debug, Default)]
struct RawDatasetEntry {
    lib_type: String,
    left_reads: Vec<PathBuf>,
    right_reads: Vec<PathBuf>,
    interlaced_reads: Vec<PathBuf>,
}

fn strip_yaml_comments(input: &str) -> String {
    let mut out = String::with_capacity(input.len());
    let mut in_single = false;
    let mut in_double = false;
    let mut chars = input.chars().peekable();
    while let Some(c) = chars.next() {
        if c == '\\' && in_double {
            out.push(c);
            if let Some(n) = chars.next() {
                out.push(n);
            }
            continue;
        }
        if c == '\'' && !in_double {
            in_single = !in_single;
        } else if c == '"' && !in_single {
            in_double = !in_double;
        } else if c == '#' && !in_single && !in_double {
            for n in chars.by_ref() {
                if n == '\n' {
                    out.push('\n');
                    break;
                }
            }
            continue;
        }
        out.push(c);
    }
    out
}

fn unquote_scalar(s: &str) -> String {
    let t = s.trim();
    if t.len() >= 2
        && ((t.starts_with('"') && t.ends_with('"')) || (t.starts_with('\'') && t.ends_with('\'')))
    {
        t[1..t.len() - 1].to_string()
    } else {
        t.to_string()
    }
}

fn resolve_dataset_path(base_dir: &Path, raw: &str) -> PathBuf {
    let p = PathBuf::from(raw.trim());
    if p.is_relative() && !base_dir.as_os_str().is_empty() {
        base_dir.join(p)
    } else {
        p
    }
}

#[derive(Debug)]
enum FlowTok {
    LBracket,
    RBracket,
    LBrace,
    RBrace,
    Comma,
    Colon,
    Atom(String),
}

fn tokenize_flow_yaml(src: &str) -> Result<Vec<FlowTok>> {
    let mut toks = Vec::new();
    let chars: Vec<char> = src.chars().collect();
    let mut i = 0usize;
    while i < chars.len() {
        let c = chars[i];
        if c.is_whitespace() {
            i += 1;
            continue;
        }
        match c {
            '[' => {
                toks.push(FlowTok::LBracket);
                i += 1;
            }
            ']' => {
                toks.push(FlowTok::RBracket);
                i += 1;
            }
            '{' => {
                toks.push(FlowTok::LBrace);
                i += 1;
            }
            '}' => {
                toks.push(FlowTok::RBrace);
                i += 1;
            }
            ',' => {
                toks.push(FlowTok::Comma);
                i += 1;
            }
            ':' => {
                toks.push(FlowTok::Colon);
                i += 1;
            }
            '"' | '\'' => {
                let q = c;
                i += 1;
                let mut val = String::new();
                let mut closed = false;
                while i < chars.len() {
                    let ch = chars[i];
                    if ch == '\\' && q == '"' && i + 1 < chars.len() {
                        val.push(chars[i + 1]);
                        i += 2;
                        continue;
                    }
                    if ch == q {
                        i += 1;
                        closed = true;
                        break;
                    }
                    val.push(ch);
                    i += 1;
                }
                if !closed {
                    anyhow::bail!("Unterminated quoted string in dataset YAML");
                }
                toks.push(FlowTok::Atom(val));
            }
            _ => {
                let mut val = String::new();
                while i < chars.len() {
                    let ch = chars[i];
                    if matches!(ch, '[' | ']' | '{' | '}' | ',' | ':') || ch.is_whitespace() {
                        break;
                    }
                    val.push(ch);
                    i += 1;
                }
                let last = toks.last_mut();
                if let Some(FlowTok::Atom(prev)) = last {
                    prev.push(' ');
                    prev.push_str(&val);
                } else {
                    toks.push(FlowTok::Atom(val));
                }
            }
        }
    }
    Ok(toks)
}

fn parse_flow_entries(src: &str, base_dir: &Path) -> Result<Vec<RawDatasetEntry>> {
    let toks = tokenize_flow_yaml(src)?;
    let mut i = 0usize;
    let mut entries = Vec::new();
    if matches!(toks.get(i), Some(FlowTok::LBracket)) {
        i += 1;
    }
    while i < toks.len() {
        match &toks[i] {
            FlowTok::Comma => i += 1,
            FlowTok::RBracket => break,
            FlowTok::LBrace => {
                i += 1;
                let mut entry = RawDatasetEntry::default();
                while i < toks.len() {
                    match &toks[i] {
                        FlowTok::Comma => {
                            i += 1;
                        }
                        FlowTok::RBrace => {
                            i += 1;
                            break;
                        }
                        FlowTok::Atom(key_raw) => {
                            let key = key_raw.to_ascii_lowercase();
                            i += 1;
                            if !matches!(toks.get(i), Some(FlowTok::Colon)) {
                                anyhow::bail!("Expected ':' after dataset key '{key}'");
                            }
                            i += 1;
                            if matches!(toks.get(i), Some(FlowTok::LBracket)) {
                                i += 1;
                                let mut list = Vec::new();
                                while i < toks.len() {
                                    match &toks[i] {
                                        FlowTok::Comma => i += 1,
                                        FlowTok::RBracket => {
                                            i += 1;
                                            break;
                                        }
                                        FlowTok::Atom(v) => {
                                            list.push(resolve_dataset_path(base_dir, v));
                                            i += 1;
                                        }
                                        _ => anyhow::bail!(
                                            "Unexpected token inside list for '{key}'"
                                        ),
                                    }
                                }
                                match key.as_str() {
                                    "left reads" => entry.left_reads.extend(list),
                                    "right reads" => entry.right_reads.extend(list),
                                    "interlaced reads" => entry.interlaced_reads.extend(list),
                                    _ => {}
                                }
                            } else if let Some(FlowTok::Atom(v)) = toks.get(i) {
                                if key == "type" {
                                    entry.lib_type = v.to_ascii_lowercase();
                                }
                                i += 1;
                            }
                        }
                        _ => anyhow::bail!("Unexpected token in dataset YAML object"),
                    }
                }
                entries.push(entry);
            }
            _ => anyhow::bail!("Malformed dataset YAML array structure"),
        }
    }
    Ok(entries)
}

fn parse_block_entries(src: &str, base_dir: &Path) -> Result<Vec<RawDatasetEntry>> {
    let mut entries = Vec::new();
    let mut current: Option<RawDatasetEntry> = None;
    let mut list_key: Option<String> = None;
    let mut entry_indent: Option<usize> = None;

    for raw_line in src.lines() {
        let trimmed = raw_line.trim();
        if trimmed.is_empty() {
            continue;
        }
        let indent = raw_line.len() - raw_line.trim_start().len();
        if let Some(after_dash) = trimmed.strip_prefix('-') {
            let after = after_dash.trim();
            if entry_indent.is_none_or(|ei| indent <= ei && after.contains(':'))
                || (after.is_empty() && list_key.is_none())
            {
                if let Some(prev) = current.take() {
                    entries.push(prev);
                }
                entry_indent = Some(indent);
                current = Some(RawDatasetEntry::default());
                list_key = None;
                if after.is_empty() {
                    continue;
                }
                if let Some((k, v)) = after.split_once(':') {
                    let key = unquote_scalar(k).to_ascii_lowercase();
                    let val = unquote_scalar(v);
                    if let Some(ref mut e) = current {
                        if key == "type" && !val.is_empty() {
                            e.lib_type = val.to_ascii_lowercase();
                        } else if val.is_empty() {
                            list_key = Some(key);
                        }
                    }
                }
                continue;
            }
            if let (Some(ref key), Some(ref mut e)) = (&list_key, &mut current) {
                let val = unquote_scalar(after);
                if !val.is_empty() {
                    let p = resolve_dataset_path(base_dir, &val);
                    match key.as_str() {
                        "left reads" => e.left_reads.push(p),
                        "right reads" => e.right_reads.push(p),
                        "interlaced reads" => e.interlaced_reads.push(p),
                        _ => {}
                    }
                }
            }
            continue;
        }

        if let Some((k, v)) = trimmed.split_once(':') {
            let key = unquote_scalar(k).to_ascii_lowercase();
            let val = unquote_scalar(v);
            if current.is_none() {
                current = Some(RawDatasetEntry::default());
            }
            if let Some(ref mut e) = current {
                if val.is_empty() {
                    list_key = Some(key);
                } else {
                    list_key = None;
                    if key == "type" {
                        e.lib_type = val.to_ascii_lowercase();
                    } else if val.starts_with('[') && val.ends_with(']') {
                        let inner = &val[1..val.len() - 1];
                        for item in inner.split(',').filter(|s| !s.trim().is_empty()) {
                            let p = resolve_dataset_path(base_dir, &unquote_scalar(item));
                            match key.as_str() {
                                "left reads" => e.left_reads.push(p),
                                "right reads" => e.right_reads.push(p),
                                "interlaced reads" => e.interlaced_reads.push(p),
                                _ => {}
                            }
                        }
                    }
                }
            }
        }
    }
    if let Some(last) = current {
        entries.push(last);
    }
    Ok(entries)
}

fn parse_dataset_yaml(yaml_path: &Path, lib_index: usize) -> Result<Vec<PairedSource>> {
    let raw = std::fs::read_to_string(yaml_path)
        .with_context(|| format!("Failed to read dataset YAML {}", yaml_path.display()))?;
    let cleaned = strip_yaml_comments(&raw);
    let trimmed = cleaned.trim_start();
    let base_dir = yaml_path.parent().unwrap_or_else(|| Path::new(""));
    let entries = if trimmed.starts_with('[') || trimmed.starts_with('{') {
        parse_flow_entries(trimmed, base_dir)?
    } else {
        parse_block_entries(trimmed, base_dir)?
    };
    if entries.is_empty() {
        anyhow::bail!("Dataset YAML {} defines no libraries", yaml_path.display());
    }
    let entry = entries.get(lib_index).ok_or_else(|| {
        anyhow::anyhow!(
            "Library index {} out of range (dataset has {} libraries)",
            lib_index,
            entries.len()
        )
    })?;
    if !entry.lib_type.is_empty()
        && !matches!(
            entry.lib_type.as_str(),
            "paired-end" | "mate-pairs" | "hq-mate-pairs" | "hic"
        )
    {
        anyhow::bail!(
            "Dataset library {} has unsupported type '{}' (expected paired-end, mate-pairs, hq-mate-pairs, or hic)",
            lib_index,
            entry.lib_type
        );
    }
    if entry.left_reads.len() != entry.right_reads.len() {
        anyhow::bail!(
            "Dataset library {} has mismatched left ({}) vs right ({}) read counts",
            lib_index,
            entry.left_reads.len(),
            entry.right_reads.len()
        );
    }
    let mut sources = Vec::new();
    for (l, r) in entry.left_reads.iter().zip(entry.right_reads.iter()) {
        if l == r {
            anyhow::bail!("Paired-end files must be distinct: {}", l.display());
        }
        sources.push(PairedSource::Separate(l.clone(), r.clone()));
    }
    for p in &entry.interlaced_reads {
        sources.push(PairedSource::Interleaved(p.clone()));
    }
    if sources.is_empty() {
        anyhow::bail!(
            "Dataset library {} contains no paired/interlaced read paths",
            lib_index
        );
    }
    Ok(sources)
}

const KMER_SHARDS: usize = 64;
const REPEATED_SEG: u32 = u32::MAX;

struct KmerSegIndex {
    k: usize,
    shards: Vec<HashMap<u64, u32>>,
}

#[inline(always)]
fn kmer_shard(can: u64) -> usize {
    ((can ^ (can >> 32) ^ (can >> 17)) as usize) & (KMER_SHARDS - 1)
}

fn build_kmer_index(segments: &[Segment]) -> Option<KmerSegIndex> {
    let k = if segments
        .iter()
        .any(|s| s.seq.as_ref().is_some_and(|seq| seq.len() >= 31))
    {
        31
    } else {
        21
    };

    let mask = if k == 32 {
        u64::MAX
    } else {
        (1u64 << (2 * k)) - 1
    };
    let rc_shift = 2 * (k - 1);
    let shards: Vec<Mutex<HashMap<u64, u32>>> = (0..KMER_SHARDS)
        .map(|_| Mutex::new(HashMap::new()))
        .collect();

    segments
        .par_chunks(64)
        .enumerate()
        .for_each(|(chunk_idx, chunk)| {
            let base_idx = chunk_idx * 64;
            let mut local_bufs: [Vec<(u64, u32)>; KMER_SHARDS] =
                std::array::from_fn(|_| Vec::new());

            for (offset, seg) in chunk.iter().enumerate() {
                let seg_id = (base_idx + offset) as u32;
                let Some(ref seq) = seg.seq else {
                    continue;
                };
                if seq.len() < k {
                    continue;
                }
                let mut fwd = 0u64;
                let mut rc = 0u64;
                let mut valid = 0usize;
                for &b in seq {
                    if let Some(code) = base_to_2bit(b) {
                        let c = u64::from(code);
                        fwd = ((fwd << 2) | c) & mask;
                        rc = (rc >> 2) | ((3 - c) << rc_shift);
                        valid += 1;
                        if valid >= k {
                            let can = fwd.min(rc);
                            local_bufs[kmer_shard(can)].push((can, seg_id));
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
                let mut guard = shards[s_idx].lock().expect("kmer shard mutex poisoned");
                for (can, seg_id) in buf {
                    guard
                        .entry(can)
                        .and_modify(|v| {
                            if *v != seg_id {
                                *v = REPEATED_SEG;
                            }
                        })
                        .or_insert(seg_id);
                }
            }
        });

    let finalized: Vec<HashMap<u64, u32>> = shards
        .into_iter()
        .map(|m| m.into_inner().expect("kmer shard mutex poisoned"))
        .collect();

    let has_unique = finalized
        .iter()
        .any(|m| m.values().any(|&v| v != REPEATED_SEG));
    if !has_unique {
        None
    } else {
        Some(KmerSegIndex {
            k,
            shards: finalized,
        })
    }
}

fn map_read_segments(seq: &[u8], idx: &KmerSegIndex) -> Vec<usize> {
    let mut segs = Vec::new();
    if seq.len() < idx.k {
        return segs;
    }
    let last = seq.len() - idx.k;
    let step = (last / 8).clamp(1, 8);
    let mut push_pos = |pos: usize| {
        if let Some(km) = string_to_kmer(&seq[pos..pos + idx.k], idx.k) {
            let (can, _) = canonical_kmer_u64(km, idx.k);
            if let Some(&seg) = idx.shards[kmer_shard(can)].get(&can) {
                if seg != REPEATED_SEG {
                    let seg_usize = seg as usize;
                    if !segs.contains(&seg_usize) {
                        segs.push(seg_usize);
                    }
                }
            }
        }
    };
    for i in (0..=last).step_by(step) {
        push_pos(i);
    }
    if !last.is_multiple_of(step) {
        push_pos(last);
    }
    segs
}

fn collect_pe_links(
    graph: &mut GfaGraph,
    sources: &[PairedSource],
    kmer_idx: Option<&KmerSegIndex>,
) -> Result<(Vec<ProbRow>, usize)> {
    let n = graph.segments.len();
    let Some(idx) = kmer_idx else {
        return Ok((vec![Vec::new(); n], 0));
    };

    let mut merged: HashMap<(usize, usize), u32> = HashMap::new();
    let chunk_size = 4096usize;

    for src in sources {
        let packed = match src {
            PairedSource::Separate(r1, r2) => PackedReads::from_paired_files(r1, r2)?,
            PairedSource::Interleaved(p) => PackedReads::from_interleaved_file(p)?,
        };
        let num_pairs = packed.pe_count();
        let num_chunks = num_pairs.div_ceil(chunk_size);
        let thread_counts: Vec<HashMap<(usize, usize), u32>> = (0..num_chunks)
            .into_par_iter()
            .map(|c_idx| {
                let start = c_idx * chunk_size;
                let end = (start + chunk_size).min(num_pairs);
                let mut b1 = Vec::with_capacity(512);
                let mut b2 = Vec::with_capacity(512);
                let mut local: HashMap<(usize, usize), u32> = HashMap::new();
                for p in start..end {
                    packed.get_pair(p, &mut b1, &mut b2);
                    let segs1 = map_read_segments(&b1, idx);
                    let segs2 = map_read_segments(&b2, idx);
                    for &u in &segs1 {
                        for &v in &segs2 {
                            if u != v {
                                let pair = if u < v { (u, v) } else { (v, u) };
                                *local.entry(pair).or_insert(0) += 1;
                            }
                        }
                    }
                }
                local
            })
            .collect();

        for part in thread_counts {
            for (pair, cnt) in part {
                *merged.entry(pair).or_insert(0) += cnt;
            }
        }
    }

    let mut adj: Vec<HashMap<usize, f64>> = graph
        .links
        .iter()
        .map(|nbrs| nbrs.iter().copied().collect())
        .collect();
    let mut pe_adj: Vec<HashMap<usize, f64>> = vec![HashMap::new(); n];
    let mut pe_links_added = 0usize;

    for ((u, v), cnt) in merged {
        if cnt >= 2 {
            let w = f64::from(cnt).log2();
            *pe_adj[u].entry(v).or_insert(0.0) += w;
            *pe_adj[v].entry(u).or_insert(0.0) += w;
            *adj[u].entry(v).or_insert(0.0) += w;
            *adj[v].entry(u).or_insert(0.0) += w;
            pe_links_added += 1;
        }
    }

    let to_sorted = |maps: Vec<HashMap<usize, f64>>| -> Vec<ProbRow> {
        maps.into_iter()
            .map(|m| {
                let mut entries: Vec<(usize, f64)> = m.into_iter().collect();
                entries.sort_unstable_by_key(|&(id, _)| id);
                entries
            })
            .collect()
    };

    graph.links = to_sorted(adj);
    Ok((to_sorted(pe_adj), pe_links_added))
}

struct InitialBinning {
    sample_id: Option<String>,
    bin_labels: Vec<String>,
    unbinned_bin_id: Option<usize>,
    edge_bins: Vec<Vec<usize>>,
    edge_mult: Vec<usize>,
    bin_cov_stats: Vec<BinCovStats>,
    initial_binned_scaffolds: usize,
}

fn load_initial_binning(
    binning_path: &Path,
    graph: &GfaGraph,
    cfg: &BinSpreadConfig,
) -> Result<InitialBinning> {
    let mut reader = open_text_reader(binning_path)?;
    let mut sample_id: Option<String> = None;
    let mut saw_cami_header = false;
    let mut scaffold_lookup: HashMap<&str, usize> =
        HashMap::with_capacity(graph.scaffold_names.len());
    for (idx, name) in graph.scaffold_names.iter().enumerate() {
        scaffold_lookup.insert(name.as_str(), idx);
    }

    let mut raw_assignments: Vec<(usize, String)> = Vec::new();
    let mut bin_label_set: HashSet<String> = HashSet::new();
    let mut line = String::new();
    let mut first_data_seen = false;

    while reader.read_line(&mut line)? > 0 {
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            line.clear();
            continue;
        }

        if cfg.cami {
            if let Some(rest) = trimmed.strip_prefix("@SampleID:").or_else(|| {
                trimmed
                    .get(..10)
                    .filter(|p| p.eq_ignore_ascii_case("@sampleid:"))
                    .map(|_| &trimmed[10..])
            }) {
                sample_id = Some(rest.trim().to_string());
                line.clear();
                continue;
            }
            if trimmed.starts_with("@@") {
                saw_cami_header = true;
                line.clear();
                continue;
            }
            if trimmed.starts_with('@') {
                line.clear();
                continue;
            }
            if !saw_cami_header {
                anyhow::bail!("Invalid CAMI binning format: missing @@SEQUENCEID\\tBINID header");
            }
        }

        let mut cols = trimmed.split('\t').map(str::trim);
        let (Some(seq_id), Some(bin_label)) = (cols.next(), cols.next()) else {
            anyhow::bail!("Malformed binning row (expected 2 tab-separated columns): {trimmed}");
        };

        if !first_data_seen {
            first_data_seen = true;
            if seq_id.eq_ignore_ascii_case("@@SEQUENCEID")
                || seq_id.eq_ignore_ascii_case("contig_id")
                || seq_id.eq_ignore_ascii_case("contig")
                || seq_id.eq_ignore_ascii_case("sequence_id")
            {
                line.clear();
                continue;
            }
        }

        if let Some(&scaf_idx) = scaffold_lookup.get(seq_id) {
            raw_assignments.push((scaf_idx, bin_label.to_string()));
            if bin_label != "0" {
                bin_label_set.insert(bin_label.to_string());
            }
        }
        line.clear();
    }

    if cfg.cami && sample_id.as_deref().is_none_or(str::is_empty) {
        anyhow::bail!("CAMI format requires non-empty @SampleID: header");
    }

    if bin_label_set.is_empty() {
        anyhow::bail!(
            "No binned contigs from {} matched graph scaffolds/segments",
            binning_path.display()
        );
    }

    let mut bin_labels: Vec<String> = bin_label_set.into_iter().collect();
    bin_labels.sort();
    let add_unbinned_bin = !cfg.no_unbinned_bin && cfg.sparse_propagation;
    let unbinned_bin_id = if add_unbinned_bin {
        let id = bin_labels.len();
        bin_labels.push("0".to_string());
        Some(id)
    } else {
        None
    };

    let mut scaffold_bin: Vec<Option<usize>> = vec![None; graph.scaffold_names.len()];
    {
        let mut label_to_id: HashMap<&str, usize> = HashMap::with_capacity(bin_labels.len());
        for (id, label) in bin_labels.iter().enumerate() {
            label_to_id.insert(label.as_str(), id);
        }
        for (scaf_idx, label) in raw_assignments {
            if label != "0" {
                if let Some(&bid) = label_to_id.get(label.as_str()) {
                    scaffold_bin[scaf_idx] = Some(bid);
                }
            }
        }
    }

    let initial_binned_scaffolds = scaffold_bin.iter().filter(|b| b.is_some()).count();
    let mut edge_bin_sets: Vec<HashSet<usize>> = vec![HashSet::new(); graph.segments.len()];
    let mut edge_mult = vec![0usize; graph.segments.len()];

    for (scaf_idx, path) in graph.scaffold_paths.iter().enumerate() {
        let bin_opt = scaffold_bin[scaf_idx];
        for &e in path {
            edge_mult[e] += 1;
            if let Some(bid) = bin_opt {
                edge_bin_sets[e].insert(bid);
            }
        }
    }

    let edge_bins: Vec<Vec<usize>> = edge_bin_sets
        .into_iter()
        .map(|s| {
            let mut v: Vec<usize> = s.into_iter().collect();
            v.sort_unstable();
            v
        })
        .collect();

    let nbins = bin_labels.len();
    let mut cov_sum = vec![0.0_f64; nbins];
    let mut len_sum = vec![0usize; nbins];
    let mut m2_sum = vec![0.0_f64; nbins];
    for (e, seg) in graph.segments.iter().enumerate() {
        if edge_mult[e] == 1 && edge_bins[e].len() == 1 {
            let bid = edge_bins[e][0];
            cov_sum[bid] += seg.cov * seg.len as f64;
            len_sum[bid] += seg.len;
            m2_sum[bid] += seg.cov * seg.cov * seg.len as f64;
        }
    }

    let bin_cov_stats = (0..nbins)
        .map(|i| {
            let mean_cov = if len_sum[i] > 0 {
                cov_sum[i] / len_sum[i] as f64
            } else {
                0.0
            };
            let m2_cov = if len_sum[i] > 0 {
                m2_sum[i] / len_sum[i] as f64
            } else {
                0.0
            };
            let var = (m2_cov - mean_cov * mean_cov).max(0.0);
            BinCovStats {
                label: bin_labels[i].clone(),
                mean_cov,
                sd_cov: var.sqrt(),
                total_len: 0,
                m2_cov,
                contig_count: 0,
            }
        })
        .collect();

    Ok(InitialBinning {
        sample_id,
        bin_labels,
        unbinned_bin_id,
        edge_bins,
        edge_mult,
        bin_cov_stats,
        initial_binned_scaffolds,
    })
}

fn run_label_propagation(
    links: &[Vec<(usize, f64)>],
    origin: &[Vec<(usize, f64)>],
    alpha: &[f64],
    nonpropagating: &[bool],
    eps: f64,
    max_iter: usize,
    num_bins: usize,
) -> (Vec<Vec<(usize, f64)>>, usize, bool) {
    let n = links.len();
    let rdeg: Vec<f64> = links
        .iter()
        .map(|nbrs| {
            let w_sum: f64 = nbrs.iter().map(|&(_, w)| w).sum();
            if w_sum > 0.0 {
                1.0 / w_sum.sqrt()
            } else {
                0.0
            }
        })
        .collect();

    let rweight: Vec<f64> = links
        .iter()
        .map(|nbrs| {
            let w: f64 = nbrs.iter().map(|&(nb, lw)| lw * rdeg[nb]).sum();
            if w > 0.0 {
                1.0 / w
            } else {
                0.0
            }
        })
        .collect();

    let mut cur: Vec<Vec<(usize, f64)>> = origin.to_vec();
    let mut next: Vec<Vec<(usize, f64)>> = origin.to_vec();
    let mut iterations = 0usize;
    let mut converged = false;

    for step in 0..max_iter {
        iterations = step + 1;

        let step_results: Vec<(ProbRow, f64, f64)> = (0..n)
            .into_par_iter()
            .map(|e| {
                let a = alpha[e];
                if a == 0.0 || rweight[e] == 0.0 {
                    let prob_sum: f64 = cur[e].iter().map(|&(_, v)| v).sum();
                    return (cur[e].clone(), prob_sum, 0.0);
                }

                let mut dense = vec![0.0_f64; num_bins];
                if a < 1.0 {
                    let keep_w = 1.0 - a;
                    for &(b, p) in &origin[e] {
                        dense[b] += keep_w * p;
                    }
                }

                if !nonpropagating[e] {
                    let self_w = rweight[e] * a;
                    for &(nb, lw) in &links[e] {
                        let incoming = self_w * rdeg[nb] * lw;
                        for &(b, p) in &cur[nb] {
                            dense[b] += incoming * p;
                        }
                    }
                }

                let after_prob: f64 = dense.iter().sum();
                let mut diff = 0.0_f64;
                let mut cur_idx = 0usize;
                for (b, &nv) in dense.iter().enumerate() {
                    let mut cv = 0.0;
                    if cur_idx < cur[e].len() && cur[e][cur_idx].0 == b {
                        cv = cur[e][cur_idx].1;
                        cur_idx += 1;
                    }
                    diff += (nv - cv).abs();
                }

                let sparse: Vec<(usize, f64)> = dense
                    .into_iter()
                    .enumerate()
                    .filter(|&(_, v)| v >= 1e-6)
                    .collect();
                (sparse, after_prob, diff)
            })
            .collect();

        let mut total_after = 0.0_f64;
        let mut total_diff = 0.0_f64;
        for (e, (row, after, diff)) in step_results.into_iter().enumerate() {
            next[e] = row;
            total_after += after;
            total_diff += diff;
        }

        std::mem::swap(&mut cur, &mut next);
        if total_after == 0.0 || (total_diff / total_after) <= eps {
            converged = true;
            break;
        }
    }

    (cur, iterations, converged)
}

fn compute_sparse_alpha_mask(
    graph: &GfaGraph,
    init: &InitialBinning,
    cfg: &BinSpreadConfig,
    out_dir: &Path,
) -> Result<Vec<f64>> {
    let n = graph.segments.len();
    let mut dist = vec![usize::MAX; n];
    let mut heap: BinaryHeap<Reverse<(usize, usize)>> = BinaryHeap::new();
    let mut dilated = vec![false; n];

    for e in 0..n {
        if !init.edge_bins[e].is_empty() && init.edge_mult[e] <= 1 {
            dilated[e] = true;
            dist[e] = 0;
            heap.push(Reverse((0, e)));
        }
    }

    while let Some(Reverse((d, u))) = heap.pop() {
        if d > dist[u] {
            continue;
        }
        for &(v, _) in &graph.links[u] {
            let v_len = graph.segments[v].len;
            if v_len > cfg.length_threshold {
                continue;
            }
            let nd = d.saturating_add(v_len);
            if nd <= cfg.distance_bound && nd < dist[v] {
                dist[v] = nd;
                dilated[v] = true;
                heap.push(Reverse((nd, v)));
            }
        }
    }

    let origin_mask: Vec<Vec<(usize, f64)>> = dilated
        .iter()
        .map(|&is_b| if is_b { vec![(0, 1.0)] } else { vec![(1, 1.0)] })
        .collect();

    let mut initial_alpha = vec![1.0_f64; n];
    for (e, seg) in graph.segments.iter().enumerate() {
        let length_coef = if seg.len > 1000 {
            0.0
        } else {
            1.0 - (seg.len.max(1) as f64).ln() / 1000.0_f64.ln()
        };
        initial_alpha[e] = cfg.metaalpha + (1.0 - cfg.metaalpha) * length_coef;
    }

    let nonprop = vec![false; n];
    let (refined_mask, _, _) = run_label_propagation(
        &graph.links,
        &origin_mask,
        &initial_alpha,
        &nonprop,
        cfg.eps,
        cfg.max_iter,
        2,
    );

    let coeffs: Vec<f64> = refined_mask
        .iter()
        .map(|row| row.iter().find(|&&(b, _)| b == 0).map_or(0.0, |&(_, v)| v))
        .collect();

    let alpha_path = out_dir.join("alpha_stats.tsv");
    let mut w = BufWriter::new(File::create(&alpha_path)?);
    writeln!(w, "Id\tBinned\tLength\tInitial alpha\tDistance coeff")?;
    for (e, seg) in graph.segments.iter().enumerate() {
        let binned = !init.edge_bins[e].is_empty();
        writeln!(
            w,
            "{}\t{}\t{}\t{:.6}\t{:.6}",
            seg.name, binned, seg.len, initial_alpha[e], coeffs[e]
        )?;
    }
    w.flush()?;

    Ok(coeffs)
}

fn choose_major_bins(weights: &[(usize, f64)], allow_multiple: bool) -> Vec<usize> {
    if weights.is_empty() {
        return Vec::new();
    }
    let mut sorted = weights.to_vec();
    sorted.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));

    if !allow_multiple {
        return vec![sorted[0].0];
    }

    let total: f64 = sorted.iter().map(|&(_, w)| w).sum();
    let mut res = Vec::new();
    let mut csum = 0.0_f64;
    let mut prev_w = 0.0_f64;

    for &(bin_id, weight) in &sorted {
        if prev_w > 0.0 && weight < prev_w * 0.33 {
            break;
        }
        res.push(bin_id);
        csum += weight;
        if csum >= 0.95 * total && (weight - prev_w).abs() > 1e-12 {
            break;
        }
        prev_w = weight;
    }
    res
}

fn p_jaccard_row_pair(a: &[(usize, f64)], b: &[(usize, f64)]) -> f64 {
    let mut ia = 0usize;
    let mut ib = 0usize;
    let mut res = 0.0_f64;

    while ia < a.len() && ib < b.len() {
        let (ka, xa) = a[ia];
        let (kb, yb) = b[ib];
        if ka == kb {
            if xa * yb > 0.0 {
                let mut ja = 0usize;
                let mut jb = 0usize;
                let mut denom = 0.0_f64;
                while ja < a.len() || jb < b.len() {
                    match (a.get(ja), b.get(jb)) {
                        (Some(&(r1, v1)), Some(&(r2, v2))) if r1 == r2 => {
                            denom += (v1 * yb).max(v2 * xa);
                            ja += 1;
                            jb += 1;
                        }
                        (Some(&(r1, v1)), Some(&(r2, _))) if r1 < r2 => {
                            denom += v1 * yb;
                            ja += 1;
                        }
                        (Some(&(_, v1)), None) => {
                            denom += v1 * yb;
                            ja += 1;
                        }
                        (_, Some(&(_, v2))) => {
                            denom += v2 * xa;
                            jb += 1;
                        }
                        (None, None) => break,
                    }
                }
                if denom > 0.0 {
                    res += (xa * yb) / denom;
                }
            }
            ia += 1;
            ib += 1;
        } else if ka < kb {
            ia += 1;
        } else {
            ib += 1;
        }
    }
    res
}

fn write_bin_dist_tsv(
    out_dir: &Path,
    bin_labels: &[String],
    scaffold_weights: &[Vec<(usize, f64)>],
) -> Result<()> {
    let nbins = bin_labels.len();
    let mut by_bin: Vec<Vec<(usize, f64)>> = vec![Vec::new(); nbins];
    for (row_idx, weights) in scaffold_weights.iter().enumerate() {
        for &(b, w) in weights {
            if b < nbins && w > 0.0 {
                by_bin[b].push((row_idx, w));
            }
        }
    }

    let mut dist = vec![vec![0.0_f64; nbins]; nbins];
    for i in 0..nbins {
        dist[i][i] = 1.0;
        let row_i = &by_bin[i];
        let cols: Vec<(usize, f64)> = ((i + 1)..nbins)
            .into_par_iter()
            .map(|j| (j, p_jaccard_row_pair(row_i, &by_bin[j])))
            .collect();
        for (j, val) in cols {
            dist[i][j] = val;
            dist[j][i] = val;
        }
    }

    let mut w = BufWriter::new(File::create(out_dir.join("bin_dist.tsv"))?);
    for label in bin_labels {
        write!(w, "\t{label}")?;
    }
    writeln!(w)?;
    for (i, label) in bin_labels.iter().enumerate() {
        write!(w, "{label}")?;
        for &val in &dist[i] {
            write!(w, "\t{val:.6}")?;
        }
        writeln!(w)?;
    }
    w.flush()?;
    Ok(())
}

fn write_links_tsv(path: &Path, segments: &[Segment], links: &[ProbRow]) -> Result<()> {
    let mut w = BufWriter::new(File::create(path)?);
    writeln!(
        w,
        "FirstId\tSecondId\tWeight\tFirstLength\tFirstCov\tSecondLength\tSecondCov"
    )?;
    for (u, nbrs) in links.iter().enumerate() {
        let su = &segments[u];
        for &(v, weight) in nbrs {
            let sv = &segments[v];
            writeln!(
                w,
                "{}\t{}\t{weight:.6}\t{}\t{:.3}\t{}\t{:.3}",
                su.name, sv.name, su.len, su.cov, sv.len, sv.cov
            )?;
        }
    }
    w.flush()?;
    Ok(())
}

fn sanitize_bin_filename(label: &str) -> String {
    let mapped: String = label
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || matches!(c, '_' | '-' | '.') {
                c
            } else {
                '_'
            }
        })
        .collect();
    let trimmed = mapped.trim_start_matches('.');
    if trimmed.is_empty() || trimmed.contains("..") {
        "bin".to_string()
    } else {
        trimmed.to_string()
    }
}

fn build_safe_bin_filenames(bin_labels: &[String]) -> Vec<String> {
    let mut used: HashSet<String> = HashSet::with_capacity(bin_labels.len() + 1);
    used.insert("unbinned".to_string());
    bin_labels
        .iter()
        .enumerate()
        .map(|(bid, label)| {
            let base = sanitize_bin_filename(label);
            let candidate = if !used.contains(&base) {
                base
            } else {
                format!("{base}_{bid}")
            };
            used.insert(candidate.clone());
            candidate
        })
        .collect()
}

struct SeqStream {
    reader: BufReader<Box<dyn Read + Send>>,
    pending_header: Option<Vec<u8>>,
}

impl SeqStream {
    fn open(path: &Path) -> Result<Self> {
        let file =
            File::open(path).with_context(|| format!("Failed to open {}", path.display()))?;
        let is_gz = path
            .extension()
            .is_some_and(|ext| ext.eq_ignore_ascii_case("gz"));
        let inner: Box<dyn Read + Send> = if is_gz {
            Box::new(MultiGzDecoder::new(file))
        } else {
            Box::new(file)
        };
        Ok(Self {
            reader: BufReader::with_capacity(512 * 1024, inner),
            pending_header: None,
        })
    }

    fn next_record(&mut self) -> Result<Option<FastqRecord>> {
        let mut line = Vec::with_capacity(256);
        let header = if let Some(h) = self.pending_header.take() {
            h
        } else {
            loop {
                line.clear();
                if self.reader.read_until(b'\n', &mut line)? == 0 {
                    return Ok(None);
                }
                while line.ends_with(b"\n") || line.ends_with(b"\r") {
                    line.pop();
                }
                if !line.is_empty() {
                    break line.clone();
                }
            }
        };

        if header.starts_with(b"@") {
            let mut seq = Vec::with_capacity(256);
            if self.reader.read_until(b'\n', &mut seq)? == 0 {
                anyhow::bail!(
                    "Truncated FASTQ sequence for {}",
                    String::from_utf8_lossy(&header)
                );
            }
            while seq.ends_with(b"\n") || seq.ends_with(b"\r") {
                seq.pop();
            }
            let mut sep = Vec::with_capacity(64);
            if self.reader.read_until(b'\n', &mut sep)? == 0 {
                anyhow::bail!(
                    "Truncated FASTQ separator for {}",
                    String::from_utf8_lossy(&header)
                );
            }
            let mut qual = Vec::with_capacity(seq.len());
            if self.reader.read_until(b'\n', &mut qual)? == 0 {
                anyhow::bail!(
                    "Truncated FASTQ quality for {}",
                    String::from_utf8_lossy(&header)
                );
            }
            while qual.ends_with(b"\n") || qual.ends_with(b"\r") {
                qual.pop();
            }
            if seq.len() != qual.len() {
                anyhow::bail!(
                    "Malformed FASTQ '{}': seq len {} != qual len {}",
                    String::from_utf8_lossy(&header),
                    seq.len(),
                    qual.len()
                );
            }
            Ok(Some(FastqRecord {
                id: header,
                seq,
                qual,
            }))
        } else if header.starts_with(b">") {
            let mut fq_id = header;
            fq_id[0] = b'@';
            let mut seq = Vec::with_capacity(256);
            loop {
                line.clear();
                if self.reader.read_until(b'\n', &mut line)? == 0 {
                    break;
                }
                while line.ends_with(b"\n") || line.ends_with(b"\r") {
                    line.pop();
                }
                if line.starts_with(b">") {
                    self.pending_header = Some(line);
                    break;
                }
                if !line.is_empty() {
                    seq.extend_from_slice(&line);
                }
            }
            let qual = vec![b'I'; seq.len()];
            Ok(Some(FastqRecord {
                id: fq_id,
                seq,
                qual,
            }))
        } else {
            anyhow::bail!(
                "Unrecognized read record header: {}",
                String::from_utf8_lossy(&header)
            );
        }
    }
}

struct BinPairWriters {
    out_dir: PathBuf,
    safe_names: Vec<String>,
    opened_once: Vec<bool>,
    cache: Vec<(usize, BufWriter<File>, BufWriter<File>)>,
    unbinned_1: Box<dyn Write>,
    unbinned_2: Box<dyn Write>,
}

impl BinPairWriters {
    const MAX_OPEN: usize = 128;

    fn new(out_dir: &Path, bin_labels: &[String]) -> Result<Self> {
        let safe_names = build_safe_bin_filenames(bin_labels);
        let unbinned_1 = open_fastq_writer(out_dir.join("unbinned_1.fastq"))?;
        let unbinned_2 = open_fastq_writer(out_dir.join("unbinned_2.fastq"))?;
        Ok(Self {
            out_dir: out_dir.to_path_buf(),
            opened_once: vec![false; safe_names.len()],
            safe_names,
            cache: Vec::with_capacity(Self::MAX_OPEN),
            unbinned_1,
            unbinned_2,
        })
    }

    fn write_pair(
        &mut self,
        bin_id: Option<usize>,
        r1: &FastqRecord,
        r2: &FastqRecord,
    ) -> Result<()> {
        let Some(bid) = bin_id else {
            write_fastq_record(&mut self.unbinned_1, r1)?;
            write_fastq_record(&mut self.unbinned_2, r2)?;
            return Ok(());
        };

        if let Some(pos) = self.cache.iter().position(|(id, _, _)| *id == bid) {
            let entry = &mut self.cache[pos];
            write_fastq_record(&mut entry.1, r1)?;
            write_fastq_record(&mut entry.2, r2)?;
            return Ok(());
        }

        if self.cache.len() >= Self::MAX_OPEN {
            let (_, mut w1, mut w2) = self.cache.remove(0);
            w1.flush()?;
            w2.flush()?;
        }

        let name = &self.safe_names[bid];
        let p1 = self.out_dir.join(format!("{name}_1.fastq"));
        let p2 = self.out_dir.join(format!("{name}_2.fastq"));
        let append = self.opened_once[bid];
        let mut opts = OpenOptions::new();
        opts.create(true).write(true);
        if append {
            opts.append(true);
        } else {
            opts.truncate(true);
        }
        let mut w1 = BufWriter::with_capacity(64 * 1024, opts.open(&p1)?);
        let mut w2 = BufWriter::with_capacity(64 * 1024, opts.open(&p2)?);
        self.opened_once[bid] = true;
        write_fastq_record(&mut w1, r1)?;
        write_fastq_record(&mut w2, r2)?;
        self.cache.push((bid, w1, w2));
        Ok(())
    }

    fn flush_all(mut self) -> Result<()> {
        self.unbinned_1.flush()?;
        self.unbinned_2.flush()?;
        for (_, mut w1, mut w2) in self.cache {
            w1.flush()?;
            w2.flush()?;
        }
        Ok(())
    }
}

fn assign_segments_weights(
    segs: &[usize],
    graph: &GfaGraph,
    refined_edge_bins: &[Vec<usize>],
    soft_edges: &[Vec<(usize, f64)>],
    cfg: &BinSpreadConfig,
    min_weight: f64,
) -> Vec<(usize, f64)> {
    let mut binned_len = 0usize;
    let mut acc: HashMap<usize, f64> = HashMap::new();
    for &e in segs {
        if refined_edge_bins[e].is_empty() {
            continue;
        }
        let e_len = graph.segments[e].len;
        match cfg.strategy {
            AssignStrategy::MajorityLength => {
                for &b in &refined_edge_bins[e] {
                    *acc.entry(b).or_insert(0.0) += e_len as f64;
                    binned_len += e_len;
                }
            }
            AssignStrategy::MaxLikelihood => {
                for &b in &refined_edge_bins[e] {
                    let p = soft_edges[e]
                        .iter()
                        .find(|&&(id, _)| id == b)
                        .map_or(0.0, |&(_, v)| v);
                    *acc.entry(b).or_insert(0.0) += e_len as f64 * p;
                }
                binned_len += e_len;
            }
        }
    }
    if binned_len == 0 {
        return Vec::new();
    }
    let inv = 1.0 / binned_len as f64;
    let mut weights: Vec<(usize, f64)> = acc
        .into_iter()
        .map(|(b, w)| (b, w * inv))
        .filter(|&(_, w)| {
            w >= min_weight
                && (cfg.strategy != AssignStrategy::MaxLikelihood || w > cfg.mle_threshold)
        })
        .collect();
    weights.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    weights
}

enum PairReader {
    Separate(SeqStream, SeqStream, PathBuf, PathBuf),
    Interleaved(SeqStream, PathBuf),
}

impl PairReader {
    fn open(src: &PairedSource) -> Result<Self> {
        match src {
            PairedSource::Separate(r1, r2) => Ok(Self::Separate(
                SeqStream::open(r1)?,
                SeqStream::open(r2)?,
                r1.clone(),
                r2.clone(),
            )),
            PairedSource::Interleaved(p) => Ok(Self::Interleaved(SeqStream::open(p)?, p.clone())),
        }
    }

    fn next_pair(&mut self) -> Result<Option<(FastqRecord, FastqRecord)>> {
        match self {
            Self::Separate(s1, s2, r1, r2) => match (s1.next_record()?, s2.next_record()?) {
                (Some(a), Some(b)) => Ok(Some((a, b))),
                (None, None) => Ok(None),
                _ => anyhow::bail!(
                    "Mismatched read counts between {} and {}",
                    r1.display(),
                    r2.display()
                ),
            },
            Self::Interleaved(s, p) => match (s.next_record()?, s.next_record()?) {
                (Some(a), Some(b)) => Ok(Some((a, b))),
                (None, None) => Ok(None),
                _ => anyhow::bail!("Odd number of records in interleaved file {}", p.display()),
            },
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn split_paired_reads_by_bin(
    out_dir: &Path,
    sources: &[PairedSource],
    kmer_idx: Option<&KmerSegIndex>,
    graph: &GfaGraph,
    init: &InitialBinning,
    refined_edge_bins: &[Vec<usize>],
    soft_edges: &[Vec<(usize, f64)>],
    cfg: &BinSpreadConfig,
) -> Result<(usize, usize)> {
    let mut writers = BinPairWriters::new(out_dir, &init.bin_labels)?;
    let mut binned_pairs = 0usize;
    let mut unbinned_pairs = 0usize;
    const BATCH: usize = 4096;

    for src in sources {
        let mut reader = PairReader::open(src)?;
        loop {
            let mut batch = Vec::with_capacity(BATCH);
            for _ in 0..BATCH {
                match reader.next_pair()? {
                    Some(pair) => batch.push(pair),
                    None => break,
                }
            }
            if batch.is_empty() {
                break;
            }
            let assigned: Vec<Vec<usize>> = batch
                .par_iter()
                .map(|(rec1, rec2)| {
                    classify_read_pair(
                        &rec1.seq,
                        &rec2.seq,
                        kmer_idx,
                        graph,
                        init,
                        refined_edge_bins,
                        soft_edges,
                        cfg,
                    )
                })
                .collect();
            for ((rec1, rec2), bins) in batch.into_iter().zip(assigned) {
                if bins.is_empty() {
                    writers.write_pair(None, &rec1, &rec2)?;
                    unbinned_pairs += 1;
                } else {
                    for bid in bins {
                        writers.write_pair(Some(bid), &rec1, &rec2)?;
                    }
                    binned_pairs += 1;
                }
            }
        }
    }

    writers.flush_all()?;
    Ok((binned_pairs, unbinned_pairs))
}

#[allow(clippy::too_many_arguments)]
fn classify_read_pair(
    seq1: &[u8],
    seq2: &[u8],
    kmer_idx: Option<&KmerSegIndex>,
    graph: &GfaGraph,
    init: &InitialBinning,
    refined_edge_bins: &[Vec<usize>],
    soft_edges: &[Vec<(usize, f64)>],
    cfg: &BinSpreadConfig,
) -> Vec<usize> {
    let Some(idx) = kmer_idx else {
        return Vec::new();
    };
    let s1 = map_read_segments(seq1, idx);
    let s2 = map_read_segments(seq2, idx);
    if s1.is_empty() || s2.is_empty() {
        return Vec::new();
    }
    let w1 = assign_segments_weights(
        &s1,
        graph,
        refined_edge_bins,
        soft_edges,
        cfg,
        cfg.bin_weight_threshold,
    );
    let w2 = assign_segments_weights(
        &s2,
        graph,
        refined_edge_bins,
        soft_edges,
        cfg,
        cfg.bin_weight_threshold,
    );
    let mut combined = Vec::new();
    for bid in choose_major_bins(&w1, cfg.allow_multiple)
        .into_iter()
        .chain(choose_major_bins(&w2, cfg.allow_multiple))
    {
        if init.unbinned_bin_id != Some(bid) && !combined.contains(&bid) {
            combined.push(bid);
        }
    }
    combined
}

pub fn run_binspreader(
    gfa_path: &Path,
    binning_path: &Path,
    out_dir: &Path,
    cfg: &BinSpreadConfig,
) -> Result<BinSpreadSummary> {
    cfg.validate()?;
    std::fs::create_dir_all(out_dir)
        .with_context(|| format!("Failed to create output dir {}", out_dir.display()))?;

    let paired_sources = if let Some(ref yaml) = cfg.dataset {
        parse_dataset_yaml(yaml, cfg.lib_index.unwrap_or(0))?
    } else if let Some((ref r1, ref r2)) = cfg.paired_reads {
        vec![PairedSource::Separate(r1.clone(), r2.clone())]
    } else {
        Vec::new()
    };

    let mut graph = parse_gfa_and_paths(gfa_path, cfg.paths_file.as_deref())?;
    let kmer_idx = if !paired_sources.is_empty() {
        build_kmer_index(&graph.segments)
    } else {
        None
    };
    let (pe_links, pe_links_added) = if !paired_sources.is_empty() {
        collect_pe_links(&mut graph, &paired_sources, kmer_idx.as_ref())?
    } else {
        (Vec::new(), 0)
    };

    let mut init = load_initial_binning(binning_path, &graph, cfg)?;
    let n = graph.segments.len();
    let num_bins = init.bin_labels.len();

    let distance_coeffs = if cfg.refiner == RefinerMode::Correction && cfg.sparse_propagation {
        Some(compute_sparse_alpha_mask(&graph, &init, cfg, out_dir)?)
    } else {
        None
    };

    let mut origin_probs: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
    let mut alpha = vec![1.0_f64; n];
    let mut nonpropagating = vec![false; n];

    for (e, seg) in graph.segments.iter().enumerate() {
        let bins = &init.edge_bins[e];
        let is_binned = !bins.is_empty();
        let is_rep = init.edge_mult[e] > 1;
        let is_long = seg.len >= cfg.length_threshold;

        if is_binned {
            let p = 1.0 / bins.len() as f64;
            origin_probs[e] = bins.iter().map(|&b| (b, p)).collect();
        } else if let Some(ub) = init.unbinned_bin_id {
            if is_long {
                origin_probs[e] = vec![(ub, 1.0)];
                nonpropagating[e] = true;
            }
        }

        alpha[e] = match cfg.refiner {
            RefinerMode::Propagation => {
                if is_binned && !is_rep {
                    0.0
                } else {
                    1.0
                }
            }
            RefinerMode::Correction => {
                if is_binned && !is_rep {
                    let length_coef = if seg.len > 1000 {
                        0.0
                    } else {
                        1.0 - (seg.len.max(1) as f64).ln() / 1000.0_f64.ln()
                    };
                    let d_coef = distance_coeffs.as_ref().map_or(1.0, |c| c[e]);
                    (cfg.labeled_alpha + (1.0 - cfg.labeled_alpha) * length_coef) * d_coef
                } else {
                    1.0
                }
            }
        };
    }

    let (soft_edges, iterations, converged) = run_label_propagation(
        &graph.links,
        &origin_probs,
        &alpha,
        &nonpropagating,
        cfg.eps,
        cfg.max_iter,
        num_bins,
    );

    let mut refined_edge_bins: Vec<Vec<usize>> = vec![Vec::new(); n];
    for (e, probs) in soft_edges.iter().enumerate() {
        match cfg.strategy {
            AssignStrategy::MajorityLength => {
                let max_p = probs.iter().map(|&(_, p)| p).fold(0.0_f64, f64::max);
                if max_p > 0.0 {
                    refined_edge_bins[e] = probs
                        .iter()
                        .filter(|&&(_, p)| (p - max_p).abs() <= 1e-12)
                        .map(|&(b, _)| b)
                        .collect();
                }
            }
            AssignStrategy::MaxLikelihood => {
                let mut is_unbinned = false;
                let mut kept = Vec::new();
                for &(b, p) in probs {
                    if p <= cfg.mle_threshold {
                        continue;
                    }
                    if init.unbinned_bin_id == Some(b) && p > 0.5 {
                        is_unbinned = true;
                    }
                    kept.push(b);
                }
                if !is_unbinned {
                    refined_edge_bins[e] = kept;
                }
            }
        }
    }

    let num_scaf = graph.scaffold_names.len();
    let mut scaffold_weights: Vec<Vec<(usize, f64)>> = Vec::with_capacity(num_scaf);
    let mut scaffold_lengths: Vec<usize> = Vec::with_capacity(num_scaf);

    for path in &graph.scaffold_paths {
        let scaf_len: usize = path.iter().map(|&e| graph.segments[e].len).sum();
        scaffold_lengths.push(scaf_len);
        scaffold_weights.push(assign_segments_weights(
            path,
            &graph,
            &refined_edge_bins,
            &soft_edges,
            cfg,
            0.0,
        ));
    }

    let mut order: Vec<usize> = (0..num_scaf).collect();
    order.sort_by(|&a, &b| {
        scaffold_lengths[b]
            .cmp(&scaffold_lengths[a])
            .then_with(|| graph.scaffold_names[a].cmp(&graph.scaffold_names[b]))
    });

    let mut out_binning = BufWriter::new(File::create(out_dir.join("binning.tsv"))?);
    if cfg.cami {
        writeln!(out_binning, "@Version:0.9.0")?;
        writeln!(
            out_binning,
            "@SampleID:{}",
            init.sample_id.as_deref().unwrap_or("sample")
        )?;
        writeln!(out_binning, "@@SEQUENCEID\tBINID")?;
    }

    let mut out_weights = BufWriter::new(File::create(out_dir.join("bin_weights.tsv"))?);
    let mut final_binned_scaffolds = 0usize;

    for &idx in &order {
        let scaf_name = &graph.scaffold_names[idx];
        let weights = &scaffold_weights[idx];
        let chosen = choose_major_bins(weights, cfg.allow_multiple);

        let is_unbinned = chosen.is_empty() || init.bin_labels[chosen[0]] == "0";
        if is_unbinned {
            if cfg.zero_bin {
                writeln!(out_binning, "{scaf_name}\t0")?;
            }
        } else {
            final_binned_scaffolds += 1;
            for &bid in &chosen {
                init.bin_cov_stats[bid].contig_count += 1;
                init.bin_cov_stats[bid].total_len += scaffold_lengths[idx];
            }
            if cfg.tall_multi {
                for &bid in &chosen {
                    writeln!(out_binning, "{scaf_name}\t{}", init.bin_labels[bid])?;
                }
            } else {
                write!(out_binning, "{scaf_name}")?;
                for &bid in &chosen {
                    write!(out_binning, "\t{}", init.bin_labels[bid])?;
                }
                writeln!(out_binning)?;
            }
        }

        write!(out_weights, "{scaf_name}\tnz: {}", weights.len())?;
        for &(bid, w) in weights {
            write!(out_weights, "\t{}:{w:.6}", init.bin_labels[bid])?;
        }
        writeln!(out_weights)?;
    }
    out_binning.flush()?;
    out_weights.flush()?;

    let mut out_edges = BufWriter::new(File::create(out_dir.join("edge_weights.tsv"))?);
    writeln!(
        out_edges,
        "# edge_id\tlength\tcoverage\tbinned\trepetitive\tedge_probs"
    )?;
    for (e, seg) in graph.segments.iter().enumerate() {
        let mut probs = soft_edges[e].clone();
        probs.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
        write!(
            out_edges,
            "{}\t{}\t{:.3}\t{}\t{}\tnz: {}",
            seg.name,
            seg.len,
            seg.cov,
            !init.edge_bins[e].is_empty(),
            init.edge_mult[e] > 1,
            probs.len()
        )?;
        for &(bid, p) in &probs {
            write!(out_edges, "\t{}:{p:.3}", init.bin_labels[bid])?;
        }
        writeln!(out_edges)?;
    }
    out_edges.flush()?;

    let mut out_stats = BufWriter::new(File::create(out_dir.join("bin_stats.tsv"))?);
    writeln!(
        out_stats,
        "bin\tcontigs\ttotal_length\tcoverage_mean\tcov_sd\tcoverage_m2"
    )?;
    for st in &init.bin_cov_stats {
        writeln!(
            out_stats,
            "{}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}",
            st.label, st.contig_count, st.total_len, st.mean_cov, st.sd_cov, st.m2_cov
        )?;
    }
    out_stats.flush()?;

    if cfg.bin_dist {
        write_bin_dist_tsv(out_dir, &init.bin_labels, &scaffold_weights)?;
    }

    if cfg.debug {
        let empty_pe = vec![Vec::new(); n];
        let pe_ref = if pe_links.is_empty() {
            &empty_pe
        } else {
            &pe_links
        };
        write_links_tsv(&out_dir.join("pe_links.tsv"), &graph.segments, pe_ref)?;
        write_links_tsv(
            &out_dir.join("graph_links.tsv"),
            &graph.segments,
            &graph.links,
        )?;
    }

    let (split_reads_binned, split_reads_unbinned) = if cfg.split_reads {
        split_paired_reads_by_bin(
            out_dir,
            &paired_sources,
            kmer_idx.as_ref(),
            &graph,
            &init,
            &refined_edge_bins,
            &soft_edges,
            cfg,
        )?
    } else {
        (0, 0)
    };

    Ok(BinSpreadSummary {
        total_segments: n,
        total_scaffolds: num_scaf,
        total_bins: num_bins,
        initial_binned_scaffolds: init.initial_binned_scaffolds,
        final_binned_scaffolds,
        pe_links_added,
        split_reads_binned,
        split_reads_unbinned,
        iterations,
        converged,
        output_dir: out_dir.to_path_buf(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn temp_dir(tag: &str) -> PathBuf {
        let dir =
            std::env::temp_dir().join(format!("spades_binspread_{tag}_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        dir
    }

    #[test]
    fn test_binspread_propagates_to_unbinned_short_contig() {
        let dir = temp_dir("unit_prop");
        let gfa = dir.join("graph.gfa");
        let bins = dir.join("bins.tsv");
        let out = dir.join("out");

        std::fs::write(
            &gfa,
            "H\tVN:Z:1.1\n\
             S\te1\t*\tLN:i:5000\tdp:f:20.0\n\
             S\te2\t*\tLN:i:150\tdp:f:19.0\n\
             S\te3\t*\tLN:i:4000\tdp:f:40.0\n\
             L\te1\t+\te2\t+\t30M\n",
        )
        .unwrap();
        std::fs::write(&bins, "e1\tbinA\ne3\tbinB\n").unwrap();

        let summary = run_binspreader(&gfa, &bins, &out, &BinSpreadConfig::default()).unwrap();
        assert!(summary.converged);
        assert_eq!(summary.initial_binned_scaffolds, 2);
        assert_eq!(summary.final_binned_scaffolds, 3);

        let result = std::fs::read_to_string(out.join("binning.tsv")).unwrap();
        assert!(result.contains("e2\tbinA"));
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_binspread_rejects_invalid_eps() {
        let cfg = BinSpreadConfig {
            eps: 0.0,
            ..Default::default()
        };
        assert!(cfg.validate().is_err());
    }

    #[test]
    fn test_binspread_rejects_invalid_flags_and_sanitizes_filenames() {
        assert!(BinSpreadConfig {
            split_reads: true,
            ..Default::default()
        }
        .validate()
        .is_err());

        assert!(BinSpreadConfig {
            bin_weight_threshold: 1.5,
            ..Default::default()
        }
        .validate()
        .is_err());

        assert!(BinSpreadConfig {
            lib_index: Some(0),
            ..Default::default()
        }
        .validate()
        .is_err());

        assert_eq!(sanitize_bin_filename("../../evil/bin"), "bin");
        assert_eq!(sanitize_bin_filename("bin/a b"), "bin_a_b");
        let names = build_safe_bin_filenames(&[
            "bin/a".to_string(),
            "bin_a".to_string(),
            "unbinned".to_string(),
        ]);
        assert_eq!(names, vec!["bin_a", "bin_a_1", "unbinned_2"]);
    }

    #[test]
    fn test_parse_dataset_yaml_flow_and_block() {
        let dir = temp_dir("yaml");
        let flow = dir.join("flow.yaml");
        std::fs::write(
            &flow,
            r#"[
              {
                orientation: "fr",
                type: "paired-end",
                left reads: [ "sub/r1.fq.gz" ],
                right reads: [ "sub/r2.fq.gz" ]
              },
              {
                orientation: "fr",
                type: "paired-end",
                left reads: [ "hic_1.fq" ],
                right reads: [ "hic_2.fq" ]
              }
            ]"#,
        )
        .unwrap();
        let srcs = parse_dataset_yaml(&flow, 1).unwrap();
        assert_eq!(
            srcs,
            vec![PairedSource::Separate(
                dir.join("hic_1.fq"),
                dir.join("hic_2.fq")
            )]
        );

        let block = dir.join("block.yaml");
        std::fs::write(
            &block,
            "- type: paired-end\n  left reads:\n    - a_1.fq\n  right reads:\n    - a_2.fq\n",
        )
        .unwrap();
        let bsrcs = parse_dataset_yaml(&block, 0).unwrap();
        assert_eq!(
            bsrcs,
            vec![PairedSource::Separate(
                dir.join("a_1.fq"),
                dir.join("a_2.fq")
            )]
        );
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_bandage_paths_multiline_and_rc_skip() {
        let dir = temp_dir("bandage");
        let gfa = dir.join("g.gfa");
        let paths = dir.join("g.paths");
        std::fs::write(
            &gfa,
            "S\ts1\t*\tLN:i:1000\nS\ts2\t*\tLN:i:500\nS\ts3\t*\tLN:i:500\n",
        )
        .unwrap();
        std::fs::write(&paths, "scaf1\ns1+,s2+;\ns3+\nscaf1'\ns3-,s2-;\ns1-\n").unwrap();
        let graph = parse_gfa_and_paths(&gfa, Some(&paths)).unwrap();
        assert_eq!(graph.scaffold_names, vec!["scaf1"]);
        assert_eq!(graph.scaffold_paths, vec![vec![0, 1, 2]]);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_kmer_seg_index_rolling_rc_and_repeat_masking() {
        let shared = b"AAACCCGGGTTTATACGTACGTACGTACGTACG"; // 33bp >= 31
        let uniq_a = b"TGACTGACTGACTGACTGACTGACTGACTGACT";
        let uniq_b = b"GCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAG";

        let mut seq0 = Vec::new();
        seq0.extend_from_slice(uniq_a);
        seq0.push(b'N');
        seq0.extend_from_slice(shared);

        let mut seq1 = Vec::new();
        seq1.extend_from_slice(shared);
        seq1.extend_from_slice(uniq_b);

        let segments = vec![
            Segment {
                name: "s0".to_string(),
                len: seq0.len(),
                cov: 10.0,
                seq: Some(seq0),
            },
            Segment {
                name: "s1".to_string(),
                len: seq1.len(),
                cov: 10.0,
                seq: Some(seq1),
            },
        ];

        let idx = build_kmer_index(&segments).expect("index should be built");
        assert_eq!(idx.k, 31);
        assert!(map_read_segments(shared, &idx).is_empty());
        assert_eq!(map_read_segments(uniq_a, &idx), vec![0]);
        let rc_b = crate::dna::revcomp_bytes(uniq_b);
        assert_eq!(map_read_segments(&rc_b, &idx), vec![1]);
    }
}
