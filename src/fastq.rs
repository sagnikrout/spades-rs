use crate::qc::FastqRecord;
use anyhow::{Context, Result};
use flate2::read::MultiGzDecoder;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

pub fn open_text_reader(path: &Path) -> Result<BufReader<Box<dyn Read + Send>>> {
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

pub fn clean_read_name(raw_id: &[u8]) -> String {
    let s = std::str::from_utf8(raw_id).unwrap_or("read");
    s.trim_start_matches(['@', '>'])
        .split_ascii_whitespace()
        .next()
        .filter(|tok| !tok.is_empty())
        .unwrap_or("read")
        .to_string()
}

pub struct SeqStream {
    reader: BufReader<Box<dyn Read + Send>>,
    pending_header: Option<Vec<u8>>,
}

impl SeqStream {
    pub fn open(path: &Path) -> Result<Self> {
        Ok(Self {
            reader: open_text_reader(path)?,
            pending_header: None,
        })
    }

    pub fn next_record(&mut self) -> Result<Option<FastqRecord>> {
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

#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum PhredEncoding {
    Phred33,

    Phred64,
}

impl PhredEncoding {
    #[inline(always)]
    pub fn offset(&self) -> u8 {
        match self {
            Self::Phred33 => 33,
            Self::Phred64 => 64,
        }
    }
}

pub fn detect_phred_offset(qualities: &[u8]) -> PhredEncoding {
    let mut min_q = 255u8;
    let mut max_q = 0u8;

    for &q in qualities {
        if q >= 33 {
            min_q = min_q.min(q);
            max_q = max_q.max(q);
        }
    }

    if min_q < 59 {
        PhredEncoding::Phred33
    } else if max_q > 74 {
        PhredEncoding::Phred64
    } else {
        PhredEncoding::Phred33
    }
}

#[derive(Clone, Debug)]
pub struct QualityFilterConfig {
    pub min_quality: u8,

    pub min_read_len: usize,

    pub max_ns: usize,

    pub phred_override: Option<PhredEncoding>,
}

impl Default for QualityFilterConfig {
    fn default() -> Self {
        Self {
            min_quality: 10,
            min_read_len: 30,
            max_ns: 3,
            phred_override: None,
        }
    }
}

#[derive(Clone, Debug)]
pub struct LinkedReadRecord {
    pub barcode: Option<u64>,

    pub seq: Vec<u8>,
}

pub fn extract_barcode_from_header(header: &[u8]) -> Option<u64> {
    let header_str = std::str::from_utf8(header).ok()?;
    for token in header_str.split_whitespace() {
        if let Some(bc_str) = token.strip_prefix("BX:Z:") {
            return encode_barcode_str(bc_str);
        }
        if let Some(bc_str) = token.strip_prefix("BC:Z:") {
            return encode_barcode_str(bc_str);
        }
    }

    if let Some(pos) = header_str.find('#') {
        let tail = header_str[pos + 1..]
            .split_whitespace()
            .next()
            .unwrap_or("");
        let bc_str = tail.split('/').next().unwrap_or(tail);
        return encode_barcode_str(bc_str);
    }
    None
}

fn encode_barcode_str(bc_str: &str) -> Option<u64> {
    let clean_str = bc_str.trim();

    let clean_str = if let Some(idx) = clean_str.rfind('-') {
        let suffix = &clean_str[idx + 1..];
        if !suffix.is_empty() && suffix.bytes().all(|b| b.is_ascii_digit()) {
            &clean_str[..idx]
        } else {
            clean_str
        }
    } else {
        clean_str
    };
    if clean_str.is_empty() {
        return None;
    }
    if clean_str.len() <= 32
        && clean_str
            .bytes()
            .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't'))
    {
        let mut val = 0u64;
        for b in clean_str.bytes() {
            let two_bit = match b {
                b'A' | b'a' => 0u64,
                b'C' | b'c' => 1u64,
                b'G' | b'g' => 2u64,
                b'T' | b't' => 3u64,
                _ => return None,
            };
            val = (val << 2) | two_bit;
        }
        Some(val)
    } else {
        let mut hash = 0xcbf29ce484222325u64;
        for b in clean_str.bytes() {
            hash ^= b as u64;
            hash = hash.wrapping_mul(0x100000001b3);
        }
        Some(hash)
    }
}

pub fn parse_reads_from_file<P: AsRef<Path>>(path: P) -> Result<Vec<Vec<u8>>> {
    parse_reads_with_quality(path, None)
}

pub fn parse_reads_with_quality<P: AsRef<Path>>(
    path: P,
    filter: Option<&QualityFilterConfig>,
) -> Result<Vec<Vec<u8>>> {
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

    let mut buf_reader = BufReader::with_capacity(512 * 1024, reader);
    let mut sequences = Vec::with_capacity(100_000);

    let mut first_byte = [0u8; 1];
    loop {
        let n = buf_reader.read(&mut first_byte)?;
        if n == 0 {
            return Ok(sequences);
        }
        if !first_byte[0].is_ascii_whitespace() {
            break;
        }
    }

    let is_fastq = match first_byte[0] {
        b'@' => true,
        b'>' => false,
        other => anyhow::bail!(
            "Malformed FASTQ/FASTA file {:?}: expected '@' or '>' header, found {:?}",
            path,
            other as char
        ),
    };

    if is_fastq {
        let mut header = Vec::with_capacity(512);
        let mut seq_buf = Vec::with_capacity(512);
        let mut qual_buf = Vec::with_capacity(512);
        let mut sep = Vec::with_capacity(128);

        buf_reader.read_until(b'\n', &mut header)?;

        let phred_override = filter.and_then(|cfg| cfg.phred_override);
        let mut phred_offset = phred_override.map(|p| p.offset()).unwrap_or(33);
        let mut phred_detected = phred_override.is_some();
        let mut buffered_early_reads: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
        let mut sample_qualities: Vec<u8> = Vec::new();

        let process_record = |seq: &[u8],
                              qual: &[u8],
                              offset: u8,
                              cfg: &QualityFilterConfig,
                              out: &mut Vec<Vec<u8>>| {
            if seq.is_empty() {
                return;
            }
            let mut valid_len = seq.len();
            while valid_len > 0 {
                let q_char = qual[valid_len - 1];
                let q_score = q_char.saturating_sub(offset);
                if q_score >= cfg.min_quality {
                    break;
                }
                valid_len -= 1;
            }
            if valid_len >= cfg.min_read_len {
                let n_count = seq[..valid_len]
                    .iter()
                    .filter(|&&b| b == b'N' || b == b'n')
                    .count();
                if n_count <= cfg.max_ns {
                    out.push(seq[..valid_len].to_vec());
                }
            }
        };

        loop {
            seq_buf.clear();
            if buf_reader.read_until(b'\n', &mut seq_buf)? == 0 {
                anyhow::bail!("Malformed FASTQ record: unexpected EOF waiting for sequence line");
            }
            while seq_buf.ends_with(b"\n") || seq_buf.ends_with(b"\r") {
                seq_buf.pop();
            }

            sep.clear();
            if buf_reader.read_until(b'\n', &mut sep)? == 0 {
                anyhow::bail!("Malformed FASTQ record: unexpected EOF waiting for '+' separator");
            }
            if !sep.starts_with(b"+") {
                anyhow::bail!("Malformed FASTQ record: expected '+' separator line");
            }

            qual_buf.clear();
            if buf_reader.read_until(b'\n', &mut qual_buf)? == 0 {
                anyhow::bail!("Malformed FASTQ record: unexpected EOF waiting for quality scores");
            }
            while qual_buf.ends_with(b"\n") || qual_buf.ends_with(b"\r") {
                qual_buf.pop();
            }
            if seq_buf.len() != qual_buf.len() {
                anyhow::bail!(
                    "Malformed FASTQ record: sequence length ({}) != quality length ({})",
                    seq_buf.len(),
                    qual_buf.len()
                );
            }

            if let Some(cfg) = filter {
                if !phred_detected {
                    sample_qualities.extend_from_slice(&qual_buf);
                    buffered_early_reads.push((seq_buf.clone(), qual_buf.clone()));
                    if qual_buf.iter().any(|&b| (33..59).contains(&b) || b > 74)
                        || buffered_early_reads.len() >= 1000
                    {
                        phred_offset = detect_phred_offset(&sample_qualities).offset();
                        phred_detected = true;
                        for (s, q) in buffered_early_reads.drain(..) {
                            process_record(&s, &q, phred_offset, cfg, &mut sequences);
                        }
                    }
                } else {
                    process_record(&seq_buf, &qual_buf, phred_offset, cfg, &mut sequences);
                }
            } else if !seq_buf.is_empty() {
                sequences.push(seq_buf.clone());
            }

            let mut found_next = false;
            loop {
                header.clear();
                if buf_reader.read_until(b'\n', &mut header)? == 0 {
                    break;
                }
                while header.ends_with(b"\n") || header.ends_with(b"\r") {
                    header.pop();
                }
                if header.is_empty() {
                    continue;
                }
                if !header.starts_with(b"@") {
                    anyhow::bail!("Malformed FASTQ record: expected '@' header");
                }
                found_next = true;
                break;
            }
            if !found_next {
                break;
            }
        }

        if let Some(cfg) = filter {
            if !phred_detected && !buffered_early_reads.is_empty() {
                phred_offset = detect_phred_offset(&sample_qualities).offset();
                for (s, q) in buffered_early_reads.drain(..) {
                    process_record(&s, &q, phred_offset, cfg, &mut sequences);
                }
            }
        }
    } else {
        let mut line = Vec::with_capacity(1024);
        let mut current_seq = Vec::with_capacity(1024);

        buf_reader.read_until(b'\n', &mut line)?;

        loop {
            line.clear();
            if buf_reader.read_until(b'\n', &mut line)? == 0 {
                break;
            }
            while line.ends_with(b"\n") || line.ends_with(b"\r") {
                line.pop();
            }
            if line.starts_with(b">") {
                if !current_seq.is_empty() {
                    sequences.push(std::mem::take(&mut current_seq));
                }
            } else {
                current_seq.extend_from_slice(&line);
            }
        }
        if !current_seq.is_empty() {
            sequences.push(current_seq);
        }
    }

    Ok(sequences)
}

pub fn parse_linked_reads_from_file<P: AsRef<Path>>(path: P) -> Result<Vec<LinkedReadRecord>> {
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

    let mut buf_reader = BufReader::with_capacity(512 * 1024, reader);
    let mut records = Vec::with_capacity(100_000);

    let mut header = Vec::with_capacity(512);
    let mut seq = Vec::with_capacity(512);
    let mut sep = Vec::with_capacity(128);
    let mut qual = Vec::with_capacity(512);

    loop {
        header.clear();
        if buf_reader.read_until(b'\n', &mut header)? == 0 {
            break;
        }
        while header.ends_with(b"\n") || header.ends_with(b"\r") {
            header.pop();
        }
        if header.is_empty() {
            continue;
        }
        if !header.starts_with(b"@") {
            anyhow::bail!("Malformed FASTQ record in linked reads: expected '@' header");
        }

        seq.clear();
        if buf_reader.read_until(b'\n', &mut seq)? == 0 {
            anyhow::bail!(
                "Malformed FASTQ record in linked reads: unexpected EOF waiting for sequence"
            );
        }
        sep.clear();
        if buf_reader.read_until(b'\n', &mut sep)? == 0 {
            anyhow::bail!(
                "Malformed FASTQ record in linked reads: unexpected EOF waiting for '+' separator"
            );
        }
        if !sep.starts_with(b"+") {
            anyhow::bail!("Malformed FASTQ record in linked reads: expected '+' separator");
        }
        qual.clear();
        if buf_reader.read_until(b'\n', &mut qual)? == 0 {
            anyhow::bail!(
                "Malformed FASTQ record in linked reads: unexpected EOF waiting for quality scores"
            );
        }

        while seq.ends_with(b"\n") || seq.ends_with(b"\r") {
            seq.pop();
        }
        while qual.ends_with(b"\n") || qual.ends_with(b"\r") {
            qual.pop();
        }
        if seq.len() != qual.len() {
            anyhow::bail!(
                "Malformed FASTQ record in linked reads: sequence length ({}) != quality length ({})",
                seq.len(),
                qual.len()
            );
        }

        if !seq.is_empty() {
            let barcode = extract_barcode_from_header(&header);
            records.push(LinkedReadRecord {
                barcode,
                seq: seq.clone(),
            });
        }
    }

    Ok(records)
}
