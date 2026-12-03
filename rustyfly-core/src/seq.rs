//! Sequence handling: 2-bit DNA codec, reverse complement, and streaming readers
//! for FASTA/FASTQ (plain or gzip) and unaligned BAM (the native PacBio format,
//! BGZF-compressed), all in pure Rust.

use crate::{Error, Result};
use flate2::read::MultiGzDecoder;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

/// One sequencing read held in memory as uppercase ASCII bases (`A C G T`,
/// with any other symbol mapped to `N`).
#[derive(Clone, Debug)]
pub struct Record {
    /// Sequence identifier (text up to the first whitespace of the header).
    pub id: String,
    /// Bases, guaranteed to contain only `A C G T N`.
    pub seq: Vec<u8>,
    /// Phred base qualities (0..=93), one per base; empty when unknown (FASTA).
    pub qual: Vec<u8>,
}

impl Record {
    /// Length of the read in bases.
    #[inline]
    pub fn len(&self) -> usize {
        self.seq.len()
    }
    /// True when the read has zero length.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.seq.is_empty()
    }
}

/// Map an ASCII base to canonical uppercase `A C G T N`.
#[inline]
pub fn normalize_base(b: u8) -> u8 {
    match b {
        b'A' | b'a' => b'A',
        b'C' | b'c' => b'C',
        b'G' | b'g' => b'G',
        b'T' | b't' | b'U' | b'u' => b'T',
        _ => b'N',
    }
}

/// 2-bit code for a base, or `None` for ambiguous bases.
#[inline]
pub fn base_to_code(b: u8) -> Option<u8> {
    let c = BASE_CODE[b as usize];
    if c < 4 {
        Some(c)
    } else {
        None
    }
}

/// 2-bit code per byte (`A`/`C`/`G`/`T`/`U`, either case); 4 = not a base.
static BASE_CODE: [u8; 256] = {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0;
    t[b'a' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'c' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'g' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b't' as usize] = 3;
    t[b'U' as usize] = 3;
    t[b'u' as usize] = 3;
    t
};

/// Inverse of [`base_to_code`].
#[inline]
pub fn code_to_base(c: u8) -> u8 {
    match c & 3 {
        0 => b'A',
        1 => b'C',
        2 => b'G',
        _ => b'T',
    }
}

/// Complement a single normalized base.
#[inline]
pub fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => b'N',
    }
}

/// Reverse complement of a base slice.
pub fn revcomp(seq: &[u8]) -> Vec<u8> {
    seq.iter().rev().map(|&b| complement(b)).collect()
}

/// Read filters applied while loading.
#[derive(Clone, Copy, Debug)]
pub struct ReadFilter {
    /// Minimum PacBio predicted accuracy (`rq` BAM tag). Reads without the tag
    /// always pass. `0.0` disables the filter.
    pub min_rq: f32,
    /// Minimum read length in bases.
    pub min_len: usize,
}

impl Default for ReadFilter {
    fn default() -> Self {
        ReadFilter {
            min_rq: 0.0,
            min_len: 1,
        }
    }
}

/// Input container detected from the first decompressed bytes.
pub(crate) enum Format {
    Fastx(Box<dyn Read + Send>),
    Bam(Box<dyn Read + Send>),
}

/// Blocks decompressed per parallel batch (each BGZF block inflates to <= 64 KiB).
const BGZF_BATCH: usize = 512;

/// BGZF (blocked gzip, used by BAM and bgzip) reader that inflates batches of
/// independent blocks in parallel on the rayon pool and serves the
/// concatenated bytes in order.
struct ParBgzfReader {
    inner: BufReader<File>,
    cur: Vec<u8>,
    pos: usize,
    done: bool,
}

impl ParBgzfReader {
    fn new(f: File) -> Self {
        ParBgzfReader {
            inner: BufReader::with_capacity(1 << 22, f),
            cur: Vec::new(),
            pos: 0,
            done: false,
        }
    }

    /// Read one raw block: returns (deflate payload, uncompressed size).
    fn raw_block(&mut self) -> std::io::Result<Option<(Vec<u8>, usize)>> {
        use std::io::{Error as IoError, ErrorKind};
        let bad = |m: &str| IoError::new(ErrorKind::InvalidData, format!("BGZF: {m}"));
        let mut hdr = [0u8; 12];
        let mut got = 0usize;
        while got < 12 {
            let k = self.inner.read(&mut hdr[got..])?;
            if k == 0 {
                if got == 0 {
                    return Ok(None);
                }
                return Err(bad("truncated block header"));
            }
            got += k;
        }
        if hdr[0] != 0x1f || hdr[1] != 0x8b || hdr[3] & 4 == 0 {
            return Err(bad("not a BGZF block"));
        }
        let xlen = u16::from_le_bytes([hdr[10], hdr[11]]) as usize;
        let mut extra = vec![0u8; xlen];
        self.inner.read_exact(&mut extra)?;
        let mut bsize: Option<usize> = None;
        let mut p = 0usize;
        while p + 4 <= extra.len() {
            let slen = u16::from_le_bytes([extra[p + 2], extra[p + 3]]) as usize;
            if extra[p] == b'B' && extra[p + 1] == b'C' && slen == 2 && p + 6 <= extra.len() {
                bsize = Some(u16::from_le_bytes([extra[p + 4], extra[p + 5]]) as usize);
            }
            p += 4 + slen;
        }
        let bsize = bsize.ok_or_else(|| bad("missing BC subfield"))?;
        let rest = (bsize + 1)
            .checked_sub(12 + xlen)
            .ok_or_else(|| bad("bad block size"))?;
        if rest < 8 {
            return Err(bad("bad block size"));
        }
        let mut body = vec![0u8; rest];
        self.inner.read_exact(&mut body)?;
        let n = body.len();
        let isize =
            u32::from_le_bytes([body[n - 4], body[n - 3], body[n - 2], body[n - 1]]) as usize;
        body.truncate(n - 8);
        Ok(Some((body, isize)))
    }

    fn next_batch(&mut self) -> std::io::Result<bool> {
        use flate2::read::DeflateDecoder;
        use rayon::prelude::*;
        let mut raw = Vec::with_capacity(BGZF_BATCH);
        for _ in 0..BGZF_BATCH {
            match self.raw_block()? {
                Some(b) => raw.push(b),
                None => {
                    self.done = true;
                    break;
                }
            }
        }
        if raw.is_empty() {
            return Ok(false);
        }
        let parts: Vec<std::io::Result<Vec<u8>>> = raw
            .par_iter()
            .map(|(cdata, isize)| {
                let mut out = Vec::with_capacity(*isize);
                DeflateDecoder::new(&cdata[..]).read_to_end(&mut out)?;
                Ok(out)
            })
            .collect();
        let total: usize = parts
            .iter()
            .map(|r| r.as_ref().map_or(0, |v| v.len()))
            .sum();
        let mut cur = Vec::with_capacity(total);
        for part in parts {
            cur.extend_from_slice(&part?);
        }
        self.cur = cur;
        self.pos = 0;
        Ok(true)
    }
}

impl Read for ParBgzfReader {
    fn read(&mut self, out: &mut [u8]) -> std::io::Result<usize> {
        while self.pos >= self.cur.len() {
            if self.done || !self.next_batch()? {
                return Ok(0);
            }
        }
        let n = out.len().min(self.cur.len() - self.pos);
        out[..n].copy_from_slice(&self.cur[self.pos..self.pos + n]);
        self.pos += n;
        Ok(n)
    }
}

/// Open a (possibly gzip/BGZF-compressed) file as a byte stream.
fn open_stream(path: &Path, gz: bool, bgzf: bool) -> std::io::Result<Box<dyn Read + Send>> {
    let f = File::open(path)?;
    Ok(if bgzf {
        Box::new(ParBgzfReader::new(f))
    } else if gz {
        Box::new(MultiGzDecoder::new(BufReader::with_capacity(1 << 20, f)))
    } else {
        Box::new(f)
    })
}

/// Open a file, transparently decompressing gzip/BGZF and recognising BAM.
pub(crate) fn open_detect(path: &Path) -> Result<Format> {
    let ctx = |e: std::io::Error| Error::Io(format!("{}: {e}", path.display()));
    let mut f = File::open(path).map_err(ctx)?;
    let mut hdr = [0u8; 16];
    let mut n = 0usize;
    while n < hdr.len() {
        let k = f.read(&mut hdr[n..]).map_err(ctx)?;
        if k == 0 {
            break;
        }
        n += k;
    }
    drop(f);
    let gz = n >= 2 && hdr[0] == 0x1f && hdr[1] == 0x8b;
    // BGZF: gzip with FEXTRA whose first subfield is 'BC'.
    let bgzf = gz && n >= 14 && hdr[3] & 4 != 0 && hdr[12] == b'B' && hdr[13] == b'C';
    if gz {
        let mut dec = open_stream(path, gz, bgzf).map_err(ctx)?;
        let mut bam_magic = [0u8; 4];
        let mut got = 0usize;
        while got < 4 {
            let k = dec.read(&mut bam_magic[got..]).map_err(ctx)?;
            if k == 0 {
                break;
            }
            got += k;
        }
        if got == 4 && &bam_magic == b"BAM\x01" {
            return Ok(Format::Bam(dec));
        }
        // Gzipped FASTA/FASTQ: reopen so the reader starts at byte 0.
        Ok(Format::Fastx(open_stream(path, gz, bgzf).map_err(ctx)?))
    } else {
        Ok(Format::Fastx(open_stream(path, false, false).map_err(ctx)?))
    }
}

/// Streaming reader over FASTA or FASTQ (auto-detected from the first non-blank
/// character: `>` = FASTA, `@` = FASTQ).
pub struct FastxReader {
    inner: BufReader<Box<dyn Read + Send>>,
    peeked: Option<String>,
    is_fastq: Option<bool>,
}

impl FastxReader {
    /// Open a path for reading (plain or gzip).
    pub fn from_path<P: AsRef<Path>>(path: P) -> Result<Self> {
        match open_detect(path.as_ref())? {
            Format::Fastx(r) => Ok(Self::from_reader(r)),
            Format::Bam(_) => Err(Error::Parse(format!(
                "{} is BAM; use BamReader / read_all_paths",
                path.as_ref().display()
            ))),
        }
    }

    pub(crate) fn from_reader(r: Box<dyn Read + Send>) -> Self {
        Self {
            inner: BufReader::with_capacity(1 << 20, r),
            peeked: None,
            is_fastq: None,
        }
    }

    fn next_line(&mut self) -> Result<Option<String>> {
        if let Some(l) = self.peeked.take() {
            return Ok(Some(l));
        }
        let mut buf = String::new();
        let n = self.inner.read_line(&mut buf)?;
        if n == 0 {
            return Ok(None);
        }
        while buf.ends_with('\n') || buf.ends_with('\r') {
            buf.pop();
        }
        Ok(Some(buf))
    }

    /// Pull the next record, or `None` at end of input.
    pub fn next_record(&mut self) -> Result<Option<Record>> {
        // Skip blank lines.
        let header = loop {
            match self.next_line()? {
                None => return Ok(None),
                Some(l) if l.is_empty() => continue,
                Some(l) => break l,
            }
        };

        let first = header.as_bytes()[0];
        if self.is_fastq.is_none() {
            self.is_fastq = Some(first == b'@');
            if first != b'@' && first != b'>' {
                return Err(Error::Parse(format!(
                    "expected FASTA '>' or FASTQ '@' header, found: {}",
                    header.chars().take(40).collect::<String>()
                )));
            }
        }
        let is_fastq = self.is_fastq.unwrap();
        let id = header[1..]
            .split_whitespace()
            .next()
            .unwrap_or("")
            .to_string();

        if is_fastq {
            let seq_line = self
                .next_line()?
                .ok_or_else(|| Error::Parse(format!("truncated FASTQ record '{id}'")))?;
            let _plus = self
                .next_line()?
                .ok_or_else(|| Error::Parse(format!("missing '+' line in '{id}'")))?;
            let qual_line = self
                .next_line()?
                .ok_or_else(|| Error::Parse(format!("missing quality line in '{id}'")))?;
            let seq: Vec<u8> = seq_line.bytes().map(normalize_base).collect();
            let qual: Vec<u8> = if qual_line.len() == seq.len() {
                qual_line
                    .bytes()
                    .map(|c| c.saturating_sub(33).min(93))
                    .collect()
            } else {
                Vec::new()
            };
            Ok(Some(Record { id, seq, qual }))
        } else {
            // FASTA: sequence may span multiple lines until next '>' or EOF.
            let mut seq = Vec::new();
            loop {
                match self.next_line()? {
                    None => break,
                    Some(l) if l.starts_with('>') || l.starts_with('@') => {
                        self.peeked = Some(l);
                        break;
                    }
                    Some(l) => seq.extend(l.bytes().map(normalize_base)),
                }
            }
            Ok(Some(Record {
                id,
                seq,
                qual: Vec::new(),
            }))
        }
    }

    /// Eagerly read every record into a vector.
    pub fn read_all(mut self) -> Result<Vec<Record>> {
        let mut out = Vec::new();
        while let Some(r) = self.next_record()? {
            out.push(r);
        }
        Ok(out)
    }
}

/// 4-bit BAM nucleotide code to ASCII (`=ACMGRSVTWYHKDBN`), normalized to ACGTN.
const BAM_NT: [u8; 16] = *b"NACNGNNNTNNNNNNN";

/// Streaming reader over unaligned (or aligned) BAM. Secondary and
/// supplementary records are skipped; the PacBio `rq` tag is honoured.
pub struct BamReader {
    inner: BufReader<Box<dyn Read + Send>>,
    buf: Vec<u8>,
    filter: ReadFilter,
    /// Records rejected by the filter so far.
    pub n_filtered: usize,
}

fn le_i32(b: &[u8]) -> i32 {
    i32::from_le_bytes([b[0], b[1], b[2], b[3]])
}
fn le_u16(b: &[u8]) -> u16 {
    u16::from_le_bytes([b[0], b[1]])
}

impl BamReader {
    /// Open a BAM file. Returns an error if the file is not BAM.
    pub fn from_path<P: AsRef<Path>>(path: P, filter: ReadFilter) -> Result<Self> {
        match open_detect(path.as_ref())? {
            Format::Bam(r) => Self::from_stream(r, filter),
            Format::Fastx(_) => Err(Error::Parse(format!(
                "{} is not a BAM file",
                path.as_ref().display()
            ))),
        }
    }

    /// Wrap a stream positioned just after the `BAM\1` magic.
    pub(crate) fn from_stream(r: Box<dyn Read + Send>, filter: ReadFilter) -> Result<Self> {
        let mut inner = BufReader::with_capacity(1 << 20, r);
        let mut b4 = [0u8; 4];
        inner.read_exact(&mut b4)?;
        let l_text = le_i32(&b4);
        if l_text < 0 {
            return Err(Error::Parse("corrupt BAM header (l_text < 0)".into()));
        }
        std::io::copy(&mut (&mut inner).take(l_text as u64), &mut std::io::sink())?;
        inner.read_exact(&mut b4)?;
        let n_ref = le_i32(&b4);
        for _ in 0..n_ref.max(0) {
            inner.read_exact(&mut b4)?;
            let l_name = le_i32(&b4).max(0) as u64;
            std::io::copy(&mut (&mut inner).take(l_name + 4), &mut std::io::sink())?;
        }
        Ok(BamReader {
            inner,
            buf: Vec::new(),
            filter,
            n_filtered: 0,
        })
    }

    /// Pull the next primary record passing the filter, or `None` at EOF.
    pub fn next_record(&mut self) -> Result<Option<Record>> {
        loop {
            let mut b4 = [0u8; 4];
            if !read_exact_or_eof(&mut self.inner, &mut b4)? {
                return Ok(None);
            }
            let bs = le_i32(&b4);
            if bs < 32 {
                return Err(Error::Parse(format!(
                    "corrupt BAM record (block_size {bs})"
                )));
            }
            self.buf.resize(bs as usize, 0);
            self.inner.read_exact(&mut self.buf)?;
            let rec = &self.buf;
            let l_read_name = rec[8] as usize;
            let n_cigar = le_u16(&rec[12..14]) as usize;
            let flag = le_u16(&rec[14..16]);
            let l_seq = le_i32(&rec[16..20]).max(0) as usize;
            let mut p = 32usize;
            let name_end = p + l_read_name;
            if name_end > rec.len() {
                return Err(Error::Parse("corrupt BAM record (read name)".into()));
            }
            let name = String::from_utf8_lossy(&rec[p..name_end.saturating_sub(1)]).into_owned();
            p = name_end + 4 * n_cigar;
            let seq_bytes = l_seq.div_ceil(2);
            if p + seq_bytes + l_seq > rec.len() {
                return Err(Error::Parse(format!(
                    "corrupt BAM record '{name}' (sequence)"
                )));
            }
            // Secondary / supplementary alignments repeat the primary read.
            if flag & 0x900 != 0 || l_seq == 0 {
                continue;
            }
            let packed = &rec[p..p + seq_bytes];
            let qual_raw = &rec[p + seq_bytes..p + seq_bytes + l_seq];
            p += seq_bytes + l_seq;
            let rq = find_rq(&rec[p..])?;
            if let Some(q) = rq {
                if q < self.filter.min_rq {
                    self.n_filtered += 1;
                    continue;
                }
            }
            if l_seq < self.filter.min_len {
                self.n_filtered += 1;
                continue;
            }
            let mut seq = Vec::with_capacity(l_seq);
            for i in 0..l_seq {
                let byte = packed[i >> 1];
                let code = if i & 1 == 0 { byte >> 4 } else { byte & 15 };
                seq.push(BAM_NT[code as usize]);
            }
            // 0xFF in the first quality byte means "qualities absent".
            let qual = if qual_raw.first() == Some(&0xff) {
                Vec::new()
            } else {
                qual_raw.iter().map(|&q| q.min(93)).collect()
            };
            return Ok(Some(Record {
                id: name,
                seq,
                qual,
            }));
        }
    }
}

/// `read_exact` that returns `Ok(false)` on a clean EOF before the first byte.
fn read_exact_or_eof<R: Read>(r: &mut R, buf: &mut [u8]) -> Result<bool> {
    let mut got = 0usize;
    while got < buf.len() {
        let k = r.read(&mut buf[got..])?;
        if k == 0 {
            if got == 0 {
                return Ok(false);
            }
            return Err(Error::Parse("truncated BAM record".into()));
        }
        got += k;
    }
    Ok(true)
}

/// Walk the BAM auxiliary fields and return the `rq:f` value if present.
fn find_rq(aux: &[u8]) -> Result<Option<f32>> {
    let mut p = 0usize;
    let size_of = |t: u8| -> Option<usize> {
        match t {
            b'A' | b'c' | b'C' => Some(1),
            b's' | b'S' => Some(2),
            b'i' | b'I' | b'f' => Some(4),
            b'd' => Some(8),
            _ => None,
        }
    };
    let bad = || Error::Parse("corrupt BAM auxiliary field".into());
    while p + 3 <= aux.len() {
        let tag = [aux[p], aux[p + 1]];
        let ty = aux[p + 2];
        p += 3;
        if let Some(sz) = size_of(ty) {
            if p + sz > aux.len() {
                return Err(bad());
            }
            if &tag == b"rq" && ty == b'f' {
                let v = f32::from_le_bytes([aux[p], aux[p + 1], aux[p + 2], aux[p + 3]]);
                return Ok(Some(v));
            }
            p += sz;
        } else if ty == b'Z' || ty == b'H' {
            let end = aux[p..].iter().position(|&c| c == 0).ok_or_else(bad)?;
            p += end + 1;
        } else if ty == b'B' {
            if p + 5 > aux.len() {
                return Err(bad());
            }
            let sub = size_of(aux[p]).ok_or_else(bad)?;
            let cnt = le_i32(&aux[p + 1..p + 5]).max(0) as usize;
            p += 5 + cnt * sub;
        } else {
            return Err(bad());
        }
    }
    Ok(None)
}

/// Read all records from one input path (FASTA, FASTQ, gzip, or BAM).
pub fn read_path_filtered<P: AsRef<Path>>(
    path: P,
    filter: ReadFilter,
) -> Result<(Vec<Record>, usize)> {
    let mut out = Vec::new();
    let mut filtered = 0usize;
    match open_detect(path.as_ref())? {
        Format::Bam(r) => {
            let mut rd = BamReader::from_stream(r, filter)?;
            while let Some(rec) = rd.next_record()? {
                out.push(rec);
            }
            filtered += rd.n_filtered;
        }
        Format::Fastx(r) => {
            let mut rd = FastxReader::from_reader(r);
            while let Some(rec) = rd.next_record()? {
                if rec.seq.len() >= filter.min_len {
                    out.push(rec);
                } else {
                    filtered += 1;
                }
            }
        }
    }
    Ok((out, filtered))
}

/// Read all records from one or more input paths, concatenated in order, with
/// a read filter. Returns the reads and the number of records filtered out.
pub fn read_all_paths_filtered<P: AsRef<Path>>(
    paths: &[P],
    filter: ReadFilter,
) -> Result<(Vec<Record>, usize)> {
    let mut all = Vec::new();
    let mut filtered = 0usize;
    for p in paths {
        let (recs, f) = read_path_filtered(p, filter)?;
        all.extend(recs);
        filtered += f;
    }
    if all.is_empty() {
        return Err(Error::Empty("no reads found in input(s)".into()));
    }
    Ok((all, filtered))
}

/// Read all records from one or more input paths, concatenated in order.
pub fn read_all_paths<P: AsRef<Path>>(paths: &[P]) -> Result<Vec<Record>> {
    read_all_paths_filtered(paths, ReadFilter::default()).map(|(r, _)| r)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn revcomp_basic() {
        assert_eq!(revcomp(b"ACGTN"), b"NACGT");
    }

    #[test]
    fn codec_roundtrip() {
        for &b in b"ACGT" {
            let c = base_to_code(b).unwrap();
            assert_eq!(code_to_base(c), b);
        }
    }

    #[test]
    fn rq_tag_parsing() {
        // NM:i:3, a B array, a Z string, then rq:f:0.995
        let mut aux = Vec::new();
        aux.extend_from_slice(b"NMi");
        aux.extend_from_slice(&3i32.to_le_bytes());
        aux.extend_from_slice(b"ipBC");
        aux.extend_from_slice(&2i32.to_le_bytes());
        aux.extend_from_slice(&[7u8, 9u8]);
        aux.extend_from_slice(b"RGZab\0");
        aux.extend_from_slice(b"rqf");
        aux.extend_from_slice(&0.995f32.to_le_bytes());
        let rq = find_rq(&aux).unwrap().unwrap();
        assert!((rq - 0.995).abs() < 1e-6);
        assert!(find_rq(b"").unwrap().is_none());
    }
}
