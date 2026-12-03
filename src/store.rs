//! Compact in-memory read store and fast streaming loaders.
//!
//! Long-read projects range from a few megabases (one bacterium) to well over
//! 100 Gb (a large eukaryote at 40x). Holding reads as ASCII plus one Phred
//! byte per base costs 2 bytes/base, i.e. >200 GB for 104 Gb of input. The
//! store keeps
//!
//! * bases as 2-bit codes (4 per byte),
//! * base qualities as 2-bit bins (4 per byte; Phred 0-9 / 10-19 / 20-29 /
//!   30+, the resolution the polisher's vote weighting uses),
//! * the rare `N` bases as sparse runs, and
//! * read names in one arena,
//!
//! i.e. 0.5 byte/base with qualities and 0.25 byte/base without (FASTA).
//! Reads are decoded on demand into caller-owned buffers, so every stage
//! streams over the store instead of holding a second copy.
//!
//! Loading decompresses on one thread while parsing and packing on another,
//! so gzip input is not bottlenecked on a single core doing both.

use crate::seq::{base_to_code, open_detect, BamReader, Format, ReadFilter, Record};
use crate::{Error, Result};
use std::io::{BufRead, BufReader, Read};
use std::path::Path;
use std::sync::mpsc::{sync_channel, Receiver};

/// Representative Phred value for each 2-bit quality bin.
pub const QBIN_REPR: [u8; 4] = [5, 15, 25, 40];

/// 2-bit bin of a Phred quality.
#[inline]
pub fn qbin(q: u8) -> u8 {
    match q {
        0..=9 => 0,
        10..=19 => 1,
        20..=29 => 2,
        _ => 3,
    }
}

const fn make_lut(sym: [u8; 4]) -> [[u8; 4]; 256] {
    let mut t = [[0u8; 4]; 256];
    let mut b = 0usize;
    while b < 256 {
        let mut j = 0usize;
        while j < 4 {
            t[b][j] = sym[(b >> (2 * j)) & 3];
            j += 1;
        }
        b += 1;
    }
    t
}

/// Byte of four 2-bit base codes -> four ASCII bases.
static BASE_LUT: [[u8; 4]; 256] = make_lut(*b"ACGT");
/// Byte of four 2-bit quality bins -> four representative Phred values.
static QUAL_LUT: [[u8; 4]; 256] = make_lut(QBIN_REPR);

/// Packed collection of reads, addressed by dense ids `0..len()`.
pub struct ReadStore {
    names: Vec<u8>,
    name_off: Vec<u64>,
    bases: Vec<u8>,
    quals: Vec<u8>,
    base_off: Vec<u64>,
    has_qual: Vec<bool>,
    /// `(global base offset, run length)` of `N` runs, ascending.
    n_runs: Vec<(u64, u32)>,
}

impl Default for ReadStore {
    fn default() -> Self {
        Self::new()
    }
}

/// Summary of a load.
#[derive(Clone, Copy, Debug, Default)]
pub struct LoadStats {
    /// Reads stored.
    pub records: usize,
    /// Records rejected by the read filter.
    pub filtered: usize,
    /// Bases stored.
    pub bases: u64,
}

impl ReadStore {
    /// Empty store.
    pub fn new() -> Self {
        ReadStore {
            names: Vec::new(),
            name_off: vec![0],
            bases: Vec::new(),
            quals: Vec::new(),
            base_off: vec![0],
            has_qual: Vec::new(),
            n_runs: Vec::new(),
        }
    }

    /// Build a store from in-memory records (tests, synthetic data).
    pub fn from_records(recs: &[Record]) -> Self {
        let mut st = ReadStore::new();
        for r in recs {
            let q = if r.qual.is_empty() {
                None
            } else {
                Some(r.qual.as_slice())
            };
            st.push(r.id.as_bytes(), &r.seq, q);
        }
        st
    }

    /// Load every read from one or more FASTA/FASTQ(.gz)/BAM files.
    pub fn load<P: AsRef<Path>>(paths: &[P], filter: ReadFilter) -> Result<(Self, LoadStats)> {
        let mut st = ReadStore::new();
        // Start the growing arrays above the allocator's largest mmap
        // threshold (32 MiB): they are then mapped from the first byte and
        // grown in place, instead of being copied out of the heap at each
        // doubling and leaving the old copies behind as unreturnable
        // fragments. Untouched capacity costs no memory.
        const MAPPED: usize = 33 << 20;
        st.names.reserve(MAPPED);
        st.bases.reserve(MAPPED);
        st.quals.reserve(MAPPED);
        st.base_off.reserve(MAPPED / 8);
        st.name_off.reserve(MAPPED / 8);
        let mut stats = LoadStats::default();
        for path in paths {
            let path = path.as_ref();
            let ctx = |e: Error| match e {
                Error::Io(m) if !m.contains(&*path.to_string_lossy()) => {
                    Error::Io(format!("{}: {m}", path.display()))
                }
                Error::Parse(m) => Error::Parse(format!("{}: {m}", path.display())),
                other => other,
            };
            match open_detect(path)? {
                Format::Bam(r) => {
                    let mut rd = BamReader::from_stream(Box::new(ChannelReader::spawn(r)), filter)
                        .map_err(ctx)?;
                    while let Some(rec) = rd.next_record().map_err(ctx)? {
                        let q = if rec.qual.is_empty() {
                            None
                        } else {
                            Some(rec.qual.as_slice())
                        };
                        st.push(rec.id.as_bytes(), &rec.seq, q);
                        stats.records += 1;
                    }
                    stats.filtered += rd.n_filtered;
                }
                Format::Fastx(r) => {
                    let mut br = BufReader::with_capacity(1 << 20, ChannelReader::spawn(r));
                    let (n, f) =
                        parse_fastx(&mut br, &mut st, filter.min_len.max(1)).map_err(ctx)?;
                    stats.records += n;
                    stats.filtered += f;
                }
            }
        }
        stats.bases = st.total_bases();
        if st.is_empty() {
            return Err(Error::Empty("no reads found in input(s)".into()));
        }
        st.shrink();
        Ok((st, stats))
    }

    /// Append one read (`seq` in ASCII; `qual` as Phred values, same length).
    /// Symbols other than `ACGTU` (any case) are stored as `N`.
    pub fn push(&mut self, name: &[u8], seq: &[u8], qual: Option<&[u8]>) {
        match std::str::from_utf8(name) {
            Ok(_) => self.names.extend_from_slice(name),
            Err(_) => self
                .names
                .extend_from_slice(String::from_utf8_lossy(name).as_bytes()),
        }
        self.name_off.push(self.names.len() as u64);

        let start = *self.base_off.last().unwrap();
        let qual = qual.filter(|q| q.len() == seq.len() && !q.is_empty());
        if qual.is_some() && self.quals.len() < self.bases.len() {
            // First read with qualities: back-fill earlier reads with bin 0.
            self.quals.resize(self.bases.len(), 0);
        }
        let track_q = qual.is_some() || !self.quals.is_empty();
        self.bases.reserve(seq.len() / 4 + 1);
        if track_q {
            self.quals.reserve(seq.len() / 4 + 1);
        }
        let mut pos = start;
        let mut n_run: Option<(u64, u32)> = None;
        for (i, &b) in seq.iter().enumerate() {
            let code = match base_to_code(b) {
                Some(c) => {
                    if let Some(run) = n_run.take() {
                        self.n_runs.push(run);
                    }
                    c
                }
                None => {
                    match &mut n_run {
                        Some(run) => run.1 += 1,
                        None => n_run = Some((pos, 1)),
                    }
                    0
                }
            };
            let shift = ((pos & 3) * 2) as u8;
            if shift == 0 {
                self.bases.push(code);
                if track_q {
                    self.quals.push(0);
                }
            } else {
                *self.bases.last_mut().unwrap() |= code << shift;
            }
            if let Some(q) = qual {
                *self.quals.last_mut().unwrap() |= qbin(q[i]) << shift;
            }
            pos += 1;
        }
        if let Some(run) = n_run {
            self.n_runs.push(run);
        }
        self.base_off.push(pos);
        self.has_qual.push(qual.is_some());
    }

    fn shrink(&mut self) {
        self.names.shrink_to_fit();
        self.name_off.shrink_to_fit();
        self.bases.shrink_to_fit();
        self.quals.shrink_to_fit();
        self.base_off.shrink_to_fit();
        self.has_qual.shrink_to_fit();
        self.n_runs.shrink_to_fit();
    }

    /// Number of reads.
    #[inline]
    pub fn len(&self) -> usize {
        self.has_qual.len()
    }

    /// True when no reads are stored.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Length of read `i`.
    #[inline]
    pub fn read_len(&self, i: usize) -> usize {
        (self.base_off[i + 1] - self.base_off[i]) as usize
    }

    /// Lengths of all reads.
    pub fn lengths(&self) -> Vec<u32> {
        self.base_off
            .windows(2)
            .map(|w| (w[1] - w[0]).min(u32::MAX as u64) as u32)
            .collect()
    }

    /// Total bases stored.
    #[inline]
    pub fn total_bases(&self) -> u64 {
        *self.base_off.last().unwrap()
    }

    /// Name of read `i`.
    pub fn name(&self, i: usize) -> &str {
        let a = self.name_off[i] as usize;
        let b = self.name_off[i + 1] as usize;
        std::str::from_utf8(&self.names[a..b]).unwrap_or("?")
    }

    /// Whether read `i` carries base qualities.
    #[inline]
    pub fn has_qual(&self, i: usize) -> bool {
        self.has_qual[i]
    }

    /// Whether any read carries base qualities.
    pub fn any_qual(&self) -> bool {
        !self.quals.is_empty()
    }

    /// Heap bytes held.
    pub fn heap_bytes(&self) -> usize {
        self.names.capacity()
            + self.name_off.capacity() * 8
            + self.bases.capacity()
            + self.quals.capacity()
            + self.base_off.capacity() * 8
            + self.has_qual.capacity()
            + self.n_runs.capacity() * 16
    }

    fn unpack(packed: &[u8], lut: &[[u8; 4]; 256], s: u64, e: u64, out: &mut Vec<u8>) {
        let mut pos = s;
        while pos < e && pos & 3 != 0 {
            out.push(lut[packed[(pos >> 2) as usize] as usize][(pos & 3) as usize]);
            pos += 1;
        }
        while pos + 4 <= e {
            out.extend_from_slice(&lut[packed[(pos >> 2) as usize] as usize]);
            pos += 4;
        }
        while pos < e {
            out.push(lut[packed[(pos >> 2) as usize] as usize][(pos & 3) as usize]);
            pos += 1;
        }
    }

    /// Decode read `i` (ASCII `ACGTN`) into `out` (cleared first).
    pub fn seq_into(&self, i: usize, out: &mut Vec<u8>) {
        out.clear();
        let (s, e) = (self.base_off[i], self.base_off[i + 1]);
        out.reserve((e - s) as usize);
        Self::unpack(&self.bases, &BASE_LUT, s, e, out);
        if !self.n_runs.is_empty() {
            let first = self.n_runs.partition_point(|r| r.0 + r.1 as u64 <= s);
            for &(rp, rl) in &self.n_runs[first..] {
                if rp >= e {
                    break;
                }
                let a = rp.max(s);
                let b = (rp + rl as u64).min(e);
                for x in a..b {
                    out[(x - s) as usize] = b'N';
                }
            }
        }
    }

    /// Decoded copy of read `i`.
    pub fn seq(&self, i: usize) -> Vec<u8> {
        let mut v = Vec::new();
        self.seq_into(i, &mut v);
        v
    }

    /// Decode read `i`'s binned qualities (representative Phred values) into
    /// `out`; leaves `out` empty and returns false when the read has none.
    pub fn qual_into(&self, i: usize, out: &mut Vec<u8>) -> bool {
        out.clear();
        if !self.has_qual[i] {
            return false;
        }
        let (s, e) = (self.base_off[i], self.base_off[i + 1]);
        out.reserve((e - s) as usize);
        Self::unpack(&self.quals, &QUAL_LUT, s, e, out);
        true
    }

    /// Materialise read `i` as a [`Record`] (small-data helpers only).
    pub fn record(&self, i: usize) -> Record {
        let mut qual = Vec::new();
        self.qual_into(i, &mut qual);
        Record {
            id: self.name(i).to_string(),
            seq: self.seq(i),
            qual,
        }
    }
}

/// Byte stream filled by a background thread, so decompression (on that
/// thread) overlaps parsing (on the caller's thread).
struct ChannelReader {
    rx: Receiver<std::io::Result<Vec<u8>>>,
    cur: Vec<u8>,
    pos: usize,
    done: bool,
}

impl ChannelReader {
    const BLOCK: usize = 4 << 20;

    fn spawn(mut src: Box<dyn Read + Send>) -> Self {
        let (tx, rx) = sync_channel::<std::io::Result<Vec<u8>>>(4);
        std::thread::spawn(move || loop {
            let mut buf = vec![0u8; Self::BLOCK];
            let mut filled = 0usize;
            let mut eof = false;
            while filled < buf.len() {
                match src.read(&mut buf[filled..]) {
                    Ok(0) => {
                        eof = true;
                        break;
                    }
                    Ok(n) => filled += n,
                    Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
                    Err(e) => {
                        let _ = tx.send(Err(e));
                        return;
                    }
                }
            }
            buf.truncate(filled);
            if filled > 0 && tx.send(Ok(buf)).is_err() {
                return;
            }
            if eof {
                return; // dropping `tx` signals end of stream
            }
        });
        ChannelReader {
            rx,
            cur: Vec::new(),
            pos: 0,
            done: false,
        }
    }
}

impl Read for ChannelReader {
    fn read(&mut self, out: &mut [u8]) -> std::io::Result<usize> {
        while self.pos >= self.cur.len() {
            if self.done {
                return Ok(0);
            }
            match self.rx.recv() {
                Ok(Ok(buf)) => {
                    self.cur = buf;
                    self.pos = 0;
                }
                Ok(Err(e)) => {
                    self.done = true;
                    return Err(e);
                }
                Err(_) => {
                    self.done = true;
                    return Ok(0);
                }
            }
        }
        let n = out.len().min(self.cur.len() - self.pos);
        out[..n].copy_from_slice(&self.cur[self.pos..self.pos + n]);
        self.pos += n;
        Ok(n)
    }
}

fn trim_eol(l: &mut Vec<u8>) {
    while matches!(l.last(), Some(b'\n') | Some(b'\r')) {
        l.pop();
    }
}

/// Text after the header marker up to the first whitespace.
fn header_name(h: &[u8]) -> &[u8] {
    let body = &h[1..];
    let end = body
        .iter()
        .position(|c| c.is_ascii_whitespace())
        .unwrap_or(body.len());
    &body[..end]
}

/// Byte-oriented FASTA/FASTQ parser packing straight into the store.
/// Returns `(records stored, records shorter than min_len)`.
fn parse_fastx<R: BufRead>(
    br: &mut R,
    st: &mut ReadStore,
    min_len: usize,
) -> Result<(usize, usize)> {
    let mut line: Vec<u8> = Vec::with_capacity(1 << 16);
    let mut header: Vec<u8> = Vec::new();
    let mut seq: Vec<u8> = Vec::with_capacity(1 << 16);
    let mut qual: Vec<u8> = Vec::with_capacity(1 << 16);
    let mut have_header = false;
    let mut is_fastq: Option<bool> = None;
    let (mut n, mut filtered) = (0usize, 0usize);
    loop {
        if !have_header {
            loop {
                line.clear();
                if br.read_until(b'\n', &mut line)? == 0 {
                    return Ok((n, filtered));
                }
                trim_eol(&mut line);
                if !line.is_empty() {
                    break;
                }
            }
            std::mem::swap(&mut header, &mut line);
        }
        have_header = false;
        let first = header[0];
        let fq = *is_fastq.get_or_insert(first == b'@');
        if first != b'@' && first != b'>' {
            let shown: String = String::from_utf8_lossy(&header).chars().take(40).collect();
            return Err(Error::Parse(format!(
                "expected FASTA '>' or FASTQ '@' header, found: {shown}"
            )));
        }
        seq.clear();
        qual.clear();
        let mut has_q = false;
        if fq {
            let name_s = String::from_utf8_lossy(header_name(&header)).into_owned();
            if br.read_until(b'\n', &mut seq)? == 0 {
                return Err(Error::Parse(format!("truncated FASTQ record '{name_s}'")));
            }
            trim_eol(&mut seq);
            line.clear();
            if br.read_until(b'\n', &mut line)? == 0 {
                return Err(Error::Parse(format!("missing '+' line in '{name_s}'")));
            }
            if br.read_until(b'\n', &mut qual)? == 0 {
                return Err(Error::Parse(format!("missing quality line in '{name_s}'")));
            }
            trim_eol(&mut qual);
            if qual.len() == seq.len() && !seq.is_empty() {
                for q in qual.iter_mut() {
                    *q = q.saturating_sub(33).min(93);
                }
                has_q = true;
            }
        } else {
            loop {
                line.clear();
                if br.read_until(b'\n', &mut line)? == 0 {
                    break;
                }
                trim_eol(&mut line);
                if line.first() == Some(&b'>') || line.first() == Some(&b'@') {
                    std::mem::swap(&mut header, &mut line);
                    // `line` now holds the finished record's header.
                    have_header = true;
                    break;
                }
                seq.extend_from_slice(&line);
            }
        }
        let name = if have_header {
            header_name(&line)
        } else {
            header_name(&header)
        };
        if seq.len() >= min_len {
            st.push(name, &seq, if has_q { Some(&qual) } else { None });
            n += 1;
        } else {
            filtered += 1;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roundtrip_bases_quals_and_ns() {
        let reads = vec![
            (
                b"r1".to_vec(),
                b"ACGTACGTTGCA".to_vec(),
                Some(vec![3u8, 12, 25, 40, 41, 0, 9, 10, 19, 20, 29, 30]),
            ),
            (b"r2".to_vec(), b"NNACGNTTANN".to_vec(), None),
            (
                b"r3".to_vec(),
                b"GGGGCCCCAAAATTTTA".to_vec(),
                Some(vec![35; 17]),
            ),
            (b"r4".to_vec(), b"T".to_vec(), Some(vec![2])),
            (b"r5".to_vec(), b"acgun".to_vec(), None),
        ];
        let mut st = ReadStore::new();
        for (n, s, q) in &reads {
            st.push(n, s, q.as_deref());
        }
        assert_eq!(st.len(), 5);
        let mut buf = Vec::new();
        let mut qb = Vec::new();
        for (i, (n, s, q)) in reads.iter().enumerate() {
            assert_eq!(st.name(i).as_bytes(), &n[..]);
            st.seq_into(i, &mut buf);
            let want: Vec<u8> = s.iter().map(|&b| crate::seq::normalize_base(b)).collect();
            assert_eq!(buf, want, "read {i}");
            let has = st.qual_into(i, &mut qb);
            assert_eq!(has, q.is_some());
            if let Some(q) = q {
                let want: Vec<u8> = q.iter().map(|&x| QBIN_REPR[qbin(x) as usize]).collect();
                assert_eq!(qb, want);
            }
            assert_eq!(st.read_len(i), s.len());
        }
        assert_eq!(
            st.total_bases(),
            reads.iter().map(|r| r.1.len() as u64).sum::<u64>()
        );
    }

    #[test]
    fn parses_fasta_and_fastq() {
        let fa = b">a desc\nACGT\nAC\n\n>b\nTTTT\n>c\nNN\n";
        let mut st = ReadStore::new();
        let (n, f) = parse_fastx(&mut &fa[..], &mut st, 3).unwrap();
        assert_eq!((n, f), (2, 1));
        assert_eq!(st.name(0), "a");
        assert_eq!(st.seq(0), b"ACGTAC");
        assert_eq!(st.name(1), "b");
        assert_eq!(st.seq(1), b"TTTT");

        let fq = b"@r1 x\r\nACGTN\r\n+\r\nIIII#\r\n@r2\nGG\n+\n!!\n";
        let mut st = ReadStore::new();
        let (n, _) = parse_fastx(&mut &fq[..], &mut st, 1).unwrap();
        assert_eq!(n, 2);
        assert_eq!(st.seq(0), b"ACGTN");
        let mut q = Vec::new();
        assert!(st.qual_into(0, &mut q));
        assert_eq!(q, vec![40, 40, 40, 40, 5]);
        assert_eq!(st.name(1), "r2");
    }
}
