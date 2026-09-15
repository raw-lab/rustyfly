//! Sequence handling: 2-bit DNA codec, reverse complement, and a streaming
//! FASTA/FASTQ reader that transparently handles gzip.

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
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' | b'U' | b'u' => Some(3),
        _ => None,
    }
}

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

/// Open a file, transparently decompressing if it starts with the gzip magic.
fn open_maybe_gzip(path: &Path) -> Result<Box<dyn Read>> {
    let mut f = File::open(path).map_err(|e| Error::Io(format!("{}: {e}", path.display())))?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    // Re-open so the reader sees the file from the beginning. (Seek would also
    // work, but re-opening keeps the trait object simple and works on pipes too
    // when the caller passes a regular file.)
    drop(f);
    let f = File::open(path)?;
    if n == 2 && magic == [0x1f, 0x8b] {
        Ok(Box::new(MultiGzDecoder::new(f)))
    } else {
        Ok(Box::new(f))
    }
}

/// Streaming reader over FASTA or FASTQ (auto-detected from the first non-blank
/// character: `>` = FASTA, `@` = FASTQ).
pub struct FastxReader {
    inner: BufReader<Box<dyn Read>>,
    peeked: Option<String>,
    is_fastq: Option<bool>,
}

impl FastxReader {
    /// Open a path for reading (plain or gzip).
    pub fn from_path<P: AsRef<Path>>(path: P) -> Result<Self> {
        let r = open_maybe_gzip(path.as_ref())?;
        Ok(Self {
            inner: BufReader::with_capacity(1 << 20, r),
            peeked: None,
            is_fastq: None,
        })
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
            let _qual = self
                .next_line()?
                .ok_or_else(|| Error::Parse(format!("missing quality line in '{id}'")))?;
            let seq: Vec<u8> = seq_line.bytes().map(normalize_base).collect();
            Ok(Some(Record { id, seq }))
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
            Ok(Some(Record { id, seq }))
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

/// Read all records from one or more input paths, concatenated in order.
pub fn read_all_paths<P: AsRef<Path>>(paths: &[P]) -> Result<Vec<Record>> {
    let mut all = Vec::new();
    for p in paths {
        let recs = FastxReader::from_path(p)?.read_all()?;
        all.extend(recs);
    }
    if all.is_empty() {
        return Err(Error::Empty("no reads found in input(s)".into()));
    }
    Ok(all)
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
}
