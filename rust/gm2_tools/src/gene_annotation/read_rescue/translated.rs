//! Scratch for a single read or a bounded, in-order replay of one family's
//! paired reads. Only sequence-derived data can cross the copy-resolution step.
use super::WIDTH;
use crate::gene_annotation::{complement, fast_codon};
use std::io;

#[derive(Clone, Copy)]
pub(super) struct Read<'a> {
    pub dna: &'a [u8],
    pub reverse: &'a [u8],
    pub peptides: &'a [u8],
}

// A strand of length n has n - 2 complete codons across its three frames.
fn size(n: usize) -> usize {
    if n < WIDTH {
        n
    } else {
        2 * n + 2 * (n - 2)
    }
}

impl<'a> Read<'a> {
    fn view(bytes: &'a [u8], len: usize) -> Self {
        let (dna, rest) = bytes.split_at(len);
        let (reverse, peptides) = rest.split_at(if len < WIDTH { 0 } else { len });
        Self {
            dna,
            reverse,
            peptides,
        }
    }
}

#[derive(Default)]
pub(super) struct Buffer {
    bytes: Vec<u8>,
    lengths: Vec<usize>,
}

impl Buffer {
    pub fn clear(&mut self) {
        self.bytes.clear();
        self.lengths.clear();
    }

    pub fn push(&mut self, dna: &[u8]) -> io::Result<Read<'_>> {
        let start = self.bytes.len();
        self.bytes.reserve(size(dna.len()));
        self.bytes.extend_from_slice(dna);
        if dna.len() >= WIDTH {
            std::str::from_utf8(dna).map_err(io::Error::other)?;
            self.bytes
                .extend(dna.iter().rev().map(|&b| complement(b) as u8));
            let end = self.bytes.len();
            self.bytes.resize(start + size(dna.len()), 0);
            let (strands, peptides) = self.bytes[start..].split_at_mut(end - start);
            let mut out = peptides.iter_mut();
            for strand in strands.chunks_exact(dna.len()) {
                for frame in 0..3 {
                    for codon in strand[frame..].as_chunks::<3>().0.iter() {
                        *out.next().unwrap() = fast_codon(codon);
                    }
                }
            }
        }
        self.lengths.push(dna.len());
        Ok(Read::view(&self.bytes[start..], dna.len()))
    }

    pub fn fits(&self, first: usize, second: usize) -> bool {
        // Never let unusually deep families retain an unbounded translation
        // cache. Fall back to streaming the complete source again.
        const LIMIT: usize = 2 << 20;
        self.bytes.len()
            + size(first)
            + size(second)
            + (self.lengths.len() + 2) * size_of::<usize>()
            <= LIMIT
    }

    pub fn pairs(&self) -> impl Iterator<Item = [Read<'_>; 2]> {
        let mut bytes = self.bytes.as_slice();
        debug_assert!(self.lengths.len().is_multiple_of(2));
        self.lengths.as_chunks::<2>().0.iter().map(move |lens| {
            [lens[0], lens[1]].map(|n| {
                let (data, rest) = bytes.split_at(size(n));
                bytes = rest;
                Read::view(data, n)
            })
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gene_annotation::{codon_aa, reverse_complement};

    #[test]
    fn all_frames_match_scalar_translation_and_replay() {
        let mut buffer = Buffer::default();
        let alphabet = "ACGTuUacgtRYKMSWBDHVN-";
        let dna = format!("{}{}", alphabet.repeat(3), "GTACCGAT".repeat(17));
        for n in 0..162 {
            buffer.push(&dna.as_bytes()[..n]).unwrap();
        }
        for (n, read) in buffer.pairs().flatten().enumerate() {
            assert_eq!(read.dna, &dna.as_bytes()[..n]);
            if n < WIDTH {
                assert!(read.peptides.is_empty());
                continue;
            }
            let reverse = reverse_complement(&dna[..n]);
            assert_eq!(read.reverse, reverse.as_bytes());
            let mut expected = Vec::new();
            for strand in [read.dna, read.reverse] {
                for frame in 0..3 {
                    expected.extend(
                        strand[frame..]
                            .as_chunks::<3>()
                            .0
                            .iter()
                            .map(|c| codon_aa(c) as u8),
                    );
                }
            }
            assert_eq!(read.peptides, expected);
        }
        for &a in alphabet.as_bytes() {
            for &b in alphabet.as_bytes() {
                for &c in alphabet.as_bytes() {
                    let mut buf = Buffer::default();
                    let read = buf.push(&[a, b, c].repeat(6)).unwrap();
                    assert_eq!(read.peptides[0], codon_aa(&[a, b, c]) as u8);
                }
            }
        }
    }
}
