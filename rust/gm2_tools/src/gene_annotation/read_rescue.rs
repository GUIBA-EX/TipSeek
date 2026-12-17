//! Secondary recruitment from the pre-assembly family read pool. All
//! proposals are placed against the frozen protein and original SCO mask.
use super::{
    codon_aa,
    exon_recovery::{MaskInterval, ScoSequence},
    local_exons::{informative, Index},
    reads::{pair_paths, Reads},
    reverse_complement,
};
use std::{io, path::Path};

const K: usize = 6;
const WIDTH: usize = 3 * K;
#[derive(Default, Debug)]
pub struct Report {
    pub available: bool,
    pub pairs: usize,
    pub recruited: usize,
    pub rejected_branches: usize,
    pub contigs: Vec<Contig>,
}
#[derive(Debug)]
pub struct Contig {
    pub start: usize,
    pub dna: String,
    pub added: usize,
    pub min_starts: usize,
    pub short: bool,
    pub extension: Option<&'static str>,
}

// One template can support a tile only once. Repeated starts, including
// identical read copies, cannot satisfy the minimum by increasing depth.
#[derive(Default)]
struct Tile {
    word: [u8; WIDTH],
    starts: Vec<isize>,
    last_pair: usize,
    short: bool,
    branch: bool,
    novel: bool,
    tolerant: bool,
    anchored: bool,
}
impl Tile {
    fn observe(&mut self, word: &[u8], pair: usize, start: isize, short: bool) {
        if self.starts.is_empty() {
            self.word.copy_from_slice(word);
            self.short = short;
        }
        if word != self.word {
            self.branch = true;
            return;
        }
        self.short &= short;
        if pair != self.last_pair && !self.starts.contains(&start) && self.starts.len() < 32 {
            self.starts.push(start);
            self.last_pair = pair;
        }
    }
    fn supported(&self) -> bool {
        !self.branch
            && self.starts.len()
                >= match (self.tolerant, self.anchored) {
                    (true, false) => 4,
                    (true, true) => 3,
                    (false, true) => 2,
                    _ if self.short => 2,
                    _ => 3,
                }
    }
}

struct Assembler<'a> {
    protein: &'a [u8],
    index: Index<'a>,
    baseline: &'a [u8],
    missing: Vec<bool>,
    tiles: Vec<Tile>,
    aa: Vec<u8>,
    adaptive: bool,
    changed_from: Option<&'a [u8]>,
    from_library: bool,
}
impl<'a> Assembler<'a> {
    fn new(protein: &'a str, recovered: &'a ScoSequence) -> Self {
        let mut missing = vec![false; protein.len()];
        for mask in &recovered.mask_intervals {
            if mask.reason == "missing_evidence" {
                let end = (mask.end / 3).min(protein.len());
                let start = mask.start.div_ceil(3).min(end);
                missing[start..end].fill(true);
            }
        }
        for &i in &recovered.paralog_conflicts.positions {
            if let Some(m) = missing.get_mut(i) {
                *m = false;
            }
        }
        Self {
            protein: protein.as_bytes(),
            index: Index::new(protein.as_bytes()),
            baseline: recovered.sequence.as_bytes(),
            missing,
            tiles: (0..protein.len()).map(|_| Tile::default()).collect(),
            aa: Vec::new(),
            adaptive: false,
            changed_from: None,
            from_library: false,
        }
    }

    // Maximal exact peptide matches must have unique anchors at both ends.
    // Overlapping placements in rival frames on the same read are rejected.
    fn recruit(&mut self, read: &[u8], pair: usize) -> io::Result<bool> {
        if read.len() < WIDTH {
            return Ok(false);
        }
        let reverse = reverse_complement(std::str::from_utf8(read).map_err(io::Error::other)?);
        let mut hits = Vec::new();
        for (rev, dna) in [(false, read), (true, reverse.as_bytes())] {
            for frame in 0..3 {
                let aa = &mut self.aa;
                aa.clear();
                aa.extend(dna[frame..].chunks_exact(3).map(|c| codon_aa(c) as u8));
                for i in 0..aa.len().saturating_sub(K - 1) {
                    let Some(q) = self.index.lookup(&aa[i..i + 5]) else {
                        continue;
                    };
                    if i > 0 && q > 0 && aa[i - 1] == self.protein[q - 1] {
                        continue;
                    }
                    let n = aa[i..]
                        .iter()
                        .zip(&self.protein[q..])
                        .take_while(|(a, b)| a == b)
                        .count();
                    // Join exact flanks across one internal substitution.
                    // Both anchors have to be unique on this protein.
                    if self.adaptive && i + n < aa.len() && q + n < self.protein.len() {
                        let extra = aa[i + n + 1..]
                            .iter()
                            .zip(&self.protein[q + n + 1..])
                            .take_while(|(x, y)| x == y)
                            .count();
                        let len = n + 1 + extra;
                        if extra >= 5
                            && len >= 14
                            && self.missing[q..q + len].contains(&true)
                            && self.index.lookup(&aa[i + len - 5..i + len]) == Some(q + len - 5)
                            && informative(&aa[i..i + len])
                            && informative(&self.protein[q..q + len])
                        {
                            let start = frame + 3 * i;
                            let raw = if rev {
                                read.len() - start - 3 * len
                            } else {
                                start
                            };
                            hits.push((raw, raw + 3 * len, rev, start, q, len, true));
                        }
                    }
                    if n < K
                        || !self.missing[q..q + n].contains(&true)
                        || self.index.lookup(&aa[i + n - 5..i + n]) != Some(q + n - 5)
                        || !informative(&aa[i..i + n])
                    {
                        continue;
                    }
                    let start = frame + 3 * i;
                    let end = start + 3 * n;
                    if n < 10 {
                        let left = start >= 2 && &dna[start - 2..start] == b"AG";
                        let right = dna.get(end..end + 2) == Some(b"GT");
                        if !(left && right || n >= 8 && (left || right)) {
                            continue;
                        }
                    }
                    let raw = if rev { read.len() - end } else { start };
                    hits.push((raw, raw + 3 * n, rev, start, q, n, false));
                }
            }
        }
        let mut recruited = false;
        for (j, &(lo, hi, rev, start, q, n, tolerant)) in hits.iter().enumerate() {
            if hits.iter().enumerate().any(|(k, h)| {
                j != k && h.0 < hi && h.1 > lo && (h.2 != rev || h.3 + 3 * q != start + 3 * h.4)
            }) {
                continue;
            }
            let dna = if rev { reverse.as_bytes() } else { read };
            let seq = &dna[start..start + 3 * n];
            if self.baseline[3 * q..3 * (q + n)]
                .iter()
                .zip(seq)
                .any(|(&a, &b)| a != b'N' && a != b)
            {
                continue;
            }
            // Never relax support across a masked conflict. The low-depth
            // exception requires an observed three-codon anchor in this read.
            let mut run = 0;
            let mut anchored = false;
            if self.adaptive {
                let mut unsafe_site = false;
                for t in q..q + n {
                    if self.baseline[t * 3..t * 3 + 3].contains(&b'N') {
                        run = 0;
                        unsafe_site |= !self.missing[t];
                    } else {
                        run += 1;
                        anchored |= run >= 3;
                    }
                }
                if unsafe_site {
                    continue;
                }
            }
            let offset = (q * 3) as isize - start as isize;
            for k in 0..=n - K {
                let tile = &mut self.tiles[q + k];
                if tile.starts.is_empty() {
                    tile.anchored = anchored;
                } else {
                    tile.anchored &= anchored;
                }
                tile.tolerant |= tolerant;
                let before = tile.starts.len();
                tile.observe(&seq[3 * k..3 * k + WIDTH], pair, offset, n < 10);
                if tile.starts.len() > before {
                    tile.novel |= self.from_library
                        || self
                            .changed_from
                            .is_some_and(|old| old[q..q + n] != self.protein[q..q + n]);
                }
            }
            recruited = true;
        }
        Ok(recruited)
    }

    // Lay out supported 18-mers at their fixed positions. Every graph
    // edge requires an exact 15-nt overlap; never walk through a branch.
    fn assemble(self, r: &mut Report) {
        let mut blocked = vec![false; self.tiles.len()];
        for (i, t) in self.tiles.iter().enumerate() {
            if t.branch {
                r.rejected_branches += 1;
                let hi = (i + K).min(blocked.len());
                blocked[i.saturating_sub(K - 1)..hi].fill(true);
            }
            if !t.supported() {
                continue;
            }
            for j in i.saturating_sub(K - 1)..i {
                let u = &self.tiles[j];
                let shift = (i - j) * 3;
                if u.supported() && u.word[shift..] != t.word[..WIDTH - shift] {
                    blocked[j] = true;
                    blocked[i] = true;
                }
            }
        }
        let mut i = 0;
        while i < self.tiles.len() {
            let t = &self.tiles[i];
            if blocked[i] || !t.supported() {
                i += 1;
                continue;
            }
            let mut seq = t.word.to_vec();
            let mut depth = t.starts.len();
            let mut short = t.short;
            let mut tolerant = t.tolerant;
            let first = i;
            i += 1;
            while i < self.tiles.len() && !blocked[i] && self.tiles[i].supported() {
                let u = &self.tiles[i];
                seq.extend_from_slice(&u.word[WIDTH - 3..]);
                depth = depth.min(u.starts.len());
                short &= u.short;
                tolerant |= u.tolerant;
                i += 1;
            }
            // Disconnected paths can overlap on the backbone. Trim the
            // duplicated prefix; a shared coordinate can be called only once.
            let previous = r.contigs.last().map_or(0, |h| h.start + h.dna.len());
            let trim = previous.saturating_sub(first * 3);
            if trim >= seq.len() {
                continue;
            }
            let start = first * 3 + trim;
            let mut called = 0;
            for (k, codon) in seq[trim..].chunks_exact_mut(3).enumerate() {
                let pos = start / 3 + k;
                if self.missing[pos] {
                    called += 3;
                } else if self.baseline[pos * 3..pos * 3 + 3].contains(&b'N') {
                    codon.fill(b'N');
                }
            }
            if called > 0 {
                r.contigs.push(Contig {
                    start,
                    dna: String::from_utf8(seq[trim..].to_vec()).unwrap(),
                    added: called,
                    min_starts: depth,
                    short,
                    extension: self.adaptive.then_some(if tolerant {
                        "tolerant_path"
                    } else {
                        "adaptive_path"
                    }),
                });
            }
        }
    }
}

fn apply(recovered: &mut ScoSequence, r: &Report) {
    let mut seq = std::mem::take(&mut recovered.sequence).into_bytes();
    for h in &r.contigs {
        for (i, (slot, b)) in seq[h.start..].iter_mut().zip(h.dna.bytes()).enumerate() {
            if *slot == b'N' && b != b'N' {
                if i % 3 == 0 {
                    recovered.read_codons.push((h.start + i) / 3);
                }
                *slot = b;
                recovered.missing_nt -= 1;
            }
        }
    }
    update_masks(recovered, seq);
}

pub(super) fn update_masks(recovered: &mut ScoSequence, seq: Vec<u8>) {
    let mut masks = Vec::new();
    for mask in std::mem::take(&mut recovered.mask_intervals) {
        let mut p = mask.start;
        while p < mask.end {
            if seq[p] != b'N' {
                p += 1;
                continue;
            }
            let start = p;
            while p < mask.end && seq[p] == b'N' {
                p += 1;
            }
            masks.push(MaskInterval {
                start,
                end: p,
                reason: mask.reason,
            });
        }
    }
    recovered.mask_intervals = masks;
    recovered.sequence = String::from_utf8(seq).unwrap();
}

pub fn recover(
    root: &Path,
    sample: &str,
    family: &str,
    protein: &str,
    recovered: &mut ScoSequence,
) -> io::Result<Report> {
    recover_mode(root, sample, family, protein, recovered, false)
}

pub fn recover_mode(
    root: &Path,
    sample: &str,
    family: &str,
    protein: &str,
    recovered: &mut ScoSequence,
    adaptive: bool,
) -> io::Result<Report> {
    if protein.len().checked_mul(3) != Some(recovered.sequence.len()) || !protein.is_ascii() {
        return Err(io::Error::other(
            "rescue requires matching protein coordinates before terminal stop",
        ));
    }
    let mut report = Report::default();
    let Some((a, b)) = pair_paths(root, sample, family)? else {
        return Ok(report);
    };
    if std::fs::canonicalize(&a)? == std::fs::canonicalize(&b)? {
        return Err(io::Error::other("rescue mates must use different files"));
    }
    report.available = true;
    let (mut r1, mut r2) = (Reads::open(&a)?, Reads::open(&b)?);
    let mut votes = Vec::new();
    votes.resize_with(recovered.copy_path.sites.len(), Default::default);
    let mut assembler = Assembler::new(protein, recovered);
    let mut shadow = adaptive.then(|| {
        let mut a = Assembler::new(protein, recovered);
        a.adaptive = true;
        a
    });
    loop {
        let pair = match (r1.next()?, r2.next()?) {
            (None, None) => break,
            (Some(a), Some(b)) if a.0 == b.0 => (a.1, b.1),
            _ => {
                return Err(io::Error::other(format!(
                    "{sample}/{family}: unmatched rescue reads"
                )))
            }
        };
        report.pairs += 1;
        recovered
            .copy_path
            .observe(&mut votes, &pair.0, report.pairs);
        recovered
            .copy_path
            .observe(&mut votes, &pair.1, report.pairs);
        let x = assembler.recruit(&pair.0, report.pairs)?;
        let y = assembler.recruit(&pair.1, report.pairs)?;
        let more = if let Some(a) = &mut shadow {
            a.recruit(&pair.0, report.pairs)? | a.recruit(&pair.1, report.pairs)?
        } else {
            false
        };
        report.recruited += usize::from(x || y || more);
    }
    // Both passes saw exactly the same original mask. An extension
    // must agree with every call already accepted in the strict pass.
    let mut extra = Report::default();
    if let Some(mut a) = shadow {
        for (i, t) in assembler.tiles.iter().enumerate() {
            a.tiles[i].branch |= t.branch;
        }
        a.assemble(&mut extra);
    }
    assembler.assemble(&mut report);
    recovered.copy_path.record(votes);
    apply(recovered, &report);
    if adaptive {
        commit_extra(recovered, &mut extra);
        report.contigs.extend(extra.contigs);
    }
    Ok(report)
}

fn commit_extra(recovered: &mut ScoSequence, extra: &mut Report) {
    extra.contigs.retain_mut(|h| {
        let old = &recovered.sequence.as_bytes()[h.start..h.start + h.dna.len()];
        let mut n = 0;
        for (&b, c) in old.iter().zip(h.dna.bytes()) {
            if c == b'N' {
                continue;
            }
            if b == b'N' {
                n += 1;
            } else if b != c {
                return false;
            }
        }
        h.added = n;
        n > 0
    });
    apply(recovered, extra);
}

/// Evidence for the two optional passes. The family pool and library
/// are kept separate so an existing template cannot be counted twice.
#[derive(Default, Debug)]
pub struct Extension {
    pub reference: Report,
    pub library: Report,
    pub assigned: usize,
    pub duplicate: usize,
}

fn additional_pass(mut a: Assembler<'_>, r: &mut Report, library: bool) {
    for t in &mut a.tiles {
        if !t.novel || t.starts.len() < 3 {
            t.starts.clear();
        }
    }
    a.assemble(r);
    for h in &mut r.contigs {
        h.extension = Some(if library {
            "library"
        } else {
            "multi_reference"
        });
    }
}

pub fn extend(
    root: &Path,
    sample: &str,
    family: &str,
    protein: &str,
    sco: &mut ScoSequence,
    library: Option<&Path>,
) -> io::Result<Extension> {
    use std::{collections::HashSet, io::BufRead};
    let mut extra = Extension::default();
    let guide = sco
        .copy_path
        .guide
        .as_ref()
        .ok_or_else(|| io::Error::other("missing reference profile"))?;
    if sco.sequence.len() != 3 * protein.len() || guide.consensus.len() != protein.len() {
        return Err(io::Error::other("invalid guide length"));
    }
    let template = guide.template(protein);
    let changed = guide.changed > 0;
    let active = library.is_some_and(Path::is_file);
    if !changed && !active {
        return Ok(extra);
    }
    let mut a = Assembler::new(&template, sco);
    a.adaptive = true;
    a.changed_from = Some(protein.as_bytes());
    let mut old = HashSet::new();
    let mut combined = active.then(|| {
        let mut x = Assembler::new(&template, sco);
        x.adaptive = true;
        x
    });
    if let Some((p, q)) = pair_paths(root, sample, family)? {
        let (mut left, mut right) = (Reads::open(&p)?, Reads::open(&q)?);
        extra.reference.available = true;
        loop {
            let (u, v) = match (left.next()?, right.next()?) {
                (None, None) => break,
                (Some(x), Some(y)) if x.0 == y.0 => (x.1, y.1),
                _ => return Err(io::Error::other("inconsistent family pairs in extension")),
            };
            extra.reference.pairs += 1;
            let id = extra.reference.pairs;
            if changed && (a.recruit(&u, id)? | a.recruit(&v, id)?) {
                extra.reference.recruited += 1;
            }
            if let Some(x) = &mut combined {
                x.recruit(&u, id)?;
                x.recruit(&v, id)?;
                old.insert((u, v));
            }
        }
    }
    if changed {
        additional_pass(a, &mut extra.reference, false);
    }
    if let (Some(mut x), Some(path)) = (combined, library) {
        extra.library.available = true;
        x.from_library = true;
        let reader = std::io::BufReader::new(std::fs::File::open(path)?);
        for line in reader.lines() {
            let line = line?;
            let (u, v) = line
                .split_once('\t')
                .ok_or_else(|| io::Error::other("invalid library pair"))?;
            extra.assigned += 1;
            let pair = (u.as_bytes().to_vec(), v.as_bytes().to_vec());
            if !old.insert(pair) {
                extra.duplicate += 1;
                continue;
            }
            extra.library.pairs += 1;
            let id = extra.reference.pairs + extra.library.pairs;
            if x.recruit(u.as_bytes(), id)? | x.recruit(v.as_bytes(), id)? {
                extra.library.recruited += 1;
            }
        }
        additional_pass(x, &mut extra.library, true);
    }
    // Neither pass can seed the other. Reject conflicting library
    // predictions and count only the net additions beyond P3-C.
    apply(sco, &extra.reference);
    commit_extra(sco, &mut extra.library);
    Ok(extra)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gene_annotation::exon_recovery::{aligned_sequence, reconstruct_with_candidates};
    use std::collections::BTreeMap;
    const DNA: &str = "ATGGCTGAATTTGGTTGGAAACCTGTTACTTATTTACAAGATTCTAATTGTATTCGTCAT";
    const AA: &str = "MAEFGWKPVTYLQDSNCIRH";
    fn empty() -> ScoSequence {
        reconstruct_with_candidates(
            &[],
            &BTreeMap::from([("p".to_owned(), AA.to_owned())]),
            None,
            &BTreeMap::new(),
        )
        .unwrap()
    }
    fn run(result: &mut ScoSequence, reads: &[(usize, String)]) -> Report {
        let mut a = Assembler::new(AA, result);
        for (pair, s) in reads {
            a.recruit(s.as_bytes(), *pair).unwrap();
        }
        let mut r = Report::default();
        a.assemble(&mut r);
        apply(result, &r);
        r
    }
    #[test]
    fn overlapping_reads_assemble_beyond_one_read_and_project_gapped_backbone() {
        let mut result = empty();
        let mut reads = Vec::new();
        for (k, part) in [&DNA[..42], &DNA[18..]].into_iter().enumerate() {
            for i in 0..3 {
                let raw = format!("{}{}", "N".repeat(i), part);
                reads.push((
                    3 * k + i + 1,
                    if i == 1 {
                        reverse_complement(&raw)
                    } else {
                        raw
                    },
                ));
            }
        }
        let report = run(&mut result, &reads);
        assert_eq!(result.sequence, DNA);
        assert_eq!(report.contigs.len(), 1);
        assert_eq!(result.missing_nt, 0);
        assert!(result.mask_intervals.is_empty());
        let gapped = BTreeMap::from([("p".into(), format!("{}-{}", &AA[..8], &AA[8..]))]);
        assert_eq!(
            aligned_sequence(&[], &BTreeMap::new(), &gapped, &result).unwrap(),
            format!("{}NNN{}", &DNA[..24], &DNA[24..])
        );
    }

    #[test]
    fn short_exons_need_distinct_pairs_starts_and_splice_evidence() {
        let short = &DNA[..21];
        let first = format!("AG{short}GT");
        let second = format!("NN{first}");
        for inputs in [
            vec![(1, first.clone()), (1, second.clone())],
            vec![(1, first.clone()), (2, first.clone())],
            vec![(1, short.to_owned()), (2, format!("NN{short}"))],
        ] {
            assert!(run(&mut empty(), &inputs).contigs.is_empty());
        }
        let mut result = empty();
        let r = run(&mut result, &[(1, first), (2, second)]);
        assert!(r.contigs[0].short);
        assert_eq!(r.contigs[0].min_starts, 2);
        assert_eq!(&result.sequence[..21], short);
        assert_eq!(result.missing_nt, 39);
        assert_eq!(result.mask_intervals[0].start, 21);
    }

    #[test]
    fn no_copy_voting_or_replacement_of_conflicting_sites() {
        let mut result = empty();
        let mut inputs = vec![
            (1, DNA.to_owned()),
            (2, format!("N{DNA}")),
            (3, format!("NN{DNA}")),
        ];
        inputs.push((4, DNA.replace("GCT", "GCC")));
        let report = run(&mut result, &inputs);
        assert!(report.rejected_branches > 0);
        assert_eq!(&result.sequence[3..6], "NNN");
        let mut result = empty();
        result.mask_intervals = vec![
            MaskInterval {
                start: 0,
                end: 3,
                reason: "base_conflict",
            },
            MaskInterval {
                start: 3,
                end: 60,
                reason: "missing_evidence",
            },
        ];
        result.conflict_nt = 3;
        result.missing_nt = 57;
        result.paralog_conflicts.positions.insert(2);
        run(&mut result, &inputs[..3]);
        assert_eq!(&result.sequence[..9], "NNNGCTNNN");
        assert_eq!(result.conflict_nt, 3);
        assert_eq!(result.missing_nt, 3);
        assert_eq!(result.mask_intervals[0].reason, "base_conflict");
    }

    #[test]
    fn library_requires_a_new_start_and_filters_exact_duplicates() {
        let root = std::env::temp_dir().join(format!("ts-ext-{}", std::process::id()));
        let dir = root.join("s/filtered_pe");
        std::fs::create_dir_all(&dir).unwrap();
        for n in [1, 2] {
            std::fs::write(
                dir.join(format!("f_{n}.fastq")),
                format!(
                    "@a/{n}\n{DNA}\n+\n{}\n@b/{n}\nN{DNA}\n+\n{}\n",
                    "I".repeat(DNA.len()),
                    "I".repeat(DNA.len() + 1)
                ),
            )
            .unwrap();
        }
        let file = root.join("f.pairs");
        let mut sco = empty();
        sco.copy_path.guide = Some(crate::gene_annotation::reference_check::Guide {
            consensus: AA.into(),
            ..Default::default()
        });
        std::fs::write(&file, format!("{DNA}\t{DNA}\n")).unwrap();
        let r = extend(&root, "s", "f", AA, &mut sco, Some(&file)).unwrap();
        assert_eq!(r.duplicate, 1);
        assert_eq!(sco.missing_nt, DNA.len());
        std::fs::write(&file, format!("NN{DNA}\tNN{DNA}\n").repeat(2)).unwrap();
        let r = extend(&root, "s", "f", AA, &mut sco, Some(&file)).unwrap();
        assert_eq!((r.assigned, r.duplicate, r.library.pairs), (2, 1, 1));
        assert_eq!(sco.sequence, DNA);
        std::fs::remove_dir_all(root).unwrap();
    }
    #[test]
    fn unmatched_reads_are_rejected_before_mutation() {
        let path = std::env::temp_dir().join(format!("ts-rescue-{}", std::process::id()));
        let dir = path.join("sample/filtered_pe");
        std::fs::create_dir_all(&dir).unwrap();
        let r1 = dir.join("f_1.fastq");
        let r2 = dir.join("f_2.fastq");
        std::fs::write(&r1, "@id/1\nACGT\n+\nIIII\n").unwrap();
        let mut result = empty();
        assert!(recover(&path, "sample", "f", AA, &mut result).is_err());
        std::fs::write(&r2, "@other/2\nACGT\n+\nIIII\n").unwrap();
        assert!(recover(&path, "sample", "f", AA, &mut result).is_err());
        assert_eq!(result.missing_nt, DNA.len());
        std::fs::remove_dir_all(path).unwrap();
    }
}

#[cfg(test)]
mod adaptive_tests {
    use super::*;
    use crate::gene_annotation::exon_recovery::reconstruct_with_candidates;
    use std::collections::BTreeMap;
    const DNA: &str = "ATGGCTGAATTTGGTTGGAAACCTGTTACTTATTTACAAGATTCTAATTGTATTCGTCAT";
    const AA: &str = "MAEFGWKPVTYLQDSNCIRH";
    fn read_calls(s: &str, n: usize, anchor: usize, adaptive: bool) -> String {
        let mut x = reconstruct_with_candidates(
            &[],
            &BTreeMap::from([("p".into(), AA.into())]),
            None,
            &BTreeMap::new(),
        )
        .unwrap();
        x.sequence.replace_range(..anchor, &DNA[..anchor]);
        x.mask_intervals[0].start = anchor;
        x.missing_nt -= anchor;
        let mut a = Assembler::new(AA, &x);
        a.adaptive = adaptive;
        for j in 0..n {
            a.recruit(format!("{}{s}", "N".repeat(j)).as_bytes(), j + 1)
                .unwrap();
        }
        let mut r = Report::default();
        a.assemble(&mut r);
        apply(&mut x, &r);
        assert_eq!(x.missing_nt, x.sequence.matches('N').count());
        x.sequence
    }
    #[test]
    fn two_starts_need_a_sample_anchor() {
        assert_eq!(read_calls(DNA, 2, 9, true), DNA);
        assert!(read_calls(DNA, 2, 9, false).contains('N'));
        assert!(read_calls(DNA, 2, 6, true).contains('N'));
        assert!(read_calls(DNA, 1, 9, true).contains('N'));
    }
    #[test]
    fn tolerate_a_substitution_only_with_flanks_and_support() {
        let mut variant = DNA.to_string();
        variant.replace_range(27..30, "GCT");
        assert_eq!(read_calls(&variant, 4, 0, true), variant);
        assert!(read_calls(&variant, 3, 0, true).contains('N'));
        assert!(read_calls(&variant, 4, 0, false).contains('N'));
        variant.replace_range(27..30, "TAA");
        assert!(read_calls(&variant, 4, 0, true).contains('N'));
    }
}
