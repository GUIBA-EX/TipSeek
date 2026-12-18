use super::{invalid, io, number, take, Data};

const EXTENDED: u8 = 4;
const MAX_READ: usize = 0x7f_ffff;

fn bases(seq: &[u8], dst: &mut Vec<u8>) -> bool {
    let start = dst.len();
    for chunk in seq.chunks(4) {
        let mut packed = 0;
        for (i, base) in chunk.iter().enumerate() {
            let code = match base.to_ascii_uppercase() {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => {
                    // Escape the whole mate, retaining all letters exactly as GM2 decodes them.
                    dst.truncate(start);
                    dst.extend(seq.iter().map(|b| {
                        if b.is_ascii_alphabetic() {
                            b.to_ascii_uppercase()
                        } else {
                            b'N'
                        }
                    }));
                    return true;
                }
            };
            packed |= code << (2 * i);
        }
        dst.push(packed);
    }
    false
}

pub(super) fn encode(pair: [(&[u8], &[u8]); 2], data: &mut Data) -> io::Result<()> {
    data.seq.clear();
    data.qual.clear();
    let long = pair.iter().any(|(s, _)| s.len() > u16::MAX as usize);
    data.seq.push(if long { EXTENDED } else { 0 });
    for (seq, qual) in pair {
        if seq.is_empty() || seq.len() > MAX_READ || seq.len() != qual.len() {
            return Err(invalid(
                "TSR requires two nonempty FASTQ mates with matching qualities",
            ));
        }
        if long {
            data.seq
                .extend_from_slice(&(seq.len() as u32).to_le_bytes());
        } else {
            data.seq
                .extend_from_slice(&(seq.len() as u16).to_le_bytes());
        }
    }
    for (i, (seq, qual)) in pair.into_iter().enumerate() {
        if bases(seq, &mut data.seq) {
            data.seq[0] |= 1 << i;
        }
        data.qual.extend(qual.iter().map(|q| q & 0x7f));
    }
    Ok(())
}

pub(super) fn decode(
    seq: &mut &[u8],
    qual: &mut Option<&[u8]>,
    out: [(&mut Vec<u8>, &mut Vec<u8>); 2],
) -> io::Result<()> {
    let tag = take(seq, 1)?[0];
    if tag & !7 != 0 {
        return Err(invalid("invalid TSR pair tag"));
    }
    let mut lengths = [0; 2];
    for n in &mut lengths {
        *n = if tag & EXTENDED != 0 {
            number(seq)? as usize
        } else {
            u16::from_le_bytes(take(seq, 2)?.try_into().unwrap()) as usize
        };
        if *n == 0 || *n > MAX_READ {
            return Err(invalid("invalid TSR mate length"));
        }
    }
    for (i, (bases, qualities)) in out.into_iter().enumerate() {
        let n = lengths[i];
        bases.clear();
        if tag & (1 << i) != 0 {
            bases.extend_from_slice(take(seq, n)?);
        } else {
            let packed = take(seq, n.div_ceil(4))?;
            bases.reserve(packed.len() * 4);
            for &b in packed {
                let b = b as usize;
                let alphabet = b"ACGT";
                bases.extend_from_slice(&[
                    alphabet[b & 3],
                    alphabet[(b >> 2) & 3],
                    alphabet[(b >> 4) & 3],
                    alphabet[b >> 6],
                ]);
            }
            bases.truncate(n);
        }
        qualities.clear();
        if let Some(q) = qual {
            qualities.extend_from_slice(take(q, n)?);
        }
    }
    Ok(())
}
