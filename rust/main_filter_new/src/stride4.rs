//! Exact stride-four rolling windows for short mapped k-mers. An invalid
//! symbol rejects the entire batch before lookup so scalar scanning can
//! resume at the correct absolute positions after each ambiguity.
use super::base_code;

pub(super) const MAX_BASES: usize = 256;
pub(super) const MAX_KEYS: usize = MAX_BASES / 4;

const fn reverse_quartets() -> [u8; 256] {
    let mut table = [0; 256];
    let mut i = 0;
    while i < 256 {
        let x = !(i as u8);
        table[i] = (x << 6) | ((x << 2) & 0x30) | ((x >> 2) & 0x0c) | (x >> 6);
        i += 1;
    }
    table
}
const RC: [u8; 256] = reverse_quartets();

fn pack_scalar(bases: &[u8], out: &mut [u32]) -> Option<()> {
    for (chunk, dst) in bases.as_chunks::<4>().0.iter().zip(out) {
        *dst = ((base_code(chunk[0])? << 6)
            | (base_code(chunk[1])? << 4)
            | (base_code(chunk[2])? << 2)
            | base_code(chunk[3])?) as u32;
    }
    Some(())
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn pack_avx2(bases: &[u8], out: &mut [u32]) -> Option<()> {
    use std::arch::x86_64::*;
    let n = bases.len() / 32;
    for (src, dst) in bases
        .as_chunks::<32>()
        .0
        .iter()
        .zip(out.as_chunks_mut::<8>().0)
    {
        // SAFETY: unaligned loads and stores cover exactly one complete chunk.
        let x = _mm256_and_si256(
            unsafe { _mm256_loadu_si256(src.as_ptr().cast()) },
            _mm256_set1_epi8(!32),
        );
        // Validate the complete normalized byte, not just its low
        // nibble. Invalid lanes (including non-ASCII) use scalar scanning.
        let letters = _mm256_broadcastsi128_si256(_mm_setr_epi8(
            -1, 65, -1, 67, 84, 85, -1, 71, -1, -1, -1, -1, -1, -1, -1, -1,
        ));
        let codes = _mm256_broadcastsi128_si256(_mm_setr_epi8(
            0, 0, 0, 1, 3, 3, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0,
        ));
        if _mm256_movemask_epi8(_mm256_cmpeq_epi8(x, _mm256_shuffle_epi8(letters, x))) != -1 {
            return None;
        }
        let code = _mm256_shuffle_epi8(codes, x);
        // Pairwise multiply-add with weights 64, 16, 4, 1.
        let pairs = _mm256_maddubs_epi16(code, _mm256_set1_epi32(0x01041040));
        let packed = _mm256_madd_epi16(pairs, _mm256_set1_epi16(1));
        unsafe { _mm256_storeu_si256(dst.as_mut_ptr().cast(), packed) };
    }
    pack_scalar(&bases[n * 32..], &mut out[n * 8..])
}

pub(super) fn windows(seq: &[u8], k: usize, keys: &mut [u64; MAX_KEYS]) -> Option<usize> {
    let mut offset = 0;
    generate::<false>(seq, k, |key| {
        keys[offset] = key;
        offset += 1;
    })
}

// The paired path consumes permuted keys directly. If an ambiguity is
// detected after emitting keys, Probes::add_pair rolls back both mates.
#[inline]
pub(super) fn generate<const PERMUTED: bool>(
    seq: &[u8],
    k: usize,
    mut emit: impl FnMut(u64),
) -> Option<usize> {
    debug_assert!((16..=32).contains(&k) && (k..=MAX_BASES).contains(&seq.len()));
    let prefix = k % 4;
    let tail = (seq.len() - k) % 4;
    let middle = &seq[prefix..seq.len() - tail];
    let mut packed = [0u32; MAX_KEYS];
    #[cfg(target_arch = "x86_64")]
    if std::arch::is_x86_feature_detected!("avx2") {
        // SAFETY: the CPU feature check guards the only SIMD call.
        unsafe { pack_avx2(middle, &mut packed) }?;
    } else {
        pack_scalar(middle, &mut packed)?;
    }
    #[cfg(not(target_arch = "x86_64"))]
    pack_scalar(middle, &mut packed)?;

    #[cfg(target_arch = "x86_64")]
    if k == 21
        && std::arch::is_x86_feature_detected!("avx512vbmi")
        && std::arch::is_x86_feature_detected!("avx512bw")
        && std::arch::is_x86_feature_detected!("avx512dq")
    {
        // SAFETY: all extensions used by windows21 are checked above.
        return unsafe { windows21::<PERMUTED>(seq, &packed, emit) };
    }
    let mut push = |key| {
        emit(if PERMUTED {
            super::compact::permute(key, k)
        } else {
            key
        })
    };
    // Keep the reverse complement left-aligned, so advancing by four
    // bases is a constant shift even when k is not a multiple of four.
    let shift = 64 - 2 * k;
    let mask = u64::MAX >> shift;
    let (mut fwd, mut rev) = (0u64, 0u64);
    for &base in &seq[..prefix] {
        let code = base_code(base)? as u64;
        fwd = (fwd << 2) | code;
        rev = (rev >> 2) | ((3 - code) << 62);
    }
    let mut n = 0;
    for (i, &q) in packed[..middle.len() / 4].iter().enumerate() {
        fwd = (fwd << 8) | q as u64;
        rev = (rev >> 8) | ((RC[q as usize] as u64) << 56);
        if i + 1 >= k / 4 {
            push((fwd & mask).min(rev >> shift));
            n += 1;
        }
    }
    if tail != 0 {
        for &base in &seq[seq.len() - tail..] {
            let code = base_code(base)? as u64;
            fwd = (fwd << 2) | code;
            rev = (rev >> 2) | ((3 - code) << 62);
        }
        push((fwd & mask).min(rev >> shift));
        n += 1;
    }
    Some(n)
}

// For k=21, each window spans the low two bits of one quartet and
// five entire quartets. VBMI gathers eight overlapping six-byte windows
// from a single register. The reversed bytes discard six low bits.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512vbmi,avx512bw,avx512dq")]
unsafe fn windows21<const PERMUTED: bool>(
    seq: &[u8],
    packed: &[u32; MAX_KEYS],
    mut emit: impl FnMut(u64),
) -> Option<usize> {
    use std::arch::x86_64::*;
    const fn idx(reverse: bool) -> [u8; 64] {
        let mut a = [0u8; 64];
        let mut j = 0;
        while j < 64 {
            if j % 8 < 6 {
                a[j] = (j / 8 + if reverse { j % 8 } else { 5 - j % 8 }) as u8;
            }
            j += 1;
        }
        a
    }
    let mut q = [0u8; 64];
    q[0] = base_code(seq[0])?;
    for (dst, &b) in q[1..].iter_mut().zip(packed) {
        *dst = b as u8;
    }
    // SAFETY: q and both index arrays each contain exactly 64 bytes.
    let src = unsafe { _mm512_loadu_si512(q.as_ptr().cast()) };
    // Reverse-complement the two bases in each nibble, then swap nibbles.
    let lut = _mm512_broadcast_i32x4(_mm_setr_epi8(
        15, 11, 7, 3, 14, 10, 6, 2, 13, 9, 5, 1, 12, 8, 4, 0,
    ));
    let mask = _mm512_set1_epi8(15);
    let rc = _mm512_or_si512(
        _mm512_slli_epi16::<4>(_mm512_shuffle_epi8(lut, _mm512_and_si512(src, mask))),
        _mm512_shuffle_epi8(lut, _mm512_and_si512(_mm512_srli_epi16::<4>(src), mask)),
    );
    let mut fi = unsafe { _mm512_loadu_si512(idx(false).as_ptr().cast()) };
    let mut ri = unsafe { _mm512_loadu_si512(idx(true).as_ptr().cast()) };
    let km = _mm512_set1_epi64((1 << 42) - 1);
    let tail = (seq.len() - 21) % 4;
    let n = (seq.len() - 21) / 4 + 1;
    let mut i = 0;
    while i < n {
        let f = _mm512_and_si512(_mm512_permutexvar_epi8(fi, src), km);
        let r = _mm512_and_si512(_mm512_srli_epi64::<6>(_mm512_permutexvar_epi8(ri, rc)), km);
        let mut keys = _mm512_min_epu64(f, r);
        if PERMUTED {
            // The exact V7 permutation, specialized to 42-bit canonical keys.
            let x = _mm512_xor_si512(keys, _mm512_srli_epi64::<21>(keys));
            let x = _mm512_and_si512(
                _mm512_mullo_epi64(x, _mm512_set1_epi64(super::compact::MULTIPLIER as i64)),
                km,
            );
            keys = _mm512_xor_si512(x, _mm512_srli_epi64::<21>(x));
        }
        let mut lanes = [0u64; 8];
        // SAFETY: lanes has room for all eight u64s, including the last partial batch.
        unsafe {
            _mm512_storeu_si512(lanes.as_mut_ptr().cast(), keys);
        }
        for key in lanes.into_iter().take(n - i) {
            emit(key);
        }
        fi = _mm512_add_epi8(fi, _mm512_set1_epi8(8));
        ri = _mm512_add_epi8(ri, _mm512_set1_epi8(8));
        i += 8;
    }
    if tail != 0 {
        let mut f = 0u64;
        let mut r = 0u64;
        for &b in &q[n - 1..n + 5] {
            f = (f << 8) | b as u64;
            r = (r >> 8) | ((RC[b as usize] as u64) << 56);
        }
        for &b in &seq[seq.len() - tail..] {
            let v = base_code(b)? as u64;
            f = (f << 2) | v;
            r = (r >> 2) | ((3 - v) << 62);
        }
        let key = (f & ((1 << 42) - 1)).min(r >> 22);
        emit(if PERMUTED {
            super::compact::permute(key, 21)
        } else {
            key
        });
        return Some(n + 1);
    }
    Some(n)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rolling_keys_match_every_scalar_window_including_tail() {
        let mut state = 1059u64;
        let mut seq = [0u8; MAX_BASES];
        for x in &mut seq {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            *x = b"ACGTUacgtu"[((state >> 32) % 10) as usize];
        }
        let mut actual = [0; MAX_KEYS];
        for k in 16..=32 {
            for len in k..=MAX_BASES {
                let n = windows(&seq[..len], k, &mut actual).unwrap();
                let mut expected = Vec::new();
                super::super::short_kmers(&seq[..len], k, |key| expected.push(key));
                let tail = len - k;
                let expected: Vec<_> = expected
                    .into_iter()
                    .enumerate()
                    .filter_map(|(i, key)| (i % 4 == 0 || i == tail).then_some(key))
                    .collect();
                assert_eq!(&actual[..n], expected, "k={k}, len={len}");
                let mut permuted = Vec::new();
                assert_eq!(
                    generate::<true>(&seq[..len], k, |key| permuted.push(key)),
                    Some(n)
                );
                assert!(
                    permuted.into_iter().eq(expected
                        .into_iter()
                        .map(|x| super::super::compact::permute(x, k))),
                    "k={k}, len={len}"
                );
            }
        }
    }

    #[test]
    fn ambiguity_anywhere_rejects_fast_path() {
        for i in 0..150 {
            let mut read = [b'G'; 150];
            read[i] = b'N';
            assert!(windows(&read, 21, &mut [0; MAX_KEYS]).is_none());
        }
    }

    #[test]
    #[cfg(target_arch = "x86_64")]
    fn avx2_matches_scalar_for_every_input_byte_and_lane() {
        if !std::arch::is_x86_feature_detected!("avx2") {
            return;
        }
        for b in 0..=255 {
            for lane in 0..32 {
                let mut seq = *b"ACGTuCGTaCGTACGTAcGTACGTACGTACGT";
                seq[lane] = b;
                let mut simd = [0; 8];
                let mut scalar = [0; 8];
                // SAFETY: AVX2 support checked above.
                let result = unsafe { pack_avx2(&seq, &mut simd) };
                assert_eq!(result, pack_scalar(&seq, &mut scalar));
                if result.is_some() {
                    assert_eq!(simd, scalar);
                }
            }
        }
    }
}
