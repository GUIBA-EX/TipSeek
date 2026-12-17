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
    for (chunk, dst) in bases.chunks_exact(4).zip(out) {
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
    for (src, dst) in bases.chunks_exact(32).zip(out.chunks_exact_mut(8)) {
        // SAFETY: unaligned loads and stores cover exactly one complete chunk.
        let x = _mm256_and_si256(
            unsafe { _mm256_loadu_si256(src.as_ptr().cast()) },
            _mm256_set1_epi8(!32),
        );
        let a = _mm256_cmpeq_epi8(x, _mm256_set1_epi8(b'A' as i8));
        let c = _mm256_cmpeq_epi8(x, _mm256_set1_epi8(b'C' as i8));
        let g = _mm256_cmpeq_epi8(x, _mm256_set1_epi8(b'G' as i8));
        let t = _mm256_or_si256(
            _mm256_cmpeq_epi8(x, _mm256_set1_epi8(b'T' as i8)),
            _mm256_cmpeq_epi8(x, _mm256_set1_epi8(b'U' as i8)),
        );
        let high = _mm256_or_si256(g, t);
        if _mm256_movemask_epi8(_mm256_or_si256(high, _mm256_or_si256(a, c))) != -1 {
            return None;
        }
        let code = _mm256_or_si256(
            _mm256_and_si256(high, _mm256_set1_epi8(2)),
            _mm256_and_si256(_mm256_or_si256(c, t), _mm256_set1_epi8(1)),
        );
        // Pairwise multiply-add with weights 64, 16, 4, 1.
        let pairs = _mm256_maddubs_epi16(code, _mm256_set1_epi32(0x01041040));
        let packed = _mm256_madd_epi16(pairs, _mm256_set1_epi16(1));
        unsafe { _mm256_storeu_si256(dst.as_mut_ptr().cast(), packed) };
    }
    pack_scalar(&bases[n * 32..], &mut out[n * 8..])
}

pub(super) fn windows(seq: &[u8], k: usize, keys: &mut [u64; MAX_KEYS]) -> Option<usize> {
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
            keys[n] = (fwd & mask).min(rev >> shift);
            n += 1;
        }
    }
    if tail != 0 {
        for &base in &seq[seq.len() - tail..] {
            let code = base_code(base)? as u64;
            fwd = (fwd << 2) | code;
            rev = (rev >> 2) | ((3 - code) << 62);
        }
        keys[n] = (fwd & mask).min(rev >> shift);
        n += 1;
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
