use super::*;
use std::fs;
use tempfile::TempDir;

fn fixture() -> (TempDir, std::path::PathBuf) {
    let root = tempfile::tempdir().unwrap();
    let dir = root.path().join("sample/filtered_pe");
    fs::create_dir_all(&dir).unwrap();
    (root, dir.join(FILE_NAME))
}

fn writer(path: &Path, quality: Quality, share_min: usize) -> Writer {
    Writer::create(
        path,
        &["A".into(), "B".into(), "empty".into()],
        Options { quality, share_min },
    )
    .unwrap()
}

fn next(r: &mut FamilyReader) -> io::Result<Option<[Vec<u8>; 4]>> {
    let mut data = [const { Vec::new() }; 4];
    let [a, b, c, d] = &mut data;
    Ok(r.read_into([(a, b), (c, d)])?.then_some(data))
}

#[test]
fn mixed_order_crosses_blocks_and_repeated_events_are_not_merged() {
    for q in [Quality::Raw, Quality::Lz4, Quality::Zstd] {
        let (_dir, path) = fixture();
        let mut w = writer(&path, q, 2);
        let seq = [b'G'; 99];
        let qual = [b'!'; 99];
        for i in 0..300 {
            let ids: &[u32] = if i % 3 == 0 { &[1, 0] } else { &[0] };
            w.push(
                ids,
                [(&seq, &qual), (b"aNry-?", &[0x83, 32, 45, 64, 100, 127])],
            )
            .unwrap();
        }
        w.finish().unwrap();
        let store = Store::open(&path, Columns::All).unwrap();
        assert_eq!(store.0.shared.offsets.len(), 100);
        assert_eq!(
            store.families().collect::<Vec<_>>(),
            [("A", 300), ("B", 100), ("empty", 0)]
        );
        assert_eq!(store.0.families[0].blocks[0].codec, q);
        for (i, n) in [(0, 300), (1, 100), (2, 0)] {
            let mut r = store.family(i).unwrap();
            for j in 1..=n {
                assert_eq!(
                    next(&mut r).unwrap().unwrap(),
                    [
                        seq.to_vec(),
                        qual.to_vec(),
                        b"ANRYNN".to_vec(),
                        vec![3, 32, 45, 64, 100, 127]
                    ]
                );
                assert_eq!(r.ordinal(), j);
            }
            assert!(next(&mut r).unwrap().is_none());
        }
    }
}

#[test]
fn shared_budget_exhaustion_and_extended_lengths_preserve_order() {
    let (_dir, path) = fixture();
    let mut w = writer(&path, Quality::Zstd, 2);
    let seq = vec![b'T'; 70001];
    let mut q = vec![40; seq.len()];
    for i in 0..165 {
        q[0] = i % 125;
        w.push(&[1, 0], [(&seq, &q), (b"AcgT", b"1234")]).unwrap();
    }
    w.finish().unwrap();
    let store = Store::open(&path, Columns::All).unwrap();
    assert!((1..165).contains(&store.0.shared.offsets.len()));
    for i in 0..2 {
        let mut r = store.family(i).unwrap();
        for j in 0..165 {
            let [s, q, t, u] = next(&mut r).unwrap().unwrap();
            assert_eq!(s, seq);
            assert_eq!(q[0], j % 125);
            assert_eq!(t, b"ACGT");
            assert_eq!(u, b"1234");
        }
        assert!(next(&mut r).unwrap().is_none());
    }
}

#[test]
fn skipped_quality_columns_are_not_read_and_full_reads_check_crc() {
    for threshold in [0, 2] {
        let (_dir, path) = fixture();
        let mut w = writer(&path, Quality::Raw, threshold);
        w.push(&[0, 1], [(b"ACGTA", b"ABCDE"), (b"NN", b"##")])
            .unwrap();
        w.finish().unwrap();
        let mut bytes = fs::read(&path).unwrap();
        let i = bytes.windows(5).position(|s| s == b"ABCDE").unwrap();
        bytes[i] ^= 1;
        fs::write(&path, &bytes).unwrap();
        let s = Store::open(&path, Columns::Sequences).unwrap();
        let mut r = s.family(0).unwrap();
        assert_eq!(
            next(&mut r).unwrap().unwrap(),
            [b"ACGTA".to_vec(), vec![], b"NN".to_vec(), vec![]]
        );
        let full = Store::open(&path, Columns::All).and_then(|s| next(&mut s.family(0)?));
        assert!(full.is_err());
    }
}

#[test]
fn damaged_files_mismatched_samples_and_partial_writes_fail_closed() {
    let (dir, path) = fixture();
    let mut w = writer(&path, Quality::Zstd, 0);
    w.push(&[0], [(b"A", b"1"), (b"N", b"2")]).unwrap();
    assert!(!path.exists());
    assert!(present(path.parent().unwrap()).is_err());
    w.finish().unwrap();
    let data = fs::read(&path).unwrap();
    {
        let mut more = writer(&path, Quality::Raw, 0);
        assert!(more.push(&[0], [(b"A", b""), (b"G", b"!")]).is_err());
        assert!(more.push(&[0], [(b"", b""), (b"G", b"!")]).is_err());
    }
    assert!(present(path.parent().unwrap()).unwrap());
    assert_eq!(fs::read(&path).unwrap(), data);
    let other = dir.path().join("other/filtered_pe");
    fs::create_dir_all(&other).unwrap();
    fs::copy(&path, other.join(FILE_NAME)).unwrap();
    assert!(Store::open(&other.join(FILE_NAME), Columns::All).is_err());
    for n in [0, 8, 12, data.len() - 1] {
        fs::write(&path, &data[..n]).unwrap();
        assert!(Store::open(&path, Columns::All).is_err());
    }
    for pos in [4, 8, data.len() - 17, data.len() - 1] {
        let mut damaged = data.clone();
        damaged[pos] ^= 1;
        fs::write(&path, damaged).unwrap();
        assert!(Store::open(&path, Columns::All)
            .and_then(|s| next(&mut s.family(0)?))
            .is_err());
    }
    fs::write(path.with_extension("gm2"), b"").unwrap();
    assert!(check_directory(path.parent().unwrap()).is_err());
}

#[test]
fn no_matches_and_raw_fallback() {
    let (_dir, path) = fixture();
    writer(&path, Quality::Raw, 0).finish().unwrap();
    let s = Store::open(&path, Columns::All).unwrap();
    assert!(s.families().all(|(_, n)| n == 0));
    drop(s);
    let mut w = writer(&path, Quality::Zstd, 0);
    w.push(&[0], [(b"T", b"1"), (b"A", b"2")]).unwrap();
    w.finish().unwrap();
    let s = Store::open(&path, Columns::All).unwrap();
    assert_eq!(s.0.families[0].blocks[0].codec, Quality::Raw);
    assert!(s.family(3).is_err());
}

#[test]
fn bounded_shared_evidence_cache_matches_streaming_sequences() {
    let (_root, path) = fixture();
    let mut w = writer(&path, Quality::Zstd, 2);
    for i in 0..290 {
        let ids: &[u32] = if i % 3 != 0 { &[0, 1] } else { &[0] };
        w.push(ids, [(&[b'C'; 13], &[42; 13]), (b"acgtNNry", b"HHHHHHHH")])
            .unwrap();
    }
    w.finish().unwrap();
    let mut budget = 193 * 21;
    let cached = Store::open_evidence(&path, &mut budget).unwrap();
    assert_eq!(budget, 0);
    assert!(cached.0.shared_decoded);
    let uncached = Store::open_evidence(&path, &mut budget).unwrap();
    assert!(!uncached.0.shared_decoded);
    for id in 0..3 {
        let mut a = cached.family(id).unwrap();
        let mut b = uncached.family(id).unwrap();
        loop {
            let pair = next(&mut a).unwrap();
            assert_eq!(pair, next(&mut b).unwrap());
            if pair.is_none() {
                break;
            }
        }
    }
}
