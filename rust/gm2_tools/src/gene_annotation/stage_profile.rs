//! One gene_workflow command per process. Wall spans cover serial stages
//! or a whole pool; worker spans sum elapsed time across concurrent families.
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering::Relaxed};
use std::time::Instant;

static ENABLED: AtomicBool = AtomicBool::new(false);

pub(super) struct Stage {
    name: &'static str,
    nanos: AtomicU64,
}

macro_rules! stages {
    ($($id:ident => $name:literal),+ $(,)?) => {
        $(pub(super) static $id: Stage = Stage { name: $name, nanos: AtomicU64::new(0) };)+
        static ALL: &[&Stage] = &[$(&$id),+];
    };
}

stages! {
    INPUT => "wall.input",
    ANNOTATE => "wall.annotation",
    MERGE => "wall.merge",
    CLEANUP => "wall.cleanup",
    SEAL => "wall.seal",
    CHECK => "wall.cache_check",
    LOAD => "wall.cache_load",
    LIBRARY => "wall.library",
    REBUILD => "wall.rebuild",
    PUBLISH => "wall.publish",
    AUDIT => "worker.read_audit",
    ALIGN => "worker.screen_align",
    INDEX => "worker.screen_index",
    TRANSLATE => "worker.screen_translate",
    MATCH => "worker.screen_match",
    FILTER => "worker.screen_filter",
    PACK => "worker.batch_prepare",
    SPAWN => "worker.batch_spawn",
    IPC => "worker.batch_io_wait",
    SPLIT => "worker.batch_parse",
    PANEL => "helper.panel_prepare",
    SKETCH => "helper.target_sketch",
    LOOKUP => "helper.seed_merge",
    MAP => "helper.map",
    ANCHORS => "helper.anchors",
    CHAIN => "helper.chaining",
    REFINE => "helper.refinement",
    DP => "helper.dp_extension",
    EMIT => "helper.emit",
    PARSE => "worker.parse_models",
    WRITE => "worker.write_models",
    CACHE => "worker.cached_models",
    PROJECT => "worker.projection",
    RESCUE => "worker.rescue",
    COPY => "worker.copy_resolution",
    EXTEND => "worker.extension",
    OUTPUT => "worker.sco_output",
}

pub(super) fn enabled() -> bool {
    ENABLED.load(Relaxed)
}

pub(super) struct Counter(&'static str, AtomicU64);
impl Counter {
    pub(super) fn add(&self, n: usize) {
        if enabled() {
            self.1.fetch_add(n as u64, Relaxed);
        }
    }
}
macro_rules! counters {
    ($($id:ident => $name:literal),+ $(,)?) => {
        $(pub(super) static $id: Counter = Counter($name, AtomicU64::new(0));)+
        static COUNTERS: &[&Counter] = &[$(&$id),+];
    };
}
counters! {
    CANDIDATES => "candidates",
    ACCEPTED => "accepted",
    BATCHES => "batch_calls",
    V4_RETRIES => "v4_retry_targets",
    AA_HIT => "refine_protein_hits",
    AA_MISS => "refine_protein_misses",
    NT_HIT => "refine_interval_hits",
    NT_MISS => "refine_interval_misses",
    RETRIES => "fallback_targets",
    QUERIES => "protein_queries",
    HITS => "shared_seed_queries",
    SPARSE => "sparse_targets",
}
pub(super) fn screen_times((translate, lookup): (std::time::Duration, std::time::Duration)) {
    TRANSLATE
        .nanos
        .fetch_add(translate.as_nanos() as u64, Relaxed);
    MATCH.nanos.fetch_add(lookup.as_nanos() as u64, Relaxed);
}

pub(super) fn helper_stats(
    [
        panel,
        sketch,
        lookup,
        map,
        emit,
        queries,
        hits,
        sparse,
        anchors,
        chain,
        refine,
        dp,
        aa_hit,
        aa_miss,
        nt_hit,
        nt_miss,
    ]: [u64; 16],
) {
    for (stage, value) in [
        (&PANEL, panel),
        (&SKETCH, sketch),
        (&LOOKUP, lookup),
        (&MAP, map),
        (&ANCHORS, anchors),
        (&CHAIN, chain),
        (&REFINE, refine),
        (&DP, dp),
        (&EMIT, emit),
    ] {
        stage.nanos.fetch_add(value, Relaxed);
    }
    for (counter, value) in [
        (&QUERIES, queries),
        (&HITS, hits),
        (&SPARSE, sparse),
        (&AA_HIT, aa_hit),
        (&AA_MISS, aa_miss),
        (&NT_HIT, nt_hit),
        (&NT_MISS, nt_miss),
    ] {
        counter.1.fetch_add(value, Relaxed);
    }
}

pub(super) struct Span(&'static Stage, Option<Instant>);
impl Stage {
    pub(super) fn start(&'static self) -> Span {
        Span(self, ENABLED.load(Relaxed).then(Instant::now))
    }
}
impl Drop for Span {
    fn drop(&mut self) {
        if let Some(start) = self.1 {
            self.0
                .nanos
                .fetch_add(start.elapsed().as_nanos() as u64, Relaxed);
        }
    }
}

pub(super) struct Report(&'static str, Instant);
impl Report {
    pub(super) fn start(command: &str) -> Option<Self> {
        let (name, flag) = match command {
            "annotate" => ("EXON", "TIPSEEK_EXON_PROFILE"),
            "recover-sco" => ("SCO", "TIPSEEK_SCO_PROFILE"),
            _ => return None,
        };
        if std::env::var_os(flag).as_deref() != Some("1".as_ref()) {
            return None;
        }
        ENABLED.store(true, Relaxed);
        Some(Self(name, Instant::now()))
    }
}
impl Drop for Report {
    fn drop(&mut self) {
        let elapsed = self.1.elapsed().as_secs_f64();
        let [memory, disk, misses, errors] = gm2_tools::gene_annotation::projection_cache::counts();
        eprintln!(
            "{}_PROJECTION_CACHE\tmemory={memory}\tdisk={disk}\tmisses={misses}\terrors={errors}",
            self.0
        );
        if self.0 == "EXON" {
            for counter in COUNTERS {
                eprintln!("EXON_COUNT\t{}\t{}", counter.0, counter.1.load(Relaxed));
            }
        }
        for stage in ALL {
            let ns = stage.nanos.load(Relaxed);
            if ns != 0 {
                eprintln!("{}_PROFILE\t{}\t{:.6}", self.0, stage.name, ns as f64 / 1e9);
            }
        }
        eprintln!("{}_PROFILE\twall.total\t{elapsed:.6}", self.0);
    }
}
