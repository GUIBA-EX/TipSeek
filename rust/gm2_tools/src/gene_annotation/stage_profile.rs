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
    PARSE => "worker.parse_models",
    WRITE => "worker.write_models",
    CACHE => "worker.cached_models",
    PROJECT => "worker.projection",
    RESCUE => "worker.rescue",
    COPY => "worker.copy_resolution",
    EXTEND => "worker.extension",
    OUTPUT => "worker.sco_output",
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
        for stage in ALL {
            let ns = stage.nanos.load(Relaxed);
            if ns != 0 {
                eprintln!("{}_PROFILE\t{}\t{:.6}", self.0, stage.name, ns as f64 / 1e9);
            }
        }
        eprintln!("{}_PROFILE\twall.total\t{elapsed:.6}", self.0);
    }
}
