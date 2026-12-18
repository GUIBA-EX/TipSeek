//! Optional cumulative stage timings for the single-process gene assembler.
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering::Relaxed};
use std::time::Instant;

#[derive(Clone, Copy)]
pub enum Stage {
    Reads,
    AutoK,
    Reference,
    Graph,
    Seeds,
    Walk,
    Support,
    Output,
}
use Stage::*;
const STAGES: [(Stage, &str); 8] = [
    (Reads, "reads"),
    (AutoK, "auto_k"),
    (Reference, "reference"),
    (Graph, "graph"),
    (Seeds, "seeds"),
    (Walk, "traversal"),
    (Support, "support"),
    (Output, "output"),
];
static ENABLED: AtomicBool = AtomicBool::new(false);
static NS: [AtomicU64; STAGES.len()] = [const { AtomicU64::new(0) }; STAGES.len()];

pub fn init() {
    ENABLED.store(
        std::env::var_os("TIPSEEK_ASSEMBLER_PROFILE").as_deref() == Some("1".as_ref()),
        Relaxed,
    );
}

pub struct Timer(Stage, Instant);

pub fn start(stage: Stage) -> Option<Timer> {
    ENABLED.load(Relaxed).then(|| Timer(stage, Instant::now()))
}

impl Drop for Timer {
    fn drop(&mut self) {
        NS[self.0 as usize].fetch_add(self.1.elapsed().as_nanos() as u64, Relaxed);
    }
}

pub fn report() {
    if ENABLED.load(Relaxed) {
        for (stage, name) in STAGES {
            let mut value = NS[stage as usize].load(Relaxed);
            // Support is measured inside traversal.
            if matches!(stage, Walk) {
                value = value.saturating_sub(NS[Support as usize].load(Relaxed));
            }
            eprintln!("assembly_profile\t{name}\t{:.6}", value as f64 / 1e9);
        }
    }
}
