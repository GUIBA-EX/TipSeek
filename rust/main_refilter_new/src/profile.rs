//! Optional worker time. Accumulate per family so reads never contend on a counter.
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering::Relaxed};
use std::time::Instant;

#[derive(Clone, Copy)]
pub enum Stage {
    Reference,
    Index,
    Decode,
    Orientation,
    Write,
    Adaptive,
    Publish,
    Copy,
}
use Stage::*;
const STAGES: [(Stage, &str); 8] = [
    (Reference, "reference"),
    (Index, "run_index"),
    (Decode, "read_decode"),
    (Orientation, "orientation"),
    (Write, "temp_write"),
    (Adaptive, "adaptive_filter"),
    (Publish, "publish"),
    (Copy, "copy_only"),
];
static ENABLED: AtomicBool = AtomicBool::new(false);
static TOTAL: [AtomicU64; STAGES.len()] = [const { AtomicU64::new(0) }; STAGES.len()];

pub fn init() {
    ENABLED.store(
        std::env::var_os("TIPSEEK_REFILTER_PROFILE").as_deref() == Some("1".as_ref()),
        Relaxed,
    );
}

pub struct Clock {
    last: Option<Instant>,
    ns: [u64; STAGES.len()],
}

impl Clock {
    pub fn new() -> Self {
        Self {
            last: ENABLED.load(Relaxed).then(Instant::now),
            ns: [0; STAGES.len()],
        }
    }
    #[inline]
    pub fn finish(&mut self, stage: Stage) {
        if let Some(last) = &mut self.last {
            let now = Instant::now();
            self.ns[stage as usize] += now.duration_since(*last).as_nanos() as u64;
            *last = now;
        }
    }
}

impl Drop for Clock {
    fn drop(&mut self) {
        if self.last.is_some() {
            for (total, ns) in TOTAL.iter().zip(self.ns) {
                total.fetch_add(ns, Relaxed);
            }
        }
    }
}

pub fn report() {
    if ENABLED.load(Relaxed) {
        for (stage, name) in STAGES {
            eprintln!(
                "refilter_profile\t{name}\t{:.6}",
                TOTAL[stage as usize].load(Relaxed) as f64 / 1e9
            );
        }
    }
}
