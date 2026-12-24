//! Resource accounting is opt-in. Child CPU time is summed; independent peaks
//! are never summed. Sampled process-tree RSS is a separate measurement.
use super::*;
use std::process::ExitStatus;

pub fn budget(s: &str) -> Result<u64, String> {
    let unit = s.find(|c: char| !c.is_ascii_digit()).unwrap_or(s.len());
    let factor = match s[unit..].to_ascii_lowercase().as_str() {
        "m" | "mib" => 1,
        "g" | "gib" => 1024,
        _ => return Err("--memory needs an integer with M, MiB, G or GiB (e.g. 6G)".into()),
    };
    s[..unit]
        .parse::<u64>()
        .ok()
        .and_then(|x| x.checked_mul(factor))
        .filter(|x| *x >= 256 && *x <= u64::MAX / 1048576)
        .ok_or_else(|| "invalid --memory (minimum 256M)".into())
}

pub fn configure(opt: &mut Options, pending: usize) {
    let available = effective_available_memory_mib();
    let budget = match (available, opt.memory) {
        (Some(a), Some(b)) => Some(a.min(b)),
        (a, b) => a.or(b),
    };
    // A scheduling heuristic: allow one active job per GiB and one CPU
    // per 512 MiB. Reserve at least half for assembly, indexes and buffers.
    if let Some(mib) = budget {
        opt.workers = opt.workers.min((mib / 512).max(1) as usize);
        opt.max_jobs = (mib / 1024).max(1) as usize;
    }
    let cpu_jobs = opt.workers / if opt.workers < 4 { 1 } else { 2 };
    opt.max_jobs = opt.max_jobs.min(cpu_jobs).min(pending.max(1));
    opt.uce_memory_limit_mib = resolve_uce_memory_limit_from_available(budget, opt.max_jobs);
    eprintln!(
        "UCE scheduling: {} CPU units, at most {} concurrent jobs, {} MiB per filter bank",
        opt.workers, opt.max_jobs, opt.uce_memory_limit_mib
    );
}

#[derive(Default, Debug, Clone, Copy)]
struct Usage {
    wall_ms: u128,
    cpu_us: u64,
    peak_kib: u64,
}

#[derive(Default, Debug, Clone)]
pub struct Metrics(Arc<Mutex<BTreeMap<String, Usage>>>);

thread_local! {
    static STAGE:std::cell::Cell<Option<Usage>>=const {std::cell::Cell::new(None)};
}

pub fn start_stage() {
    STAGE.set(Some(Usage::default()))
}

impl Metrics {
    pub fn finish_stage(&self, name: &str, start: Instant) {
        let usage = STAGE.take().unwrap_or_default();
        let mut rows = self.0.lock().unwrap();
        let row = rows.entry(name.into()).or_default();
        row.wall_ms += start.elapsed().as_millis();
        row.cpu_us += usage.cpu_us;
        row.peak_kib = row.peak_kib.max(usage.peak_kib);
    }
}

#[cfg(unix)]
fn convert(raw: &libc::rusage) -> Usage {
    let us = |v: libc::timeval| v.tv_sec as u64 * 1_000_000 + v.tv_usec as u64;
    let rss = raw.ru_maxrss as u64;
    Usage {
        cpu_us: us(raw.ru_utime) + us(raw.ru_stime),
        peak_kib: if cfg!(target_os = "macos") {
            rss / 1024
        } else {
            rss
        },
        wall_ms: 0,
    }
}

#[cfg(unix)]
fn process_usage() -> Usage {
    let mut result = Usage::default();
    for who in [libc::RUSAGE_SELF, libc::RUSAGE_CHILDREN] {
        let mut raw = std::mem::MaybeUninit::uninit();
        // SAFETY: getrusage fills the entire output on success.
        if unsafe { libc::getrusage(who, raw.as_mut_ptr()) } == 0 {
            let usage = convert(&unsafe { raw.assume_init() });
            result.cpu_us += usage.cpu_us;
            result.peak_kib = result.peak_kib.max(usage.peak_kib);
        }
    }
    result
}
#[cfg(not(unix))]
fn process_usage() -> Usage {
    Usage::default()
}

#[cfg(unix)]
thread_local! {
    static LOCK: std::cell::RefCell<Option<Arc<fs::File>>> = const {std::cell::RefCell::new(None)};
}
#[cfg(unix)]
pub fn inherit_lock(lock: Option<Arc<fs::File>>) {
    LOCK.with(|cell| cell.replace(lock));
}

pub fn status(cmd: &mut Command) -> io::Result<ExitStatus> {
    #[cfg(unix)]
    if let Some(lock) = LOCK.with(|cell| cell.borrow().clone()) {
        use std::os::{fd::AsRawFd, unix::process::CommandExt};
        // The worker must keep the directory locked if the dispatcher dies.
        // SAFETY: only async-signal-safe fcntl runs in the forked child, on
        // a live descriptor held by the closure. The parent's flags are unchanged.
        unsafe {
            cmd.pre_exec(move || {
                if libc::fcntl(lock.as_raw_fd(), libc::F_SETFD, 0) == -1 {
                    return Err(io::Error::last_os_error());
                }
                Ok(())
            });
        }
    }
    #[cfg(unix)]
    if let Some(mut stage) = STAGE.get() {
        use std::os::unix::process::ExitStatusExt;
        let mut child = cmd.spawn()?;
        let mut status = 0;
        let mut raw = std::mem::MaybeUninit::uninit();
        loop {
            // SAFETY: wait only for this owned child. No concurrent wait on
            // this PID. Both output buffers are read only after success.
            let result =
                unsafe { libc::wait4(child.id() as libc::pid_t, &mut status, 0, raw.as_mut_ptr()) };
            if result > 0 {
                break;
            }
            if io::Error::last_os_error().kind() != io::ErrorKind::Interrupted {
                return child.wait();
            }
        }
        let usage = convert(&unsafe { raw.assume_init() });
        stage.cpu_us += usage.cpu_us;
        stage.peak_kib = stage.peak_kib.max(usage.peak_kib);
        STAGE.set(Some(stage));
        return Ok(ExitStatus::from_raw(status));
    }
    cmd.status()
}

#[cfg(target_os = "linux")]
fn tree_kib() -> Option<u64> {
    let mut todo = vec![std::process::id()];
    let mut seen = BTreeSet::new();
    let mut total = 0;
    while let Some(pid) = todo.pop() {
        if !seen.insert(pid) {
            continue;
        }
        let Ok(status) = fs::read_to_string(format!("/proc/{pid}/status")) else {
            continue;
        };
        total += status
            .lines()
            .find_map(|l| {
                l.strip_prefix("VmRSS:")?
                    .split_whitespace()
                    .next()?
                    .parse::<u64>()
                    .ok()
            })
            .unwrap_or(0);
        if let Ok(tasks) = fs::read_dir(format!("/proc/{pid}/task")) {
            for task in tasks.flatten() {
                if let Ok(children) = fs::read_to_string(task.path().join("children")) {
                    todo.extend(
                        children
                            .split_whitespace()
                            .filter_map(|s| s.parse::<u32>().ok()),
                    );
                }
            }
        }
    }
    (total > 0).then_some(total)
}

#[cfg(target_os = "macos")]
fn tree_kib() -> Option<u64> {
    // Use libproc rather than spawning a sampling subprocess.
    let mut todo = vec![std::process::id() as i32];
    let mut seen = BTreeSet::new();
    let mut total = 0;
    while let Some(pid) = todo.pop() {
        if !seen.insert(pid) {
            continue;
        }
        let mut raw = std::mem::MaybeUninit::<libc::proc_taskinfo>::uninit();
        let size = std::mem::size_of::<libc::proc_taskinfo>() as i32;
        // SAFETY: buffer types and byte counts match libproc's ABI.
        if unsafe {
            libc::proc_pidinfo(
                pid,
                libc::PROC_PIDTASKINFO,
                0,
                raw.as_mut_ptr().cast(),
                size,
            )
        } == size
        {
            total += unsafe { raw.assume_init() }.pti_resident_size / 1024;
        }
        let mut pids = [0i32; 1024];
        let count = unsafe {
            libc::proc_listchildpids(
                pid,
                pids.as_mut_ptr().cast(),
                std::mem::size_of_val(&pids) as i32,
            )
        };
        if count > 0 {
            todo.extend(pids.iter().take(count as usize).copied().filter(|p| *p > 0));
        }
    }
    (total > 0).then_some(total)
}
#[cfg(not(any(target_os = "linux", target_os = "macos")))]
fn tree_kib() -> Option<u64> {
    None
}

const INTERVAL: u64 = 200;
pub struct Monitor {
    start: Instant,
    baseline: Usage,
    stop: mpsc::Sender<()>,
    thread: thread::JoinHandle<Option<u64>>,
}
impl Monitor {
    pub fn start() -> Self {
        let start = Instant::now();
        let baseline = process_usage();
        let (stop, rx) = mpsc::channel();
        let thread = thread::spawn(move || {
            let mut peak = None;
            loop {
                peak = peak.max(tree_kib());
                if !matches!(
                    rx.recv_timeout(std::time::Duration::from_millis(INTERVAL)),
                    Err(mpsc::RecvTimeoutError::Timeout)
                ) {
                    return peak;
                }
            }
        });
        Self {
            start,
            baseline,
            stop,
            thread,
        }
    }

    pub fn report(self, root: &Path, ok: bool) -> Result<(), String> {
        self.stop(root, ok).map(|_| ())
    }
    fn stop(
        self,
        root: &Path,
        ok: bool,
    ) -> Result<(Usage, Option<u64>, std::time::Duration), String> {
        let _ = self.stop.send(());
        let tree = self
            .thread
            .join()
            .map_err(|_| "resource sampler panicked")?;
        let final_usage = process_usage();
        let elapsed = self.start.elapsed();
        let cpu = final_usage.cpu_us.saturating_sub(self.baseline.cpu_us);
        let usage = Usage {
            wall_ms: elapsed.as_millis(),
            cpu_us: cpu,
            peak_kib: final_usage.peak_kib,
        };
        if ok {
            performance::publish(root, usage.wall_ms, cpu, usage.peak_kib, tree, INTERVAL)?;
        }
        Ok((usage, tree, elapsed))
    }
    pub fn finish(self, opt: &Options, samples: &[Sample], ok: bool) -> Result<(), String> {
        let (final_usage, tree, elapsed) = self.stop(Path::new(&opt.output), ok)?;
        let cpu = final_usage.cpu_us;
        let cores = cpu as f64 / elapsed.as_micros().max(1) as f64;
        let root = Path::new(&opt.output);
        let plan = opt.checkpoint.as_ref().unwrap();
        let mut rows = String::from(
            "sample\tstate\tactive_wall_ms\tchild_cpu_us\tmax_child_rss_kib\tdirectory_bytes\n",
        );
        let stats = opt.metrics.0.lock().unwrap();
        for s in samples {
            let name = &s.name;
            let status = if plan.reused.contains(name) {
                "reused"
            } else if plan.dir.join(format!("{name}.tsv")).is_file() {
                "completed"
            } else {
                "incomplete"
            };
            let row = stats.get(name).map_or_else(
                || "NA\tNA\tNA".into(),
                |u| format!("{}\t{}\t{}", u.wall_ms, u.cpu_us, u.peak_kib),
            );
            rows.push_str(&format!(
                "{name}\t{status}\t{row}\t{}\n",
                profile_path_size(&root.join(name))
            ));
        }
        checkpoint::atomic(&root.join("resource_usage.tsv"), &rows)?;
        let mib = opt.memory.map_or_else(|| "null".into(), |n| n.to_string());
        let sampled = tree.map_or_else(|| "null".into(), |n| n.to_string());
        let json=format!(concat!("{{\n  \"version\": \"{}\", \"os\": \"{}\", \"arch\": \"{}\",\n",
          "  \"success\": {}, \"samples\": {}, \"reused\": {}, \"elapsed_ms\": {},\n",
          "  \"cpu_us\": {}, \"average_cores\": {:.4}, \"max_process_rss_kib\": {},\n",
          "  \"tree_sample_interval_ms\": {}, \"sampled_tree_peak_rss_kib\": {},\n",
          "  \"requested_memory_mib\": {}, \"workers\": {}, \"max_jobs\": {}, \"filter_bank_mib\": {}\n}}\n"),
          env!("CARGO_PKG_VERSION"),env::consts::OS,env::consts::ARCH,ok,samples.len(),plan.reused.len(),elapsed.as_millis(),cpu,cores,final_usage.peak_kib,INTERVAL,sampled,mib,opt.workers,opt.max_jobs,opt.uce_memory_limit_mib);
        checkpoint::atomic(&root.join("run_summary.json"), &json)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn checked_units() {
        assert_eq!(budget("6G"), Ok(6144));
        assert_eq!(budget("512MiB"), Ok(512));
        for s in ["", "128M", "0G", "6.2G", "2048", "18446744073709551615G"] {
            assert!(budget(s).is_err());
        }
    }
}
