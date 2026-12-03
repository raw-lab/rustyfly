//! Host introspection: memory available to this process and resident size.
//! Linux reads `/proc` and the cgroup (v1/v2) limits that batch schedulers
//! (SLURM, PBS, containers) impose; elsewhere a conservative default is used.

/// Fallback when the system cannot be queried.
const DEFAULT_MEM: u64 = 16 << 30;

fn read_u64(path: &str) -> Option<u64> {
    std::fs::read_to_string(path).ok()?.trim().parse().ok()
}

/// `MemAvailable` (else `MemTotal`) from `/proc/meminfo`, in bytes.
fn meminfo() -> Option<u64> {
    let s = std::fs::read_to_string("/proc/meminfo").ok()?;
    let field = |name: &str| -> Option<u64> {
        s.lines()
            .find(|l| l.starts_with(name))?
            .split_whitespace()
            .nth(1)?
            .parse::<u64>()
            .ok()
            .map(|kb| kb * 1024)
    };
    field("MemAvailable:").or_else(|| field("MemTotal:"))
}

/// Memory limit of the enclosing cgroup, if any.
fn cgroup_limit() -> Option<u64> {
    let mut best: Option<u64> = None;
    let mut take = |v: Option<u64>| {
        if let Some(v) = v {
            // "unlimited" is reported as a huge number.
            if v > 0 && v < (1u64 << 60) {
                best = Some(best.map_or(v, |b| b.min(v)));
            }
        }
    };
    // v2: the process's own cgroup, then the root.
    if let Ok(cg) = std::fs::read_to_string("/proc/self/cgroup") {
        for line in cg.lines() {
            if let Some(path) = line.strip_prefix("0::") {
                take(read_u64(&format!(
                    "/sys/fs/cgroup{}/memory.max",
                    path.trim_end_matches('/')
                )));
            }
        }
    }
    take(read_u64("/sys/fs/cgroup/memory.max"));
    // v1.
    take(read_u64("/sys/fs/cgroup/memory/memory.limit_in_bytes"));
    best
}

/// Bytes this process can reasonably use: 85% of the smaller of available
/// physical memory and any cgroup limit.
pub fn available_memory() -> u64 {
    let phys = meminfo();
    let cg = cgroup_limit();
    let m = match (phys, cg) {
        (Some(a), Some(b)) => a.min(b),
        (Some(a), None) => a,
        (None, Some(b)) => b,
        (None, None) => DEFAULT_MEM,
    };
    (m as f64 * 0.85) as u64
}

/// Current and peak resident set size in bytes (Linux), else `(0, 0)`.
pub fn rss() -> (u64, u64) {
    let s = match std::fs::read_to_string("/proc/self/status") {
        Ok(s) => s,
        Err(_) => return (0, 0),
    };
    let field = |name: &str| -> u64 {
        s.lines()
            .find(|l| l.starts_with(name))
            .and_then(|l| l.split_whitespace().nth(1))
            .and_then(|kb| kb.parse::<u64>().ok())
            .map(|kb| kb * 1024)
            .unwrap_or(0)
    };
    (field("VmRSS:"), field("VmHWM:"))
}
