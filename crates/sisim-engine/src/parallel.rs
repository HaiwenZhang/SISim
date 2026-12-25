// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::collections::HashMap;
use std::sync::{Arc, Mutex, OnceLock};

use rayon::{ThreadPool, ThreadPoolBuilder};

/// Default upper cap for automatic thread selection (`threads == 0`).
/// Keeps single-job pools within a NUMA-friendly core count on high-core-count servers
/// while explicit `--mt N` honors any caller-requested `N >= 1`.
pub const DEFAULT_MAX_AUTO_THREADS: usize = 16;

/// Resolve a requested thread count (`0` = auto capped at `DEFAULT_MAX_AUTO_THREADS`).
#[inline]
pub fn resolve_num_threads(requested: usize) -> usize {
    if requested == 0 {
        std::thread::available_parallelism()
            .map(|n| n.get().clamp(1, DEFAULT_MAX_AUTO_THREADS))
            .unwrap_or(1)
    } else {
        requested
    }
}

/// Returns `true` only when executing inside an active multi-threaded Rayon `ThreadPool`.
/// Uses `rayon::current_thread_index()` first so it never lazily spawns Rayon's default global pool.
#[inline]
pub fn par_enabled() -> bool {
    rayon::current_thread_index().is_some() && rayon::current_num_threads() > 1
}

fn pool_cache() -> &'static Mutex<HashMap<usize, Arc<ThreadPool>>> {
    static CACHE: OnceLock<Mutex<HashMap<usize, Arc<ThreadPool>>>> = OnceLock::new();
    CACHE.get_or_init(|| Mutex::new(HashMap::new()))
}

fn get_or_build_pool(num_threads: usize) -> Option<Arc<ThreadPool>> {
    let mut guard = pool_cache().lock().ok()?;
    if let Some(pool) = guard.get(&num_threads) {
        return Some(Arc::clone(pool));
    }
    let pool = ThreadPoolBuilder::new()
        .num_threads(num_threads)
        .thread_name(move |idx| format!("sisim-mt{num_threads}-{idx}"))
        .build()
        .ok()?;
    let arc = Arc::new(pool);
    guard.insert(num_threads, Arc::clone(&arc));
    Some(arc)
}

/// Run `op` inside a dedicated cached Rayon `ThreadPool` sized to `resolve_num_threads(requested)`.
///
/// - When `effective == 1` and the caller is outside any Rayon pool, executes `op()` directly
///   without spawning any worker threads.
/// - When already executing inside a pool with the exact target thread count, executes `op()`
///   directly to avoid redundant re-entry overhead.
pub fn install_pool<R: Send>(requested: usize, op: impl FnOnce() -> R + Send) -> R {
    let n = resolve_num_threads(requested);
    let inside_pool = rayon::current_thread_index().is_some();
    if n <= 1 && !inside_pool {
        return op();
    }
    if inside_pool && rayon::current_num_threads() == n {
        return op();
    }
    if let Some(pool) = get_or_build_pool(n) {
        pool.install(op)
    } else {
        op()
    }
}
