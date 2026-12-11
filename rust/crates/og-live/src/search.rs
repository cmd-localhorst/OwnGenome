//! The live page's search box.
//!
//! Step 24 writes `<run>_search_index.json` beside the report: every gene
//! symbol and rsID the results mention, with the sections that name them.
//! The browser may fetch that file (`/runs/<run>/<run>_search_index.json`,
//! [`crate::plugins::RUN_GLOBS`]), and `state.json` says under
//! `plugins.search` whether it is there and when it was written.
//! `assets/live/plugins/search.js` filters it in the browser, so a query is
//! in no request and no log.

use pycompat::json::Value;
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::Mutex;

type Stamp = (i128, u64);

#[derive(Default)]
pub(crate) struct Sidecars(Mutex<HashMap<PathBuf, (Stamp, bool)>>);

impl Sidecars {
    fn allows(&self, path: &Path, stamp: Stamp, read: impl FnOnce() -> Option<bool>) -> bool {
        let mut cache = crate::state::lock(&self.0);
        if let Some(&(cached_stamp, allowed)) = cache.get(path)
            && cached_stamp == stamp
        {
            return allowed;
        }
        let Some(allowed) = read() else {
            return false;
        };
        cache.insert(path.to_owned(), (stamp, allowed));
        allowed
    }
}

/// `{file, mtime}` (mtime in ns) of the file `<folder name><suffix>` in
/// `run_dir`, or `{}` while there is none.
pub fn file_state(run_dir: &Path, suffix: &str) -> Value {
    cached_file_state(
        run_dir,
        suffix,
        &Sidecars::default(),
        crate::state::secondary_findings_enabled(run_dir),
    )
}

pub(crate) fn cached_file_state(
    run_dir: &Path,
    suffix: &str,
    cache: &Sidecars,
    show_secondary: bool,
) -> Value {
    let base = run_dir
        .components()
        .next_back()
        .map(|c| c.as_os_str().to_string_lossy().into_owned())
        .unwrap_or_default();
    let name = format!("{base}{suffix}");
    let p = run_dir.join(&name);
    let mut o = indexmap::IndexMap::new();
    if p.is_file()
        && let Some(stamp) = crate::state::file_stamp(&p)
        && (show_secondary
            || cache.allows(&p, stamp, || {
                std::fs::read(&p).ok().map(|body| filtered_json(&body))
            }))
    {
        o.insert("file".to_owned(), Value::Str(name));
        o.insert("mtime".to_owned(), Value::Int(stamp.0));
    }
    Value::Object(o)
}

/// Check the markers on the exact legacy sidecar bytes being considered.
pub(crate) fn filtered_json(body: &[u8]) -> bool {
    pycompat::json::loads(&String::from_utf8_lossy(body))
        .as_ref()
        .is_ok_and(og_summary::secondary_findings::annotsv_spans_filtered)
}

/// `plugins.search` of `state.json`: `{file, mtime}` of the run's
/// `<run>_search_index.json`, or `{}` while there is none.
pub fn state(run_dir: &Path) -> Value {
    file_state(run_dir, "_search_index.json")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sidecar_marker_is_read_once_per_file_version() {
        let cache = Sidecars::default();
        let path = Path::new("S/S_search_index.json");
        assert!(!cache.allows(path, (1, 10), || None));
        assert!(!cache.allows(path, (1, 10), || Some(false)));
        assert!(!cache.allows(path, (1, 10), || panic!("unchanged file was read")));
        assert!(cache.allows(path, (2, 10), || Some(true)));
        assert!(cache.allows(path, (2, 10), || panic!("unchanged replacement was read")));
    }

    #[test]
    fn the_index_file_or_nothing() {
        let d = std::env::temp_dir().join(format!("og-live-search-{}", std::process::id()));
        let run = d.join("S1");
        std::fs::create_dir_all(&run).unwrap();
        assert_eq!(state(&run), Value::Object(indexmap::IndexMap::new()));
        std::fs::write(run.join("S1_search_index.json"), "{}").unwrap();
        let v = state(&run);
        let Value::Object(o) = &v else { panic!() };
        assert_eq!(o["file"], Value::Str("S1_search_index.json".into()));
        assert!(matches!(o["mtime"], Value::Int(n) if n > 0));
        std::fs::remove_dir_all(&d).unwrap();
    }
}
