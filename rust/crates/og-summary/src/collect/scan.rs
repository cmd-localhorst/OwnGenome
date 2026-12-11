//! [`FolderIndex`]: one walk of a sample folder, then every section's file
//! found in it by pattern.
//!
//! The Python collector called `glob` once per candidate path of every
//! section (`first_existing`), about 100 directory listings per summary.
//! Here the folder is listed once, and each candidate is matched against
//! that list in the order Python tried them: candidate order, then sorted
//! path within one candidate, the first regular file wins.

use pycompat::mtime::{fnmatch, py_cmp};
use std::collections::HashSet;
use std::path::{Path, PathBuf};
use std::{fs, io};

/// How deep the walk goes below the sample folder. The deepest file a
/// section reads today is three folders down.
pub const MAX_DEPTH: usize = 6;

/// The top-level folder the walk leaves out: `run-all.sh` launches
/// Nextflow in `<sample>/nextflow`, whose `work/` holds every task's
/// files and staged links (a whole VEP cache among them). No section
/// reads a file there, and the Python collector, which globbed each
/// section's own folder, never listed it.
pub const SKIP_TOP: &str = "nextflow";

/// Every regular file of a sample folder, by its path relative to the
/// folder (`/` between parts). The default walk follows staged links for
/// HTML_REPORT. The contained walk follows links within the sample folder.
/// The depth cap ends a symlink loop.
#[derive(Debug, Default)]
pub struct FolderIndex {
    files: HashSet<String>,
    /// The same paths, sorted as Python sorts them, for wildcard patterns.
    sorted: Vec<String>,
    canonical_root: Option<PathBuf>,
}

impl FolderIndex {
    /// Walks `root`. A folder that cannot be read counts as empty, as it
    /// does for `glob`; a missing root gives an empty index, so
    /// `og summary collect` refuses a root it cannot list before it walks.
    /// A name that is not UTF-8 is left out: no pattern of a section can
    /// name it.
    pub fn walk(root: &Path) -> FolderIndex {
        Self::walk_with(root, None)
    }

    /// Walk a sample folder, leaving out entries whose resolved paths
    /// fall outside it or cannot be resolved.
    pub fn walk_within(root: &Path) -> std::io::Result<FolderIndex> {
        Ok(Self::walk_with(root, Some(root.canonicalize()?)))
    }

    fn walk_with(root: &Path, canonical_root: Option<PathBuf>) -> FolderIndex {
        let mut index = FolderIndex {
            canonical_root,
            ..Default::default()
        };
        let mut stack: Vec<(PathBuf, String, usize)> = vec![(root.to_path_buf(), String::new(), 0)];
        while let Some((dir, rel, depth)) = stack.pop() {
            let Ok(entries) = fs::read_dir(&dir) else {
                continue;
            };
            for e in entries.flatten() {
                let Ok(name) = e.file_name().into_string() else {
                    continue;
                };
                let path = e.path();
                if !index.allows(&path) {
                    continue;
                }
                let Ok(meta) = fs::metadata(&path) else {
                    continue; // a broken symlink: no file, as os.path.isfile says
                };
                let rel = if rel.is_empty() {
                    name
                } else {
                    format!("{rel}/{name}")
                };
                if meta.is_file() {
                    index.files.insert(rel);
                } else if meta.is_dir() && depth + 1 < MAX_DEPTH && !(depth == 0 && rel == SKIP_TOP)
                {
                    stack.push((path, rel, depth + 1));
                }
            }
        }
        index.sorted = index.files.iter().cloned().collect();
        index.sorted.sort_by(|a, b| py_cmp(a, b));
        index
    }

    /// Apply the same policy to companion files opened by name.
    pub(super) fn allows(&self, path: impl AsRef<Path>) -> bool {
        self.canonical_root
            .as_deref()
            .is_none_or(|root| within(root, path.as_ref()))
    }

    /// Refused run metadata must be distinguishable from absent metadata.
    pub(super) fn allows_metadata(&self, path: &Path) -> io::Result<bool> {
        match self.canonical_root.as_deref() {
            Some(root) => metadata_within(root, path),
            None => Ok(true),
        }
    }

    pub(super) fn is_file(&self, path: impl AsRef<Path>) -> bool {
        self.allows(&path) && path.as_ref().is_file()
    }

    /// `first_existing(base, patterns)`: the first file the patterns name,
    /// relative to the folder. A pattern is a relative path whose parts may
    /// hold `*`, `?` and `[...]`; a part that is exactly `**` stands for any
    /// number of folders. As in `glob`, a wildcard part never matches a
    /// name starting with `.`.
    pub fn first(&self, patterns: &[String]) -> Option<&str> {
        for p in patterns {
            if !has_magic(p) {
                if let Some(f) = self.files.get(p.as_str()) {
                    return Some(f);
                }
                continue;
            }
            let pat: Vec<&str> = p.split('/').collect();
            if let Some(f) = self.sorted.iter().find(|f| {
                let parts: Vec<&str> = f.split('/').collect();
                matches(&parts, &pat)
            }) {
                return Some(f);
            }
        }
        None
    }

    /// Every file of one pattern, sorted (`sorted(glob(pattern))`, files
    /// only).
    pub fn all(&self, pattern: &str) -> Vec<&str> {
        if !has_magic(pattern) {
            return self
                .files
                .get(pattern)
                .map(|f| vec![f.as_str()])
                .unwrap_or_default();
        }
        let pat: Vec<&str> = pattern.split('/').collect();
        self.sorted
            .iter()
            .filter(|f| {
                let parts: Vec<&str> = f.split('/').collect();
                matches(&parts, &pat)
            })
            .map(String::as_str)
            .collect()
    }
}

fn within(canonical_root: &Path, path: &Path) -> bool {
    path.canonicalize()
        .is_ok_and(|real| real.starts_with(canonical_root))
}

pub(super) fn metadata_within(canonical_root: &Path, path: &Path) -> io::Result<bool> {
    match path.canonicalize() {
        Ok(real) if real.starts_with(canonical_root) => Ok(true),
        Ok(_) => Err(refused_metadata(path)),
        Err(e) if e.kind() == io::ErrorKind::NotFound => missing_or_refused(path),
        Err(e) => Err(e),
    }
}

/// A missing directory or file is normal. A dangling link is present.
pub(super) fn missing_or_refused(path: &Path) -> io::Result<bool> {
    match path.symlink_metadata() {
        Ok(_) => Err(refused_metadata(path)),
        Err(e) if e.kind() == io::ErrorKind::NotFound => Ok(false),
        Err(e) => Err(e),
    }
}

fn refused_metadata(path: &Path) -> io::Error {
    io::Error::new(
        io::ErrorKind::PermissionDenied,
        format!("{}: refused sample metadata path", path.display()),
    )
}

/// The contigs of the sample VCF's records, each once, in the order first
/// seen: the part of the genome the run called. A record is what the
/// variant count reads as one, a line not starting with `#` with seven
/// cells or more; `\r\n` and a lone `\r` end a line too. An error is a file
/// that cannot be read to its end, whose contigs are then not known.
pub fn vcf_contigs(path: &str) -> Result<Vec<String>, String> {
    use std::io::BufRead;
    let fail = |e: std::io::Error| {
        format!(
            "{}: {}",
            crate::basename(path),
            super::sections::gzip_message(&e)
        )
    };
    let mut r = og_io::bgzf::open(path, og_io::bgzf::workers()).map_err(fail)?;
    let mut seen: Vec<Vec<u8>> = Vec::new();
    let mut buf = Vec::with_capacity(1 << 16);
    let mut record = |line: &[u8]| {
        if line.first() == Some(&b'#') {
            return;
        }
        let chrom = line.split(|&c| c == b'\t').next().unwrap_or(line);
        // A sorted VCF repeats its last contig line after line.
        if seen.last().is_some_and(|c| c == chrom) || seen.iter().any(|c| c == chrom) {
            return;
        }
        if memchr::memchr_iter(b'\t', line).take(6).count() == 6 {
            seen.push(chrom.to_vec());
        }
    };
    loop {
        buf.clear();
        if r.read_until(b'\n', &mut buf).map_err(fail)? == 0 {
            break;
        }
        let line = buf.strip_suffix(b"\n").unwrap_or(&buf);
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        line.split(|&c| c == b'\r').for_each(&mut record);
    }
    Ok(seen
        .into_iter()
        .map(|c| String::from_utf8_lossy(&c).into_owned())
        .collect())
}

fn has_magic(s: &str) -> bool {
    s.contains(['*', '?', '['])
}

/// One path, in parts, against one pattern, in parts.
fn matches(parts: &[&str], pat: &[&str]) -> bool {
    match (pat.first(), parts.first()) {
        (None, None) => true,
        (None, Some(_)) => false,
        (Some(&"**"), _) => {
            // Zero folders, or one more (not a hidden one) and try again.
            matches(parts, &pat[1..])
                || (parts.len() > 1 && !parts[0].starts_with('.') && matches(&parts[1..], pat))
        }
        (Some(_), None) => false,
        (Some(&p), Some(&name)) => {
            let ok = if has_magic(p) {
                (!name.starts_with('.') || p.starts_with('.')) && fnmatch(name, p)
            } else {
                name == p
            };
            ok && matches(&parts[1..], &pat[1..])
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testutil::Dir;

    fn pats(p: &[&str]) -> Vec<String> {
        p.iter().map(|s| (*s).to_owned()).collect()
    }

    #[test]
    fn candidates_in_order_then_sorted_paths() {
        let d = Dir::new("scan-order");
        d.put("indexcov/B-indexcov.ped", "x");
        d.put("indexcov/A-indexcov.ped", "x");
        d.put("indexcov/.C-indexcov.ped", "x");
        d.put("coverage/S.mosdepth.summary.txt", "x");
        std::fs::create_dir_all(d.path("mosdepth/S.mosdepth.summary.txt")).unwrap();
        let ix = FolderIndex::walk(&d.0);
        // A folder of the first candidate's name is no file.
        assert_eq!(
            ix.first(&pats(&[
                "mosdepth/S.mosdepth.summary.txt",
                "coverage/S.mosdepth.summary.txt"
            ])),
            Some("coverage/S.mosdepth.summary.txt")
        );
        assert_eq!(
            ix.first(&pats(&[
                "indexcov/indexcov-indexcov.ped",
                "indexcov/*-indexcov.ped"
            ])),
            Some("indexcov/A-indexcov.ped")
        );
        assert_eq!(
            ix.first(&pats(&["indexcov/.C-indexcov.ped"])),
            Some("indexcov/.C-indexcov.ped")
        );
        assert_eq!(ix.first(&pats(&["nothing/*"])), None);
    }

    #[test]
    fn wildcards_skip_hidden_names_and_recurse() {
        let d = Dir::new("scan-hidden");
        d.put("indexcov/.x-indexcov.ped", "x");
        d.put("manta/a/b/diploidSV.vcf.gz", "x");
        d.put("manta/.h/diploidSV.vcf.gz", "x");
        let ix = FolderIndex::walk(&d.0);
        assert_eq!(ix.first(&pats(&["indexcov/*-indexcov.ped"])), None);
        assert_eq!(
            ix.first(&pats(&["manta/**/diploidSV.vcf.gz"])),
            Some("manta/a/b/diploidSV.vcf.gz")
        );
    }

    #[test]
    fn symlinks_count_as_their_targets() {
        let d = Dir::new("scan-links");
        d.put("store/qc/S_read_count.tsv", "x");
        d.put("store/vcf.gz", "x");
        std::os::unix::fs::symlink("store/qc", d.path("qc")).unwrap();
        std::fs::create_dir_all(d.path("vcf")).unwrap();
        std::os::unix::fs::symlink("../store/vcf.gz", d.path("vcf/S.vcf.gz")).unwrap();
        std::os::unix::fs::symlink("nowhere", d.path("vcf/T.vcf.gz")).unwrap();
        // A loop ends at the depth cap.
        std::os::unix::fs::symlink(".", d.path("store/loop")).unwrap();
        let ix = FolderIndex::walk(&d.0);
        assert_eq!(
            ix.first(&pats(&["qc/S_read_count.tsv"])),
            Some("qc/S_read_count.tsv")
        );
        assert_eq!(ix.first(&pats(&["vcf/S.vcf.gz"])), Some("vcf/S.vcf.gz"));
        assert_eq!(ix.first(&pats(&["vcf/T.vcf.gz"])), None);
    }

    #[test]
    fn contained_walk_keeps_only_paths_resolved_within_the_root() {
        use std::os::unix::fs::symlink;

        let d = Dir::new("scan-contained");
        d.put("sample/plain.txt", "fixture");
        d.put("sample/storage/item.txt", "fixture");
        d.put("sample-other/folder/item.txt", "fixture");
        symlink("sample", d.path("root-alias")).unwrap();
        symlink("storage", d.path("sample/linked-dir")).unwrap();
        symlink("storage/item.txt", d.path("sample/linked-file.txt")).unwrap();
        symlink("../sample-other/folder", d.path("sample/staged-dir")).unwrap();
        symlink(
            "../sample-other/folder/item.txt",
            d.path("sample/staged-file.txt"),
        )
        .unwrap();
        symlink("missing", d.path("sample/broken.txt")).unwrap();

        let root = d.path("root-alias");
        let live = FolderIndex::walk_within(Path::new(&root)).unwrap();
        let offline = FolderIndex::walk(Path::new(&root));
        for path in ["plain.txt", "linked-dir/item.txt", "linked-file.txt"] {
            assert_eq!(live.first(&pats(&[path])), Some(path));
        }
        for path in ["staged-dir/item.txt", "staged-file.txt"] {
            assert_eq!(live.first(&pats(&[path])), None);
            assert_eq!(offline.first(&pats(&[path])), Some(path));
            assert!(!live.is_file(d.path(&format!("root-alias/{path}"))));
        }
        assert_eq!(live.first(&pats(&["broken.txt"])), None);
        assert_eq!(offline.first(&pats(&["broken.txt"])), None);
        assert_eq!(
            live.first(&pats(&["staged-file.txt", "plain.txt"])),
            Some("plain.txt")
        );
        assert!(FolderIndex::walk_within(Path::new(&d.path("missing"))).is_err());
    }

    #[test]
    fn the_nextflow_launch_folder_is_left_out() {
        let d = Dir::new("scan-nextflow");
        d.put("nextflow/work/ab/cd/vcf/S.vcf.gz", "x");
        d.put("nextflow/S_sample_qc.tsv", "x");
        d.put("qc/nextflow/S_sample_qc.tsv", "x");
        let ix = FolderIndex::walk(&d.0);
        assert_eq!(ix.first(&pats(&["nextflow/work/ab/cd/vcf/S.vcf.gz"])), None);
        assert_eq!(ix.first(&pats(&["nextflow/*"])), None);
        // Only the top-level folder: a deeper one of that name is read.
        assert_eq!(
            ix.first(&pats(&["qc/nextflow/S_sample_qc.tsv"])),
            Some("qc/nextflow/S_sample_qc.tsv")
        );
    }

    #[test]
    fn vcf_contigs_are_the_records_contigs_once_in_order() {
        let d = Dir::new("scan-contigs");
        let p = d.put_gz(
            "S.vcf.gz",
            "##contig=<ID=chr1>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\n\
             chr22\t1\t.\tA\tG\t1\tPASS\nchr22\t2\t.\tA\tG\t1\tPASS\n\
             chr3\t1\t.\tA\tG\t1\r\nchr7\t1\t.\tA\tG\t1\tPASS\rchrX\t1\t.\tA\tG\t1\t.\n\
             chr9\t1\t.\tA\tG\t1\nchr22\t3\t.\tA\tG\t1\tPASS\n",
        );
        // chr1 is only a header line; chr3 and chr9 have six cells.
        assert_eq!(vcf_contigs(&p).unwrap(), ["chr22", "chr7", "chrX"]);
        let empty = d.put_gz("E.vcf.gz", "#CHROM\n");
        assert!(vcf_contigs(&empty).unwrap().is_empty());
        let cut = d.put("C.vcf.gz", b"\x1f\x8b\x08\x00\x00\x00\x00\x00\x00\x03");
        assert!(vcf_contigs(&cut).is_err());
        assert!(vcf_contigs(&d.path("none.vcf.gz")).is_err());
    }

    #[test]
    fn a_missing_folder_is_empty() {
        let ix = FolderIndex::walk(Path::new("/nonexistent/og-summary-scan"));
        assert_eq!(ix.first(&pats(&["a"])), None);
    }
}
