//! Count interpreter mentions in source files and check their per-file limits.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::LazyLock;

use regex::Regex;

const USAGE: &str = "usage: og dev python-gate [--root DIR] [--allow FILE] [--list]\n";
pub const ALLOW: &str = "tests/python-allow.tsv";

static MENTIONS: LazyLock<Regex> = LazyLock::new(|| {
    Regex::new(concat!(
        r"(?-u:\b(?:python|pypy|pip)[0-9]*(?:\.[0-9]+)*\b)",
        r"|(?-u:\b(?:pipx|uv|uvx|PYTHON_IMAGE|OG_PYTHON)\b)",
        // Raw spellings that the earlier gate recognized when reading literals.
        r"|(?-u:\B)\\(?:x70|u\{0*70\})(?:ython|ypy|ip)[0-9]*(?:\.[0-9]+)*(?-u:\b)",
        // Consume the full run before a heredoc can match its last two brackets.
        r"|<{3,}",
        r#"|<<-?[ \t]*['"\\]?(?i:py[a-z0-9_]*|[a-z0-9_]*python[a-z0-9_]*|eopy)(?-u:\b)"#,
    ))
    .expect("valid interpreter mention pattern")
});

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Finding {
    pub file: String,
    pub line: usize,
    pub kind: &'static str,
    pub text: String,
}

fn finding(rel: &str, line: usize, kind: &'static str, text: &str) -> Finding {
    let text = text.trim();
    let text = if text.chars().count() > 120 {
        format!("{}...", text.chars().take(117).collect::<String>())
    } else {
        text.to_owned()
    };
    Finding {
        file: rel.to_owned(),
        line,
        kind,
        text,
    }
}

fn owned_path(rel: &str) -> Option<Finding> {
    let name = rel.rsplit('/').next().unwrap_or(rel);
    ([
        ".py", ".pyw", ".pyi", ".ipynb", ".pyz", ".pyx", ".pxd", ".py.in", ".smk",
    ]
    .iter()
    .any(|suffix| name.ends_with(suffix))
        || matches!(name, "Snakefile" | "snakefile"))
    .then(|| finding(rel, 0, "file", "a Python file"))
}

fn covered(rel: &str, text: &str) -> bool {
    if text.starts_with("#!") {
        return true;
    }
    let name = rel.rsplit('/').next().unwrap_or(rel);
    let ext = name.rsplit_once('.').map_or("", |(_, ext)| ext);
    match ext {
        "sh" | "bash" | "ksh" | "zsh" | "mk" | "bats" | "dockerfile" | "Dockerfile" | "nf"
        | "config" | "groovy" | "rs" | "js" | "mjs" | "cjs" | "jsx" | "ts" | "mts" | "cts"
        | "tsx" => true,
        "yaml" | "yml" => {
            matches!(name, "action.yml" | "action.yaml")
                || [
                    ".github/workflows/",
                    ".github/actions/",
                    ".gitea/workflows/",
                    ".forgejo/workflows/",
                ]
                .iter()
                .any(|prefix| rel.starts_with(prefix))
        }
        "tsv" => text
            .lines()
            .take_while(|line| line.starts_with('#'))
            .chain(text.lines().find(|line| !line.starts_with('#')))
            .any(|line| {
                line.trim_start_matches('#')
                    .split('\t')
                    .any(|field| field.trim() == "command")
            }),
        _ => {
            name.starts_with("Dockerfile")
                || name.starts_with("Containerfile")
                || matches!(
                    name,
                    "Makefile" | "makefile" | "GNUmakefile" | "justfile" | "Justfile" | ".justfile"
                )
        }
    }
}

/// Emit one finding per raw occurrence, including multiple occurrences on a line.
pub fn scan_text(rel: &str, text: &str) -> Vec<Finding> {
    if let Some(owned) = owned_path(rel) {
        return vec![owned];
    }
    if !covered(rel, text) {
        return Vec::new();
    }
    let mut findings = Vec::new();
    for (index, line) in text.lines().enumerate() {
        let kind = if index == 0 && line.starts_with("#!") {
            "shebang"
        } else {
            "mention"
        };
        for mention in MENTIONS.find_iter(line) {
            if !mention.as_str().starts_with("<<<") {
                findings.push(finding(rel, index + 1, kind, line));
            }
        }
    }
    findings
}

fn read_allow(path: &Path, label: &str) -> Result<(BTreeMap<String, usize>, Vec<String>), String> {
    let text =
        fs::read_to_string(path).map_err(|err| format!("cannot read {}: {err}", path.display()))?;
    let mut rows = BTreeMap::new();
    let mut failures = Vec::new();
    for (index, line) in text.lines().enumerate() {
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let at = format!("{label}:{}", index + 1);
        let Some((file, count)) = line.split_once('\t') else {
            failures.push(format!("{at}: expected file<TAB>count"));
            continue;
        };
        let Ok(count) = count.parse::<usize>() else {
            failures.push(format!("{at}: expected a positive count for {file}"));
            continue;
        };
        if count == 0
            || file.is_empty()
            || !Path::new(file)
                .components()
                .all(|component| matches!(component, std::path::Component::Normal(_)))
            || file.contains(['*', '?', '['])
            || file.ends_with('/')
        {
            failures.push(format!("{at}: name one file with a positive count"));
        } else if rows.insert(file.to_owned(), count).is_some() {
            failures.push(format!("{at}: {file} is named twice"));
        }
    }
    Ok((rows, failures))
}

fn git_path(p: &[u8]) -> Result<String, String> {
    String::from_utf8(p.to_vec()).map_err(|_| {
        format!(
            "git lists a path that is not UTF-8 ({}): rename it",
            String::from_utf8_lossy(p)
        )
    })
}

/// The files to scan: tracked, plus new files that are not ignored.
fn repo_files(root: &Path) -> Result<Vec<String>, String> {
    let out = Command::new("git")
        .arg("-C")
        .arg(root)
        .args([
            "ls-files",
            "-z",
            "--cached",
            "--others",
            "--exclude-standard",
        ])
        .output()
        .map_err(|e| format!("cannot run git ls-files in {}: {e}", root.display()))?;
    if !out.status.success() {
        return Err(format!(
            "git ls-files failed in {}: {}",
            root.display(),
            String::from_utf8_lossy(&out.stderr).trim()
        ));
    }
    let mut files: BTreeSet<String> = BTreeSet::new();
    for p in out.stdout.split(|&c| c == 0) {
        if p.is_empty() {
            continue;
        }
        files.insert(git_path(p)?);
    }
    Ok(files.into_iter().collect())
}

pub struct Report {
    pub findings: Vec<Finding>,
    pub failures: Vec<String>,
    pub scanned: usize,
    pub rows: usize,
}

pub fn check(root: &Path, allow: &Path) -> Result<Report, String> {
    let label = if allow == root.join(ALLOW) {
        ALLOW.to_owned()
    } else {
        allow.display().to_string()
    };
    let (mut limits, mut failures) = read_allow(allow, &label)?;
    let rows = limits.len();
    let mut findings = Vec::new();
    let mut scanned = 0;
    for rel in repo_files(root)? {
        let path = root.join(&rel);
        let metadata = match fs::symlink_metadata(&path) {
            Ok(metadata) => metadata,
            Err(err) if err.kind() == std::io::ErrorKind::NotFound => continue,
            Err(err) => return Err(format!("cannot stat {rel}: {err}")),
        };
        let found = if metadata.is_file() {
            let bytes = fs::read(&path).map_err(|err| format!("cannot read {rel}: {err}"))?;
            scanned += 1;
            scan_text(&rel, &String::from_utf8_lossy(&bytes))
        } else if metadata.file_type().is_symlink() {
            owned_path(&rel).into_iter().collect()
        } else {
            continue;
        };

        let count = found.len();
        let limit = limits.remove(&rel).unwrap_or(0);
        if count > limit {
            failures.push(format!(
                "{rel}: {count} matches exceed the allowed count of {limit} in {label}"
            ));
        } else if count < limit {
            if count == 0 {
                failures.push(format!(
                    "{rel}: no matches remain. Remove its row from {label}."
                ));
            } else {
                failures.push(format!(
                    "{rel}: {count} matches remain. Lower its count from {limit} in {label}."
                ));
            }
        }
        for item in &found {
            if matches!(item.kind, "file" | "shebang") || count > limit {
                failures.push(format!(
                    "{}:{}: {}: {}",
                    item.file, item.line, item.kind, item.text
                ));
            }
        }
        findings.extend(found);
    }
    for rel in limits.keys() {
        failures.push(format!(
            "{rel}: no scanned file. Remove its row from {label}."
        ));
    }
    Ok(Report {
        findings,
        failures,
        scanned,
        rows,
    })
}

pub fn cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let mut root = PathBuf::from(".");
    let mut allow = None;
    let mut list = false;
    let mut args = args.iter();
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--root" | "--allow" => {
                let Some(value) = args.next() else {
                    let _ = write!(err, "{USAGE}");
                    let _ = writeln!(err, "og dev python-gate: error: {arg} needs a value");
                    return 2;
                };
                if arg == "--root" {
                    root = PathBuf::from(value);
                } else {
                    allow = Some(PathBuf::from(value));
                }
            }
            "--list" => list = true,
            "-h" | "--help" => {
                let _ = write!(out, "{USAGE}");
                return 0;
            }
            _ => {
                let _ = write!(err, "{USAGE}");
                let _ = writeln!(
                    err,
                    "og dev python-gate: error: unexpected argument '{arg}'"
                );
                return 2;
            }
        }
    }
    let allow = allow.unwrap_or_else(|| root.join(ALLOW));
    let report = match check(&root, &allow) {
        Ok(report) => report,
        Err(err_message) => {
            let _ = writeln!(err, "og dev python-gate: {err_message}");
            return 2;
        }
    };
    if list {
        for item in &report.findings {
            let _ = writeln!(
                out,
                "{}\t{}\t{}\t{}",
                item.file, item.line, item.kind, item.text
            );
        }
    }
    for failure in &report.failures {
        let _ = writeln!(out, "FAIL {failure}");
    }
    if report.failures.is_empty() {
        let _ = writeln!(
            out,
            "OK: {} files read, {} interpreter mentions within the {} file limits",
            report.scanned,
            report.findings.len(),
            report.rows
        );
        0
    } else {
        let _ = writeln!(
            out,
            "{} problems in the interpreter gate",
            report.failures.len()
        );
        1
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn repo(name: &str) -> PathBuf {
        let root = std::env::temp_dir().join(format!("og-gate-{}-{name}", std::process::id()));
        let _ = fs::remove_dir_all(&root);
        fs::create_dir_all(&root).unwrap();
        assert!(
            Command::new("git")
                .args(["init", "-q"])
                .current_dir(&root)
                .status()
                .unwrap()
                .success()
        );
        root
    }

    fn run(name: &str, file: &str, text: &str, limits: &str) -> Report {
        let root = repo(name);
        fs::write(root.join(file), text).unwrap();
        let allow = root.join("limits.tsv");
        fs::write(&allow, limits).unwrap();
        let report = check(&root, &allow).unwrap();
        fs::remove_dir_all(root).unwrap();
        report
    }

    #[test]
    fn continuations_and_compact_comments_are_scanned_at_their_source_lines() {
        assert_eq!(
            scan_text("script.sh", "printf ok\npython3\\\n    -V\n"),
            [finding("script.sh", 2, "mention", "python3\\")]
        );
        for path in ["source.rs", "source.js"] {
            assert_eq!(
                scan_text(path, "/*python3*/\n"),
                [finding(path, 1, "mention", "/*python3*/")]
            );
        }
    }

    #[test]
    fn here_strings_do_not_match_heredoc_delimiters() {
        let report = run("here-string", "script.sh", "cat <<<pyproject\n", "");
        assert!(report.failures.is_empty(), "{:?}", report.failures);
        assert!(scan_text("script.sh", "cat <<<<pyproject\n").is_empty());
        assert_eq!(scan_text("script.sh", "cat <<<python\n").len(), 1);
        assert_eq!(
            scan_text("script.sh", "cat <<'PY'\nprint(1)\nPY\n").len(),
            1
        );
    }

    #[test]
    fn only_ascii_letters_digits_and_underscores_stop_a_match() {
        let findings = scan_text(
            "code.sh",
            "my_python python_helper PYTHON_IMAGE_EXTRA python3d apypy 1pipx python3_12\n\
             python3.12 pypy3 pip3.12 pipx uvx uv; /usr/bin/python, (pypy)\n\
             äpython3ñ _pip_",
        );
        assert_eq!(findings.iter().filter(|f| f.line == 2).count(), 8);
        assert_eq!(findings.iter().filter(|f| f.line == 3).count(), 1);
        assert!(!findings.iter().any(|f| f.line == 1));
    }

    #[test]
    fn incidental_text_cannot_increase_a_files_count() {
        let probes = [
            ("stdin", "script.sh", "python3 -V < <(printf %s /tool/pre)"),
            ("stdout", "script.sh", "python3 -V > >(printf %s /tool/pre)"),
            (
                "eval",
                "script.sh",
                r#"eval "python3 -V; printf %s /tool/pre""#,
            ),
            (
                "ansi-newline",
                "script.sh",
                r"bash -lc $'python3 -V\nprintf %s /tool/pre'",
            ),
            ("comment", "script.sh", "python3 -V\t# /tool/pre"),
            (
                "rust-comment",
                "source.rs",
                r#"std::process::Command::new("python3") /* /tool/pre */.status();"#,
            ),
            (
                "old-probe",
                "script.sh",
                r#"python3 -V; printf "%s\n" /tool/pre"#,
            ),
        ];
        for (name, file, probe) in probes {
            let source = format!("# retained mention: python3\n{probe}\n");
            let limit = format!("{file}\t1\n");
            let report = run(name, file, &source, &limit);
            assert_eq!(report.findings.len(), 2, "{name}");
            assert!(
                report
                    .failures
                    .iter()
                    .any(|f| f.starts_with(&format!("{file}:2: mention:"))),
                "{name}"
            );
            assert!(
                report
                    .failures
                    .iter()
                    .any(|f| f.contains("allowed count of 1")),
                "{name}"
            );
        }
    }

    #[test]
    fn quoted_punctuation_needs_only_the_correct_count() {
        let report = run(
            "punctuation",
            "script.sh",
            r#"python3 -c "print(1); print(2)" /tool/pre"#,
            "script.sh\t1\n",
        );
        assert_eq!(report.findings.len(), 1);
        assert!(report.failures.is_empty(), "{:?}", report.failures);
    }

    #[test]
    fn count_reductions_and_removed_rows_are_reported() {
        let report = run("lower", "script.sh", "python3 -V\n", "script.sh\t2\n");
        assert!(report.failures[0].contains("Lower its count from 2"));
        let report = run(
            "remove",
            "script.sh",
            "# empty\n",
            "script.sh\t1\nmissing.sh\t1\n",
        );
        assert_eq!(report.failures.len(), 2);
        assert!(report.failures.iter().all(|f| f.contains("Remove its row")));
        let report = run("unlisted", "new.sh", "echo ready\n# python3\n", "");
        assert!(
            report
                .failures
                .iter()
                .any(|f| f.starts_with("new.sh:2: mention:"))
        );
    }

    #[test]
    fn table_rejects_zero_duplicate_invalid_and_marked_rows() {
        let report = run(
            "invalid",
            "script.sh",
            "python3 -V\n",
            "script.sh\t1\nscript.sh\t1\nzero.sh\t0\n../other.sh\t1\nmarked.sh\t1\treason\tmark\n",
        );
        assert_eq!(report.failures.len(), 4, "{:?}", report.failures);
    }

    #[test]
    fn owned_files_and_shebangs_cannot_be_listed() {
        let report = run("owned", "owned.py", "print(1)\n", "owned.py\t1\n");
        assert!(
            report
                .failures
                .iter()
                .any(|f| f.starts_with("owned.py:0: file:"))
        );
        let report = run(
            "shebang",
            "launcher",
            "#!/usr/bin/env -S uv run --script\n",
            "launcher\t1\n",
        );
        assert!(
            report
                .failures
                .iter()
                .any(|f| f.starts_with("launcher:1: shebang:"))
        );
        for path in ["Snakefile", "module.py.in", "app.pyz", "x.pyx"] {
            assert_eq!(scan_text(path, "").first().unwrap().kind, "file");
        }
    }

    #[test]
    fn source_coverage_includes_workflows_command_tables_and_scripts_identified_by_shebang() {
        for (path, source) in [
            ("bin/helper", "#!/bin/sh\npython3 -V\n"),
            ("build/Dockerfile.test", "FROM python:3\n"),
            ("tools/action.yml", "name: python3\n"),
            (".forgejo/workflows/example.yml", "name: python3\n"),
            (
                "tests/smoke/commands.tsv",
                "#var\tcommand\texpect\nX\techo ok\tpython3\n",
            ),
        ] {
            assert_eq!(scan_text(path, source).len(), 1, "{path}");
        }
        for path in ["docs/demo.md", "config.yml", "tests/inputs.tsv"] {
            assert!(scan_text(path, "python3").is_empty(), "{path}");
        }
    }

    #[test]
    fn unreadable_indexed_paths_remain_errors_and_deleted_files_are_skipped() {
        let root = repo("indexed");
        let path = root.join("nested/tool.sh");
        fs::create_dir(path.parent().unwrap()).unwrap();
        fs::write(&path, "echo ok\n").unwrap();
        assert!(
            Command::new("git")
                .args(["add", "nested/tool.sh"])
                .current_dir(&root)
                .status()
                .unwrap()
                .success()
        );
        fs::remove_file(&path).unwrap();
        let allow = root.join("limits.tsv");
        fs::write(&allow, "").unwrap();
        assert!(check(&root, &allow).unwrap().failures.is_empty());
        fs::remove_dir(path.parent().unwrap()).unwrap();
        fs::write(path.parent().unwrap(), "").unwrap();
        assert!(
            matches!(check(&root, &allow), Err(err) if err.starts_with("cannot stat nested/tool.sh:"))
        );
        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn a_non_utf8_name_cannot_be_silently_ignored() {
        assert!(matches!(git_path(b"bin/x\xff.sh"), Err(err) if err.contains("not UTF-8")));
    }
}
