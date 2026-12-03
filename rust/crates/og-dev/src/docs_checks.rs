//! `og dev docs-check`: the checks that keep the docs true to the code.
//!
//! One check today, on what a default run screens for secondary findings.
//! A direct `nextflow run` screens them only through the `clinvar` (the
//! report's card) and `cpsr` (step 17) tools. While the default `tools` of
//! `nextflow.config` lacks either, no page under `docs/` may say in one
//! sentence that secondary findings are "on by default". And while it has
//! either, `docs/interpreting-results.md` may not say that the default has
//! neither.

use std::io::Write;
use std::path::{Path, PathBuf};

/// The sentence of `docs/interpreting-results.md` that the reverse check reads.
pub const NEITHER: &str = "has neither `clinvar` nor `cpsr`";

/// The `tools` of nextflow.config's `params`: the default `--tools` list.
pub fn default_tools(config: &str) -> Result<Vec<String>, String> {
    for line in config.lines() {
        let t = line.trim_start();
        let Some(rest) = t.strip_prefix("tools") else {
            continue;
        };
        let Some(rest) = rest.trim_start().strip_prefix('=') else {
            continue;
        };
        let rest = rest.trim();
        let q = rest.chars().next().filter(|c| *c == '\'' || *c == '"');
        let Some(q) = q else {
            return Err(format!(
                "nextflow.config: tools is not a quoted string: {t}"
            ));
        };
        let Some(end) = rest[1..].find(q) else {
            return Err(format!("nextflow.config: tools has no closing quote: {t}"));
        };
        return Ok(rest[1..1 + end]
            .split(',')
            .map(|s| s.trim().to_owned())
            .filter(|s| !s.is_empty())
            .collect());
    }
    Err("nextflow.config: no `tools = '...'` line".into())
}

/// Every `.md` file under `dir`, sorted.
fn md_files(dir: &Path, out: &mut Vec<PathBuf>) -> Result<(), String> {
    let rd = std::fs::read_dir(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    for entry in rd {
        let p = entry.map_err(|e| format!("{}: {e}", dir.display()))?.path();
        if p.is_dir() {
            md_files(&p, out)?;
        } else if p.extension().is_some_and(|x| x == "md") {
            out.push(p);
        }
    }
    out.sort();
    Ok(())
}

/// The sentences of one line that say secondary findings are on by default.
fn claims_default_on(line: &str) -> bool {
    let l = line.to_lowercase();
    l.split(". ")
        .any(|s| s.contains("secondary findings") && s.contains("on by default"))
}

/// The problems, one line each, of the docs under `repo`.
pub fn check(repo: &Path) -> Result<Vec<String>, String> {
    let read =
        |rel: &str| std::fs::read_to_string(repo.join(rel)).map_err(|e| format!("{rel}: {e}"));
    let tools = default_tools(&read("nextflow.config")?)?;
    let has = |t: &str| tools.iter().any(|x| x == t);
    let mut problems = Vec::new();
    if !(has("clinvar") && has("cpsr")) {
        let mut files = Vec::new();
        md_files(&repo.join("docs"), &mut files)?;
        for f in files {
            let text = std::fs::read_to_string(&f).map_err(|e| format!("{}: {e}", f.display()))?;
            let rel = f.strip_prefix(repo).unwrap_or(&f).display().to_string();
            for (n, line) in text.lines().enumerate() {
                if claims_default_on(line) {
                    problems.push(format!(
                        "{rel}:{}: says secondary findings are on by default, but the default \
                         tools of nextflow.config lack {}",
                        n + 1,
                        missing(&has)
                    ));
                }
            }
        }
    }
    if has("clinvar") || has("cpsr") {
        let rel = "docs/interpreting-results.md";
        for (n, line) in read(rel)?.lines().enumerate() {
            if line.contains(NEITHER) {
                problems.push(format!(
                    "{rel}:{}: says the default tools {NEITHER}, but nextflow.config's has {}",
                    n + 1,
                    ["clinvar", "cpsr"]
                        .into_iter()
                        .filter(|t| has(t))
                        .collect::<Vec<_>>()
                        .join(" and ")
                ));
            }
        }
    }
    Ok(problems)
}

fn missing(has: &dyn Fn(&str) -> bool) -> String {
    ["clinvar", "cpsr"]
        .into_iter()
        .filter(|t| !has(t))
        .collect::<Vec<_>>()
        .join(" and ")
}

const USAGE: &str = "usage: og dev docs-check [--repo DIR]";

/// `og dev docs-check [--repo DIR]`: exit 0 when the docs pass, 1 with one
/// line per problem on stderr, 2 on a usage or read error.
pub fn cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let mut repo = PathBuf::from(".");
    let mut it = args.iter();
    while let Some(a) = it.next() {
        match a.as_str() {
            "--repo" => match it.next() {
                Some(d) => repo = PathBuf::from(d),
                None => {
                    let _ = writeln!(err, "og dev docs-check: --repo needs a folder\n{USAGE}");
                    return 2;
                }
            },
            "-h" | "--help" => {
                let _ = writeln!(out, "{USAGE}");
                return 0;
            }
            other => {
                let _ = writeln!(
                    err,
                    "og dev docs-check: unexpected argument {other:?}\n{USAGE}"
                );
                return 2;
            }
        }
    }
    match check(&repo) {
        Ok(p) if p.is_empty() => {
            let _ = writeln!(out, "og dev docs-check: ok");
            0
        }
        Ok(p) => {
            for line in p {
                let _ = writeln!(err, "{line}");
            }
            1
        }
        Err(e) => {
            let _ = writeln!(err, "og dev docs-check: {e}");
            2
        }
    }
}
