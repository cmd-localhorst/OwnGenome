//! Checks download URLs in shell scripts, fenced examples and setup sources.
mod inventory;
mod probe;
mod smoke;

#[cfg(test)]
mod tests;

use indexmap::IndexMap;
use regex::Regex;
use std::fs;
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use std::sync::{
    LazyLock,
    atomic::{AtomicUsize, Ordering},
};

type Result<T> = std::result::Result<T, String>;
const USAGE: &str = "Usage: og dev links [ROOT]\n       og dev links --since REF [ROOT]\n       og dev links --list [ROOT]\n       og dev links --self-test\n";
const OUTAGES: &str = "scripts/ci/check-links-outages.tsv";

pub fn cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let result = run(args, out);
    match result {
        Ok(status) => status,
        Err(error) => {
            let _ = writeln!(err, "ERROR: {error}");
            1
        }
    }
}

fn run(args: &[String], out: &mut dyn Write) -> Result<u8> {
    let checkout = og_setup::fetch::root_of(None);
    let (root, since, list) = match args {
        [] => (checkout.clone(), None, false),
        [arg] if matches!(arg.as_str(), "-h" | "--help") => {
            write_report(out, USAGE)?;
            return Ok(0);
        }
        [arg] if arg == "--self-test" => {
            return smoke::run_local(out, &probe::Config::from_env()?);
        }
        [arg] if arg == "--list" => (checkout.clone(), None, true),
        [arg, dir] if arg == "--list" => (PathBuf::from(dir), None, true),
        [arg, base] if arg == "--since" => (checkout.clone(), Some(base.as_str()), false),
        [arg, base, dir] if arg == "--since" => (PathBuf::from(dir), Some(base.as_str()), false),
        [arg] if !arg.starts_with('-') => (PathBuf::from(arg), None, false),
        _ => return Err(USAGE.trim_end().to_owned()),
    };
    if list {
        let links = inventory::scan(&root).map_err(|e| scan_error(&root, &e))?;
        for (url, loc) in links {
            write_report(out, &format!("{url}\t{}\n", loc.join(", ")))?;
        }
        return Ok(0);
    }
    let config = probe::Config::from_env()?;
    // Like the shell entry point, defaults come from the checkout running
    // the checker, even when ROOT names a separate fixture or base tree.
    let outages = std::env::var_os("LINKS_OUTAGES_FILE")
        .filter(|value| !value.is_empty())
        .map_or_else(|| checkout.join(OUTAGES), PathBuf::from);
    let report = check(
        &root,
        since,
        &read_outages(&outages)?,
        &config,
        &probe::curl,
    )?;
    report.write(out)
}

fn scan_error(root: &Path, reason: &str) -> String {
    format!("could not scan sources under {}: {reason}", root.display())
}

fn write_report(out: &mut dyn Write, text: &str) -> Result<()> {
    out.write_all(text.as_bytes())
        .map_err(|e| format!("could not write link report: {e}"))
}

fn read(path: &Path) -> Result<String> {
    fs::read_to_string(path).map_err(|e| format!("could not read {}: {e}", path.display()))
}

fn command_output(command: &mut Command, context: &str) -> Result<Output> {
    let output = command.output().map_err(|e| format!("{context}: {e}"))?;
    if !output.status.success() {
        let diagnostic = String::from_utf8_lossy(&output.stderr);
        return Err(
            format!("{context}: {} {}", output.status, diagnostic.trim())
                .trim_end()
                .to_owned(),
        );
    }
    Ok(output)
}

fn today() -> Result<String> {
    let output = command_output(
        Command::new("date").args(["-u", "+%F"]),
        "could not read the UTC date",
    )?;
    let date = std::str::from_utf8(&output.stdout)
        .map_err(|e| format!("could not read the UTC date: {e}"))?
        .trim_end();
    if !DATE.is_match(date) {
        return Err("could not read the UTC date: expected YYYY-MM-DD".into());
    }
    Ok(date.to_owned())
}

static DATE: LazyLock<Regex> = LazyLock::new(|| {
    Regex::new(r"^[0-9]{4}-(0[1-9]|1[0-2])-(0[1-9]|[12][0-9]|3[01])$")
        .expect("a valid date pattern")
});

#[derive(Default, Debug)]
struct Outages {
    active: Vec<Outage>,
    expired: Vec<Failure>,
}

#[derive(Debug)]
struct Outage {
    expires: String,
    code: u16,
    url: String,
}

fn read_outages(path: &Path) -> Result<Outages> {
    let text = read(path).map_err(|e| format!("could not read outage exceptions: {e}"))?;
    parse_outages(&text, path, &today()?)
}

fn parse_outages(text: &str, path: &Path, today: &str) -> Result<Outages> {
    let mut outages = Outages::default();
    for (number, line) in text.lines().enumerate() {
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let fields: Vec<_> = line.splitn(4, '\t').collect();
        let invalid = || format!("invalid outage entry in {}:{}", path.display(), number + 1);
        let [expires, code, url, reason] = fields.as_slice() else {
            return Err(invalid());
        };
        let status = code.parse::<u16>().map_err(|_| invalid())?;
        if !DATE.is_match(expires)
            || code.len() != 3
            || !(500..600).contains(&status)
            || inventory::authority(url).is_none()
            || url.contains(char::is_whitespace)
            || reason.is_empty()
        {
            return Err(invalid());
        }
        if *expires <= today {
            outages.expired.push(Failure {
                reason: format!("outage exception expired on {expires} UTC"),
                subject: (*url).to_owned(),
                locations: "outage exception list".into(),
            });
        } else {
            outages.active.push(Outage {
                expires: (*expires).into(),
                code: status,
                url: (*url).into(),
            });
        }
    }
    Ok(outages)
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct Failure {
    reason: String,
    subject: String,
    locations: String,
}

#[derive(Default, Debug)]
struct Report {
    intro: String,
    failures: Vec<Failure>,
    checked: usize,
    good: usize,
    bad: usize,
    outages: Vec<String>,
    recovered: Vec<String>,
    skipped: Vec<(String, String)>,
}

impl Report {
    fn write(&self, out: &mut dyn Write) -> Result<u8> {
        use std::fmt::Write as _;
        let mut text = self.intro.clone();
        if !self.failures.is_empty() {
            text.push_str("\n| HTTP or check failure | URL or input | Where |\n|---|---|---|\n");
            for failure in &self.failures {
                writeln!(
                    text,
                    "| {} | {} | {} |",
                    failure.reason, failure.subject, failure.locations
                )
                .expect("writing to a String");
            }
        }
        if self.bad > 0 {
            writeln!(text, "\n{} of {} failed.", self.bad, self.checked)
                .expect("writing to a String");
        }
        if self.checked > 0 {
            writeln!(
                text,
                "\n{} of {} answered successfully.",
                self.good, self.checked
            )
            .expect("writing to a String");
        }
        for (title, notes) in [
            ("Temporary upstream outages", &self.outages),
            ("Recovered upstream URLs", &self.recovered),
        ] {
            if !notes.is_empty() {
                writeln!(text, "\n{title}\n").expect("writing to a String");
                for note in notes {
                    writeln!(text, "- {note}").expect("writing to a String");
                }
            }
        }
        if !self.skipped.is_empty() {
            writeln!(text, "\n<details><summary>Not checked, because they hold a run-time value: {}</summary>\n", self.skipped.len())
                .expect("writing to a String");
            for (url, loc) in &self.skipped {
                writeln!(text, "- `{url}` ({loc})").expect("writing to a String");
            }
            text.push_str("\n</details>\n");
        }
        write_report(out, &text)?;
        Ok(u8::from(!self.failures.is_empty()))
    }
}

fn check(
    root: &Path,
    since: Option<&str>,
    outages: &Outages,
    config: &probe::Config,
    request: &probe::Request<'_>,
) -> Result<Report> {
    let links = inventory::scan(root).map_err(|e| scan_error(root, &e))?;
    let mut report = Report {
        failures: outages.expired.clone(),
        ..Report::default()
    };
    if links.is_empty() {
        report.failures.push(Failure {
            reason: "no URL found".into(),
            subject: root.display().to_string(),
            locations: "-".into(),
        });
        return Ok(report);
    }
    let old = since
        .map(|base| inventory::base(root, base))
        .transpose()?
        .unwrap_or_default();
    let mut candidates = IndexMap::new();
    let mut unchanged = 0;
    for (url, locations) in links {
        if old.contains(&url) {
            unchanged += 1;
        } else if inventory::unresolved(&url, &locations) {
            report.skipped.push((url, locations.join(", ")));
        } else {
            candidates.insert(url, locations.join(", "));
        }
    }
    let count = candidates.len();
    report.checked = count;
    match (count, since) {
        (0, Some(base)) => {
            report.intro = format!(
                "No new or changed download URL since {base} ({unchanged} unchanged, not requested).\n"
            )
        }
        (0, None) => report.failures.push(Failure {
            reason: "no URL to check".into(),
            subject: root.display().to_string(),
            locations: "-".into(),
        }),
        (_, Some(base)) => {
            report.intro = format!(
                "Checked {count} download URLs that are new since {base} ({unchanged} unchanged, not requested).\n"
            )
        }
        (_, None) => {
            report.intro = format!(
                "Checked {count} download URLs from scripts/, docs/ code blocks and assets/data-sources.tsv.\n"
            )
        }
    }
    // Carry each URL's locations through the probe. No lookup from a
    // separate results file can drop a failure or change the denominator.
    for (url, locations, outcome) in probe::all(&candidates, config, request)? {
        match outcome {
            Ok(code @ (200 | 206)) => {
                report.good += 1;
                if outages.active.iter().any(|entry| entry.url == url) {
                    report.recovered.push(format!(
                        "HTTP {code} {url}. Exception no longer needed, remove it."
                    ));
                }
            }
            outcome => {
                if let Ok(code) = outcome
                    && let Some(entry) = outages
                        .active
                        .iter()
                        .find(|entry| entry.url == url && entry.code == code)
                {
                    report.outages.push(format!(
                        "HTTP {code} {url} ({locations}), expires {} UTC",
                        entry.expires
                    ));
                } else {
                    report.bad += 1;
                    report.failures.push(Failure {
                        reason: match outcome {
                            Ok(0) => "no answer".into(),
                            Ok(code) => code.to_string(),
                            Err(error) => error,
                        },
                        subject: url.to_owned(),
                        locations: locations.to_owned(),
                    });
                }
            }
        }
    }
    Ok(report)
}

struct Scratch(PathBuf);

impl Scratch {
    fn new() -> Result<Self> {
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        loop {
            let path = std::env::temp_dir().join(format!(
                "og-links-{}-{}",
                std::process::id(),
                NEXT.fetch_add(1, Ordering::Relaxed)
            ));
            match fs::create_dir(&path) {
                Ok(()) => return Ok(Self(path)),
                Err(error) if error.kind() == io::ErrorKind::AlreadyExists => continue,
                Err(error) => {
                    return Err(format!(
                        "could not create link-check scratch directory: {error}"
                    ));
                }
            }
        }
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
