use super::*;

const GOOD: &str = "https://github.com/GeiserX/OwnGenome";
const BAD: &str = "https://github.com/GeiserX/OwnGenome/blob/main/no-such-file-link-check-control";
const UNREACHABLE: &str = "https://192.0.2.1/unreachable.tgz";

pub(super) fn put(root: &Path, relative: &str, text: &str) -> Result<()> {
    let path = root.join(relative);
    let parent = path
        .parent()
        .ok_or_else(|| format!("missing parent of {}", path.display()))?;
    fs::create_dir_all(parent)
        .and_then(|()| fs::write(&path, text))
        .map_err(|e| format!("could not write self-test fixture {}: {e}", path.display()))
}

pub(super) fn commit(root: &Path) -> Result<()> {
    for args in [
        &["init", "-q"][..],
        &["add", "."][..],
        &[
            "-c",
            "user.name=link-check",
            "-c",
            "user.email=link-check@example.invalid",
            "-c",
            "commit.gpgsign=false",
            "commit",
            "-q",
            "--allow-empty",
            "-m",
            "base",
        ][..],
    ] {
        command_output(
            Command::new("git").arg("-C").arg(root).args(args),
            "could not commit link self-test fixture",
        )?;
    }
    Ok(())
}

pub(super) fn run(
    out: &mut dyn Write,
    config: &probe::Config,
    request: &probe::Request<'_>,
) -> Result<u8> {
    let scratch = Scratch::new()?;
    let root = &scratch.0;
    let outages = Outages::default();
    put(
        root,
        "versions.env",
        &format!(
            "TESTREPO=\"OwnGenome\"\nTABLE_URL=\"{BAD}/pinned-download\"\nTABLE_CHECKSUMS_URL=\"{BAD}/pinned-checksums\"\nTABLE_SHA256=\"0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef\"\n"
        ),
    )?;
    put(
        root,
        "scripts/a.sh",
        &format!(
            "#!/usr/bin/env bash\n# {BAD}/in-a-comment\nfetch \"https://github.com/GeiserX/${{TESTREPO}}\" out\nwget -O x \"{BAD}\"\nURL=${{URL:-{GOOD}/blob/main/README.md}}\necho \"https://ftp.example.invalid/x/${{UNKNOWN_VAR}}.tgz\"\n"
        ),
    )?;
    put(
        root,
        "scripts/ci/tool.sh",
        &format!("wget {BAD}/in-scripts-ci\n"),
    )?;
    put(
        root,
        "assets/data-sources.tsv",
        &format!(
            "# a table\n{}\nx\tsetup\t1\tdownloads/x{{part}}\t7..7\t{BAD}/in-the-table-{{part}}\tsha256\t${{TABLE_SHA256}}\t\t\tx{{part}}.done\ny\tsetup\t1\tdownloads/y\t\t${{TABLE_URL}}\tsha256\t$TABLE_CHECKSUMS_URL\t\t\ty.done\n",
            og_setup::fetch::COLUMNS.join("\t"),
        ),
    )?;
    put(
        root,
        "docs/a.md",
        &format!(
            "Prose link, not checked: {BAD}/in-prose\n\n```bash\ncurl -O {UNREACHABLE}\nwget {GOOD}/blob/main/LICENSE\n```\n"
        ),
    )?;

    let full = check(root, None, &outages, config, request)?;
    full.write(out)?;
    let mut passed = !outage_notes(&full, out)?;
    let mut rendered = Vec::new();
    full.write(&mut rendered)?;
    let rendered = String::from_utf8(rendered)
        .map_err(|e| format!("could not read smoke-test report: {e}"))?;
    let reported = |reason: &str, url: &str, location: &str| {
        full.failures
            .iter()
            .any(|f| f.reason == reason && f.subject == url && f.locations == location)
    };
    for (ok, diagnostic) in [
        (!full.failures.is_empty(), "a tree with a dead URL passed"),
        (
            reported("404", BAD, "scripts/a.sh:4"),
            "the 404 URL was not reported",
        ),
        (
            reported(
                "404",
                &format!("{BAD}/in-the-table-7"),
                "assets/data-sources.tsv:3",
            ),
            "the dead URL of the sources table was not reported",
        ),
        (
            reported(
                "404",
                &format!("{BAD}/pinned-download"),
                "assets/data-sources.tsv:4",
            ),
            "the pinned download URL was not reported",
        ),
        (
            reported(
                "404",
                &format!("{BAD}/pinned-checksums"),
                "assets/data-sources.tsv:4",
            ),
            "the pinned checksum-list URL was not reported",
        ),
        (
            full.failures.iter().any(|f| {
                f.subject == UNREACHABLE && matches!(f.reason.as_str(), "no answer" | "timed out")
            }),
            "a URL with no answer was not a failure",
        ),
        (
            full.checked == 8,
            "expected 8 URLs from scripts, docs and the sources table",
        ),
        (full.bad == 5, "expected 5 of the 8 URLs to fail"),
        (
            !rendered.contains("TESTREPO"),
            "${TESTREPO} was not filled in from versions.env",
        ),
        (
            !["in-a-comment", "in-prose", "in-scripts-ci"]
                .iter()
                .any(|token| rendered.contains(token)),
            "a comment, prose or scripts/ci URL was checked",
        ),
        (
            full.skipped
                .iter()
                .any(|(url, _)| url.contains("UNKNOWN_VAR")),
            "an unresolved URL was not listed as skipped",
        ),
    ] {
        passed &= require(ok, diagnostic, out)?;
    }

    let since = root.join("since");
    let unchanged_url = format!("wget {GOOD}/blob/main/README.md\n");
    put(&since, "scripts/b.sh", &unchanged_url)?;
    commit(&since)?;
    let unchanged = check(&since, Some("HEAD"), &outages, config, request)?;
    passed &= !outage_notes(&unchanged, out)?;
    let unchanged_ok = unchanged.failures.is_empty()
        && unchanged
            .intro
            .starts_with("No new or changed download URL since HEAD (1 unchanged");
    if !unchanged_ok {
        unchanged.write(out)?;
    }
    passed &= require(unchanged_ok, "--since with no new URL did not pass", out)?;

    let added = format!("{BAD}/added-by-the-change");
    put(
        &since,
        "scripts/b.sh",
        &format!("{unchanged_url}wget {added}\n"),
    )?;
    let touched = check(&since, Some("HEAD"), &outages, config, request)?;
    touched.write(out)?;
    passed &= !outage_notes(&touched, out)?;
    passed &= require(
        touched.checked == 1
            && touched
                .failures
                .iter()
                .any(|f| f.reason == "404" && f.subject == added),
        "--since did not request exactly the added URL",
        out,
    )?;

    let strict = root.join("strict");
    put(&strict, "scripts/c.sh", &unchanged_url)?;
    put(&strict, "versions.env", "TESTREPO=\"${OTHER}\"\n")?;
    let pins = check(&strict, None, &outages, config, request);
    let pins_ok = pins
        .as_ref()
        .is_err_and(|e| e.contains("versions.env:1: not a NAME=\"value\" line"));
    if !pins_ok {
        match pins {
            Ok(report) => {
                report.write(out)?;
            }
            Err(e) => write_report(out, &format!("ERROR: {e}\n"))?,
        }
    }
    passed &= require(
        pins_ok,
        "a versions.env line with an expansion was read",
        out,
    )?;

    let empty = root.join("empty");
    fs::create_dir(&empty)
        .map_err(|e| format!("could not create empty link self-test fixture: {e}"))?;
    passed &= require(
        is_empty_control(&check(&empty, None, &outages, config, request), &empty)?,
        "an empty tree passed",
        out,
    )?;

    if passed {
        write_report(
            out,
            "SELF-TEST OK: a 404 (in a script and in the sources table), no answer, an unreadable versions.env line and an empty tree fail; comments, prose and scripts/ci are left out; ${VAR} is filled from versions.env; --since requests only added URLs.\n",
        )?;
    }
    Ok(u8::from(!passed))
}

pub(super) fn is_empty_control(report: &Result<Report>, path: &Path) -> Result<bool> {
    let report = report
        .as_ref()
        .map_err(|e| format!("could not run the empty-tree smoke control: {e}"))?;
    Ok(report.failures
        == [Failure {
            reason: "no URL found".into(),
            subject: path.display().to_string(),
            locations: "-".into(),
        }])
}

fn require(ok: bool, text: &str, out: &mut dyn Write) -> Result<bool> {
    if !ok {
        write_report(out, &format!("SELF-TEST FAIL: {text}\n"))?;
    }
    Ok(ok)
}

fn outage_notes(report: &Report, out: &mut dyn Write) -> Result<bool> {
    let mut found = false;
    for failure in &report.failures {
        if failure
            .reason
            .parse::<u16>()
            .is_ok_and(|code| (500..600).contains(&code))
        {
            let url = &failure.subject;
            let host = inventory::authority(url)
                .ok_or_else(|| format!("could not determine smoke-test host for {url}"))?;
            write_report(
                out,
                &format!(
                    "SELF-TEST FAIL: {host} answered {} to {url} after its allowed attempts: that is an outage at {host}, not a fault in this check. Rerun the job once {host} answers again.\n",
                    failure.reason,
                ),
            )?;
            found = true;
        }
    }
    Ok(found)
}

/// Local HTTP server for `--self-test` so the link-checker self-test runs real
/// `curl` probes without depending on live github.com availability.
pub(super) struct LocalStub {
    port: u16,
    stop: std::sync::Arc<std::sync::atomic::AtomicBool>,
    handle: Option<std::thread::JoinHandle<()>>,
}

impl LocalStub {
    pub(super) fn start<F>(answer: F) -> Result<Self>
    where
        F: Fn(&str) -> Option<u16> + Send + Sync + 'static,
    {
        use std::io::{BufRead, BufReader};
        use std::net::TcpListener;
        use std::sync::Arc;
        use std::sync::atomic::{AtomicBool, Ordering};

        let listener = TcpListener::bind("127.0.0.1:0")
            .map_err(|e| format!("could not bind local link self-test stub: {e}"))?;
        let port = listener
            .local_addr()
            .map_err(|e| format!("could not read local link self-test stub address: {e}"))?
            .port();
        let stop = Arc::new(AtomicBool::new(false));
        let stop_bg = Arc::clone(&stop);
        let handle = std::thread::spawn(move || {
            for stream in listener.incoming() {
                if stop_bg.load(Ordering::Relaxed) {
                    break;
                }
                let Ok(mut stream) = stream else {
                    continue;
                };
                let _ = stream.set_read_timeout(Some(std::time::Duration::from_secs(2)));
                let mut line = String::new();
                {
                    let mut reader = BufReader::new(&stream);
                    if reader.read_line(&mut line).is_err() {
                        continue;
                    }
                    loop {
                        let mut hdr = String::new();
                        match reader.read_line(&mut hdr) {
                            Ok(0) | Err(_) => break,
                            Ok(_) if hdr == "\r\n" || hdr == "\n" => break,
                            Ok(_) => {}
                        }
                    }
                }
                let mut parts = line.split_whitespace();
                let method = parts.next().unwrap_or("");
                let path = parts.next().unwrap_or("/");
                let Some(code) = answer(path) else {
                    // Close without writing any response so curl reports "no answer".
                    continue;
                };
                let reason = match code {
                    200 => "OK",
                    404 => "Not Found",
                    503 => "Service Unavailable",
                    _ => "Status",
                };
                let body: &[u8] = if code == 200 { b"ok" } else { b"" };
                let _ = write!(
                    stream,
                    "HTTP/1.0 {code} {reason}\r\nContent-Length: {}\r\nConnection: close\r\n\r\n",
                    body.len()
                );
                if method != "HEAD" && !body.is_empty() {
                    let _ = stream.write_all(body);
                }
                let _ = stream.flush();
            }
        });
        Ok(Self {
            port,
            stop,
            handle: Some(handle),
        })
    }

    pub(super) fn port(&self) -> u16 {
        self.port
    }
}

impl Drop for LocalStub {
    fn drop(&mut self) {
        self.stop.store(true, std::sync::atomic::Ordering::Relaxed);
        let _ = std::net::TcpStream::connect(("127.0.0.1", self.port));
        if let Some(h) = self.handle.take() {
            let _ = h.join();
        }
    }
}

pub(super) fn run_local(out: &mut dyn Write, config: &probe::Config) -> Result<u8> {
    let stub = LocalStub::start(|path| {
        if path.contains("no-such-file-link-check-control") {
            Some(404)
        } else if matches!(
            path,
            "/GeiserX/OwnGenome"
                | "/GeiserX/OwnGenome/blob/main/README.md"
                | "/GeiserX/OwnGenome/blob/main/LICENSE"
        ) {
            Some(200)
        } else {
            Some(404)
        }
    })?;
    let dead = LocalStub::start(|_| None)?;
    let ok_port = stub.port();
    let dead_port = dead.port();
    let request = move |url: &str, method: probe::Method, timeout: std::time::Duration| {
        if let Some(rest) = url.strip_prefix("https://github.com/") {
            probe::curl(
                &format!("http://127.0.0.1:{ok_port}/{rest}"),
                method,
                timeout,
            )
        } else if let Some(rest) = url.strip_prefix("https://192.0.2.1/") {
            probe::curl(
                &format!("http://127.0.0.1:{dead_port}/{rest}"),
                method,
                timeout,
            )
        } else {
            probe::curl(url, method, timeout)
        }
    };
    run(out, config, &request)
}
