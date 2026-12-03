use super::*;
use std::thread;
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

type Status = std::result::Result<u16, String>;
pub(super) type Request<'a> = dyn Fn(&str, Method, Duration) -> Result<Status> + Sync + 'a;
type Row<'a> = (&'a str, &'a str, Status);

#[derive(Clone, Copy, Debug)]
pub(super) struct Config {
    pub jobs: usize,
    pub request_timeout: Duration,
    pub url_timeout: Duration,
    pub batch_timeout: Duration,
    pub http_tries: u32,
    pub retry_delay: Duration,
    pub deadline: Option<u64>,
}

impl Default for Config {
    fn default() -> Self {
        Self {
            jobs: 8,
            request_timeout: Duration::from_secs(8),
            url_timeout: Duration::from_secs(25),
            batch_timeout: Duration::from_secs(240),
            http_tries: 3,
            retry_delay: Duration::from_secs(2),
            deadline: None,
        }
    }
}

impl Config {
    pub fn from_env() -> Result<Self> {
        let default = Self::default();
        Ok(Self {
            jobs: number("LINKS_JOBS", 1, 99)?.map_or(default.jobs, |n| n as usize),
            request_timeout: duration("LINKS_REQUEST_TIMEOUT", 1, 99, default.request_timeout)?,
            url_timeout: duration("LINKS_URL_TIMEOUT", 1, 99, default.url_timeout)?,
            batch_timeout: duration("LINKS_BATCH_TIMEOUT", 1, 999, default.batch_timeout)?,
            http_tries: number("LINKS_5XX_TRIES", 1, 5)?.map_or(default.http_tries, |n| n as u32),
            retry_delay: duration("LINKS_5XX_DELAY", 0, 5, default.retry_delay)?,
            deadline: number("LINKS_BATCH_DEADLINE", 0, 999_999_999_999)?,
        })
    }

    fn end(&self) -> Result<Instant> {
        let start = Instant::now();
        let timeout = if let Some(deadline) = self.deadline {
            let now = SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .map_err(|e| format!("could not read the link probe clock: {e}"))?;
            Duration::from_secs(deadline)
                .saturating_sub(now)
                .min(self.batch_timeout)
        } else {
            self.batch_timeout
        };
        Ok(start + timeout)
    }
}

fn number(key: &str, min: u64, max: u64) -> Result<Option<u64>> {
    let value = match std::env::var(key) {
        Ok(value) if !value.is_empty() => value,
        Ok(_) | Err(std::env::VarError::NotPresent) => return Ok(None),
        Err(error) => {
            return Err(format!(
                "invalid link worker, timeout or retry setting {key}: {error}"
            ));
        }
    };
    let invalid = || format!("invalid link worker, timeout or retry setting {key}");
    if value.len() > max.to_string().len()
        || !value.bytes().all(|b| b.is_ascii_digit())
        || (key != "LINKS_BATCH_DEADLINE" && value.len() > 1 && value.starts_with('0'))
    {
        return Err(invalid());
    }
    let value = value.parse::<u64>().map_err(|_| invalid())?;
    if !(min..=max).contains(&value) {
        return Err(invalid());
    }
    Ok(Some(value))
}

fn duration(key: &str, min: u64, max: u64, default: Duration) -> Result<Duration> {
    Ok(number(key, min, max)?.map_or(default, Duration::from_secs))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Method {
    Head,
    Range,
}

pub(super) fn all<'a>(
    urls: &'a IndexMap<String, String>,
    config: &Config,
    request: &Request<'_>,
) -> Result<Vec<Row<'a>>> {
    if urls.is_empty() {
        return Ok(Vec::new());
    }
    let mut groups: IndexMap<String, Vec<(&str, &str)>> = IndexMap::new();
    let mut rows: Vec<Row<'a>> = Vec::with_capacity(urls.len());
    for (url, loc) in urls {
        if let Some(authority) = inventory::authority(url) {
            let host = authority.rsplit('@').next().unwrap_or(authority);
            let host = host
                .rsplit_once(':')
                .filter(|(_, port)| !port.is_empty() && port.bytes().all(|b| b.is_ascii_digit()))
                .map_or(host, |(host, _)| host);
            groups
                .entry(host.to_ascii_lowercase())
                .or_default()
                .push((url, loc));
        } else {
            rows.push((url, loc, Err("could not determine URL host".into())));
        }
    }
    // Host groups are dispatched in hostname order.
    groups.sort_keys();
    let batch = config.end()?;
    let next = AtomicUsize::new(0);
    thread::scope(|scope| -> Result<()> {
        let mut workers = Vec::new();
        for _ in 0..config.jobs.min(groups.len()) {
            let job = || {
                let mut answers = Vec::new();
                while let Some((_, links)) = groups.get_index(next.fetch_add(1, Ordering::Relaxed))
                {
                    for &(url, loc) in links {
                        answers.push((url, loc, probe(url, config, batch, request)));
                    }
                }
                answers
            };
            let worker = thread::Builder::new()
                .spawn_scoped(scope, job)
                .map_err(|e| format!("could not start URL probe worker: {e}"))?;
            workers.push(worker);
        }
        for worker in workers {
            let answers = worker
                .join()
                .map_err(|_| "URL probe worker failed".to_owned())?;
            rows.extend(answers);
        }
        Ok(())
    })?;
    rows.sort_unstable_by(|a, b| a.0.cmp(b.0));
    if rows.len() != urls.len() {
        return Err(format!(
            "could not reconcile URL results: expected {}, got {}",
            urls.len(),
            rows.len()
        ));
    }
    Ok(rows)
}

pub(super) fn probe(url: &str, config: &Config, batch: Instant, request: &Request<'_>) -> Status {
    let url_end = Instant::now() + config.url_timeout;
    let end = batch.min(url_end);
    let mut method = Method::Head;
    let mut attempt = 1;
    let mut transport_retried = false;
    loop {
        let now = Instant::now();
        if now >= batch {
            return Err("batch budget exhausted".into());
        }
        if now >= end {
            return Err("timed out".into());
        }
        let status = request(url, method, (end - now).min(config.request_timeout))?;
        let delay = match status.as_ref().copied().map_err(String::as_str) {
            Ok(200 | 206 | 404 | 410) => return status,
            Ok(0) | Err("timed out") if !transport_retried => {
                transport_retried = true;
                config.retry_delay
            }
            Ok(408 | 429 | 500..=599) if attempt < config.http_tries => {
                let delay = config.retry_delay * attempt;
                attempt += 1;
                method = Method::Range;
                delay
            }
            Ok(code)
                if code != 0
                    && !matches!(code, 408 | 429 | 500..=599)
                    && method == Method::Head =>
            {
                method = Method::Range;
                Duration::ZERO
            }
            _ => return status,
        };
        if Instant::now() + delay >= end {
            return status;
        }
        if !delay.is_zero() {
            thread::sleep(delay);
        }
    }
}

pub(super) fn curl(url: &str, method: Method, timeout: Duration) -> Result<Status> {
    // Round down to curl's millisecond resolution. Curl interprets zero
    // as no time limit, so a sub-millisecond remainder is already spent.
    if timeout.as_millis() == 0 {
        return Ok(Err("timed out".into()));
    }
    let seconds = format!("{:.3}", timeout.as_millis() as f64 / 1000.0);
    let limit = seconds.trim_end_matches('0').trim_end_matches('.');
    let mut command = Command::new("curl");
    command.args([
        "-q",
        "-s",
        "-o",
        "/dev/null",
        "-w",
        "%{http_code}\t%{url_effective}\t%{size_download}\t%{errormsg}",
        "-L",
        "--globoff",
        "--path-as-is",
        "--connect-timeout",
        limit,
        "--max-time",
        limit,
        "-A",
        "OwnGenome link check (curl)",
    ]);
    match method {
        Method::Head => command.arg("-I"),
        Method::Range => command.args(["-r", "0-0", "--max-filesize", "1"]),
    };
    let result = command
        .arg(url)
        .output()
        .map_err(|e| format!("could not run curl: {e}"))?;
    let exit = result
        .status
        .code()
        .ok_or_else(|| format!("curl terminated: {}", result.status))?;
    let output = std::str::from_utf8(&result.stdout)
        .map_err(|e| format!("could not read curl result: {e}"))?;
    classify(url, method, exit, output)
}

pub(super) fn classify(url: &str, method: Method, exit: i32, output: &str) -> Result<Status> {
    let mut fields = output.split('\t');
    let (Some(code), Some(effective), Some(size), Some(error)) =
        (fields.next(), fields.next(), fields.next(), fields.next())
    else {
        return Err(format!(
            "could not read curl result (exit {exit}): incomplete response metadata"
        ));
    };
    if fields.next().is_some() {
        return Err(format!(
            "could not read curl result (exit {exit}): unexpected extra fields in response metadata"
        ));
    }
    if exit == 0 && !error.is_empty() {
        return Err(format!(
            "could not read curl result (exit {exit}): expected an empty error field on success"
        ));
    }
    if code.len() != 3 || !code.bytes().all(|b| b.is_ascii_digit()) {
        return Err(format!(
            "could not read curl result (exit {exit}): expected an HTTP status"
        ));
    }
    let code = code
        .parse::<u16>()
        .map_err(|e| format!("could not read curl HTTP status: {e}"))?;
    // Curl uses 000 when it received no HTTP response. A real status must
    // have an effective URL, which we validate without rewriting its path.
    if code != 0
        && (inventory::authority(effective).is_none()
            || effective.contains(|c: char| c.is_whitespace() || c.is_control() || c == '\\')
            || url::Url::parse(effective).is_err())
    {
        return Err(format!(
            "could not read curl result (exit {exit}): expected an HTTP(S) effective URL"
        ));
    }
    if !size.bytes().all(|b| b.is_ascii_digit()) || size.parse::<u64>().is_err() {
        return Err(format!(
            "could not read curl result (exit {exit}): expected a numeric download size"
        ));
    }
    if (400..600).contains(&code) {
        // Keep a known server error even if its body did not finish.
        return Ok(Ok(code));
    }
    if exit == 28 {
        return Ok(Err("timed out".into()));
    }
    let ok = matches!(code, 200 | 206);
    let capped = exit == 63
        || (exit == 56
            && size == "1"
            && error.starts_with("Exceeded the maximum allowed file size "));
    if exit != 0 && !(method == Method::Range && ok && capped) {
        return match exit {
            // Curl's network, TLS, protocol and transfer failures.
            5 | 6 | 7 | 8 | 16 | 18 | 35 | 47 | 51 | 52 | 55 | 56 | 58 | 60 | 63 | 80 | 83 | 90
            | 91 | 92 | 95 | 96 | 97 => Ok(Ok(0)),
            _ => Err(format!("curl failed with exit {exit}")),
        };
    }
    if ok
        && let Some(target) = homepage(effective)
        && homepage(url).is_none()
    {
        return Ok(Err(format!("homepage redirect to {target}")));
    }
    Ok(Ok(code))
}

fn homepage(url: &str) -> Option<String> {
    let base = url.split(['?', '#']).next()?;
    let authority = inventory::authority(base)?;
    let (scheme, rest) = base.split_once("://")?;
    let suffix = rest.strip_prefix(authority)?;
    if !matches!(suffix, "" | "/") {
        return None;
    }
    let host = authority.rsplit('@').next()?;
    Some(format!("{scheme}://{host}{suffix}"))
}
