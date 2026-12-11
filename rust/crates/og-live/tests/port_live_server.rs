//! `og live serve` on the synthetic DEMO-001 run (tests/fixtures/live): the
//! pages, `state.json`, `/runs.json`, the event stream, the run files, the
//! policy on every answer, the access log, the plugins' parts of
//! `state.json` and the family pages. These are the checks of the Python
//! server's tests that need no login; the login, the sessions and the
//! ingest listener are `port_live_auth_ingest*.rs`.

#[path = "port_live_server_util.rs"]
mod util;

use og_live::server::{self, Server};
use og_live::state;
use og_runlog::state::{RunFiles, Sources};
use pycompat::json::Value;
use std::fs;
use std::io::{BufRead, BufReader, Write};
use std::net::TcpStream;
use std::path::Path;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::{Duration, Instant};
use util::*;

fn get_key<'a>(v: &'a Value, k: &str) -> &'a Value {
    match v {
        Value::Object(o) => o.get(k).unwrap_or(&Value::Null),
        _ => &Value::Null,
    }
}

fn s(v: &Value) -> &str {
    match v {
        Value::Str(x) => x,
        _ => "",
    }
}

fn steps_of(v: &Value) -> Vec<(String, String)> {
    match get_key(v, "steps") {
        Value::Array(a) => a
            .iter()
            .map(|x| {
                (
                    s(get_key(x, "step")).to_owned(),
                    s(get_key(x, "state")).to_owned(),
                )
            })
            .collect(),
        _ => Vec::new(),
    }
}

const CLINVAR_DONE: &str = r#"{"event": "process_completed", "utcTime": "2026-01-02T10:06:30Z", "trace": {"task_id": 9, "name": "CLINICAL:CLINVAR_SCREEN (DEMO-001)", "process": "CLINICAL:CLINVAR_SCREEN", "tag": "DEMO-001", "status": "COMPLETED", "exit": 0, "start": 1767348360000, "complete": 1767348390000}}"#;
const STEP06_OK: &str =
    r#"{"event": "pgp_step", "step": "06", "state": "ok", "utcTime": "2026-01-02T10:06:40Z"}"#;

/// The genome folder with DEMO-001's messages stored, and the site on it.
fn site(name: &str) -> (Work, Server) {
    let w = Work::new(name);
    make_root(&w);
    let ev = fixture_events();
    store(&w, RUN, &ev.iter().map(String::as_str).collect::<Vec<_>>());
    store(&w, RUN, &[CLINVAR_DONE, STEP06_OK]);
    let srv = start(config(&w));
    (w, srv)
}

#[test]
fn state_json_is_the_run_state_with_anchors_headlines_and_plugins() {
    let (w, srv) = site("state");
    let p = srv.port();
    let r = get(p, &format!("/runs/{RUN}/state.json"));
    assert_eq!(r.status, 200);
    assert!(policy_ok(&r), "{:?}", r.headers);
    let v = r.json();
    // The same files read by og-runlog directly give the same step states.
    let steps = og_runlog::steps::read_steps(&repo().join("assets/steps.tsv")).unwrap();
    let ev = events_path(&w, RUN);
    let files = RunFiles::read(
        &w.root().join(RUN),
        &Sources {
            traces: &[],
            events: Some(&ev),
            stale: false,
        },
    )
    .unwrap();
    let want = files
        .state(RUN, &steps, state::now(), &jiff::tz::TimeZone::system())
        .to_json();
    assert_eq!(steps_of(&v), steps_of(&want));
    let mine: std::collections::HashMap<_, _> = steps_of(&v).into_iter().collect();
    assert_eq!(
        (
            mine["06"].as_str(),
            mine["07"].as_str(),
            mine["11"].as_str(),
            mine["12"].as_str()
        ),
        ("done", "waiting", "done", "skipped")
    );
    let anchors = get_key(&v, "anchors");
    assert_eq!(s(get_key(anchors, "clinvar")), "clinvar");
    assert_eq!(s(get_key(anchors, "carrier")), "carrier-list");
    assert_eq!(s(get_key(anchors, "roh")), "roh");
    assert_eq!(
        get_key(&v, "events"),
        &Value::Int(fixture_events().len() as i128 + 2)
    );
    let Value::Object(plugins) = get_key(&v, "plugins") else {
        panic!("no plugins: {v:?}")
    };
    let names: Vec<&str> = plugins.keys().map(String::as_str).collect();
    assert_eq!(names, ["charts", "family", "ops", "recheck", "search"]);
    assert_eq!(get_key(get_key(&v, "plugins"), "family"), &Value::Null);
    assert!(matches!(
        get_key(get_key(get_key(&v, "plugins"), "ops"), "run"),
        Value::Object(_)
    ));
    assert!(matches!(get_key(&v, "headlines"), Value::Object(_)));
    assert_eq!(s(get_key(get_key(&v, "run"), "state")), "running");
}

#[test]
fn a_run_is_finished_while_pgp_run_finished_is_its_newest_message() {
    let w = Work::new("finished");
    make_root(&w);
    store(
        &w,
        RUN,
        &[
            r#"{"event": "started"}"#,
            r#"{"event": "pgp_run_finished", "exit": 0}"#,
        ],
    );
    let srv = start(config(&w));
    let state_of = || {
        s(get_key(
            get_key(
                &get(srv.port(), &format!("/runs/{RUN}/state.json")).json(),
                "run",
            ),
            "state",
        ))
        .to_owned()
    };
    assert_eq!(state_of(), "finished");
    store(
        &w,
        RUN,
        &[r#"{"event": "pgp_step", "step": "14", "state": "started"}"#],
    );
    assert_ne!(state_of(), "finished");
}

#[test]
fn a_rerun_is_the_new_run_with_every_message_counted() {
    let w = Work::new("rerun");
    let again = "DEMO-RERUN";
    let d = w.root().join(again);
    let now = state::now() as i64;
    write(
        &d.join("logs/run_status.tsv"),
        &format!("meta\tstarted_epoch\t{now}\nstep\t11\tplanned\n"),
    );
    let roh = r#"{"task_id": 8, "name": "CLINICAL:ROH (DEMO-RERUN)", "process": "CLINICAL:ROH", "tag": "DEMO-RERUN", "status": "COMPLETED", "exit": 0, "submit": 1767348300000, "start": 1767348302000, "complete": 1767348340000}"#;
    let done = format!(r#"{{"event": "process_completed", "trace": {roh}}}"#);
    let old = [
        r#"{"event": "started"}"#,
        done.as_str(),
        r#"{"event": "completed"}"#,
        r#"{"event": "pgp_run_finished", "exit": 0}"#,
        r#"{"event": "started"}"#,
    ];
    store(&w, again, &old);
    let srv = start(config(&w));
    let v = get(srv.port(), &format!("/runs/{again}/state.json")).json();
    let st: std::collections::HashMap<_, _> = steps_of(&v).into_iter().collect();
    assert_eq!(s(get_key(get_key(&v, "run"), "state")), "running");
    assert_ne!(st["11"], "done");
    assert_eq!(get_key(&v, "events"), &Value::Int(5));
    // The control: the whole file read as one run marks step 11 done.
    let all: Vec<Value> = old
        .iter()
        .map(|l| pycompat::json::loads(l).unwrap())
        .collect();
    assert_eq!(state::current_run(&all).len(), 1);
    assert_eq!(state::current_run(&all[..4]).len(), 4);
}

#[test]
fn headlines_read_as_the_report_does_and_say_nothing_is_fine() {
    let sm = |sec: &str| {
        og_render::model::Summary::parse(&format!(
            r#"{{"databases": {{}}, "sections": {{{sec}}}}}"#
        ))
        .unwrap()
    };
    let one = |key: &str, sec: &str| {
        let summary = sm(&format!(r#""{key}": {sec}"#));
        let raw = pycompat::json::loads(sec).unwrap();
        state::headline(key, Some(&raw), &summary)
    };
    let cp = |plp: &str| {
        format!(
            r#"{{"state": "ok", "title": "CPSR", "data": {{"plp": {plp}, "call_floor_dp": 10, "low_confidence": 0}}}}"#
        )
    };
    let tc: Vec<_> = ["[]", r#"[{"gene": "GENEA"}]"#]
        .iter()
        .map(|p| one("cpsr", &cp(p)).unwrap())
        .collect();
    let mito = |n: u8| {
        format!(
            r#"{{"state": "ok", "title": "Mito", "data": {{"annotation": {{"source": "VEP", "clinvar_plp": {n}}}}}}}"#
        )
    };
    let tm: Vec<_> = [0, 2]
        .iter()
        .map(|n| one("mito", &mito(*n)).unwrap())
        .collect();
    let tones: Vec<&str> = tc.iter().chain(&tm).map(|t| t.1).collect();
    assert_eq!(tones, ["info", "attention", "info", "attention"]);
    assert!(
        tc[1].0.contains("Pathogenic/Likely Pathogenic rows: 1"),
        "{}",
        tc[1].0
    );
    assert_eq!(tm[1].0, "ClinVar pathogenic or likely pathogenic: 2");
    let cv: Vec<_> = [0, 3]
        .iter()
        .map(|c| one("clinvar", &format!(r#"{{"state": "ok", "title": "ClinVar screen", "data": {{"count": {c}, "hits": []}}}}"#)).unwrap())
        .collect();
    assert_eq!((cv[0].1, cv[1].1), ("info", "attention"));
    assert!(
        cv.iter()
            .all(|t| t.0.contains(og_render::notes::CLINVAR_FREQ_NOTE))
    );
    assert_eq!(one("roh", r#"{"state": "missing"}"#), None);
    let failed = one(
        "roh",
        r#"{"state": "failed", "title": "ROH", "note": "the step failed"}"#,
    )
    .unwrap();
    assert_eq!(failed, ("ROH: the step failed".to_owned(), "attention"));
    // A helper that cannot read its data: the title and a pointer to the report.
    let odd = one(
        "clinvar",
        r#"{"state": "ok", "title": "ClinVar screen", "data": {"count": "x"}}"#,
    )
    .unwrap();
    assert_eq!(
        odd,
        (
            "ClinVar screen: finished, see the report".to_owned(),
            "info"
        )
    );
}

#[test]
fn the_run_files_the_report_links_and_nothing_else() {
    let (w, srv) = site("files");
    let p = srv.port();
    let mut seen = Vec::new();
    let mut go = |path: &str| {
        let r = get(p, path);
        seen.push((path.to_owned(), r.clone()));
        r
    };
    let r = go(&format!("/runs/{RUN}/report.html"));
    assert_eq!(r.status, 200);
    assert!(r.text().contains("clinvar/hits.tsv"));
    assert_eq!(
        r.header("content-security-policy"),
        Some(og_live::csp::RUN_HTML_CSP)
    );
    let r = go(&format!("/runs/{RUN}/clinvar/hits.tsv?x=1"));
    assert_eq!(
        (r.status, r.header("content-type")),
        (200, Some("text/plain; charset=utf-8"))
    );
    assert!(r.body.starts_with(b"gene\t"));
    for bad in [
        format!("/runs/{RUN}/clinvar/unlinked.tsv"),
        format!("/runs/{RUN}/clinvar/escape.tsv"),
        format!("/runs/{RUN}/logs/run_status.tsv"),
        format!("/runs/{RUN}/..%2F..%2Foutside.txt"),
        format!("/runs/{RUN}/cpsr/{RUN}.cpsr.grch38.classification.tsv.gz"),
        format!("/runs/{RUN}/twopages/"),
        format!("/runs/{RUN}/clinvar/"),
        format!("/runs/{RUN}/twopages/a.html"),
        "/runs/NO-SUCH-RUN/".to_owned(),
        "/runs/../x".to_owned(),
        "/nothing/here".to_owned(),
    ] {
        assert_eq!(go(&bad).status, 404, "{bad}");
    }
    let r = go(&format!("/runs/{RUN}/cpsr/"));
    let page = format!("/runs/{RUN}/cpsr/{RUN}.cpsr.grch38.html");
    assert_eq!((r.status, r.header("location")), (302, Some(page.as_str())));
    let r = go(&page);
    assert_eq!(r.status, 200);
    assert!(r.text().contains("<title>CPSR"));
    assert_eq!(
        r.header("content-security-policy"),
        Some(og_live::csp::RUN_HTML_CSP)
    );
    let r = go(&format!("/runs/{RUN}"));
    assert_eq!(
        (r.status, r.header("location")),
        (301, Some("/runs/DEMO-001/"))
    );
    let r = go("/");
    assert_eq!(r.status, 200);
    assert!(r.text().contains("/runs/DEMO-001/"));
    let r = go(&format!("/runs/{RUN}/"));
    assert_eq!(r.status, 200);
    assert!(r.text().contains("data-mode=\"live\"") || r.text().contains("live"));
    let r = go("/runs.json");
    let v = r.json();
    let Value::Array(people) = get_key(&v, "runs") else {
        panic!("{v:?}")
    };
    assert_eq!(s(get_key(&people[0], "name")), RUN);
    assert_eq!(s(get_key(&people[0], "state")), "running");
    assert_eq!(get_key(&people[0], "attention"), &Value::Null);
    assert_eq!(get_key(&v, "families"), &Value::Array(Vec::new()));
    let r = go("/assets/live.css");
    assert_eq!(
        (r.status, r.header("content-type")),
        (200, Some("text/css; charset=utf-8"))
    );
    assert_eq!(
        go("/assets/index.html").status,
        404,
        "a page template is never an asset"
    );
    assert_eq!(go("/assets/..%2Findex.html").status, 404);
    let r = go("/login?next=%2Fruns%2F");
    assert_eq!(r.status, 200);
    let r = go(&format!("/runs/{RUN}/results.json"));
    assert_eq!(r.status, 200);
    assert_eq!(
        s(get_key(&r.json(), "note")),
        og_live::plugins::NO_RESULTS_NOTE
    );
    assert_eq!(go(&format!("/runs/{RUN}/finding/clinvar-x-1/")).status, 404);
    // Every answer carries the policy, nosniff, no-referrer and no-store.
    let bad: Vec<&str> = seen
        .iter()
        .filter(|(_, r)| {
            !policy_ok(r) && r.header("content-security-policy") != Some(og_live::csp::RUN_HTML_CSP)
        })
        .map(|(p, _)| p.as_str())
        .collect();
    assert!(bad.is_empty(), "no policy on {bad:?}");
    // The access log: a row per page read, no query string.
    let rows = log_rows(&w);
    let has = |a: &str, run: &str, sec: &str, st: &str| {
        rows.iter()
            .any(|r| r.len() == 7 && r[3] == a && r[4] == run && r[5] == sec && r[6] == st)
    };
    assert!(has("report", RUN, "-", "200"), "{rows:?}");
    assert!(has("file", RUN, "clinvar/hits.tsv", "200"), "{rows:?}");
    assert!(has("file", RUN, "clinvar/escape.tsv", "404"), "{rows:?}");
    assert!(has("index", "-", "-", "200") && has("runs", "-", "-", "200"));
    assert!(
        !fs::read_to_string(w.state().join("access.log"))
            .unwrap()
            .contains('?')
    );
}

#[test]
fn a_foreign_host_and_a_post_from_another_site_are_refused() {
    let (w, srv) = site("host");
    let p = srv.port();
    let r = request(p, "GET", "/", &[("Host", "evil.example.net")]);
    assert_eq!(r.status, 403);
    assert!(policy_ok(&r));
    assert_eq!(
        request(p, "GET", "/", &[("Host", "localhost:8443")]).status,
        200
    );
    assert_eq!(request(p, "GET", "/", &[("Host", "[::1]:1")]).status, 200);
    assert_eq!(
        request(p, "GET", "/", &[("Host", "127.0.0.1:x")]).status,
        403
    );
    let evil = request(
        p,
        "POST",
        "/logout",
        &[
            ("Origin", "https://evil.example.net"),
            ("Content-Length", "0"),
        ],
    );
    assert_eq!(evil.status, 403);
    let site = request(
        p,
        "POST",
        "/logout",
        &[("Sec-Fetch-Site", "cross-site"), ("Content-Length", "0")],
    );
    assert_eq!(site.status, 403);
    let own = request(
        p,
        "POST",
        "/logout",
        &[("Origin", "null"), ("Content-Length", "0")],
    );
    assert_eq!((own.status, own.header("location")), (303, Some("/login")));
    assert!(own.header("set-cookie").unwrap_or("").contains("Max-Age=0"));
    let login = request(p, "POST", "/login", &[("Content-Length", "10")]);
    assert_eq!((login.status, login.header("location")), (303, Some("/")));
    assert_eq!(
        request(
            p,
            "POST",
            &format!("/runs/{RUN}/map.json"),
            &[("Content-Length", "0")]
        )
        .status,
        404
    );
    assert_eq!(request(p, "PUT", "/", &[]).status, 501);
    let head = request(p, "HEAD", "/", &[]);
    assert_eq!(head.status, 200);
    assert!(head.body.is_empty());
    let rows = log_rows(&w);
    assert!(rows.iter().any(|r| r[3] == "host-refused" && r[6] == "403"));
    assert!(
        rows.iter()
            .any(|r| r[3] == "origin-refused" && r[6] == "403")
    );
}

#[test]
fn the_run_page_gets_one_script_tag_per_plugin_script() {
    let w = Work::new("plugin-tags");
    make_root(&w);
    let assets = w.dir.join("assets/live");
    fs::create_dir_all(assets.join("plugins")).unwrap();
    for f in ["index.html", "home.html", "login.html", "live.css"] {
        fs::copy(repo().join("assets/live").join(f), assets.join(f)).unwrap();
    }
    for f in ["a.js", "b.js", "notes.txt", ".hidden.js"] {
        write(&assets.join("plugins").join(f), "// plugin\n");
    }
    let mut c = config(&w);
    c.assets = assets;
    let srv = start(c);
    let page = get(srv.port(), &format!("/runs/{RUN}/")).text();
    let tags: Vec<&str> = page
        .split("<script src=\"/assets/plugins/")
        .skip(1)
        .filter_map(|x| x.split('"').next())
        .collect();
    assert_eq!(tags, ["a.js", "b.js"]);
    assert_eq!(get(srv.port(), "/assets/plugins/a.js").status, 200);
    assert_eq!(get(srv.port(), "/assets/plugins/.hidden.js").status, 404);
}

#[test]
fn search_charts_and_recheck_files_are_served_and_named_in_state_json() {
    let (w, srv) = site("run-globs");
    let d = w.root().join(RUN);
    write(
        &d.join(format!("{RUN}_search_index.json")),
        "{\"genes\": {}}\n",
    );
    write(&d.join(format!("{RUN}_charts.json")), "{}\n");
    write(&d.join("OTHER_charts.json"), "{}\n");
    write(
        &d.join("recheck/state.json"),
        r#"{"checked_utc": "2026-10-06T00:00:00Z", "items": []}"#,
    );
    let p = srv.port();
    let v = get(p, &format!("/runs/{RUN}/state.json")).json();
    let pl = get_key(&v, "plugins");
    assert_eq!(
        s(get_key(get_key(pl, "search"), "file")),
        format!("{RUN}_search_index.json")
    );
    assert_eq!(
        s(get_key(get_key(pl, "charts"), "file")),
        format!("{RUN}_charts.json")
    );
    assert!(matches!(get_key(get_key(pl, "search"), "mtime"), Value::Int(n) if *n > 0));
    assert_eq!(
        s(get_key(get_key(pl, "recheck"), "banner")),
        "Database re-check of 2026-10-06T00:00:00Z: nothing newer than this run"
    );
    for f in [
        format!("{RUN}_search_index.json"),
        format!("{RUN}_charts.json"),
        "OTHER_charts.json".into(),
        "recheck/state.json".into(),
    ] {
        let r = get(p, &format!("/runs/{RUN}/{f}"));
        assert_eq!(
            (r.status, r.header("content-type")),
            (200, Some("application/json")),
            "{f}"
        );
    }
    assert_eq!(get(p, &format!("/runs/{RUN}/recheck/log.tsv")).status, 404);
}

/// An open `/events` stream, read in a thread.
struct Stream {
    items: Arc<Mutex<Vec<(usize, Value)>>>,
    comments: Arc<AtomicUsize>,
    closed: Arc<AtomicBool>,
    status: Arc<Mutex<String>>,
    sock: TcpStream,
}

impl Stream {
    fn open(port: u16, last: Option<usize>) -> Stream {
        let mut sock = TcpStream::connect(("127.0.0.1", port)).unwrap();
        let mut head = format!("GET /runs/{RUN}/events HTTP/1.1\r\nHost: 127.0.0.1:{port}\r\n");
        if let Some(l) = last {
            head.push_str(&format!("Last-Event-ID: {l}\r\n"));
        }
        sock.write_all(format!("{head}\r\n").as_bytes()).unwrap();
        let (items, comments, closed, status) = (
            Arc::new(Mutex::new(Vec::new())),
            Arc::new(AtomicUsize::new(0)),
            Arc::new(AtomicBool::new(false)),
            Arc::new(Mutex::new(String::new())),
        );
        let r = sock.try_clone().unwrap();
        let (i2, c2, d2, s2) = (
            items.clone(),
            comments.clone(),
            closed.clone(),
            status.clone(),
        );
        thread::spawn(move || {
            let mut lines = BufReader::new(r).lines();
            if let Some(Ok(l)) = lines.next() {
                *s2.lock().unwrap() = l;
            }
            for l in lines.by_ref() {
                match l {
                    Ok(l) if l.is_empty() => break,
                    Ok(_) => {}
                    Err(_) => break,
                }
            }
            let mut id = 0;
            let mut data = None;
            for l in lines {
                let Ok(l) = l else { break };
                if let Some(x) = l.strip_prefix("id: ") {
                    id = x.parse().unwrap();
                } else if let Some(x) = l.strip_prefix("data: ") {
                    data = Some(pycompat::json::loads(x).unwrap());
                } else if l.starts_with(": heartbeat") {
                    c2.fetch_add(1, Ordering::SeqCst);
                } else if l.is_empty()
                    && let Some(d) = data.take()
                {
                    i2.lock().unwrap().push((id, d));
                }
            }
            d2.store(true, Ordering::SeqCst);
        });
        Stream {
            items,
            comments,
            closed,
            status,
            sock,
        }
    }

    fn wait(&self, n: usize, t: Duration) -> bool {
        let end = Instant::now() + t;
        while Instant::now() < end && self.items.lock().unwrap().len() < n {
            thread::sleep(Duration::from_millis(20));
        }
        self.items.lock().unwrap().len() >= n
    }

    fn items(&self) -> Vec<(usize, Value)> {
        self.items.lock().unwrap().clone()
    }
}

impl Drop for Stream {
    fn drop(&mut self) {
        let _ = self.sock.shutdown(std::net::Shutdown::Both);
    }
}

#[test]
fn the_event_stream_sends_each_stored_message_and_resumes_after_last_event_id() {
    let w = Work::new("stream");
    make_root(&w);
    let ev = fixture_events();
    store(&w, RUN, &ev.iter().map(String::as_str).collect::<Vec<_>>());
    let mut c = config(&w);
    c.heartbeat = Duration::from_millis(300);
    let srv = start(c);
    let p = srv.port();
    let n0 = ev.len();
    let st = Stream::open(p, None);
    assert!(st.wait(n0, Duration::from_secs(5)), "{:?}", st.items());
    assert!(st.status.lock().unwrap().contains(" 200 "));
    let t0 = Instant::now();
    store(&w, RUN, &[CLINVAR_DONE]);
    assert!(st.wait(n0 + 1, Duration::from_secs(2)), "not within 2 s");
    let last = st.items().last().unwrap().1.clone();
    assert_eq!(
        (s(get_key(&last, "event")), s(get_key(&last, "step"))),
        ("process_completed", "06")
    );
    assert!(t0.elapsed() < Duration::from_secs(2));
    // What the stream sent is messages() of the stored file.
    let steps = og_runlog::steps::read_steps(&repo().join("assets/steps.tsv")).unwrap();
    let stored = og_runlog::files::read_events(Some(&events_path(&w, RUN))).unwrap();
    let want = state::messages(&stored, &steps, 0);
    assert_eq!(st.items(), want);
    let text = state::dumps(&Value::Array(want.iter().map(|(_, v)| v.clone()).collect()));
    for leak in [
        "/data/",
        "workDir",
        "outdir",
        "\"tag\"",
        "HP:0001250",
        "bcftools",
    ] {
        assert!(!text.contains(leak), "{leak} in {text}");
    }
    thread::sleep(Duration::from_millis(800));
    assert!(st.comments.load(Ordering::SeqCst) >= 1, "no heartbeat");
    assert!(
        !st.closed.load(Ordering::SeqCst),
        "a quiet stream was closed"
    );
    let st2 = Stream::open(p, Some(n0 - 1));
    assert!(st2.wait(2, Duration::from_secs(5)));
    let ids: Vec<usize> = st2.items().iter().map(|(i, _)| *i).collect();
    assert_eq!(ids, [n0, n0 + 1]);
    // Every slot taken: 503, and the stream is not opened.
    srv.live().max_streams.store(2, Ordering::SeqCst);
    let r = get(p, &format!("/runs/{RUN}/events"));
    assert_eq!(
        (r.status, r.text().as_str()),
        (503, "too many open event streams\n")
    );
    drop(st);
    drop(st2);
    let end = Instant::now() + Duration::from_secs(5);
    while srv.live().streams.load(Ordering::SeqCst) > 0 && Instant::now() < end {
        thread::sleep(Duration::from_millis(50));
    }
    assert_eq!(
        srv.live().streams.load(Ordering::SeqCst),
        0,
        "a closed stream kept its slot"
    );
    let rows = log_rows(&w);
    assert!(rows.iter().any(|r| r[3] == "events" && r[6] == "503"));
}

#[test]
fn the_command_line_refuses_what_it_cannot_do_yet() {
    let w = Work::new("cli");
    make_root(&w);
    let root = w.root().to_string_lossy().into_owned();
    let run = |a: &[&str]| {
        let args: Vec<String> = a.iter().map(|x| (*x).to_owned()).collect();
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let code = server::cli(&args, &mut out, &mut err);
        (code, String::from_utf8_lossy(&err).into_owned())
    };
    // Through configure_with with no hash: an exported
    // OWNGENOME_LIVE_PASSWORD_HASH would let cli start and never return.
    let bind_any: Vec<String> = ["--root", &root, "--bind", "0.0.0.0", "--port", "0"]
        .iter()
        .map(|x| (*x).to_owned())
        .collect();
    let (code, err) = server::configure_with(&bind_any, None).err().unwrap();
    assert!(code == 2 && err.contains("password"), "{code} {err}");
    let (code, err) = run(&["--root", &root, "--password-file", "/nonexistent"]);
    assert!(code == 1 && err.contains("password hash"), "{code} {err}");
    let (code, err) = run(&["--port", "0"]);
    assert!(
        code == 2 && err.contains("--root is required"),
        "{code} {err}"
    );
    let (code, err) = run(&["--root", "/nonexistent/genome", "--port", "0"]);
    assert!(code == 1 && err.contains("not a folder"), "{code} {err}");
    let conf = w.dir.join("live.conf");
    write(&conf, &format!("root = {root}\nmax-streams = 3\n"));
    let c = server::configure(&["--config".into(), conf.to_string_lossy().into_owned()]).unwrap();
    assert_eq!((c.root.as_path(), c.max_streams), (Path::new(&root), 3));
    assert_eq!(c.state_dir, w.root().join(".owngenome-live"));
}

#[test]
fn a_family_folder_is_a_run_with_its_own_page_and_files() {
    let w = Work::new("family");
    make_root(&w);
    let fam = "DEMO-FAMILY";
    let fd = w.root().join(fam);
    fs::create_dir_all(&fd).unwrap();
    for e in fs::read_dir(repo().join("tests/fixtures/live/demo").join(fam)).unwrap() {
        let e = e.unwrap();
        fs::copy(e.path(), fd.join(e.file_name())).unwrap();
    }
    let srv = start(config(&w));
    let p = srv.port();
    let v = get(p, "/runs.json").json();
    let Value::Array(fams) = get_key(&v, "families") else {
        panic!("{v:?}")
    };
    assert_eq!(fams.len(), 1);
    assert_eq!(s(get_key(&fams[0], "name")), fam);
    assert_eq!(s(get_key(&fams[0], "url")), "/runs/DEMO-FAMILY/");
    assert!(matches!(get_key(&fams[0], "members"), Value::Array(m) if !m.is_empty()));
    let page = get(p, &format!("/runs/{fam}/")).text();
    let want = fs::read_to_string(repo().join("assets/live/family.html")).unwrap();
    assert!(
        page.starts_with(&want[..want.find("{{").unwrap()]),
        "not the family page"
    );
    let st = get(p, &format!("/runs/{fam}/state.json")).json();
    assert_eq!(
        s(get_key(get_key(get_key(&st, "plugins"), "family"), "kind")),
        "family"
    );
    let r = get(p, &format!("/runs/{fam}/family.json"));
    assert_eq!(r.status, 200, "{}", r.text());
    let page = r.json();
    assert!(
        matches!(get_key(&page, "layout"), Value::Object(_)),
        "{page:?}"
    );
    let runs = get_key(&page, "runs");
    assert_eq!(
        s(get_key(get_key(runs, RUN), "url")),
        "/runs/DEMO-001/",
        "{runs:?}"
    );
    assert_eq!(get_key(get_key(runs, RUN), "child"), &Value::Bool(false));
    let r = get(p, &format!("/family/{fam}/pedigree.svg"));
    assert_eq!(
        (r.status, r.header("content-type")),
        (200, Some("image/svg+xml"))
    );
    assert!(r.text().contains("<svg"));
    let r = get(p, &format!("/family/{fam}/relationships.tsv"));
    assert_eq!(
        (r.status, r.header("content-type")),
        (200, Some("text/plain; charset=utf-8"))
    );
    for bad in [
        format!("/family/{fam}/de_novo.tsv"),
        format!("/family/{fam}/nothing.tsv"),
        format!("/family/{RUN}/pedigree.svg"),
        format!("/runs/{RUN}/family.json"),
        "/family/NO-SUCH/pedigree.svg".into(),
    ] {
        assert_eq!(get(p, &bad).status, 404, "{bad}");
    }
    // A member's page names its family; DEMO-001 has no parents listed.
    let st = get(p, &format!("/runs/{RUN}/state.json")).json();
    let m = get_key(get_key(&st, "plugins"), "family");
    assert_eq!(s(get_key(m, "kind")), "member", "{m:?}");
    assert_eq!(get_key(m, "child"), &Value::Bool(false));
    let Value::Array(listed) = get_key(m, "families") else {
        panic!("{m:?}")
    };
    assert_eq!(s(get_key(&listed[0], "url")), "/runs/DEMO-FAMILY/");
    let rows = log_rows(&w);
    assert!(
        rows.iter()
            .any(|r| r[3] == "family" && r[4] == fam && r[5] == "pedigree.svg" && r[6] == "200")
    );
}

#[test]
fn cli_configuration_serves_the_journal_and_finding_pages() {
    let w = Work::new("cli-results");
    let root = make_root(&w);
    let events = fixture_events();
    store(
        &w,
        RUN,
        &events.iter().map(String::as_str).collect::<Vec<_>>(),
    );
    store(&w, RUN, &[CLINVAR_DONE, STEP06_OK]);
    write(
        &root.join(RUN).join("summary.json"),
        r#"{"sample":"DEMO-001","sections":{"clinvar":{"state":"ok","data":{"hits":[
            {"gene":"GENEA","chrom":"chr1","pos":100,"ref":"A","alt":"G",
             "significance":"Pathogenic","stars":2}
        ]}}}}"#,
    );
    let assets = repo().join("assets");
    let args = [
        "--root",
        root.to_str().unwrap(),
        "--state-dir",
        w.state().to_str().unwrap(),
        "--assets",
        assets.join("live").to_str().unwrap(),
        "--steps",
        assets.join("steps.tsv").to_str().unwrap(),
        "--port",
        "0",
        "--ingest-port",
        "0",
        "--quiet",
    ]
    .map(str::to_owned);
    let srv = start(server::configure_with(&args, None).unwrap());
    let port = srv.port();
    let response = get(port, &format!("/runs/{RUN}/results.json"));
    assert_eq!(response.status, 200);
    let results = response.json();
    assert_eq!(s(get_key(&results, "sample")), RUN);
    assert!(
        matches!(get_key(&results, "chapters"), Value::Array(chapters) if chapters.len() == 7),
        "{results:?}"
    );
    let Value::Array(findings) = get_key(&results, "findings") else {
        panic!("missing journal findings");
    };
    let id = s(get_key(&findings[0], "id"));
    assert_eq!(get(port, &format!("/runs/{RUN}/finding/{id}/")).status, 200);
    assert_eq!(
        get(port, &format!("/runs/{RUN}/finding/unknown/")).status,
        404
    );
    assert_eq!(get(port, &format!("/runs/{RUN}/summary.json")).status, 404);

    let index = get(port, "/runs.json").json();
    let Value::Array(runs) = get_key(&index, "runs") else {
        panic!("missing runs");
    };
    let run = runs
        .iter()
        .find(|run| s(get_key(run, "name")) == RUN)
        .unwrap();
    assert_eq!(get_key(run, "screened"), &Value::Bool(true));
    let rows = log_rows(&w);
    assert_eq!(
        rows.iter()
            .filter(|row| row[3] == "results" && row[4] == RUN)
            .count(),
        1
    );
}

#[test]
fn opted_out_live_results_hide_unnamed_annotsv_overlaps() {
    let w = Work::new("annotsv-sf-span");
    let root = make_root(&w);
    let run = root.join(RUN);
    store(
        &w,
        RUN,
        &[
            CLINVAR_DONE,
            STEP06_OK,
            r#"{"event":"pgp_step","step":"05","state":"ok","utcTime":"2026-01-02T10:06:40Z"}"#,
        ],
    );

    // Invented calls on chr19. LDLR starts at 11089418 (GRCh38, 1-based).
    // AnnotSV uses the base before the event for SV_start.
    write(
        &run.join(format!("annotsv/{RUN}_sv_class4_5_checked.tsv")),
        concat!(
            "ID\tSV_chrom\tSV_start\tSV_end\tSV_type\tACMG_class\tCaller\tGene_name\tExon_edge\tPopulation_AF\tCommon\n",
            "OVERLAP\t19\t11088300\t11089418\tDEL\t4\tmanta\t\tno\t\tno\n",
            "DOT\tchr19\t11088301\t11089419\tDEL\t4\tmanta\t.\tno\t\tno\n",
            "NEARBY\tchr19\t11088302\t11089417\tDEL\t4\tmanta\t\tno\t\tno\n",
            "NAMED_SECONDARY\t19\t11087000\t11088300\tDEL\t4\tmanta\tBRCA1;ldlr\tno\t\tno\n",
            "NAMED_PRIMARY\t19\t11088303\t11089420\tDEL\t4\tmanta\tBRCA1\tno\t\tno\n",
        ),
    );

    let mut cfg = config(&w);
    cfg.results = Some(og_live::plugins::ResultsFns {
        build: og_live::results::build_with_steps,
        overview: og_live::results::overview,
    });
    let srv = start(cfg);
    let results = |show_secondary| {
        write(
            &run.join(".owngenome-secondary-findings"),
            if show_secondary { "true\n" } else { "false\n" },
        );
        let response = get(srv.port(), &format!("/runs/{RUN}/results.json"));
        assert_eq!(response.status, 200);
        response.text()
    };
    let rows = [
        ("19:11088300-11089418", false),
        ("chr19:11088301-11089419", false),
        ("chr19:11088302-11089417", true),
        ("19:11087000-11088300", false),
        ("19:11088303-11089420", true),
    ];
    let shown = results(true);
    let hidden = results(false);
    for (span, remains_visible) in rows {
        assert!(
            shown.contains(span),
            "opted-in call missing at {span}: {shown}"
        );
        assert_eq!(
            hidden.contains(span),
            remains_visible,
            "wrong opted-out visibility at {span}"
        );
    }
}

#[test]
fn opted_out_live_results_guard_legacy_annotsv_summary() {
    let w = Work::new("annotsv-sf-span-saved");
    let run = make_root(&w).join(RUN);
    store(
        &w,
        RUN,
        &[
            CLINVAR_DONE,
            STEP06_OK,
            r#"{"event":"pgp_step","step":"05","state":"ok","utcTime":"2026-01-02T10:06:40Z"}"#,
        ],
    );
    write(
        &run.join(format!("annotsv/{RUN}_sv_class4_5_checked.tsv")),
        concat!(
            "ID\tSV_chrom\tSV_start\tSV_end\tSV_type\tACMG_class\tCaller\tGene_name\tExon_edge\tPopulation_AF\tCommon\n",
            "OVERLAP\t19\t11088300\t11089418\tDEL\t4\tmanta\t\tno\t\tno\n",
            "NEARBY\tchr19\t11088302\t11089417\tDEL\t4\tmanta\t\tno\t\tno\n",
            "NAMED_PRIMARY\t19\t11088303\t11089420\tDEL\t4\tmanta\tBRCA1\tno\t\tno\n",
        ),
    );
    let preference = run.join(".owngenome-secondary-findings");
    write(&preference, "true\n");
    let summary = og_summary::collect::post::collect(&og_summary::collect::Input {
        sample: RUN.to_owned(),
        sample_dir: run.to_str().unwrap().to_owned(),
        declared_sex: None,
        assets: repo().join("assets").to_str().unwrap().to_owned(),
        group: og_summary::collect::Group::All,
        tables: repo().join("bin").to_str().unwrap().to_owned(),
    })
    .unwrap();
    let Value::Object(mut summary) = summary else {
        panic!("collector did not return a summary object");
    };
    // This is what an older collector wrote for an opted-out run: a
    // summary marked filtered, with an unnamed overlapping SV still in it.
    summary.insert("secondary_findings".into(), Value::Bool(false));
    write(
        &run.join("summary.json"),
        &state::dumps(&Value::Object(summary)),
    );
    fs::remove_file(run.join(format!("annotsv/{RUN}_sv_class4_5_checked.tsv"))).unwrap();
    write(&preference, "false\n");

    let mut cfg = config(&w);
    cfg.results = Some(og_live::plugins::ResultsFns {
        build: og_live::results::build_with_steps,
        overview: og_live::results::overview,
    });
    let srv = start(cfg);
    let response = get(srv.port(), &format!("/runs/{RUN}/results.json"));
    assert_eq!(response.status, 200);
    let results = response.text();
    assert!(results.contains("chr19:11088302-11089417"), "{results}");
    assert!(results.contains("19:11088303-11089420"), "{results}");
    assert!(
        !results.contains("19:11088300-11089418"),
        "older saved summary exposed a secondary-only overlap"
    );
    assert!(results.contains(r#"["AnnotSV class 4 and 5", "2"]"#));
}

#[test]
fn opted_out_run_withholds_a_saved_report_and_search_index_until_replaced() {
    let w = Work::new("sf-opt-out");
    make_root(&w);
    store(&w, RUN, &[CLINVAR_DONE, STEP06_OK]);
    let mut cfg = config(&w);
    cfg.results = Some(og_live::plugins::ResultsFns {
        build: og_live::results::build_with_steps,
        overview: og_live::results::overview,
    });
    let srv = start(cfg);
    let d = w.root().join(RUN);
    let path = |part: &str| format!("/runs/{RUN}/{part}");
    let html = d.join(format!("{RUN}_report.html"));
    let search_name = format!("{RUN}_search_index.json");
    fs::write(
        &html,
        "<p>Secondary finding in MYH7</p><a href=\"clinvar/hits.tsv\">Hits</a>",
    )
    .unwrap();
    fs::write(d.join(&search_name), r#"{"terms":{"MYH7":[]}}"#).unwrap();
    fs::write(d.join("summary.json"), r#"{"sample":"DEMO-001","sections":{"clinvar":{"state":"ok","data":{"hits":[
        {"gene":"MYH7","chrom":"chr1","pos":100,"ref":"A","alt":"G","significance":"Pathogenic","stars":2}
    ]}}}}"#).unwrap();
    assert_eq!(get(srv.port(), &path("report.html")).status, 200);
    assert_eq!(get(srv.port(), &path("clinvar/hits.tsv")).status, 200);
    assert!(
        get(srv.port(), &path("results.json"))
            .text()
            .contains("MYH7")
    );

    fs::write(d.join(".owngenome-secondary-findings"), "false\n").unwrap();
    let pending = get(srv.port(), &path("report.html"));
    let message = "The saved report is hidden until a filtered report is ready.";
    assert_eq!(pending.status, 409);
    assert!(!pending.text().contains("MYH7"));
    let run_page = get(srv.port(), &path("")).text();
    assert!(run_page.contains(message));
    assert!(run_page.contains(r#"id="report-link" hidden"#));
    assert!(run_page.contains(r#"id="report-btn" hidden"#));
    let state = get(srv.port(), &path("state.json")).json();
    assert_eq!(s(get_key(&state, "report_pending")), message);
    assert!(s(get_key(&state, "results_stamp")).ends_with("-filtered"));
    assert!(
        pending
            .text()
            .contains("The saved report is hidden until a filtered report is ready.")
    );
    assert_eq!(get(srv.port(), &path(&search_name)).status, 404);
    assert_eq!(get(srv.port(), &path("clinvar/hits.tsv")).status, 404);
    assert!(
        !get(srv.port(), &path("results.json"))
            .text()
            .contains("MYH7")
    );
    assert!(!get(srv.port(), "/runs.json").text().contains("MYH7"));

    fs::write(d.join("summary.json"), r#"{
        "sample":"DEMO-001",
        "secondary_findings":false,
        "sections":{
          "clinical":{"state":"ok","data":{"variants":1,"genes":1,"by_impact":{"HIGH":1}}},
          "cpsr":{"state":"ok","data":{"classification":{"Pathogenic":1},"call_floor_dp":10,"low_confidence":0,"plp":[
            {"gene":"BRCA1","variant":"chr1:102 A>C","final":"Pathogenic"}
          ]}},
          "cpic":{"state":"ok","data":{"non_normal":1,"ambiguous":0,"not_called":0,"warnings":[],"genes":[
            {"gene":"RYR1","diplotype":"fixture","phenotype":"Malignant Hyperthermia Susceptibility","status":"non-normal"}
          ]}}
        }
    }"#).unwrap();
    let completed = [
        ("CLINICAL:CPSR", 10),
        ("ANNOTATION:CLINICAL_FILTER", 11),
        ("PGX:CPIC_LOOKUP", 12),
    ]
    .map(|(process, id)| {
        format!(
        r#"{{"event":"process_completed","utcTime":"2026-01-02T10:07:00Z","trace":{{"task_id":{id},
           "name":"{process} ({RUN})","process":"{process}","tag":"{RUN}","status":"COMPLETED",
           "exit":0,"start":1767348360000,"complete":1767348420000}}}}"#
    ).replace('\n', "")
    });
    store(&w, RUN, &completed.each_ref().map(String::as_str));
    let results = get(srv.port(), &path("results.json")).text();
    for expected in [
        "Variants after the clinical filter",
        "Cancer predisposition (BRCA1)",
        "one finding should go to a doctor",
        "One medicine result",
        "RYR1: Malignant Hyperthermia Susceptibility",
    ] {
        assert!(results.contains(expected), "missing {expected}: {results}");
    }
    for hidden in ["MYH7", "ACMG SF", "Secondary finding"] {
        assert!(!results.contains(hidden), "unexpected {hidden}");
    }
    let state = get(srv.port(), &path("state.json")).json();
    assert_eq!(s(get_key(&state, "report_pending")), message);
    assert!(s(get_key(&state, "results_stamp")).ends_with("-filtered"));
    let headlines = get_key(&state, "headlines");
    assert!(
        s(get_key(get_key(headlines, "cpsr"), "text"))
            .contains("Pathogenic/Likely Pathogenic rows: 1"),
        "{headlines:?}"
    );

    // This raw path is allowed by a plugin even if the report links are
    // pruned. Only the raw-result gate can withhold it.
    fs::create_dir_all(d.join("recheck")).unwrap();
    fs::write(d.join("recheck/state.json"), "{}").unwrap();
    fs::create_dir_all(d.join("pharmcat")).unwrap();
    fs::write(d.join("pharmcat/fixture.html"), "<p>Drug safety</p>").unwrap();
    fs::create_dir_all(d.join("cpic")).unwrap();
    fs::write(
        d.join("cpic/fixture.tsv"),
        "Gene\tPhenotype\nRYR1\tMalignant Hyperthermia Susceptibility\n",
    )
    .unwrap();
    fs::write(
        &html,
        concat!(
            "<meta name=\"owngenome-secondary-findings\" content=\"false\">\n",
            "<meta name=\"owngenome-annotsv-spans-filtered\" content=\"true\">\n",
            "<p>Cancer predisposition (BRCA1)</p>",
            "<a href=\"clinvar/hits.tsv\">ClinVar table</a>",
            "<a href=\"recheck/state.json\">Raw recheck</a>",
            "<a href=\"pharmcat/fixture.html\">PharmCAT</a>",
            "<a href=\"cpic/fixture.tsv\">CPIC</a>",
        ),
    )
    .unwrap();
    let report = get(srv.port(), &path("report.html"));
    assert_eq!(report.status, 200);
    assert!(report.text().contains("BRCA1"));
    assert!(report.text().contains("recheck/state.json"));
    assert_eq!(get(srv.port(), &path("recheck/state.json")).status, 404);
    assert_eq!(get(srv.port(), &path("clinvar/hits.tsv")).status, 404);
    assert_eq!(get(srv.port(), &path("pharmcat/fixture.html")).status, 200);
    assert_eq!(get(srv.port(), &path("cpic/fixture.tsv")).status, 200);
    let ready = get(srv.port(), &path("state.json")).json();
    assert_eq!(get_key(&ready, "report_pending"), &Value::Null);
    assert_eq!(
        get_key(&ready, "results_stamp"),
        get_key(&state, "results_stamp")
    );
    let run_page = get(srv.port(), &path("")).text();
    assert!(!run_page.contains(message));
    assert!(!run_page.contains(r#"id="report-link" hidden"#));
    assert!(!run_page.contains(r#"id="report-btn" hidden"#));

    fs::write(
        d.join(&search_name),
        r#"{"secondary_findings":false,"annotsv_spans_filtered":true,"terms":{"BRCA1":[]}}"#,
    )
    .unwrap();
    assert_eq!(get(srv.port(), &path(&search_name)).status, 200);
    fs::write(d.join(".owngenome-secondary-findings"), "true\n").unwrap();
    assert_eq!(get(srv.port(), &path("recheck/state.json")).status, 200);
    assert_eq!(get(srv.port(), &path("clinvar/hits.tsv")).status, 200);
}

#[test]
fn live_results_collect_cpic_from_an_in_sample_link() {
    let w = Work::new("collect-linked-cpic");
    let run = w.root().join(RUN);
    write(&run.join("logs/run_status.tsv"), "step\t27\tok\n");
    write(
        &run.join(format!("staged/{RUN}_phenotypes.tsv")),
        "Gene\tDiplotype\tPhenotype\tStatus\nRYR1\tfixture\tMalignant Hyperthermia Susceptibility\tnon-normal\n",
    );
    std::os::unix::fs::symlink("staged", run.join("cpic")).unwrap();

    let mut cfg = config(&w);
    cfg.results = Some(og_live::results::FNS);
    let srv = start(cfg);
    let response = get(srv.port(), &format!("/runs/{RUN}/results.json"));
    assert_eq!(response.status, 200);
    let body = response.text();
    assert!(body.contains("One medicine result"), "{body}");
    assert!(
        body.contains("RYR1: Malignant Hyperthermia Susceptibility"),
        "{body}"
    );
}

#[test]
fn live_results_ignore_cpic_from_another_sample() {
    let w = Work::new("collect-foreign-cpic");
    let run = w.root().join(RUN);
    let other = format!("{RUN}-other");
    let marker = "Synthetic different-run phenotype";
    write(&run.join("logs/run_status.tsv"), "step\t27\tok\n");
    let outside = w
        .root()
        .join(&other)
        .join(format!("cpic/{other}_phenotypes.tsv"));
    write(
        &outside,
        &format!("Gene\tDiplotype\tPhenotype\tStatus\nRYR1\tfixture\t{marker}\tnon-normal\n"),
    );
    let cpic = run.join("cpic");
    std::fs::create_dir(&cpic).unwrap();
    std::os::unix::fs::symlink(&outside, cpic.join(format!("{RUN}_phenotypes.tsv"))).unwrap();

    let mut cfg = config(&w);
    cfg.results = Some(og_live::results::FNS);
    let srv = start(cfg);
    let response = get(srv.port(), &format!("/runs/{RUN}/results.json"));
    assert_eq!(response.status, 200);
    assert!(
        !response.text().contains(marker),
        "the selected sample results contained the sibling run's synthetic CPIC value"
    );
}

#[test]
fn live_results_explain_an_invalid_publication_and_collect_when_absent() {
    let w = Work::new("saved-callability-cutoff");
    let root = make_root(&w);
    store(&w, RUN, &[CLINVAR_DONE, STEP06_OK]);
    let path = root.join(RUN).join("summary.json");
    let save = |cutoff: &str, stamp| {
        write(
            &path,
            &format!(
                r#"{{"run_id":"historical-save","sample":"{RUN}","sections":{{"callability":{{"state":"ok","data":{{
                "min_share":{cutoff},"catalog_genes":1,"read":0,
                "not_read":[{{"gene":"SAVEDGENE","share":0.9,"status":"not read"}}],
                "not_read_owned":[]}}}}}}}}"#
            ),
        );
        fs::File::options()
            .write(true)
            .open(&path)
            .unwrap()
            .set_modified(stamp)
            .unwrap();
    };
    let mut c = config(&w);
    c.results = Some(og_live::plugins::ResultsFns {
        build: og_live::results::build_with_steps,
        overview: og_live::results::overview,
    });
    let srv = start(c);
    let results = || {
        let response = get(srv.port(), &format!("/runs/{RUN}/results.json"));
        assert_eq!(response.status, 200);
        response.json()
    };
    let has_cards =
        |result: &Value| matches!(get_key(result, "chapters"), Value::Array(c) if !c.is_empty());
    let fresh = std::time::SystemTime::now() + Duration::from_secs(3600);
    save("0.904123456000001", fresh);
    assert!(format!("{:?}", results()).contains("SAVEDGENE"));

    let invalid = "0.9041234560000011";
    save(invalid, fresh + Duration::from_secs(1));
    let error = results();
    let note = s(get_key(&error, "note"));
    assert!(
        note.contains("callability.min_share") && note.contains("15 decimal places"),
        "{note:?}"
    );
    assert!(
        !has_cards(&error),
        "an invalid current summary must not be recollected"
    );
    assert_eq!(
        results(),
        error,
        "the cached read must keep the validation error"
    );

    save(
        "0.9041234560000012",
        std::time::UNIX_EPOCH + Duration::from_secs(946_684_800),
    );
    assert!(
        s(get_key(&results(), "note")).contains("15 decimal places"),
        "the saved error stays visible after changing the file time"
    );
    fs::remove_file(path).unwrap();
    let absent = results();
    assert!(has_cards(&absent), "an absent summary must recollect");
    assert!(!format!("{absent:?}").contains("SAVEDGENE"));
}

#[test]
fn a_late_trace_completion_changes_the_snapshot_and_keeps_the_publication() {
    let w = Work::new("late-trace-cutoff");
    let root = make_root(&w);
    store(&w, RUN, &[CLINVAR_DONE, STEP06_OK]);
    let path = root.join(RUN).join("summary.json");
    write(
        &path,
        r#"{"sample":"DEMO-001","sections":{"callability":{"state":"ok","data":{
            "min_share":0.9041234560000011,"not_read":[],"not_read_owned":[]
        }}}}"#,
    );
    let summary_time = std::time::UNIX_EPOCH + Duration::from_secs(1_767_398_400);
    fs::File::options()
        .write(true)
        .open(&path)
        .unwrap()
        .set_modified(summary_time)
        .unwrap();

    let mut c = config(&w);
    c.results = Some(og_live::plugins::ResultsFns {
        build: og_live::results::build_with_steps,
        overview: og_live::results::overview,
    });
    let srv = start(c);
    let json = |name: &str| {
        let response = get(srv.port(), &format!("/runs/{RUN}/{name}.json"));
        assert_eq!(response.status, 200);
        response.json()
    };
    let first_hash = snapshot_hash(&srv);
    let before = json("state");
    assert!(s(get_key(&json("results"), "note")).contains("15 decimal places"));
    write(
        &root.join("pipeline_info/trace_2026-01-04_12-00-00.txt"),
        &format!(
            "task_id\thash\tnative_id\tname\tstatus\texit\tsubmit\tduration\trealtime\n\
             19\tab/000019\t1\tCLINICAL:CLINVAR_SCREEN ({RUN})\tCOMPLETED\t0\t2026-01-04 12:00:00.000\t5m\t5m\n"
        ),
    );
    let after = json("state");
    assert_eq!(get_key(&before, "events"), get_key(&after, "events"));
    assert_eq!(steps_of(&before), steps_of(&after));
    assert_eq!(
        fs::metadata(&path).unwrap().modified().unwrap(),
        summary_time
    );
    assert!(
        completion(&after) > completion(&before),
        "the late trace must advance the done step"
    );

    assert_ne!(snapshot_hash(&srv), first_hash);
    assert!(s(get_key(&json("results"), "note")).contains("15 decimal places"));
}

fn cutoff_snapshot_fixture(name: &str) -> (Work, std::path::PathBuf) {
    let w = Work::new(name);
    let root = make_root(&w);
    let first = CLINVAR_DONE.replace(
        r#""task_id": 9,"#,
        r#""task_id": 9, "attempt": 1, "hash": "ab/000009","#,
    );
    store(&w, RUN, &[&first, STEP06_OK]);
    let path = root.join(RUN).join("summary.json");
    write(
        &path,
        r#"{"sample":"DEMO-001","sections":{"callability":{"state":"ok","data":{
        "min_share":0.9041234560000011,"catalog_genes":1,"read":0,
        "not_read":[{"gene":"REVISIONGENE","share":0.9,"status":"not read"}],"not_read_owned":[]
    }}}}"#,
    );
    set_cutoff_mtime(&path);
    (w, path)
}

fn set_cutoff_mtime(path: &Path) {
    fs::File::options()
        .write(true)
        .open(path)
        .unwrap()
        .set_modified(std::time::UNIX_EPOCH + Duration::new(1_767_348_390, 400_000_000))
        .unwrap();
}

fn cutoff_snapshot_server(w: &Work) -> Server {
    let mut c = config(w);
    // Keep host disk telemetry out of the ETag comparison.
    c.ops.disk_warn_percent = Some("invalid".into());
    c.results = Some(og_live::plugins::ResultsFns {
        build: og_live::results::build_with_steps,
        overview: og_live::results::overview,
    });
    start(c)
}

fn cutoff_snapshot_response(server: &Server, endpoint: &str) -> Value {
    let response = get(server.port(), &format!("/runs/{RUN}/{endpoint}.json"));
    assert_eq!(response.status, 200);
    response.json()
}

fn snapshot_hash(server: &Server) -> String {
    let path = format!("/runs/{RUN}/snapshot.json");
    let response = request(server.port(), "HEAD", &path, &[]);
    assert_eq!(response.status, 200);
    assert!(response.body.is_empty());
    assert_eq!(response.header("x-run-active"), Some("true"));
    response.header("etag").unwrap().to_owned()
}

fn completion(state: &Value) -> String {
    let Value::Array(steps) = get_key(state, "steps") else {
        panic!("expected steps")
    };
    let step = steps
        .iter()
        .find(|step| s(get_key(step, "step")) == "06")
        .unwrap();
    s(get_key(step, "ended_utc")).to_owned()
}

fn cutoff_snapshot_trace(w: &Work, id: u32, attempt: u32, submit: &str, duration: &str) {
    write(
        &w.root().join("pipeline_info/trace_snapshot.txt"),
        &format!(
            "task_id\thash\tnative_id\tname\tstatus\texit\tsubmit\tduration\trealtime\tattempt\n\
         {id}\tab/000019\t1\tCLINICAL:CLINVAR_SCREEN ({RUN})\tCOMPLETED\t0\t2026-01-02 {submit}\t{duration}\t{duration}\t{attempt}\n"
        ),
    );
}

fn cutoff_notice(server: &Server) -> String {
    s(get_key(
        &cutoff_snapshot_response(server, "results"),
        "note",
    ))
    .to_owned()
}

fn assert_trace_snapshot(submit: &str, duration: &str, id: u32, attempt: u32, expected: &str) {
    let (w, _) = cutoff_snapshot_fixture("trace-selection");
    let server = cutoff_snapshot_server(&w);
    let before = snapshot_hash(&server);
    cutoff_snapshot_trace(&w, id, attempt, submit, duration);
    let after = snapshot_hash(&server);
    let state = cutoff_snapshot_response(&server, "state");
    assert_eq!(completion(&state), expected);
    assert_ne!(after, before);
    assert_eq!(snapshot_hash(&cutoff_snapshot_server(&w)), after);
    assert!(cutoff_notice(&server).contains("15 decimal places"));
}

#[test]
fn snapshot_ignores_subsecond_changes_outside_the_rendered_precision() {
    let (w, _) = cutoff_snapshot_fixture("subsecond");
    let server = cutoff_snapshot_server(&w);
    // Match the unaffected display start and change only the completion's fraction.
    cutoff_snapshot_trace(&w, 19, 1, "10:06:00.000", "30s 200ms");
    let before = snapshot_hash(&server);
    cutoff_snapshot_trace(&w, 19, 1, "10:06:00.000", "30s 800ms");
    assert_eq!(snapshot_hash(&server), before);
}

#[test]
fn snapshot_displays_a_new_attempt_after_a_clock_rollback() {
    assert_trace_snapshot("10:06:19.000", "1s", 19, 2, "2026-01-02T10:06:20Z");
}

#[test]
fn snapshot_displays_the_latest_attempt_after_reusing_a_task_id() {
    assert_trace_snapshot("10:07:00.000", "1s", 9, 2, "2026-01-02T10:07:01Z");
}

#[test]
fn snapshot_reads_a_same_size_same_mtime_summary_replacement() {
    let (w, path) = cutoff_snapshot_fixture("snapshot-replacement");
    let server = cutoff_snapshot_server(&w);
    let before = snapshot_hash(&server);
    assert!(cutoff_notice(&server).contains("15 decimal places"));
    let old = fs::read_to_string(&path).unwrap();
    let replacement = old.replace("0.9041234560000011", "0.9041234560000010");
    assert_eq!(old.len(), replacement.len());
    let temp = path.with_extension("new");
    write(&temp, &replacement);
    set_cutoff_mtime(&temp);
    fs::rename(temp, &path).unwrap();
    let result = cutoff_snapshot_response(&server, "results");
    assert!(
        s(get_key(&result, "note")).is_empty(),
        "cached cutoff notice"
    );
    assert!(
        format!("{result:?}").contains("REVISIONGENE"),
        "saved results should be served"
    );
    let after = snapshot_hash(&server);
    assert_ne!(before, after);
    assert_eq!(snapshot_hash(&server), after);
}

#[test]
fn snapshot_ignores_a_summary_mtime_change_with_unchanged_content() {
    let (w, path) = cutoff_snapshot_fixture("snapshot-mtime-only");
    let summary = fs::read_to_string(&path)
        .unwrap()
        .replace("0.9041234560000011", "0.9041234560000010");
    write(&path, &summary);
    set_cutoff_mtime(&path);
    let server = cutoff_snapshot_server(&w);
    let before = snapshot_hash(&server);
    let results = || cutoff_snapshot_response(&server, "results");
    assert!(format!("{:?}", results()).contains("REVISIONGENE"));

    fs::File::options()
        .write(true)
        .open(path)
        .unwrap()
        .set_modified(std::time::UNIX_EPOCH + Duration::from_secs(1_767_348_300))
        .unwrap();
    assert!(
        format!("{:?}", results()).contains("REVISIONGENE"),
        "a timestamp-only change must not replace the cached saved results"
    );
    assert_eq!(snapshot_hash(&server), before);
}

#[test]
fn parallel_fixtures_with_the_same_label_have_distinct_directories() {
    let first = Work::new("parallel-fixture");
    let second = Work::new("parallel-fixture");
    assert_ne!(first.dir, second.dir);
}
