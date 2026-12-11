//! Live document refreshes in headless Chromium, against the real site and
//! synthetic run files. The fetch fixture lets a publication land between
//! navigation and the initial snapshot without a timing race in the test.

#[path = "port_live_server_util.rs"]
mod util;

use og_browser::{Browser, Value, chrome_or_skip, js_str};
use og_live::server::{Config, Server};
use pycompat::json::loads;
use std::fs;
use std::thread;
use std::time::{Duration, Instant};
use util::*;

const TASK: &str = r#"{"event":"process_completed","utcTime":"2026-01-02T10:06:30Z","trace":{"task_id":9,"attempt":1,"hash":"ab/000009","name":"CLINICAL:CLINVAR_SCREEN (DEMO-001)","status":"COMPLETED","start":1767348360000,"complete":1767348390000}}"#;
const DONE: &str =
    r#"{"event":"pgp_step","step":"06","state":"ok","utcTime":"2026-01-02T10:06:40Z"}"#;
const FINISHED: &str = r#"{"event":"pgp_run_finished","utcTime":"2026-01-02T10:06:40Z"}"#;
const OLD: &str = "SYNTHETICOLD";
const NEW: &str = "SYNTHETICNEW";
const CARD: &str = "document.getElementById('results').textContent";
const READY: &str = "document.documentElement.dataset.pgpStatus === 'ready'";
const POLL: Duration = Duration::from_millis(5_500);

fn publication(w: &Work, gene: &str, planned: &str) {
    let d = w.root().join(RUN);
    let path = d.join("summary.json");
    let temp = d.join("summary.new");
    write(
        &temp,
        &format!(
            r#"{{"sample":"{RUN}","sections":{{"clinvar":{{"state":"ok","data":{{"hits":[{{"gene":"{gene}","chrom":"chr1","pos":100,"ref":"A","alt":"G","significance":"Pathogenic","stars":2}}]}}}}}}}}"#
        ),
    );
    fs::rename(temp, path).unwrap();
    if !planned.is_empty() {
        write(&d.join("logs/run_status.tsv"), planned);
    }
}

fn run_config(w: &Work) -> Config {
    let mut cfg = config(w);
    cfg.results = Some(og_live::results::FNS);
    // Keep the runner's changing disk usage out of this synthetic report.
    cfg.ops.disk_warn_percent = Some("invalid".into());
    cfg
}

fn fixture(w: &Work, final_run: bool) -> Server {
    make_root(w);
    store(w, RUN, &[TASK, DONE]);
    if final_run {
        store(w, RUN, &[FINISHED]);
    }
    publication(w, OLD, "");
    start(run_config(w))
}

fn path(server: &Server) -> String {
    format!("http://127.0.0.1:{}/runs/{RUN}/", server.port())
}

fn browser(w: &Work, script: &str) -> Option<Browser> {
    let chrome = chrome_or_skip("check the live document in dark mode")?;
    let mut b = Browser::launch(&chrome, &w.dir.join("chrome")).unwrap();
    b.call(
        "Emulation.setEmulatedMedia",
        loads(r#"{"features":[{"name":"prefers-color-scheme","value":"dark"}]}"#).unwrap(),
    )
    .unwrap();
    b.call(
        "Page.addScriptToEvaluateOnNewDocument",
        loads(&format!(r#"{{"source":{}}}"#, js_str(script))).unwrap(),
    )
    .unwrap();
    Some(b)
}

fn is_true(b: &mut Browser, expression: &str) -> bool {
    b.eval(expression) == Ok(Value::Bool(true))
}

fn wait(b: &mut Browser, expression: &str) -> bool {
    b.wait(expression, Duration::from_secs(9)).is_some()
}

fn ready_with(gene: &str) -> String {
    format!("{READY} && {CARD}.includes('{gene}')")
}

const COUNT: &str = r#"
sessionStorage.r8Navigations = Number(sessionStorage.r8Navigations || 0) + 1;
const trigger = sessionStorage.getItem('og-snapshot-reload:' + location.pathname + ':last');
if (trigger !== null) {
  const triggers = JSON.parse(sessionStorage.reloadTriggers || '[]');
  triggers.push(Number(trigger));
  sessionStorage.reloadTriggers = JSON.stringify(triggers);
}
const r8Native = window.fetch.bind(window);
window.fetch = (url, opts) => {
  if (/(state|snapshot)\.json$/.test(String(url))) sessionStorage.r8Requests = Number(sessionStorage.r8Requests || 0) + 1;
  return r8Native(url, opts);
};
"#;

#[test]
fn fresh_snapshot_renders_the_person_before_reporting_ready() {
    let w = Work::new("fresh-ready");
    let Some(mut b) = browser(&w, COUNT) else {
        return;
    };
    let server = fixture(&w, false);
    b.go(&path(&server)).unwrap();
    assert!(wait(&mut b, READY), "the person page did not report ready");
    assert!(
        is_true(&mut b, &ready_with(OLD)),
        "the document claimed ready without rendering the saved finding: {:?}",
        b.page_errors()
    );
    assert!(b.page_errors().is_empty());
}

#[test]
fn step_detail_hides_its_report_link_when_the_snapshot_has_no_report() {
    let w = Work::new("report-link-unavailable");
    let Some(mut b) = browser(
        &w,
        r#"
        const native = window.fetch.bind(window);
        window.fetch = async (url, opts) => {
          const response = await native(url, opts);
          if (!String(url).endsWith('snapshot.json') || !response.ok) return response;
          const doc = await response.json();
          doc.results.report_available = false;
          doc.state.report_pending = null;
          doc.state.steps.find(step => step.step === '06').sections = ['fixture'];
          return new Response(JSON.stringify(doc), {status: response.status, headers: response.headers});
        };
        "#,
    ) else {
        return;
    };
    let server = fixture(&w, true);
    b.go(&path(&server)).unwrap();
    assert!(wait(&mut b, READY));
    // The results can be ready before the timeline renders its step buttons.
    const STEP_BUTTON: &str = r#"document.querySelector('#map g.box[data-step="06"]')"#;
    assert!(
        wait(&mut b, &format!("Boolean({STEP_BUTTON})")),
        "the step 06 timeline button did not appear: {:?}",
        b.page_errors()
    );
    b.eval(&format!(
        "{STEP_BUTTON}.dispatchEvent(new MouseEvent('click'))"
    ))
    .unwrap();
    assert!(is_true(
        &mut b,
        r#"(() => {
          const detail = document.getElementById('detail');
          return detail.textContent.includes('Step 06:') && !detail.querySelector('a[href^="report.html#"]');
        })()"#
    ));
}

#[test]
fn fresh_snapshot_never_reports_ready_after_a_failed_results_load() {
    let w = Work::new("fresh-failed");
    let Some(mut b) = browser(
        &w,
        r#"
        const native = window.fetch.bind(window);
        window.fetch = (url, opts) => /(results|snapshot)\.json$/.test(String(url))
          ? Promise.resolve(new Response('', {status: 503})) : native(url, opts);
        "#,
    ) else {
        return;
    };
    let server = fixture(&w, false);
    b.go(&path(&server)).unwrap();
    assert!(
        wait(
            &mut b,
            "document.documentElement.hasAttribute('data-pgp-status')"
        ),
        "the failed request never settled"
    );
    assert!(
        !is_true(&mut b, READY),
        "a failed results request claimed ready"
    );
}

#[test]
fn fresh_snapshot_reloads_when_a_restarted_server_has_different_content() {
    let w = Work::new("fresh-restart");
    let Some(mut b) = browser(&w, COUNT) else {
        return;
    };
    let first = fixture(&w, false);
    let url = path(&first);
    let port = first.port();
    assert_eq!(get(port, &format!("/runs/{RUN}/results.json")).status, 200);
    b.go(&url).unwrap();
    assert!(wait(&mut b, READY));
    drop(first);
    publication(&w, NEW, "");
    let mut cfg = run_config(&w);
    cfg.port = port;
    let restarted = start(cfg);
    assert!(
        get(restarted.port(), &format!("/runs/{RUN}/results.json"))
            .text()
            .contains(NEW)
    );
    assert!(
        wait(
            &mut b,
            &format!(
                "Number(sessionStorage.r8Navigations) === 2 && {}",
                ready_with(NEW)
            )
        ),
        "the open document did not reload to the restarted server's finding"
    );
}

#[test]
fn fresh_snapshot_bootstraps_if_the_initial_fetch_crosses_a_publication() {
    let w = Work::new("fresh-mid-fetch");
    let script = format!(
        "{COUNT}\n{}",
        r#"
        const counted = window.fetch;
        window.fetch = (url, opts) => {
          if (sessionStorage.r8Navigations === '1' && /(results|snapshot)\.json$/.test(String(url))) {
            return new Promise(resolve => { window.r8Release = () => resolve(counted(url, opts)); });
          }
          return counted(url, opts);
        };
        "#,
    );
    let Some(mut b) = browser(&w, &script) else {
        return;
    };
    let server = fixture(&w, false);
    b.go(&path(&server)).unwrap();
    assert!(
        wait(&mut b, "typeof window.r8Release === 'function'"),
        "initial results request never started"
    );
    assert!(
        !is_true(&mut b, READY),
        "the page claimed ready with results in flight"
    );
    publication(&w, NEW, "step\t07\tplanned\n");
    b.eval("window.r8Release(); true").unwrap();
    assert!(
        wait(
            &mut b,
            &format!(
                "Number(sessionStorage.r8Navigations) === 1 && {} && document.querySelector('g.box[data-step=\"07\"]').dataset.state === 'waiting'",
                ready_with(NEW)
            )
        ),
        "snapshot bootstrap did not render both updates in the first document"
    );
}

#[test]
fn fresh_snapshot_reuses_identical_rendered_content_after_a_rerun() {
    let w = Work::new("fresh-identical");
    let Some(mut b) = browser(&w, COUNT) else {
        return;
    };
    let warm = fixture(&w, false);
    let route = format!("/runs/{RUN}/results.json");
    assert!(get(warm.port(), &route).text().contains(OLD));
    b.go(&path(&warm)).unwrap();
    assert!(wait(&mut b, READY));
    let repeated = TASK
        .replace("ab/000009", "ab/000010")
        .replace("\"attempt\":1", "\"attempt\":2");
    store(
        &w,
        RUN,
        &[
            r#"{"event":"started","runId":"synthetic-rerun"}"#,
            &repeated,
            DONE,
        ],
    );
    publication(&w, OLD, "");
    let cold = start(run_config(&w));
    let warm_body = get(warm.port(), &route).text();
    let cold_body = get(cold.port(), &route).text();
    assert!(
        warm_body.contains(OLD) && cold_body.contains(OLD),
        "warm and cold servers disagreed about an identical publication"
    );
    thread::sleep(POLL);
    assert!(is_true(
        &mut b,
        &format!(
            "sessionStorage.r8Navigations === '1' && {}",
            ready_with(OLD)
        )
    ));
}

#[test]
fn fresh_snapshot_polls_only_while_visible() {
    let w = Work::new("fresh-hidden");
    let script = format!(
        "{COUNT}\n{}",
        r#"
        window.r8Visibility = 'hidden';
        Object.defineProperty(document, 'visibilityState', {get: () => window.r8Visibility});
    "#
    );
    let Some(mut b) = browser(&w, &script) else {
        return;
    };
    let server = fixture(&w, false);
    b.go(&path(&server)).unwrap();
    assert!(wait(&mut b, READY));
    b.eval("window.r8Before = Number(sessionStorage.r8Requests || 0)")
        .unwrap();
    thread::sleep(POLL);
    assert!(
        is_true(
            &mut b,
            "Number(sessionStorage.r8Requests || 0) === window.r8Before"
        ),
        "a hidden document polled"
    );
    b.eval("window.r8Visibility = 'visible'; document.dispatchEvent(new Event('visibilitychange')); true").unwrap();
    assert!(
        wait(
            &mut b,
            "Number(sessionStorage.r8Requests || 0) > window.r8Before"
        ),
        "an active visible document did not resume polling"
    );
}

#[test]
fn fresh_snapshot_never_polls_a_finished_run() {
    let w = Work::new("fresh-finished");
    let Some(mut b) = browser(&w, COUNT) else {
        return;
    };
    let server = fixture(&w, true);
    b.go(&path(&server)).unwrap();
    assert!(wait(&mut b, READY));
    b.eval("window.r8Before = Number(sessionStorage.r8Requests || 0)")
        .unwrap();
    thread::sleep(POLL);
    assert!(
        is_true(
            &mut b,
            "Number(sessionStorage.r8Requests || 0) === window.r8Before"
        ),
        "a finished document polled"
    );
    b.eval("document.dispatchEvent(new Event('visibilitychange')); true")
        .unwrap();
    thread::sleep(POLL);
    assert!(
        is_true(
            &mut b,
            "Number(sessionStorage.r8Requests || 0) === window.r8Before"
        ),
        "visibility restarted a finished poll"
    );
}

#[test]
fn fresh_snapshot_bounds_reload_rate_during_trace_progress() {
    let w = Work::new("fresh-trace-rate");
    let Some(mut b) = browser(&w, COUNT) else {
        return;
    };
    let server = fixture(&w, false);
    b.go(&path(&server)).unwrap();
    assert!(wait(&mut b, &ready_with(OLD)));
    let publishing = Instant::now();
    for seconds in 0..17 {
        write(
            &w.root().join("pipeline_info/trace_browser.txt"),
            &format!(
                "task_id\thash\tnative_id\tname\tstatus\texit\tsubmit\tduration\trealtime\n\
                 21\tab/000021\t1\tPGX:PHARMCAT_PREPROCESS ({RUN})\tCOMPLETED\t0\t2026-01-02 10:07:{seconds:02}.000\t200ms\t200ms\n"
            ),
        );
        thread::sleep(Duration::from_secs(1));
    }
    assert!(
        wait(&mut b, "Number(sessionStorage.r8Navigations) >= 3"),
        "the second trace reload did not arrive"
    );
    assert!(wait(&mut b, READY), "the last reload did not render");
    let triggers = reload_triggers(&mut b);
    let gaps: Vec<_> = triggers.windows(2).map(|p| p[1] - p[0]).collect();
    println!(
        "17 trace publications over {:.2} seconds, {} reloads, trigger gaps (ms) {gaps:.1?}",
        publishing.elapsed().as_secs_f64(),
        triggers.len(),
    );
    assert!(!gaps.is_empty(), "too few reload triggers: {triggers:?}");
    assert!(
        gaps.iter().all(|gap| *gap >= 10_000.0),
        "reloaded too often: {gaps:?}"
    );
}

fn reload_triggers(b: &mut Browser) -> Vec<f64> {
    let Value::Array(values) = b
        .eval("JSON.parse(sessionStorage.reloadTriggers || '[]')")
        .unwrap()
    else {
        panic!("missing reload trigger times");
    };
    values
        .into_iter()
        .map(|value| match value {
            Value::Float(time) => time,
            Value::Int(time) => time as f64,
            _ => panic!("{value:?}"),
        })
        .collect()
}

fn current_run(w: &Work, id: &str) {
    let d = w.root().join(RUN);
    let progress = fs::read_to_string(d.join("logs/run_status.tsv")).unwrap();
    og_summary::publication::start(&d, id).unwrap();
    assert!(og_summary::publication::progress(&d, id, progress).unwrap());
}

fn publish_as(w: &Work, id: &str) -> bool {
    let d = w.root().join(RUN);
    let stage = w.dir.join(format!("stage-{id}"));
    write(
        &stage.join("summary.json"),
        &format!(
            r#"{{"run_id":"{id}","sample":"{RUN}","sections":{{"clinvar":{{"state":"ok","data":{{"hits":[{{"gene":"{OLD}","chrom":"chr1","pos":100,"ref":"A","alt":"G","significance":"Pathogenic","stars":2}}]}}}}}}}}"#
        ),
    );
    write(
        &stage.join(format!("{RUN}_search_index.json")),
        r#"{"terms":{"CURRENTSEARCH":[{"anchor":"clinvar","label":"CURRENTSEARCH"}]}}"#,
    );
    og_summary::publication::report(&d, id, &stage).unwrap()
}

#[test]
fn an_unpublished_rerun_has_no_old_results_in_http_or_chromium() {
    let w = Work::new("unpublished-rerun");
    let Some(mut b) = browser(&w, COUNT) else {
        return;
    };
    let server = fixture(&w, true);
    let route = format!("/runs/{RUN}/snapshot.json");
    current_run(&w, "first-run");
    assert!(publish_as(&w, "first-run"));
    let before = get(server.port(), &route);
    assert!(before.text().contains(OLD));
    current_run(&w, "next-run");
    store(&w, RUN, &[TASK, DONE, FINISHED]);
    let after = get(server.port(), &route);
    assert_eq!(after.status, 200);

    b.go(&path(&server)).unwrap();
    assert!(wait(&mut b, READY));
    let shown = b.eval(CARD).unwrap();
    assert!(
        !after.text().contains(OLD) && !format!("{shown:?}").contains(OLD),
        "HTTP and browser must both withhold the previous finding (HTTP: {}, browser: {shown:?})",
        after.text().contains(OLD)
    );
    assert!(after.text().contains("No results yet for this run"));
    assert!(format!("{shown:?}").contains("No results yet for this run"));

    // The new attempt can publish the same findings without inheriting the old publication.
    assert!(publish_as(&w, "next-run"));
    let republished = get(server.port(), &route);
    assert!(republished.text().contains(OLD));
    assert!(
        republished
            .text()
            .contains(r#""summary_run_id":"next-run""#)
    );
    b.go(&path(&server)).unwrap();
    assert!(wait(&mut b, &ready_with(OLD)));
}

const ACCELERATED: &str = r#"
const realTimeout = window.setTimeout.bind(window);
window.setTimeout = (callback, ms, ...args) => realTimeout(callback, ms === 5000 ? 100 : ms, ...args);
"#;

// Lets a test hold the HEAD polls. r8InFlight counts the polls the server
// is still answering.
const POLL_GATE: &str = r#"
let r8Gate = null;
window.r8InFlight = 0;
window.r8Hold = () => { r8Gate = new Promise(resolve => { window.r8Release = resolve; }); return true; };
const r8Ungated = window.fetch;
window.fetch = async (url, opts) => {
  if (!String(url).endsWith('snapshot.json') || !opts || opts.method !== 'HEAD') return r8Ungated(url, opts);
  if (r8Gate) await r8Gate;
  window.r8InFlight += 1;
  try { return await r8Ungated(url, opts); } finally { window.r8InFlight -= 1; }
};
"#;

#[test]
fn a_hidden_finished_document_bootstraps_from_one_response() {
    let w = Work::new("initial-snapshot-mismatches");
    let script = format!(
        "{COUNT}\n{ACCELERATED}\n{}",
        r#"
        Object.defineProperty(document, 'visibilityState', {get: () => 'hidden'});
        const counted = window.fetch;
        window.fetch = async (url, opts) => {
          const response = await counted(url, opts);
          const fetches = Number(sessionStorage.r8Requests);
          if (!String(url).endsWith('snapshot.json') || fetches > 3) return response;
          const headers = new Headers(response.headers);
          headers.set('ETag', '"' + String(fetches).repeat(64) + '"');
          return new Response(await response.text(), {status: response.status, headers});
        };
        "#,
    );
    let Some(mut b) = browser(&w, &script) else {
        return;
    };
    let server = fixture(&w, true);
    b.go(&path(&server)).unwrap();
    assert!(wait(&mut b, &ready_with(OLD)));
    thread::sleep(Duration::from_millis(450));
    assert_eq!(
        b.eval("Number(sessionStorage.r8Navigations)").unwrap(),
        Value::Int(1),
        "bootstrap mismatch reloaded a hidden, finished page"
    );
    assert!(is_true(
        &mut b,
        "sessionStorage.r8Requests === '1' && document.documentElement.dataset.pgpSnapshot === '1'.repeat(64)"
    ));
}

#[test]
fn repeated_poll_mismatches_allow_only_one_automatic_reload() {
    let w = Work::new("repeat-snapshot-mismatches");
    let script = format!(
        "{COUNT}\n{ACCELERATED}\n{}",
        r#"
        const counted = window.fetch;
        window.fetch = async (url, opts) => {
          const response = await counted(url, opts);
          if (!String(url).endsWith('snapshot.json') || opts.method !== 'HEAD') return response;
          sessionStorage.r9Mismatch = Number(sessionStorage.r9Mismatch || 0) + 1;
          return new Response(null, {headers: {'ETag': '"' + 'a'.repeat(64) + '"', 'X-Run-Active': 'true'}});
        };
        "#,
    );
    let Some(mut b) = browser(&w, &script) else {
        return;
    };
    let server = fixture(&w, false);
    b.go(&path(&server)).unwrap();
    assert!(wait(&mut b, "Number(sessionStorage.r9Mismatch) >= 2"));
    thread::sleep(Duration::from_millis(400));
    assert_eq!(
        b.eval("Number(sessionStorage.r8Navigations)").unwrap(),
        Value::Int(2),
        "more than one automatic reload targeted the same hash"
    );
    assert!(is_true(
        &mut b,
        "document.documentElement.dataset.pgpStatus === 'stale' && document.body.textContent.includes('Results changed. Reload')"
    ));
}

#[test]
fn a_poll_reporting_final_never_navigates() {
    let w = Work::new("finished-snapshot-mismatch");
    let Some(mut b) = browser(&w, &format!("{COUNT}\n{ACCELERATED}\n{POLL_GATE}")) else {
        return;
    };
    let server = fixture(&w, false);
    b.go(&path(&server)).unwrap();
    assert!(wait(&mut b, &ready_with(OLD)));
    // The new finding and the end of the run land in two files. Hold the
    // polls so none reads one file without the other.
    assert!(is_true(&mut b, "window.r8Hold()"));
    assert!(
        wait(&mut b, "window.r8InFlight === 0"),
        "a poll never ended"
    );
    publication(&w, NEW, "");
    store(&w, RUN, &[FINISHED]);
    b.eval("window.r8Release(); true").unwrap();
    thread::sleep(Duration::from_millis(600));
    assert_eq!(
        b.eval("Number(sessionStorage.r8Navigations)").unwrap(),
        Value::Int(1),
        "the finished run triggered a navigation"
    );
    assert!(is_true(
        &mut b,
        "document.documentElement.dataset.pgpStatus === 'stale' && document.body.textContent.includes('Results changed. Reload')"
    ));
}

#[test]
fn chart_object_key_order_does_not_change_the_snapshot_etag() {
    let w = Work::new("snapshot-chart-order");
    let server = fixture(&w, false);
    let route = format!("/runs/{RUN}/snapshot.json");
    let charts = w.root().join(RUN).join(format!("{RUN}_charts.json"));
    write(&charts, r#"{"charts":[],"unused":{"a":1,"b":2}}"#);
    let original = get(server.port(), &route);
    assert!(original.text().contains(r#""unused""#));
    write(&charts, r#"{"unused":{"b":2,"a":1},"charts":[]}"#);
    let reordered = get(server.port(), &route);
    assert_eq!(original.header("etag"), reordered.header("etag"));
}

#[test]
fn a_new_progress_file_cannot_pair_with_an_old_summary() {
    let w = Work::new("publication-progress");
    let Some(mut b) = browser(&w, COUNT) else {
        return;
    };
    let server = fixture(&w, false);
    current_run(&w, "first-run");
    assert!(publish_as(&w, "first-run"));
    let route = format!("/runs/{RUN}/snapshot.json");
    let old = get(server.port(), &route);
    assert!(old.text().contains(OLD));

    // Pause Bash immediately after the write that used to precede the ID transition.
    let status = w.root().join(RUN).join("logs/run_status.tsv");
    write(&status, "meta\tstarted_epoch\t1767348277\nstep\t06\tok\n");
    let current = get(server.port(), &route);
    assert_eq!(current.status, 200);
    b.go(&path(&server)).unwrap();
    assert!(wait(&mut b, READY));
    let mixed_http = current.text().contains("10:04:37Z") && current.text().contains(OLD);
    let mixed_browser = is_true(
        &mut b,
        &format!(
            "window.PGP.state.run.started_utc === '2026-01-02T10:04:37Z' && {CARD}.includes('{OLD}')"
        ),
    );
    assert!(
        !mixed_http && !mixed_browser,
        "new progress and the old finding appeared together"
    );
}

#[test]
fn a_current_summary_cannot_expose_an_older_search_sidecar() {
    let w = Work::new("publication-search");
    let Some(mut b) = browser(&w, COUNT) else {
        return;
    };
    let server = fixture(&w, true);
    current_run(&w, "current-run");
    assert!(publish_as(&w, "current-run"));
    write(
        &w.root().join(RUN).join(format!("{RUN}_search_index.json")),
        r#"{"terms":{"OLDERSEARCH":[{"anchor":"clinvar","label":"OLDERSEARCH"}]}}"#,
    );
    for file in [
        format!("{RUN}_search_index.json"),
        format!("{RUN}%5fsearch_index.json"),
    ] {
        let export = get(server.port(), &format!("/runs/{RUN}/{file}"));
        assert_eq!(export.status, 200);
        assert!(export.text().contains("CURRENTSEARCH"));
        assert!(!export.text().contains("OLDERSEARCH"));
    }
    let response = get(server.port(), &format!("/runs/{RUN}/snapshot.json"));
    assert_eq!(response.status, 200);
    b.go(&path(&server)).unwrap();
    assert!(wait(&mut b, &ready_with(OLD)));
    assert!(
        response.text().contains("CURRENTSEARCH")
            && !response.text().contains("OLDERSEARCH")
            && is_true(
                &mut b,
                "!JSON.stringify(window.PGP.state.plugins.search).includes('OLDERSEARCH')"
            ),
        "the older search index accompanied the current finding"
    );
}

#[test]
fn opting_out_withholds_unfiltered_published_chart_data_on_every_route() {
    let w = Work::new("filtered-publication-charts");
    let server = fixture(&w, true);
    current_run(&w, "current-run");
    let d = w.root().join(RUN);
    let stage = w.dir.join("stage-charts");
    write(
        &stage.join("summary.json"),
        &format!(r#"{{"run_id":"current-run","sample":"{RUN}","sections":{{}}}}"#),
    );
    write(
        &stage.join(format!("{RUN}_charts.json")),
        r#"{"charts":[],"unfiltered_tag":"OLD_SECONDARY_CHART"}"#,
    );
    assert!(og_summary::publication::report(&d, "current-run", &stage).unwrap());
    let chart_url = format!("/runs/{RUN}/{RUN}_charts.json");
    let initial = get(server.port(), &chart_url);
    assert_eq!(initial.status, 200);
    assert!(initial.text().contains("OLD_SECONDARY_CHART"));
    let snapshot_url = format!("/runs/{RUN}/snapshot.json");
    let before = get(server.port(), &snapshot_url);
    assert_eq!(before.status, 200);
    assert!(before.text().contains("OLD_SECONDARY_CHART"));

    write(&d.join(".owngenome-secondary-findings"), "false");
    let direct = get(server.port(), &chart_url);
    let state = get(server.port(), &format!("/runs/{RUN}/state.json"));
    let snapshot = get(server.port(), &snapshot_url);
    assert_eq!(state.status, 200);
    assert_eq!(snapshot.status, 200);
    let state_leaks = state.text().contains("OLD_SECONDARY_CHART");
    let snapshot_leaks = snapshot.text().contains("OLD_SECONDARY_CHART");
    assert!(
        direct.status == 404 && !state_leaks && !snapshot_leaks,
        "old chart after opt-out: file status {}, state contains old data {state_leaks}, snapshot contains old data {snapshot_leaks}",
        direct.status
    );
    assert_ne!(before.header("etag"), snapshot.header("etag"));
    assert!(
        og_summary::publication::Publication::read(&d)
            .unwrap()
            .unwrap()
            .value("charts")
            .is_some()
    );
}

#[test]
fn an_older_publication_cannot_make_current_results_disappear() {
    let w = Work::new("publication-order");
    let Some(mut b) = browser(&w, COUNT) else {
        return;
    };
    let server = fixture(&w, true);
    current_run(&w, "current-run");
    assert!(publish_as(&w, "current-run"));
    let route = format!("/runs/{RUN}/snapshot.json");
    let current = get(server.port(), &route);
    assert!(current.text().contains(OLD));

    // Leave the old writer's compatibility export as a synthetic late write.
    assert!(!publish_as(&w, "previous-run"));
    let d = w.root().join(RUN);
    assert!(
        fs::read_to_string(d.join("summary.json"))
            .unwrap()
            .contains("current-run")
    );
    fs::copy(
        w.dir.join("stage-previous-run/summary.json"),
        d.join("summary.json"),
    )
    .unwrap();
    let next = get(server.port(), &route);
    b.go(&path(&server)).unwrap();
    assert!(wait(&mut b, READY));
    assert!(
        next.text().contains(OLD) && is_true(&mut b, &ready_with(OLD)),
        "a late writer hid the committed current finding"
    );
}

#[test]
fn distinct_etags_share_a_ten_second_reload_window() {
    let w = Work::new("distinct-reload-window");
    let script = format!(
        "{COUNT}\n{ACCELERATED}\n{}",
        r#"
        const counted = window.fetch;
        window.fetch = async (url, opts) => {
          const response = await counted(url, opts);
          if (!String(url).endsWith('snapshot.json') || opts.method !== 'HEAD') return response;
          const count = Number(sessionStorage.r10Changes || 0) + 1;
          sessionStorage.r10Changes = count;
          const next = String(Math.min(count, 3)).repeat(64);
          return new Response(null, {headers: {'ETag': '"' + next + '"', 'X-Run-Active': 'true'}});
        };
        "#,
    );
    let Some(mut b) = browser(&w, &script) else {
        return;
    };
    let server = fixture(&w, false);
    b.go(&path(&server)).unwrap();
    assert!(wait(&mut b, "Number(sessionStorage.r10Changes) >= 3"));
    thread::sleep(Duration::from_millis(250));
    assert_eq!(
        b.eval("Number(sessionStorage.r8Navigations)").unwrap(),
        Value::Int(2),
        "three rapid distinct ETags may cause only one reload"
    );
    assert!(
        b.wait(
            "Number(sessionStorage.r8Navigations) === 3",
            Duration::from_secs(12)
        )
        .is_some(),
        "the latest change did not reload after the window"
    );
    let triggers = reload_triggers(&mut b);
    let [first, second] = triggers.as_slice() else {
        panic!("expected two reload triggers, got {triggers:?}");
    };
    let gap = second - first;
    assert!(gap >= 10_000.0, "reloads triggered {gap:.1} ms apart");
}
