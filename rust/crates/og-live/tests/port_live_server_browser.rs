//! The live run page served by `og live serve`, in a headless Chrome
//! (og-browser; skipped without Chrome, except in CI): the step map, a
//! snapshot reload after a stored message, report anchors and the site's policy.

#[path = "port_live_server_util.rs"]
mod util;

use og_browser::{Browser, Value, chrome_or_skip};
use std::time::Duration;
use util::*;

fn text(v: Option<Value>) -> String {
    match v {
        Some(Value::Str(s)) => s,
        Some(Value::Int(n)) => n.to_string(),
        Some(Value::Bool(b)) => b.to_string(),
        _ => String::new(),
    }
}

fn box_state(b: &mut Browser, step: &str) -> String {
    text(b.eval(&format!("(function(){{var g=document.querySelector('g.box[data-step=\"{step}\"]');return g?g.dataset.state:'';}})()")).ok())
}

#[test]
fn the_run_page_draws_steps_from_a_fresh_document() {
    let Some(chrome) = chrome_or_skip("load the live run page") else {
        return;
    };
    let w = Work::new("browser");
    make_root(&w);
    let ev = fixture_events();
    store(&w, RUN, &ev.iter().map(String::as_str).collect::<Vec<_>>());
    store(
        &w,
        RUN,
        &[
            r#"{"event": "process_completed", "utcTime": "2026-01-02T10:06:30Z", "trace": {"task_id": 9, "name": "CLINICAL:CLINVAR_SCREEN (DEMO-001)", "process": "CLINICAL:CLINVAR_SCREEN", "tag": "DEMO-001", "status": "COMPLETED", "exit": 0, "start": 1767348360000, "complete": 1767348390000}}"#,
            r#"{"event": "pgp_step", "step": "06", "state": "ok", "utcTime": "2026-01-02T10:06:40Z"}"#,
        ],
    );
    let srv = start(config(&w));
    let base = format!("http://127.0.0.1:{}", srv.port());
    let mut b = Browser::launch(&chrome, &w.dir.join("chrome")).unwrap();
    let wait = |b: &mut Browser, expr: &str, secs: u64| b.wait(expr, Duration::from_secs(secs));

    b.go(&format!("{base}/runs/{RUN}/")).unwrap();
    let ready = wait(
        &mut b,
        "document.documentElement.dataset.pgpStatus === 'ready'",
        30,
    );
    assert!(
        ready.is_some(),
        "the run page did not load: {}",
        text(
            b.eval("location.href + ' ' + document.documentElement.outerHTML.slice(0, 600)")
                .ok()
        )
    );
    let n = text(
        b.eval("document.querySelectorAll('#map g.box').length")
            .ok(),
    );
    assert!(n.parse::<usize>().is_ok_and(|n| n >= 4), "boxes: {n}");
    assert_eq!(box_state(&mut b, "06"), "done");

    // A stored message produces a new document.
    b.eval("window.previousDocument = true").unwrap();
    assert_eq!(box_state(&mut b, "07"), "waiting");
    store(
        &w,
        RUN,
        &[
            r#"{"event": "process_started", "utcTime": "2026-01-02T10:07:00Z", "trace": {"task_id": 20, "name": "PGX:PHARMCAT_PREPROCESS (DEMO-001)", "process": "PGX:PHARMCAT_PREPROCESS", "tag": "DEMO-001", "status": "RUNNING", "start": 1767348420000}}"#,
        ],
    );
    let after = wait(
        &mut b,
        "document.querySelector('g.box[data-step=\"07\"]').dataset.state === 'running' && 'running'",
        10,
    );
    assert_eq!(text(after), "running", "07 did not repaint");

    assert_eq!(
        b.eval("typeof window.previousDocument").unwrap(),
        Value::Str("undefined".into())
    );

    // A box's detail: its tasks, and a link to each section's report anchor.
    b.eval("document.querySelector('g.box[data-step=\"11\"]').dispatchEvent(new MouseEvent('click', {bubbles: true})); true").unwrap();
    let detail = text(wait(
        &mut b,
        "document.getElementById('detail').textContent.indexOf('Step 11') >= 0 && document.getElementById('detail').textContent",
        20,
    ));
    assert!(detail.contains("ROH"), "{detail}");
    b.eval("document.querySelector('g.box[data-step=\"06\"]').dispatchEvent(new MouseEvent('click', {bubbles: true})); true").unwrap();
    let links = text(wait(
        &mut b,
        "document.getElementById('detail').textContent.indexOf('Step 06') >= 0 && \
         Array.from(document.querySelectorAll('#detail a')).map(function (a) { return a.getAttribute('href'); }).join(' ')",
        20,
    ));
    assert!(
        links.contains("report.html#clinvar") && links.contains("report.html#carrier-list"),
        "{links}"
    );
    let blocked = text(
        b.eval("document.documentElement.dataset.pgpBlocked || ''")
            .ok(),
    );
    assert_eq!(blocked, "", "the policy blocked what the page needed");
    let errors = b.page_errors();
    assert!(errors.is_empty(), "page errors: {errors:?}");
}

/// What the hook below keeps of the page: the person plugin as person.js
/// registers it, and the last state it was given.
const KEEP_PERSON: &str = "(function () {
  var real;
  Object.defineProperty(window, 'PGP', { configurable: true, get: function () { return real; }, set: function (v) {
    var reg = v.register;
    v.register = function (p) {
      if (p && p.name === 'person') {
        window.__person = p;
        var on = p.onState;
        p.onState = function (s) { window.__state = s; return on.apply(this, arguments); };
      }
      return reg.apply(this, arguments);
    };
    real = v;
  } });
}());";

#[test]
fn the_report_reads_a_state_without_a_step_list_and_an_older_finding_link() {
    let Some(chrome) = chrome_or_skip("load the live report and a finding page") else {
        return;
    };
    let w = Work::new("browser-report");
    make_root(&w);
    write(
        &w.root().join(RUN).join("summary.json"),
        r#"{"databases": {}, "sections": {
          "clinical": {"state": "ok", "step": "23", "data": {"variants": 1, "acmg_sf": {
            "version": "ACMG SF v3.3", "genes_on_list": 84, "high_impact_checked": false,
            "high_impact": [], "clinvar_hits": [{"gene": "BRCA1", "variant": "chr17:43057100 C>T",
              "genotype": "het", "significance": "Pathogenic", "stars": 3, "low_confidence": false,
              "rule": "All P and LP"}]}}},
          "cpsr": {"state": "ok", "step": "17", "data": {"plp": [{"gene": "BRCA1",
            "variant": "17:43057100 C>T", "final": "Pathogenic", "clinvar": "Pathogenic",
            "low_confidence": false}]}}}}"#,
    );
    let ev = fixture_events();
    store(&w, RUN, &ev.iter().map(String::as_str).collect::<Vec<_>>());
    store(
        &w,
        RUN,
        &[
            r#"{"event": "process_completed", "utcTime": "2026-01-02T10:06:30Z", "trace": {"task_id": 9, "name": "CLINICAL:CLINVAR_SCREEN (DEMO-001)", "process": "CLINICAL:CLINVAR_SCREEN", "tag": "DEMO-001", "status": "COMPLETED", "exit": 0, "start": 1767348360000, "complete": 1767348390000}}"#,
            r#"{"event": "process_completed", "utcTime": "2026-01-02T10:17:30Z", "trace": {"task_id": 31, "name": "CLINICAL:CPSR (DEMO-001)", "process": "CLINICAL:CPSR", "tag": "DEMO-001", "status": "COMPLETED", "exit": 0, "start": 1767348960000, "complete": 1767349050000}}"#,
            r#"{"event": "process_completed", "utcTime": "2026-01-02T10:19:00Z", "trace": {"task_id": 32, "name": "CLINICAL:CLINICAL_FILTER (DEMO-001)", "process": "CLINICAL:CLINICAL_FILTER", "tag": "DEMO-001", "status": "COMPLETED", "exit": 0, "start": 1767349080000, "complete": 1767349140000}}"#,
        ],
    );
    let mut c = config(&w);
    c.results = Some(og_live::results::FNS);
    let srv = start(c);
    let base = format!("http://127.0.0.1:{}", srv.port());
    let mut b = Browser::launch(&chrome, &w.dir.join("chrome")).unwrap();
    let wait = |b: &mut Browser, expr: &str, secs: u64| b.wait(expr, Duration::from_secs(secs));
    let hook = format!(r#"{{"source": {}}}"#, og_browser::js_str(KEEP_PERSON));
    b.call(
        "Page.addScriptToEvaluateOnNewDocument",
        pycompat::json::loads(&hook).unwrap(),
    )
    .unwrap();

    // 1. A state whose steps is an object, not a list, draws as one with
    // no steps: no exception.
    b.go(&format!("{base}/runs/{RUN}/")).unwrap();
    let ready = wait(
        &mut b,
        "document.documentElement.dataset.pgpStatus === 'ready' && window.__person && window.__state && 'ready'",
        30,
    );
    assert_eq!(text(ready), "ready", "the report page did not load");
    let got = text(
        b.eval(
            "(function () { try { window.__person.onState(Object.assign({}, window.__state, \
             { steps: { '06': { step: '06', state: 'done' } } })); return 'drawn'; } \
             catch (e) { return 'threw: ' + e.message; } }())",
        )
        .ok(),
    );
    assert_eq!(got, "drawn");
    std::thread::sleep(Duration::from_secs(1));
    let errors = b.page_errors();
    assert!(errors.is_empty(), "{errors:?}");

    // 2. The CPSR finding's link from while step 23 waited opens the finding
    // once step 23 is done and the SF card presents it.
    b.go(&format!(
        "{base}/runs/{RUN}/finding/cpsr-brca1-17-43057100-c-t/"
    ))
    .unwrap();
    let back = text(wait(
        &mut b,
        "document.documentElement.dataset.pgpStatus === 'ready' && \
         (document.querySelector('a.back') || {}).getAttribute && document.querySelector('a.back').getAttribute('href')",
        30,
    ));
    assert!(
        back.ends_with("#f/variant-17-43057100-c-t"),
        "{back} {}",
        text(
            b.eval("document.querySelector('main') && document.querySelector('main').textContent")
                .ok()
        )
    );
    let main = text(b.eval("document.querySelector('main').textContent").ok());
    assert!(
        !main.contains("not in the results of this run now"),
        "{main}"
    );
    let errors = b.page_errors();
    assert!(errors.is_empty(), "{errors:?}");
}

#[test]
fn repeat_gauges_flag_review_and_action_rows() {
    let Some(chrome) = chrome_or_skip("check repeat gauge attention") else {
        return;
    };
    let w = Work::new("repeat-gauge");
    let run = make_root(&w).join(RUN);
    write(
        &run.join("summary.json"),
        r#"{"databases":{},"sections":{
          "expansions":{"state":"ok","step":"09","data":{"records":4,"stranger":true,"intermediate":[],"unsized":[],"loci":[
            {"locus":"LOCUS1","sizing":"sized","repeat_count":"17/20","status":"normal,normal"},
            {"locus":"LOCUS2","sizing":"sized","repeat_count":"22","clinical_status":"normal","status":"normal"},
            {"locus":"LOCUS3","sizing":"sized","repeat_count":"30/55","clinical_status":"review","status":"normal,pre_mutation"},
            {"locus":"LOCUS4","sizing":"sized","repeat_count":"10/55","clinical_status":"action","status":"normal,full_mutation"}
          ]}}
        }}"#,
    );
    write(
        &run.join("logs/run_status.tsv"),
        "meta\tstarted_epoch\t1767347940\nstep\t09\tok\n",
    );
    let mut c = config(&w);
    c.results = Some(og_live::results::FNS);
    let srv = start(c);
    let mut b = Browser::launch(&chrome, &w.dir.join("chrome")).unwrap();
    b.call(
        "Emulation.setDeviceMetricsOverride",
        pycompat::json::loads(
            r#"{"width":1400,"height":900,"deviceScaleFactor":1,"mobile":false}"#,
        )
        .unwrap(),
    )
    .unwrap();
    b.go(&format!("http://127.0.0.1:{}/runs/{RUN}/", srv.port()))
        .unwrap();
    let rows = b.wait(
        r#"(() => {
          const rows = document.querySelectorAll('#card-expansions [data-widget="str"] .w-row');
          if (rows.length !== 4) return false;
          return Array.from(rows, row => [
            row.querySelector('.w-name').textContent,
            row.querySelector('.w-extra').textContent,
            row.classList.contains('w-attn')
          ].join('|')).join('\n');
        })()"#,
        Duration::from_secs(30),
    );
    assert!(
        rows.is_some(),
        "repeat gauge rows not drawn: {:?}; results: {}",
        b.eval("[location.href, document.documentElement.dataset, document.querySelector('#card-expansions')?.textContent, document.querySelectorAll('[data-widget]').length]"),
        get(srv.port(), &format!("/runs/{RUN}/results.json"))
            .text()
            .chars()
            .take(3000)
            .collect::<String>()
    );
    assert_eq!(
        text(rows),
        "LOCUS1|normal,normal|false\n\
         LOCUS2|within the usual size range (Stranger: normal)|false\n\
         LOCUS3|clinical follow-up (Stranger: normal,pre_mutation)|true\n\
         LOCUS4|expanded repeat for clinical confirmation (Stranger: normal,full_mutation)|true"
    );
    let errors = b.page_errors();
    assert!(errors.is_empty(), "{errors:?}");
}
