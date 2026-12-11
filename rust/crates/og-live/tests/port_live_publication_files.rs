//! The report and its links must come from the same run publication.

#[path = "port_live_server_util.rs"]
mod util;

use og_summary::publication;
use std::fs;
use util::{RUN, Work, config, get, make_root, start, write};

#[test]
fn attachment_allowlist_follows_the_published_report() {
    let work = Work::new("publication-attachments");
    let root = make_root(&work);
    let sample = root.join(RUN);
    let srv = start(config(&work));
    let fetch = |name| get(srv.port(), &format!("/runs/{RUN}/{name}"));
    let old_file = "cpsr/old.html";
    let new_file = "cpsr/new.html";
    let old_html = format!("<p>old report</p><a href=\"{old_file}\">CPSR</a>");
    let export = sample.join(format!("{RUN}_report.html"));
    write(&export, &old_html);
    write(&sample.join(old_file), "old attachment");
    assert_eq!(fetch("report.html").status, 200);
    assert_eq!(fetch(old_file).status, 200);

    // A new attempt may replace output files before rendering its report.
    publication::start(&sample, "current").unwrap();
    write(&sample.join(old_file), "new output at the old path");
    assert_eq!(fetch("report.html").status, 404);
    assert_eq!(fetch(old_file).status, 404);

    let stage = work.dir.join("report-stage");
    let current_html = format!("<p>current report</p><a href=\"{new_file}\">CPSR</a>");
    write(
        &stage.join("summary.json"),
        r#"{"run_id":"current","sections":{}}"#,
    );
    write(&stage.join(format!("{RUN}_report.html")), &current_html);
    write(&sample.join(new_file), "current attachment");
    assert!(publication::report(&sample, "current", &stage).unwrap());
    // A stale export must not override a valid committed report.
    write(&export, &old_html);
    assert!(fetch("report.html").text().contains("current report"));
    assert_eq!(fetch(old_file).status, 404);
    assert_eq!(fetch(new_file).text(), "current attachment");

    fs::write(sample.join(".owngenome-secondary-findings"), "false\n").unwrap();
    assert_eq!(fetch("report.html").status, 409);
    assert_eq!(fetch(new_file).status, 404);
}

#[test]
fn closing_an_output_snapshot_keeps_the_legacy_preference_record() {
    let work = Work::new("publication-finish-snapshot");
    let root = make_root(&work);
    let sample = root.join(RUN);
    let status = sample.join("logs/run_status.tsv");
    let old_status = "meta\tcpsr_secondary_findings\tfalse\n";
    write(&status, old_status);
    publication::start(&sample, "current").unwrap();
    let args = [
        "finish",
        sample.to_str().unwrap(),
        "current",
        "2026-01-02 10:06:40 UTC",
        "--snapshot-only",
    ]
    .map(str::to_owned);
    let (mut out, mut err) = (Vec::new(), Vec::new());
    assert_eq!(publication::cli(&args, &mut out, &mut err), 0, "{err:?}");
    assert_eq!(fs::read_to_string(&status).unwrap(), old_status);
    let snapshot = publication::Publication::read(&sample).unwrap().unwrap();
    assert_eq!(snapshot.run_id(), "current");
    assert!(
        snapshot.text("progress").unwrap().contains("finished_utc"),
        "the output snapshot must stop reporting an active run"
    );
    assert!(snapshot.text("html").is_none());
}
