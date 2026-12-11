#[path = "port_live_server_util.rs"]
mod util;

use og_live::{plugins::ResultsFns, results, state::dumps};
use og_summary::collect::{Group, Input, post::collect};
use og_summary::{publication, secondary_findings};
use pycompat::json::Value;
use std::fs;
use std::path::Path;
use util::*;

const HIDDEN: &str = "19:11088300-11089418";
const VISIBLE: &str = "chr19:11088302-11089417";
const SPAN_MARKER: &str = r#"<meta name="owngenome-annotsv-spans-filtered" content="true">"#;

fn save_generation(w: &Work, dir: &Path, opted_in: bool, stale: bool, committed: bool) {
    let preference = dir.join(secondary_findings::PREFERENCE);
    write(
        &preference,
        if opted_in || stale {
            "true\n"
        } else {
            "false\n"
        },
    );
    write(
        &dir.join(format!("annotsv/{RUN}_sv_class4_5_checked.tsv")),
        concat!(
            "ID\tSV_chrom\tSV_start\tSV_end\tSV_type\tACMG_class\tCaller\tGene_name\tExon_edge\tPopulation_AF\tCommon\n",
            "HIDDEN\t19\t11088300\t11089418\tDEL\t4\tmanta\t\tno\t\tno\n",
            "VISIBLE\tchr19\t11088302\t11089417\tDEL\t4\tmanta\t\tno\t\tno\n",
        ),
    );
    let Value::Object(mut summary) = collect(&Input {
        sample: RUN.into(),
        sample_dir: dir.to_str().unwrap().into(),
        declared_sex: None,
        assets: repo().join("assets").to_str().unwrap().into(),
        group: Group::All,
        tables: repo().join("bin").to_str().unwrap().into(),
    })
    .unwrap() else {
        panic!("expected a collected summary object");
    };
    if stale {
        summary.insert(secondary_findings::FIELD.into(), Value::Bool(false));
    }
    write(&preference, if opted_in { "true\n" } else { "false\n" });
    let generation = if committed {
        w.dir.join("stage")
    } else {
        dir.to_owned()
    };
    let id = "synthetic-annotsv-generation";
    summary.insert("run_id".into(), Value::Str(id.into()));
    write(
        &generation.join("summary.json"),
        &dumps(&Value::Object(summary)),
    );
    let place = if stale || opted_in { HIDDEN } else { VISIBLE };
    let current_legacy = !committed && !opted_in && !stale;
    let proof = if current_legacy {
        r#","annotsv_spans_filtered":true"#
    } else {
        ""
    };
    let value = format!(r#"{{"secondary_findings":false{proof},"locus":"{place}"}}"#);
    write(&generation.join(format!("{RUN}_charts.json")), &value);
    write(&generation.join(format!("{RUN}_search_index.json")), &value);
    write(
        &generation.join(format!("{RUN}_report.html")),
        &format!(
            "{}\n{}\n<p>{place}</p>\n",
            secondary_findings::REPORT_MARKER,
            if current_legacy { SPAN_MARKER } else { "" },
        ),
    );
    if committed {
        let status = fs::read_to_string(dir.join("logs/run_status.tsv")).unwrap();
        publication::start(dir, id).unwrap();
        assert!(publication::progress(dir, id, status).unwrap());
        assert!(publication::report(dir, id, &generation).unwrap());
        // A committed generation must use its own summary, not the loose export.
        write(
            &dir.join("summary.json"),
            r#"{"secondary_findings":false,"sections":{}}"#,
        );
    }
}

fn check_artifacts(committed: bool) {
    let w = Work::new("annotsv-report-artifacts");
    let dir = make_root(&w).join(RUN);
    let status = dir.join("logs/run_status.tsv");
    let progress = fs::read_to_string(&status).unwrap();
    write(&status, &format!("{progress}step\t05\tok\n"));
    let mut cfg = config(&w);
    cfg.results = Some(ResultsFns {
        build: results::build_with_steps,
        overview: results::overview,
    });
    let srv = start(cfg);
    let fetch = |part: &str| get(srv.port(), &format!("/runs/{RUN}/{part}"));
    let mut failures = Vec::new();
    for (label, opted_in, stale) in [
        ("old opted-out", false, true),
        ("current filtered", false, false),
        ("opted-in", true, false),
    ] {
        save_generation(&w, &dir, opted_in, stale, committed);
        let place = if opted_in { HIDDEN } else { VISIBLE };
        let report = fetch("report.html");
        let alias = fetch(&format!("{RUN}_report.html"));
        let charts = fetch(&format!("{RUN}_charts.json"));
        let search = fetch(&format!("{RUN}_search_index.json"));
        let snapshot = fetch("snapshot.json");
        let state = fetch("state.json");
        let results = fetch("results.json");
        let landing = fetch("");
        let pending = secondary_findings::REPORT_PENDING;
        let controls = if stale {
            [
                (
                    "report pending",
                    report.status == 409 && report.text().contains(pending),
                ),
                ("report alias denied", alias.status == 409),
                ("charts withheld", charts.status == 404),
                ("search withheld", search.status == 404),
                (
                    "snapshot safe",
                    snapshot.status == 200
                        && snapshot.text().contains(pending)
                        && !snapshot.text().contains(HIDDEN),
                ),
                (
                    "state safe",
                    state.status == 200
                        && state.text().contains(pending)
                        && !state.text().contains(HIDDEN),
                ),
                (
                    "landing pending",
                    landing.status == 200 && landing.text().contains(pending),
                ),
            ]
        } else {
            [
                (
                    "report retained",
                    report.status == 200 && report.text().contains(place),
                ),
                (
                    "report alias",
                    opted_in || (alias.status == 200 && alias.text().contains(place)),
                ),
                (
                    "charts retained",
                    charts.status == 200 && charts.text().contains(place),
                ),
                (
                    "search retained",
                    search.status == 200 && search.text().contains(place),
                ),
                (
                    "snapshot retained",
                    snapshot.status == 200
                        && snapshot.text().contains(place)
                        && !snapshot.text().contains(pending),
                ),
                (
                    "state ready",
                    state.status == 200 && !state.text().contains(pending),
                ),
                (
                    "landing ready",
                    landing.status == 200 && !landing.text().contains(pending),
                ),
            ]
        };
        for (surface, okay) in controls {
            if !okay {
                failures.push(format!("{label}: {surface}"));
            }
        }
        if results.status != 200
            || !results.text().contains(VISIBLE)
            || results.text().contains(HIDDEN) != opted_in
        {
            failures.push(format!("{label}: results.json"));
        }
        if committed && snapshot.text().contains("\"report_available\":true") == stale {
            failures.push(format!("{label}: committed snapshot report availability"));
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
}

#[test]
fn legacy_annotsv_artifacts_follow_saved_summary_visibility() {
    check_artifacts(false);
}

#[test]
fn published_annotsv_artifacts_follow_committed_summary_visibility() {
    check_artifacts(true);
}

#[test]
fn old_filtered_summary_is_pruned_by_the_live_and_report_clis() {
    let w = Work::new("annotsv-cli-visibility");
    let dir = make_root(&w).join(RUN);
    let path = dir.join("summary.json");
    let html = w.dir.join("report.html");
    let mut failures = Vec::new();
    for (label, opted_in, stale) in [
        ("old opted-out", false, true),
        ("current filtered", false, false),
        ("opted-in", true, false),
    ] {
        save_generation(&w, &dir, opted_in, stale, false);
        let mut out = Vec::new();
        let mut err = Vec::new();
        assert_eq!(
            results::cli(
                &["--summary".into(), path.to_str().unwrap().into()],
                &mut out,
                &mut err
            ),
            0,
            "{err:?}",
        );
        let live = String::from_utf8(out).unwrap();
        if !live.contains(VISIBLE) || live.contains(HIDDEN) != opted_in {
            failures.push(format!("{label}: live results CLI"));
        }
        assert_eq!(
            og_render::render::cli(
                &[
                    "--summary".into(),
                    path.to_str().unwrap().into(),
                    "--out".into(),
                    html.to_str().unwrap().into(),
                ],
                &mut Vec::new(),
                &mut err
            ),
            0,
            "{err:?}",
        );
        let report = fs::read_to_string(&html).unwrap();
        if !report.contains(VISIBLE) || report.contains(HIDDEN) != opted_in {
            failures.push(format!("{label}: report render CLI"));
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
}

#[test]
fn legacy_opted_out_artifacts_require_independent_span_provenance() {
    let w = Work::new("annotsv-legacy-artifact-provenance");
    let dir = make_root(&w).join(RUN);
    let summary = dir.join("summary.json");
    let preference = dir.join(secondary_findings::PREFERENCE);
    save_generation(&w, &dir, false, false, false);
    let clean = fs::read_to_string(&summary).unwrap();
    let mut cfg = config(&w);
    cfg.results = Some(ResultsFns {
        build: results::build_with_steps,
        overview: results::overview,
    });
    let srv = start(cfg);
    let fetch = |part: &str| get(srv.port(), &format!("/runs/{RUN}/{part}"));
    let html = format!("{RUN}_report.html");
    let charts = format!("{RUN}_charts.json");
    let search = format!("{RUN}_search_index.json");
    let old_page = format!(
        "{}\n<p>{HIDDEN}</p>\n<a href=\"attachment.txt\">Text</a><a href=\"pages/\">Pages</a>\n",
        secondary_findings::REPORT_MARKER,
    );
    let old_json = format!(r#"{{"secondary_findings":false,"locus":"{HIDDEN}"}}"#);
    write(&dir.join(&html), &old_page);
    write(&dir.join(&charts), &old_json);
    write(&dir.join(&search), &old_json);
    write(&dir.join("attachment.txt"), HIDDEN);
    write(&dir.join("pages/one.html"), &format!("<p>{HIDDEN}</p>"));

    let mut failures = Vec::new();
    for (label, replacement) in [
        ("clean replacement", Some(clean.as_str())),
        ("missing summary", None),
        ("unreadable summary", Some("{")),
        (
            "refused summary",
            Some(r#"{"secondary_findings":true,"sections":{}}"#),
        ),
    ] {
        if let Some(value) = replacement {
            write(&summary, value);
        } else {
            fs::remove_file(&summary).unwrap();
        }
        for part in [
            "report.html",
            &html,
            &charts,
            &search,
            "attachment.txt",
            "pages/",
            "pages/one.html",
        ] {
            let answer = fetch(part);
            let expected = if part == "report.html" || part == html {
                409
            } else {
                404
            };
            if answer.status != expected || answer.text().contains(HIDDEN) {
                failures.push(format!("{label}: {part} returned {}", answer.status));
            }
        }
        for part in ["", "state.json", "snapshot.json"] {
            let answer = fetch(part);
            if answer.status != 200
                || !answer.text().contains(secondary_findings::REPORT_PENDING)
                || answer.text().contains(HIDDEN)
                || answer.text().contains(&charts)
                || answer.text().contains(&search)
            {
                failures.push(format!(
                    "{label}: {part} exposed an artifact or missed pending"
                ));
            }
        }
        for (file, bytes) in [
            (&html, &old_page),
            (&charts, &old_json),
            (&search, &old_json),
        ] {
            assert_eq!(
                fs::read(dir.join(file)).unwrap(),
                bytes.as_bytes(),
                "{label}: {file}"
            );
        }
    }

    write(&preference, "true\n");
    for part in [
        "report.html",
        &charts,
        &search,
        "attachment.txt",
        "pages/one.html",
    ] {
        let answer = fetch(part);
        assert_eq!(answer.status, 200, "{part}");
        assert!(answer.text().contains(HIDDEN), "{part}");
    }
    assert_eq!(fetch("pages/").status, 302);

    write(&preference, "false\n");
    write(&summary, &clean);
    let mut err = Vec::new();
    assert_eq!(
        og_render::render::cli(
            &[
                "--summary".into(),
                summary.to_str().unwrap().into(),
                "--out".into(),
                dir.join(&html).to_str().unwrap().into(),
                "--charts-json".into(),
                dir.join(&charts).to_str().unwrap().into(),
                "--search-index".into(),
                dir.join(&search).to_str().unwrap().into(),
            ],
            &mut Vec::new(),
            &mut err,
        ),
        0,
        "{err:?}"
    );
    let answer = fetch("report.html");
    assert_eq!(answer.status, 200);
    assert!(answer.text().contains(VISIBLE));
    if !answer.text().contains(SPAN_MARKER) {
        failures.push("current renderer omitted the HTML provenance marker".into());
    }
    for part in [&charts, &search] {
        let answer = fetch(part);
        assert_eq!(answer.status, 200, "{part}");
        if !matches!(answer.json(), Value::Object(fields)
            if fields.get("annotsv_spans_filtered") == Some(&Value::Bool(true)))
        {
            failures.push(format!("current renderer omitted {part} provenance"));
        }
    }
    fs::remove_file(&summary).unwrap();
    let snapshot = fetch("snapshot.json");
    assert_eq!(snapshot.status, 200);
    assert!(!snapshot.text().contains(secondary_findings::REPORT_PENDING));

    // A marked report and search sidecar cannot authorize an old chart.
    write(&dir.join(&charts), &old_json);
    if fetch(&charts).status != 404
        || fetch(&search).status != 200
        || fetch("report.html").status != 200
        || fetch("snapshot.json").text().contains(HIDDEN)
        || fetch("state.json").text().contains(&charts)
    {
        failures.push("mixed artifact provenance".into());
    }
    assert!(failures.is_empty(), "{failures:#?}");
}
