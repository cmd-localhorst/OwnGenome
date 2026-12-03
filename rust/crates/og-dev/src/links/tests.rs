use super::probe::{Config, Method, classify};
use super::*;
use std::collections::{BTreeSet, HashMap};
use std::sync::Mutex;
use std::time::{Duration, Instant};

const HOST: &str = "https://fixture.test";
const REPO: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../..");

fn test_config() -> Config {
    Config {
        retry_delay: Duration::ZERO,
        ..Config::default()
    }
}

fn write_fixture(root: &Path, path: &str, text: &str) {
    smoke::put(root, path, text).unwrap();
}

fn table(root: &Path, rows: &str) {
    let header = og_setup::fetch::COLUMNS.join("|");
    write_fixture(
        root,
        og_setup::fetch::TABLE,
        &format!("{header}\n{rows}").replace('|', "\t"),
    );
}

fn render(report: &Report) -> (u8, String) {
    let mut stdout = Vec::new();
    let status = report.write(&mut stdout).unwrap();
    (status, String::from_utf8(stdout).unwrap())
}

#[test]
fn github_smoke_recovers_after_503_or_429() {
    for transient in [503, 429] {
        let calls = Mutex::new(HashMap::<String, usize>::new());
        let request = move |url: &str, method, _: Duration| {
            let mut calls = calls.lock().unwrap();
            let count = calls.entry(url.to_owned()).or_default();
            *count += 1;
            let status = if url.contains("192.0.2.1") {
                return Ok(Err("timed out".into()));
            } else if *count <= 2 {
                assert_eq!(
                    method,
                    if *count == 1 {
                        Method::Head
                    } else {
                        Method::Range
                    }
                );
                transient
            } else if url.contains("no-such-file") {
                assert_eq!(*count, 3);
                404
            } else {
                assert_eq!(*count, 3);
                200
            };
            Ok(Ok(status))
        };
        let mut out = Vec::new();
        assert_eq!(smoke::run(&mut out, &test_config(), &request).unwrap(), 0);
        assert!(String::from_utf8(out).unwrap().contains("SELF-TEST OK"));
    }
}

#[test]
fn persistent_github_503_names_the_outage_and_stops_after_three_attempts() {
    let requests = Mutex::new(HashMap::<String, Vec<Method>>::new());
    let request = {
        let requests = &requests;
        move |url: &str, method, _: Duration| {
            requests
                .lock()
                .unwrap()
                .entry(url.to_owned())
                .or_default()
                .push(method);
            Ok(Ok(503))
        }
    };
    let mut out = Vec::new();
    assert_eq!(smoke::run(&mut out, &test_config(), &request).unwrap(), 1);
    let out = String::from_utf8(out).unwrap();
    assert!(out.contains("SELF-TEST FAIL: github.com answered 503 "));
    assert!(out.contains("after its allowed attempts: that is an outage at github.com"));
    assert!(!out.contains("SELF-TEST OK"));
    assert_eq!(
        requests.into_inner().unwrap()["https://github.com/GeiserX/OwnGenome/blob/main/LICENSE"],
        [Method::Head, Method::Range, Method::Range]
    );
}

#[test]
fn table_only_changes_preserve_url_paths_and_freshness_scope() {
    let tree = Scratch::new().unwrap();
    let root = &tree.0;
    table(root, "ok|setup|1|files/ok||https://fixture.test/ok|||||-\n");
    write_fixture(
        root,
        "versions.env",
        "TABLE_RELEASE=\"42\"\nTABLE_PUNCT=\"https://fixture.test/folder/../end.\"\nTABLE_CHECKSUM=\"0123456789abcdef\"\nTOKEN=\"substituted\"\n",
    );

    write_fixture(
        root,
        "scripts/fetch.sh",
        "fetch https://fixture.test/from-script\n",
    );
    write_fixture(
        root,
        "docs/install.md",
        "outside https://fixture.test/ignored\n~~~sh\nfetch https://fixture.test/from-fence\n~~~\n",
    );
    smoke::commit(root).unwrap();
    table(
        root,
        concat!(
            "ok|setup|1|files/ok||https://fixture.test/ok|||||-\n",
            "punct|setup|1|files/punct||${TABLE_PUNCT}|sha256|$TABLE_CHECKSUM|||-\n",
            "encoded|setup|1|files/encoded||https://fixture.test/no-such-file%20data|||||-\n",
            "default|setup|1|files/default||${CHECK_LINKS_TEST_UNSET:-https://fixture.test/no-such-file-default}|||||-\n",
            "release|setup|1|files/release||https://fixture.test/release${TABLE_RELEASE}/file|md5|https://fixture.test/release${TABLE_RELEASE}/MD5SUMS|||-\n",
            "runtime|setup|1|files/runtime||https://fixture.test/runtime-%s|||||-\n",
            "literal|setup|1|files/literal||https://fixture.test/literal/$TOKEN|||||-\n",
        ),
    );
    let inventory = inventory::scan(root).unwrap();
    for (tail, location) in [
        ("from-script", "scripts/fetch.sh:1"),
        ("from-fence", "docs/install.md:3"),
        ("ok", "assets/data-sources.tsv:2"),
    ] {
        assert_eq!(inventory[&format!("{HOST}/{tail}")], [location]);
    }
    assert!(!inventory.contains_key(&format!("{HOST}/ignored")));

    let called = Mutex::new(Vec::new());
    let request = {
        let called = &called;
        move |url: &str, _, _| {
            called.lock().unwrap().push(url.to_owned());
            Ok(Ok(
                if url.contains("no-such-file") || url.ends_with("$TOKEN") {
                    404
                } else {
                    200
                },
            ))
        }
    };
    let report = check(
        root,
        Some("HEAD"),
        &Outages::default(),
        &test_config(),
        &request,
    )
    .unwrap();
    let (status, output) = render(&report);
    assert_eq!(status, 1);
    assert!(
        output.contains(
            "Checked 6 download URLs that are new since HEAD (3 unchanged, not requested)."
        )
    );
    assert!(output.contains(
        "| 404 | https://fixture.test/no-such-file%20data | assets/data-sources.tsv:4 |"
    ));
    assert!(output.contains(
        "| 404 | https://fixture.test/no-such-file-default | assets/data-sources.tsv:5 |"
    ));
    assert!(
        output
            .contains("| 404 | https://fixture.test/literal/$TOKEN | assets/data-sources.tsv:8 |")
    );
    assert!(output.contains("`https://fixture.test/runtime-%s`"));
    assert_eq!(
        called.into_inner().unwrap(),
        [
            "https://fixture.test/folder/../end.",
            "https://fixture.test/no-such-file%20data",
            "https://fixture.test/no-such-file-default",
            "https://fixture.test/release42/file",
            "https://fixture.test/release42/MD5SUMS",
            "https://fixture.test/literal/$TOKEN",
        ]
    );

    let base = git(root, &["rev-parse", "HEAD"]);
    smoke::commit(root).unwrap();
    let output = workflow_step(root, "id: scope")
        .envs([
            ("EVENT", "pull_request"),
            ("BASE", base.trim()),
            ("HEAD_SHA", "HEAD"),
        ])
        .output()
        .unwrap();
    assert!(output.status.success(), "{output:?}");
    assert_eq!(read(&root.join("status")).unwrap(), "run=true\n");
}

#[test]
fn full_tree_inventory_matches_setup_for_every_row_part_and_field() {
    use og_setup::fetch::{Ctx, Sources, TABLE};
    let root = Path::new(REPO);
    let inventory = inventory::scan(root).unwrap();
    let setup = Ctx::from_env(root).unwrap();
    let source = Sources::read(root).unwrap();
    let mut expected = BTreeSet::new();
    for row in source.rows.values() {
        for part in row
            .parts
            .iter()
            .map(|s| Some(s.as_str()))
            .chain(row.parts.is_empty().then_some(None))
        {
            let url = setup.url(row, part).unwrap();
            let value = if row.value.starts_with('@') {
                String::new()
            } else {
                setup.value(&source, row, part).unwrap()
            };
            for url in [url, value] {
                if url.starts_with("http://") || url.starts_with("https://") {
                    expected.insert((url, format!("{TABLE}:{}", row.line)));
                }
            }
        }
    }
    let actual: BTreeSet<_> = inventory
        .into_iter()
        .flat_map(|(url, locations)| {
            locations
                .into_iter()
                .filter(|location| location.starts_with(TABLE))
                .map(move |location| (url.clone(), location))
        })
        .collect();
    assert!(!expected.is_empty());
    assert_eq!(actual, expected);
}

#[test]
fn unresolved_table_pin_names_its_field_even_with_healthy_links() {
    let tree = Scratch::new().unwrap();
    table(
        &tree.0,
        concat!(
            "ok|setup|1|files/ok||https://fixture.test/ok|||||-\n",
            "bad|setup|1|files/bad||${UNKNOWN_LINK_CHECK_PIN}|||||-\n",
        ),
    );
    let error = check(
        &tree.0,
        None,
        &Outages::default(),
        &test_config(),
        &never_probe,
    )
    .unwrap_err();
    assert!(error.contains("assets/data-sources.tsv:3: cannot resolve url for bad"));
}

#[test]
fn head_falls_back_to_range_but_404_and_410_fail_on_the_first_response() {
    for (first, next, expected) in [
        (503, 206, 206),
        (405, 200, 200),
        (404, 200, 404),
        (410, 200, 410),
    ] {
        let calls = Mutex::new(Vec::new());
        let result = probe::probe(
            HOST,
            &test_config(),
            Instant::now() + Duration::from_secs(10),
            &|_, method, _| {
                calls.lock().unwrap().push(method);
                Ok(Ok(if method == Method::Head { first } else { next }))
            },
        );
        assert_eq!(result, Ok(expected));
        let calls = calls.into_inner().unwrap();
        if matches!(first, 404 | 410) {
            assert_eq!(calls, [Method::Head]);
        } else {
            assert_eq!(calls, [Method::Head, Method::Range]);
        }
    }
}

#[test]
fn timeout_retries_once_and_range_is_hard_limited() {
    for (first, next, result, methods) in [
        ("000", "200", Ok(200), vec![Method::Head, Method::Head]),
        (
            "000",
            "000",
            Err("timed out".to_owned()),
            vec![Method::Head, Method::Head],
        ),
        (
            "405",
            "200",
            Err("timed out".to_owned()),
            vec![Method::Head, Method::Range, Method::Range],
        ),
    ] {
        let called = Mutex::new(Vec::new());
        let config = Config {
            request_timeout: Duration::from_secs(1),
            ..test_config()
        };
        let status = probe::probe(
            HOST,
            &config,
            Instant::now() + Duration::from_secs(20),
            &|url, method, limit| {
                assert_eq!(limit, Duration::from_secs(1));
                let mut called = called.lock().unwrap();
                let initial = called.is_empty();
                called.push(method);
                let code = if initial { first } else { next };
                let exit = if code == "000" || (first == "405" && !initial) {
                    28
                } else {
                    0
                };
                classify(url, method, exit, &format!("{code}\t{url}\t0\t"))
            },
        );
        assert_eq!(status, result);
        assert_eq!(called.into_inner().unwrap(), methods);
    }
}

#[test]
fn batch_timeout_reports_every_unstarted_url() {
    let before = "https://fixture.test/slow-first".to_owned();
    let later = "https://fixture.test/never-started".to_owned();
    let urls = [
        (before.clone(), "a:1".into()),
        (later.clone(), "a:2".into()),
    ]
    .into_iter()
    .collect();
    let config = Config {
        batch_timeout: Duration::from_millis(150),
        ..test_config()
    };
    let calls = Mutex::new(Vec::new());
    let rows = probe::all(&urls, &config, &|url, _, limit| {
        calls.lock().unwrap().push(url.to_owned());
        assert!(limit <= config.batch_timeout);
        std::thread::sleep(limit + Duration::from_millis(2));
        Ok(Err("timed out".into()))
    })
    .unwrap();
    assert_eq!(
        rows,
        [
            (later.as_str(), "a:2", Err("batch budget exhausted".into())),
            (before.as_str(), "a:1", Err("timed out".into())),
        ]
    );
    assert_eq!(calls.into_inner().unwrap(), [before]);
}

#[test]
fn curl_distinguishes_range_caps_from_a_reset_or_stalled_body() {
    let output = |message: &str| format!("200\t{HOST}\t1\t{message}");
    assert_eq!(
        classify(HOST, Method::Range, 63, &output("")).unwrap(),
        Ok(200)
    );
    assert_eq!(
        classify(
            HOST,
            Method::Range,
            56,
            &output("Exceeded the maximum allowed file size (1) with 1 bytes")
        )
        .unwrap(),
        Ok(200)
    );
    assert_eq!(
        classify(
            HOST,
            Method::Range,
            56,
            &output("Recv failure: Connection reset by peer")
        )
        .unwrap(),
        Ok(0)
    );
    assert_eq!(
        classify(HOST, Method::Range, 28, &output("")).unwrap(),
        Err("timed out".into())
    );
    assert_eq!(
        classify(HOST, Method::Head, 28, &format!("410\t{HOST}\t0\t")).unwrap(),
        Ok(410)
    );
}

#[test]
fn final_homepages_fail_without_leaking_query_or_credentials() {
    for target in [
        "https://fixture.test/",
        "https://another.test/",
        "http://user:secret@another.test/?q=synthetic#f",
    ] {
        let result = classify(
            "https://fixture.test/deep",
            Method::Head,
            0,
            &format!("200\t{target}\t0\t"),
        )
        .unwrap();
        let reason = result.unwrap_err();
        assert!(reason.starts_with("homepage redirect to "));
        assert!(!reason.contains("secret") && !reason.contains("synthetic"));
    }
    for (original, final_url) in [
        (HOST, HOST),
        (
            "https://fixture.test/deep",
            "https://another.test/files/replacement",
        ),
    ] {
        assert_eq!(
            classify(original, Method::Head, 0, &format!("200\t{final_url}\t0\t")).unwrap(),
            Ok(200)
        );
    }
}

#[test]
fn dated_outages_probe_exact_status_note_recovery_and_report_expiry_with_other_failures() {
    let tree = Scratch::new().unwrap();
    let root = &tree.0;
    write_fixture(
        root,
        "scripts/links.sh",
        concat!(
            "fetch https://fixture.test/outage\nfetch https://fixture.test/no-such-file\n",
            "fetch https://fixture.test/gone\nfetch https://fixture.test/persistent-503\nfetch https://fixture.test/healthy\n"
        ),
    );
    for (expiry, code, status, note) in [
        ("2099-01-01", 502, 1, "Temporary upstream outages"),
        (
            "2099-01-01",
            200,
            1,
            "Exception no longer needed, remove it.",
        ),
        (
            "2099-01-01",
            404,
            1,
            "| 404 | https://fixture.test/outage |",
        ),
        (
            "2026-11-29",
            200,
            1,
            "outage exception expired on 2026-11-29 UTC",
        ),
        (
            "2000-01-01",
            502,
            1,
            "| 502 | https://fixture.test/outage |",
        ),
    ] {
        let time = "2026-11-29";
        let list = parse_outages(
            &format!("{expiry}\t502\t{HOST}/outage\tfixture evidence"),
            root,
            time,
        )
        .unwrap();
        let calls = Mutex::new(HashMap::<String, usize>::new());
        let report = check(root, None, &list, &test_config(), &|url, _, _| {
            *calls.lock().unwrap().entry(url.to_owned()).or_default() += 1;
            Ok(Ok(match url.rsplit('/').next().unwrap() {
                "no-such-file" => 404,
                "gone" => 410,
                "persistent-503" => 503,
                "outage" => code,
                _ => 200,
            }))
        })
        .unwrap();
        let (rc, text) = render(&report);
        assert_eq!(rc, status);
        assert!(text.contains(note), "{text}");
        for row in [
            "| 404 | https://fixture.test/no-such-file |",
            "| 410 | https://fixture.test/gone |",
            "| 503 | https://fixture.test/persistent-503 |",
        ] {
            assert!(text.contains(row), "{text}");
        }
        assert!(text.contains(&format!(
            "{} of 5 answered successfully.",
            1 + usize::from(code == 200)
        )));
        assert_eq!(
            text.contains("Temporary upstream outages"),
            expiry > time && code == 502
        );
        assert_eq!(
            text.contains("Exception no longer needed"),
            expiry > time && code == 200
        );
        assert_eq!(
            calls.into_inner().unwrap()["https://fixture.test/outage"],
            if code == 502 { 3 } else { 1 }
        );
    }

    write_fixture(
        root,
        "scripts/links.sh",
        "fetch https://fixture.test/outage\n",
    );
    let active = parse_outages(
        &format!("2099-01-01\t502\t{HOST}/outage\tfixture evidence\n"),
        root,
        "2026-11-29",
    )
    .unwrap();
    for code in [200, 502] {
        assert_eq!(
            render(
                &check(root, None, &active, &test_config(), &move |_, _, _| Ok(Ok(
                    code
                )))
                .unwrap()
            )
            .0,
            0
        );
    }
}

fn never_probe(_: &str, _: Method, _: Duration) -> Result<std::result::Result<u16, String>> {
    panic!("a failed scan or unchanged tree tried to probe a URL");
}

#[test]
fn incomplete_source_discovery_and_source_reads_fail_before_probing() {
    let tree = Scratch::new().unwrap();
    let root = &tree.0;
    write_fixture(
        root,
        "docs/install.md",
        "~~~sh\nfetch https://fixture.test/ok\n~~~\n",
    );
    write_fixture(root, "scripts", "not a directory");
    let error = check(
        root,
        None,
        &Outages::default(),
        &test_config(),
        &never_probe,
    )
    .unwrap_err();
    assert!(error.contains("could not scan sources") && error.contains("could not enumerate"));

    fs::remove_file(root.join("scripts")).unwrap();
    write_fixture(root, "scripts/a.sh", "fetch https://fixture.test/ok\n");
    write_fixture(
        root,
        "scripts/b.sh",
        "fetch https://fixture.test/no-such-file\n",
    );
    let path = root.join("scripts/b.sh");
    fs::write(&path, b"fetch https://fixture.test/no-such-file\n\xff").unwrap();
    let error = check(
        root,
        None,
        &Outages::default(),
        &test_config(),
        &never_probe,
    )
    .unwrap_err();
    assert!(error.contains("could not scan sources") && error.contains("scripts/b.sh"));

    fs::remove_file(path).unwrap();
    fs::create_dir_all(root.join("assets/data-sources.tsv")).unwrap();
    let error = check(
        root,
        None,
        &Outages::default(),
        &test_config(),
        &never_probe,
    )
    .unwrap_err();
    assert!(error.contains("could not scan sources") && error.contains("assets/data-sources.tsv"));
}

#[test]
fn base_read_or_pin_fault_never_becomes_a_zero_url_count() {
    let tree = Scratch::new().unwrap();
    let root = &tree.0;
    write_fixture(
        root,
        "scripts/links.sh",
        "fetch https://fixture.test/no-such-file\n",
    );
    fs::write(
        root.join("scripts/links.sh"),
        b"fetch https://fixture.test/old\n\xff",
    )
    .unwrap();
    smoke::commit(root).unwrap();
    write_fixture(
        root,
        "scripts/links.sh",
        "fetch https://fixture.test/no-such-file\n",
    );
    let error = check(
        root,
        Some("HEAD"),
        &Outages::default(),
        &test_config(),
        &never_probe,
    )
    .unwrap_err();
    assert!(error.contains("could not scan sources in HEAD") && error.contains("scripts/links.sh"));
    let error = check(
        root,
        Some("no-such-ref"),
        &Outages::default(),
        &test_config(),
        &never_probe,
    )
    .unwrap_err();
    assert!(error.contains("could not read the tree of no-such-ref"));

    fs::create_dir(root.join("versions.env")).unwrap();
    let error = check(
        root,
        None,
        &Outages::default(),
        &test_config(),
        &never_probe,
    )
    .unwrap_err();
    assert!(error.contains("could not scan sources") && error.contains("versions.env"));
    fs::remove_dir(root.join("versions.env")).unwrap();

    smoke::commit(root).unwrap();
    let report = check(
        root,
        Some("HEAD"),
        &Outages::default(),
        &test_config(),
        &never_probe,
    )
    .unwrap();
    assert_eq!(
        render(&report),
        (
            0,
            "No new or changed download URL since HEAD (1 unchanged, not requested).\n".to_owned()
        )
    );
}

#[test]
fn invalid_probe_result_cannot_drop_failure_rows_or_change_counts() {
    let tree = Scratch::new().unwrap();
    write_fixture(
        &tree.0,
        "scripts/links.sh",
        concat!(
            "fetch https://fixture.test/404\nfetch https://fixture.test/200\n",
            "fetch https://fixture.test/503\nfetch https://fixture.test/410\n",
            "fetch https://fixture.test/bad-result\nfetch https://placeholder.invalid/%s\n"
        ),
    );
    let report = check(
        &tree.0,
        None,
        &Outages::default(),
        &test_config(),
        &|url, method, _| {
            let code = url.rsplit('/').next().unwrap();
            classify(url, method, 0, &format!("{code}\t{url}\t0\t"))
        },
    )
    .unwrap();
    let (status, text) = render(&report);
    assert_eq!(status, 1);
    assert!(text.contains("1 of 5 answered successfully."));
    assert!(text.contains("4 of 5 failed."));
    assert!(text.contains("hold a run-time value: 1"));
    assert_eq!(
        report
            .failures
            .iter()
            .map(|row| row.reason.as_str())
            .collect::<Vec<_>>(),
        [
            "404",
            "410",
            "503",
            "could not read curl result (exit 0): expected an HTTP status"
        ]
    );
}

#[test]
fn outage_read_errors_are_not_end_of_file() {
    let tree = Scratch::new().unwrap();
    let file = tree.0.join("outages.tsv");
    fs::create_dir(&file).unwrap();
    assert!(
        read_outages(&file)
            .unwrap_err()
            .contains("could not read outage exceptions")
    );
    fs::remove_dir(&file).unwrap();
    fs::write(
        &file,
        b"2099-01-01\t502\thttps://fixture.test/outage\tfixture evidence\n\xff",
    )
    .unwrap();
    assert!(
        read_outages(&file)
            .unwrap_err()
            .contains("could not read outage exceptions")
    );
}

#[test]
fn empty_tree_smoke_requires_the_expected_failure_and_propagates_read_errors() {
    let tree = Scratch::new().unwrap();
    let root = &tree.0;
    let report = check(
        root,
        None,
        &Outages::default(),
        &test_config(),
        &never_probe,
    );
    assert!(smoke::is_empty_control(&report, root).unwrap());
    assert_eq!(render(&report.unwrap()).0, 1);
    fs::create_dir(root.join("versions.env")).unwrap();
    let error = check(
        root,
        None,
        &Outages::default(),
        &test_config(),
        &never_probe,
    );
    assert!(
        smoke::is_empty_control(&error, root)
            .unwrap_err()
            .contains("could not run the empty-tree smoke control")
    );
}

#[test]
fn report_writer_failure_is_diagnosed() {
    struct Fails;
    impl Write for Fails {
        fn write(&mut self, _: &[u8]) -> std::io::Result<usize> {
            Err(std::io::Error::other("injected result write failure"))
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    let report = Report {
        intro: "Checked 1 download URLs\n".into(),
        ..Report::default()
    };
    assert!(
        report
            .write(&mut Fails)
            .unwrap_err()
            .contains("could not write link report")
    );
}

#[test]
fn curl_handles_a_real_http_404_from_the_stub_server() {
    use std::net::TcpListener;
    let listener = TcpListener::bind("127.0.0.1:0").unwrap();
    listener.set_nonblocking(true).unwrap();
    let host = listener.local_addr().unwrap();
    let worker = std::thread::spawn(move || {
        let deadline = Instant::now() + Duration::from_secs(4);
        loop {
            match listener.accept() {
                Ok((stream, _)) => {
                    stream.set_nonblocking(false).unwrap();
                    stream
                        .set_read_timeout(Some(Duration::from_secs(1)))
                        .unwrap();
                    crate::stub_http::handle_test_connection(stream, "/not-found=404").unwrap();
                    break;
                }
                Err(e) if e.kind() == io::ErrorKind::WouldBlock && Instant::now() < deadline => {
                    std::thread::sleep(Duration::from_millis(5));
                }
                Err(e) => panic!("no test connection: {e}"),
            }
        }
    });
    let url = format!("http://{host}/not-found");
    assert_eq!(
        probe::curl(&url, Method::Head, Duration::from_secs(2)).unwrap(),
        Ok(404)
    );
    worker.join().unwrap();
}

fn git(root: &Path, args: &[&str]) -> String {
    let output = command_output(
        Command::new("git").arg("-C").arg(root).args(args),
        "git fixture",
    )
    .unwrap();
    String::from_utf8(output.stdout).unwrap()
}

fn workflow_step(root: &Path, marker: &str) -> Command {
    let yaml = include_str!("../../../../../.github/workflows/freshness.yml");
    let (_, step) = yaml.split_once(marker).unwrap();
    let (_, block) = step.split_once("        run: |\n").unwrap();
    let mut code = block
        .lines()
        .take_while(|line| line.starts_with("          "))
        .map(|line| &line[10..])
        .collect::<Vec<_>>()
        .join("\n");
    // GitHub substitutes this expression before invoking Bash.
    code = code.replace("${{ github.repository }}", "fixture/example");
    assert!(code.starts_with("set -euo pipefail\n"), "{marker}");
    let mut command = Command::new("bash");
    command
        .current_dir(root)
        .args(["-c", &code])
        .env("GITHUB_STEP_SUMMARY", root.join("summary"))
        .env("GITHUB_OUTPUT", root.join("status"))
        .env("RUNNER_TEMP", root);
    command
}

fn executable(root: &Path, path: &str, text: &str) {
    use std::os::unix::fs::PermissionsExt;
    write_fixture(root, path, &format!("#!/bin/bash\n{text}"));
    fs::set_permissions(root.join(path), fs::Permissions::from_mode(0o755)).unwrap();
}

fn test_path(root: &Path) -> std::ffi::OsString {
    let current = std::env::var_os("PATH").unwrap();
    std::env::join_paths(std::iter::once(root.join("bin")).chain(std::env::split_paths(&current)))
        .unwrap()
}

#[test]
fn workflow_scope_only_accepts_a_real_grep_no_match() {
    let tree = Scratch::new().unwrap();
    let root = &tree.0;
    smoke::commit(root).unwrap();
    let run = |marker| {
        let mut command = workflow_step(root, marker);
        command.envs([
            ("EVENT", "pull_request"),
            ("BASE", "HEAD"),
            ("HEAD_SHA", "HEAD"),
            ("BASES", "HEAD"),
        ]);
        command
    };
    let output = run("id: scope").output().unwrap();
    assert!(output.status.success(), "{output:?}");
    assert_eq!(read(&root.join("status")).unwrap(), "run=false\n");

    executable(root, "bin/grep", "exit 2\n");
    for marker in ["id: scope", "id: changed"] {
        fs::write(root.join("status"), "").unwrap();
        let output = run(marker).env("PATH", test_path(root)).output().unwrap();
        assert_eq!(output.status.code(), Some(2), "{output:?}");
        let error = String::from_utf8(output.stderr).unwrap();
        assert!(error.contains("grep exited 2"), "{error}");
        assert_eq!(read(&root.join("status")).unwrap(), "");
    }
}

#[test]
fn workflow_clock_errors_fail_without_hiding_the_scheduled_report() {
    let tree = Scratch::new().unwrap();
    let root = &tree.0;
    executable(root, "bin/date", "exit 2\n");
    executable(root, "bin/gh", "printf '2026-11-01T00:00:00Z\\n'\n");
    for (marker, diagnostic) in [
        (
            "name: Every download URL this pull request adds answers",
            "could not read the clock for the link-check deadline",
        ),
        (
            "name: Keep the schedule alive",
            "could not read the dates for the freshness keepalive",
        ),
    ] {
        let output = workflow_step(root, marker)
            .envs([("BASES", "HEAD"), ("REPO", "fixture/example")])
            .env("PATH", test_path(root))
            .output()
            .unwrap();
        assert_eq!(output.status.code(), Some(1), "{output:?}");
        assert!(
            String::from_utf8(output.stderr)
                .unwrap()
                .contains(diagnostic)
        );
    }
    make_report_commands(root, "printf 'LINK REPORT\\n'\n");
    let output = workflow_step(root, "id: checks")
        .env("RUN_URL", "https://fixture.test/run")
        .env("PATH", test_path(root))
        .output()
        .unwrap();
    assert!(output.status.success(), "{output:?}");
    assert!(
        String::from_utf8(output.stderr)
            .unwrap()
            .contains("could not read the Freshness report date")
    );
    let report = read(&root.join("body.md")).unwrap();
    for text in [
        "date unavailable",
        "PIN REPORT",
        "LINK REPORT",
        "PGS REPORT",
    ] {
        assert!(report.contains(text), "{report}");
    }
    assert_eq!(read(&root.join("status")).unwrap(), "rc=1\n");
}

fn make_report_commands(root: &Path, links: &str) {
    executable(
        root,
        "rust/target/release/og",
        &format!(
            r#"
case "$2" in
  links)
{links}
    ;;
  freshness)
    case "$3" in
      --out) printf 'PIN REPORT\n' > "$4" ;;
      --update-issue) cp "$4" "$RUNNER_TEMP/issue.md" ;;
      *) exit 2 ;;
    esac
    ;;
  *) exit 2 ;;
esac
"#
        ),
    );
    executable(
        root,
        "scripts/ci/check-pgs-labels.sh",
        "printf 'PGS REPORT\\n'\n",
    );
}

#[test]
fn scheduled_workflow_publishes_expiry_and_all_link_failures_before_failing() {
    let tree = Scratch::new().unwrap();
    let root = &tree.0;
    write_fixture(
        root,
        "scripts/download.sh",
        concat!(
            "fetch https://fixture.test/404\nfetch https://fixture.test/410\n",
            "fetch https://fixture.test/503\nfetch https://fixture.test/200\n",
        ),
    );
    let outages = parse_outages(
        "2000-01-01\t502\thttps://fixture.test/200\tfixture evidence\n",
        root,
        "2026-11-29",
    )
    .unwrap();
    let report = check(root, None, &outages, &test_config(), &|url, _, _| {
        Ok(Ok(url.rsplit('/').next().unwrap().parse().unwrap()))
    })
    .unwrap();
    let (status, text) = render(&report);
    assert_eq!(status, 1);
    write_fixture(root, "fixture-links.md", &text);
    make_report_commands(root, "cat fixture-links.md\nexit 1\n");

    let output = workflow_step(root, "id: checks")
        .env("RUN_URL", "https://fixture.test/run")
        .output()
        .unwrap();
    assert!(output.status.success(), "{output:?}");
    let summary = read(&root.join("summary")).unwrap();
    assert!(summary.contains(&text), "{summary}");
    assert!(summary.contains("PIN REPORT"));
    assert!(summary.contains("PGS REPORT"));
    assert!(summary.contains("outage exception list |"));
    assert!(summary.contains("1 of 4 answered successfully."));
    assert_eq!(read(&root.join("status")).unwrap(), "rc=1\n");

    assert!(
        workflow_step(root, "name: Create or edit the one freshness issue")
            .status()
            .unwrap()
            .success()
    );
    assert_eq!(read(&root.join("issue.md")).unwrap(), summary);
    assert_eq!(
        workflow_step(root, "name: Fail when a check needs attention")
            .output()
            .unwrap()
            .status
            .code(),
        Some(1)
    );

    let yaml = include_str!("../../../../../.github/workflows/freshness.yml");
    let report_header = yaml
        .split_once("\n  report:\n")
        .unwrap()
        .1
        .split_once("    steps:")
        .unwrap()
        .0;
    assert!(!report_header.contains("needs:"));
}

#[test]
fn scheduled_workflow_publishes_other_sections_when_the_link_report_is_unreadable() {
    let tree = Scratch::new().unwrap();
    let root = &tree.0;
    make_report_commands(root, "printf 'LINK REPORT\\n'\n");
    executable(
        root,
        "bin/cat",
        "case \"$1\" in */links.md) exit 2;; esac\nexec /bin/cat \"$@\"\n",
    );
    let output = workflow_step(root, "id: checks")
        .env("RUN_URL", "https://fixture.test/run")
        .env("PATH", test_path(root))
        .output()
        .unwrap();
    assert!(output.status.success(), "{output:?}");
    let summary = read(&root.join("summary")).unwrap();
    for text in [
        "PIN REPORT",
        "ERROR: could not read the download links report",
        "PGS REPORT",
    ] {
        assert!(summary.contains(text), "{summary}");
    }
    assert_eq!(read(&root.join("status")).unwrap(), "rc=1\n");
}

#[test]
fn inventory_sorts_full_paths_in_c_order() {
    let tree = Scratch::new().unwrap();
    write_fixture(
        &tree.0,
        "scripts/foo/bar.sh",
        "fetch https://fixture.test/nested\nfetch https://fixture.test/shared\n",
    );
    write_fixture(
        &tree.0,
        "scripts/foo-bar.sh",
        "fetch https://fixture.test/sibling\nfetch https://fixture.test/shared\n",
    );
    let mut out = Vec::new();
    let status = run(&["--list".into(), tree.0.display().to_string()], &mut out).unwrap();
    assert_eq!(status, 0);
    assert_eq!(
        String::from_utf8(out).unwrap(),
        concat!(
            "https://fixture.test/sibling\tscripts/foo-bar.sh:1\n",
            "https://fixture.test/shared\tscripts/foo-bar.sh:2, scripts/foo/bar.sh:2\n",
            "https://fixture.test/nested\tscripts/foo/bar.sh:1\n",
        ),
    );
}

#[test]
fn batch_deadline_dispatches_ten_groups_in_hostname_order() {
    // Bash sorts discovery slot 10 ahead of slot 2, so put host 9 in slot 10.
    let urls: IndexMap<_, _> = (1..=8)
        .chain([10, 9])
        .map(|n| (format!("https://host{n}.test/file"), format!("a:{n}")))
        .collect();
    let config = Config {
        jobs: 1,
        batch_timeout: Duration::from_millis(400),
        ..test_config()
    };
    let calls = Mutex::new(Vec::new());
    let results = probe::all(&urls, &config, &|url, _, limit| {
        calls.lock().unwrap().push(url.to_owned());
        if url == "https://host2.test/file" {
            std::thread::sleep(limit);
            return Ok(Err("timed out".into()));
        }
        Ok(Ok(if url == "https://host10.test/file" {
            404
        } else {
            200
        }))
    })
    .unwrap();
    assert_eq!(
        calls.into_inner().unwrap(),
        [
            "https://host1.test/file",
            "https://host10.test/file",
            "https://host2.test/file",
        ],
    );
    assert_eq!(results.len(), 10);
    assert_eq!(results[0].2, Ok(200));
    assert_eq!(results[1].2, Ok(404));
    assert_eq!(
        results[2].2.as_ref().map_err(String::as_str),
        Err("timed out")
    );
    assert!(
        results[3..]
            .iter()
            .all(|(_, _, status)| status.as_ref().map_err(String::as_str)
                == Err("batch budget exhausted"))
    );
}

#[test]
fn local_smoke_self_test_passes_through_curl_without_github() {
    let mut out = Vec::new();
    let status = smoke::run_local(&mut out, &test_config()).unwrap();
    let rendered = String::from_utf8(out).unwrap();
    assert_eq!(status, 0, "local smoke self-test failed:\n{rendered}");
    assert!(rendered.contains("SELF-TEST OK"), "{rendered}");
}

#[test]
fn stub_returning_503_reproduces_outage_and_since_failure() {
    let stub = smoke::LocalStub::start(|_| Some(503)).unwrap();
    let dead = smoke::LocalStub::start(|_| None).unwrap();
    let port = stub.port();
    let dead_port = dead.port();
    let request = move |url: &str, method: Method, timeout: Duration| {
        if let Some(rest) = url.strip_prefix("https://github.com/") {
            probe::curl(&format!("http://127.0.0.1:{port}/{rest}"), method, timeout)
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
    let mut out = Vec::new();
    let status = smoke::run(&mut out, &test_config(), &request).unwrap();
    let rendered = String::from_utf8(out).unwrap();
    assert_eq!(
        status, 1,
        "expected 503 stub to fail smoke::run:\n{rendered}"
    );
    assert!(
        rendered.contains("SELF-TEST FAIL: github.com answered 503 "),
        "{rendered}"
    );
    assert!(
        rendered.contains("SELF-TEST FAIL: --since did not request exactly the added URL"),
        "{rendered}"
    );
}
