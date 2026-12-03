use og_setup::install::{self, Mode, Run, Vars, base};
use std::collections::BTreeMap;
use std::path::Path;

#[test]
fn full_setup_modes_are_dispatched_to_rust() {
    let vars = |_: &str| None;
    let version = |_: &str| String::new();
    for (args, mode) in [
        (vec!["/tmp/data"], Mode::Full),
        (vec!["--no-clinical-data", "/tmp/data"], Mode::NoClinical),
        (vec!["--refresh", "clinvar", "/tmp/data"], Mode::Refresh),
        (vec!["--everything", "/tmp/data"], Mode::Everything),
        (
            vec!["--strchive-data", "/tmp/data"],
            Mode::OptIn("strchive-data".into()),
        ),
    ] {
        let args = args.into_iter().map(String::from).collect::<Vec<_>>();
        let parsed = install::parse(&args, &vars, &version, "./scripts/setup.sh").unwrap();
        assert_eq!(parsed.mode, mode);
        assert!(install::ported(parsed.mode.key()));
    }
}

#[test]
fn missing_engine_stops_before_installing_reference_or_clinvar() {
    let vars = Vars::from_map(BTreeMap::from([(
        "CONTAINER_ENGINE".into(),
        "/dev/null/nonexistent-engine".into(),
    )]));
    let mut out = Vec::new();
    let mut err = Vec::new();
    let run = Run::new(
        Path::new(env!("CARGO_MANIFEST_DIR")),
        vars,
        "./scripts/setup.sh",
        "/dev/null/should-not-create",
        false,
        &mut err,
    )
    .unwrap();
    for key in [install::DEFAULT_RUN, "no-clinical-data", "refresh"] {
        out.clear();
        assert_eq!(base::run(key, &run, &mut out, &mut err), Some(1));
        let out = String::from_utf8_lossy(&out);
        assert!(out.contains("ERROR: Docker is not installed."));
        assert!(!out.contains("=== Phase 1:"));
        assert!(!out.contains("=== Refreshing ClinVar ==="));
    }
    assert!(err.is_empty());
}
