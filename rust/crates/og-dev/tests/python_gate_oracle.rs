use og_dev::python_gate::scan_text;
use pycompat::json::{Value, loads};

// Main's observed findings on the 38 cases in the gate regression corpus.
// The detached Rust literal duplicates its constructor, so both represent
// one use. Keep the raw count and the explicit duplicate in the fixture.
const CORPUS: &str = include_str!("../../../../tests/rust/vectors/python-gate-main.json");

#[test]
fn the_gate_preserves_mains_detections() {
    preserves_mains_detections(CORPUS, 38);
}

#[test]
fn the_gate_preserves_mains_review_three_detections() {
    let corpus = include_str!("../../../../tests/rust/vectors/python-gate-review3.json");
    preserves_mains_detections(corpus, 39);
}

fn preserves_mains_detections(source: &str, case_count: usize) {
    let Value::Object(corpus) = loads(source).unwrap() else {
        panic!("expected an object with the recorded main detections");
    };
    let Value::Array(cases) = &corpus["cases"] else {
        panic!("expected recorded detection cases");
    };
    assert_eq!(cases.len(), case_count);

    let mut lost = Vec::new();
    for case in cases {
        let Value::Array(row) = case else {
            panic!("expected a case row");
        };
        let [
            Value::Str(path),
            Value::Int(recorded),
            Value::Int(duplicates),
            Value::Str(source),
        ] = row.as_slice()
        else {
            panic!("expected a path, main detection count, duplicate count, and source");
        };
        let mut minimum = usize::try_from(recorded - duplicates).unwrap();
        // Both old scanners missed the substitution after an ambiguous comment.
        if path == "shell/18-case-comment.sh" {
            minimum = 1;
        }
        let actual = scan_text(path, source).len();
        if actual < minimum {
            lost.push(format!(
                "{path}: main detected {minimum} uses, head detected {actual}"
            ));
        }
    }
    assert!(
        lost.is_empty(),
        "Lost main detections:\n{}",
        lost.join("\n")
    );
}

const HEREDOCS: &str = include_str!("../../../../tests/rust/vectors/gate-heredocs-review7.json");

#[test]
fn the_gate_preserves_recheck_seven_heredoc_detections() {
    preserves_mains_detections(HEREDOCS, 8);
}

#[test]
fn a_reviewed_rust_shift_is_covered_by_the_file_count() {
    use og_dev::python_gate::check;
    use std::{fs, process::Command};

    let Value::Object(corpus) = loads(HEREDOCS).unwrap() else {
        panic!("expected an object with the shift fixture");
    };
    let Value::Str(source) = &corpus["accepted_shift"] else {
        panic!("expected the Rust shift fixture");
    };

    let root = std::env::temp_dir().join(format!("og-gate-shift-{}", std::process::id()));
    fs::create_dir(&root).unwrap();
    assert!(
        Command::new("git")
            .args(["init", "-q"])
            .current_dir(&root)
            .status()
            .unwrap()
            .success()
    );

    let allow = root.join("limits.tsv");
    fs::write(root.join("shift.rs"), source).unwrap();
    fs::write(&allow, "").unwrap();
    let unlisted = check(&root, &allow);
    fs::write(&allow, "shift.rs\t1\n").unwrap();
    let listed = check(&root, &allow);
    fs::remove_dir_all(root).unwrap();

    let unlisted = unlisted.unwrap();
    let listed = listed.unwrap();
    assert_eq!(unlisted.findings.len(), 1);
    assert_eq!(unlisted.findings[0].file, "shift.rs");
    assert_eq!(unlisted.findings[0].line, 1);
    assert!(!unlisted.failures.is_empty());
    assert_eq!(listed.findings, unlisted.findings);
    assert!(listed.failures.is_empty(), "{:?}", listed.failures);
}
