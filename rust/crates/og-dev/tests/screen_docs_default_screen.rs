//! `og dev docs-check` on this checkout, and on planted docs. The check must
//! pass here and fail on each planted mistake, because a check that cannot
//! fail is no check.

use og_dev::docs_checks::{NEITHER, check, cli, default_tools};
use std::fs;
use std::path::{Path, PathBuf};

fn repo() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../..")
        .canonicalize()
        .unwrap()
}

/// A planted tree: nextflow.config with `tools`, and docs pages.
fn plant(name: &str, tools: &str, pages: &[(&str, &str)]) -> PathBuf {
    let base = std::env::var_os("TMPDIR").map_or_else(std::env::temp_dir, PathBuf::from);
    let root = base.join(format!("og-docs-check-{}-{name}", std::process::id()));
    let _ = fs::remove_dir_all(&root);
    fs::create_dir_all(root.join("docs/results")).unwrap();
    fs::write(
        root.join("nextflow.config"),
        format!("params {{\n    tools_note = 'x'\n    tools = '{tools}'\n}}\n"),
    )
    .unwrap();
    fs::write(root.join("docs/interpreting-results.md"), "").unwrap();
    for (rel, text) in pages {
        fs::write(root.join(rel), text).unwrap();
    }
    root
}

const DEFAULTS: &str = "pharmcat,cpic,roh,html_report";
const BOTH: &str = "pharmcat,clinvar,cpsr,html_report";

#[test]
fn this_checkout_passes() {
    let p = check(&repo()).unwrap();
    assert!(p.is_empty(), "{p:?}");
}

#[test]
fn reads_the_default_tools() {
    let t = default_tools("params {\n  tools_x = 'no'\n  tools = 'a, b,c'\n}\n").unwrap();
    assert_eq!(t, ["a", "b", "c"]);
    assert!(default_tools("params {}\n").is_err());
    assert!(default_tools("  tools = a,b\n").is_err());
}

#[test]
fn on_by_default_fails_while_the_defaults_lack_cpsr() {
    let page = "Intro.\n\n- **Secondary findings are on by default.** Step 17 runs CPSR.\n";
    let root = plant("on", DEFAULTS, &[("docs/results/x.md", page)]);
    let p = check(&root).unwrap();
    assert_eq!(p.len(), 1, "{p:?}");
    assert!(p[0].starts_with("docs/results/x.md:3: "), "{p:?}");
    assert!(p[0].ends_with("lack clinvar and cpsr"), "{p:?}");

    // One of the two is not enough.
    let root = plant("on-one", "clinvar,roh", &[("docs/x.md", page)]);
    let p = check(&root).unwrap();
    assert!(p.len() == 1 && p[0].ends_with("lack cpsr"), "{p:?}");

    // With both in the defaults the sentence is true.
    let root = plant("on-both", BOTH, &[("docs/x.md", page)]);
    assert!(check(&root).unwrap().is_empty());

    // The two words in different sentences are no claim.
    let page = "Secondary findings need step 17. It is on by default in run-all.sh.\n";
    let root = plant("apart", DEFAULTS, &[("docs/x.md", page)]);
    assert!(check(&root).unwrap().is_empty());
}

#[test]
fn neither_fails_once_the_defaults_have_one() {
    let page = format!("The default `--tools` {NEITHER}, so it screens none.\n");
    let pages = [("docs/interpreting-results.md", page.as_str())];
    assert!(
        check(&plant("neither-ok", DEFAULTS, &pages))
            .unwrap()
            .is_empty()
    );
    let p = check(&plant("neither", "roh,cpsr", &pages)).unwrap();
    assert_eq!(p.len(), 1, "{p:?}");
    assert!(
        p[0].starts_with("docs/interpreting-results.md:1: "),
        "{p:?}"
    );
    assert!(p[0].ends_with("has cpsr"), "{p:?}");
}

#[test]
fn cli_exit_codes() {
    let mut out = Vec::new();
    let mut err = Vec::new();
    let r = repo().display().to_string();
    assert_eq!(
        cli(&["--repo".into(), r], &mut out, &mut err),
        0,
        "{}",
        String::from_utf8_lossy(&err)
    );

    let page = "Secondary findings are on by default.\n";
    let bad = plant("cli", DEFAULTS, &[("docs/x.md", page)])
        .display()
        .to_string();
    let (mut out, mut err) = (Vec::new(), Vec::new());
    assert_eq!(cli(&["--repo".into(), bad], &mut out, &mut err), 1);
    assert!(String::from_utf8(err).unwrap().contains("docs/x.md:1: "));

    let (mut out, mut err) = (Vec::new(), Vec::new());
    assert_eq!(cli(&["--nope".into()], &mut out, &mut err), 2);
    let (mut out, mut err) = (Vec::new(), Vec::new());
    assert_eq!(cli(&["--repo".into()], &mut out, &mut err), 2);
}
