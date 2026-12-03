use std::fs;
use std::os::unix::fs::PermissionsExt;
use std::path::PathBuf;
use std::process::Command;

#[test]
fn links_rejects_empty_or_invalid_curl_success_metadata() {
    let root = std::env::temp_dir().join(format!("og-link-metadata-{}", std::process::id()));
    fs::create_dir(&root).unwrap();
    struct Cleanup(PathBuf);
    impl Drop for Cleanup {
        fn drop(&mut self) {
            let _ = fs::remove_dir_all(&self.0);
        }
    }
    let fixture = Cleanup(root);
    let root = &fixture.0;
    fs::create_dir(root.join("scripts")).unwrap();
    fs::write(
        root.join("scripts/urls.sh"),
        "fetch https://fixture.test/healthy\nfetch https://fixture.test/dead\n",
    )
    .unwrap();
    fs::write(root.join("outages.tsv"), "").unwrap();
    let curl = root.join("curl");
    fs::write(
        &curl,
        r#"#!/bin/bash
if [[ "${*: -1}" = */dead ]]; then
    printf '%b' "$LINK_TEST_METADATA"
else
    printf '200\t%s\t0\t' "${*: -1}"
fi
"#,
    )
    .unwrap();
    fs::set_permissions(&curl, fs::Permissions::from_mode(0o755)).unwrap();
    let current_path = std::env::var_os("PATH").unwrap();
    let path = std::env::join_paths(
        std::iter::once(root.to_path_buf()).chain(std::env::split_paths(&current_path)),
    )
    .unwrap();

    for (metadata, diagnostic) in [
        (r"200\t\t\t", "expected an HTTP(S) effective URL"),
        (r"200\t\t0\t", "expected an HTTP(S) effective URL"),
        (
            r"200\tftp://fixture.test/dead\t0\t",
            "expected an HTTP(S) effective URL",
        ),
        (
            r"200\thttps://fixture.test:invalid/dead\t0\t",
            "expected an HTTP(S) effective URL",
        ),
        (
            r"200\thttps:///dead\t0\t",
            "expected an HTTP(S) effective URL",
        ),
        (
            r"200\thttps://fixture.test/dead\t\t",
            "expected a numeric download size",
        ),
        (
            r"200\thttps://fixture.test/dead\tnan\t",
            "expected a numeric download size",
        ),
        (
            r"200\thttps://fixture.test/dead\t0\t\tsurplus",
            "unexpected extra fields in response metadata",
        ),
        (
            r"200\thttps://fixture.test/dead\t0\t\r\n",
            "expected an empty error field on success",
        ),
        (
            r"200\thttps://fixture.test/dead\t0\tunexpected error text",
            "expected an empty error field on success",
        ),
    ] {
        let result = Command::new(env!("CARGO_BIN_EXE_og"))
            .args(["dev", "links"])
            .arg(root)
            .env("PATH", &path)
            .env("LINKS_OUTAGES_FILE", root.join("outages.tsv"))
            .env("LINK_TEST_METADATA", metadata)
            .output()
            .unwrap();
        let report = String::from_utf8(result.stdout).unwrap();
        assert_eq!(result.status.code(), Some(1), "{metadata}: {report}");
        assert!(
            report.contains(&format!(
                "| could not read curl result (exit 0): {diagnostic} | https://fixture.test/dead |"
            )),
            "{metadata}: {report}"
        );
        assert!(report.contains("1 of 2 answered successfully."), "{report}");
    }
}
