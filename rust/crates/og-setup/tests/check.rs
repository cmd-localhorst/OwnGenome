//! og setup check reads the component table og setup install installs from.
//! These tests hold the two together: every installed path of the table is
//! read by a check or listed in NOT_CHECKED with its reason, and the lists
//! the check keeps beside the table (the installed small files, the academic
//! scores of assets/pgs_scores.tsv) say what their sources say. The output
//! is also exercised by the setup-check fake Docker cases.

use og_setup::check::{
    self, Check, Colors, DATA_FILES, NOT_CHECKED, Report, days_since, fixed, pgs_rows, uncovered,
    validate_sample, vcf_header_samples,
};
use og_setup::components::TABLE;
use og_setup::install::Vars;
use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use std::process::Command;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../..")
        .canonicalize()
        .unwrap()
}

/// A scratch folder of this test process, removed first.
fn scratch(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("og-setup-check-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// The (component, template) pairs one whole check asks the table for, run
/// over GENOME with no container engine (so no image is inspected).
fn seen_over(genome: &Path) -> BTreeSet<(String, String)> {
    let mut env = BTreeMap::new();
    for k in ["PATH", "HOME"] {
        if let Ok(v) = std::env::var(k) {
            env.insert(k.to_owned(), v);
        }
    }
    env.insert("GENOME_DIR".into(), genome.to_string_lossy().into_owned());
    env.insert("CONTAINER_ENGINE".into(), "og-check-test-no-engine".into());
    let c = Check::new(&root(), Vars::from_map(env), "").unwrap();
    let mut out = Vec::new();
    let mut r = Report::new(&mut out, Colors::default());
    c.run(&mut r, &mut Vec::new());
    c.seen.into_inner()
}

fn rows() -> Vec<(&'static str, &'static [&'static str])> {
    TABLE.iter().map(|c| (c.key, c.installed)).collect()
}

#[test]
fn every_installed_path_is_checked_or_listed() {
    let g = scratch("cover");
    let seen = seen_over(&g);
    let bad = uncovered(rows(), &seen);
    assert!(bad.is_empty(), "{}", bad.join("\n"));
    // A filled tree asks for the same paths as an empty one: every path is
    // asked for before the branch that reads it.
    std::fs::create_dir_all(g.join("reference")).unwrap();
    std::fs::write(g.join("reference/Homo_sapiens_assembly38.fasta"), "").unwrap();
    assert_eq!(seen_over(&g), seen);
    let _ = std::fs::remove_dir_all(&g);
}

#[test]
fn a_new_row_whose_path_no_check_reads_fails() {
    let g = scratch("red");
    let seen = seen_over(&g);
    let mut planted = rows();
    planted.push(("planted-data", &["reference/planted/DONE"]));
    let bad = uncovered(planted, &seen);
    assert_eq!(
        bad,
        ["planted-data: reference/planted/DONE is read by no check and not in NOT_CHECKED"]
    );
    // And a path moved inside a row: the old one is no longer in any row.
    let moved: Vec<_> = rows()
        .into_iter()
        .map(|(k, t)| {
            if k == "kir-data" {
                (k, &["kir/IPD-KIR_${KIR_DB_RELEASE}/moved.dat"][..])
            } else {
                (k, t)
            }
        })
        .collect();
    let bad = uncovered(moved, &seen);
    assert!(
        bad.iter()
            .any(|l| l.contains("moved.dat is read by no check"))
            && bad
                .iter()
                .any(|l| l.contains("kir.dat is read by a check but in no row")),
        "{bad:?}"
    );
    let _ = std::fs::remove_dir_all(&g);
}

#[test]
fn not_checked_gives_a_reason_for_each_path() {
    for (k, t, why) in NOT_CHECKED {
        assert!(!why.trim().is_empty(), "{k}: {t} has no reason");
    }
}

#[test]
#[should_panic(expected = "the kir-data row has no installed path")]
fn a_check_of_a_path_the_row_does_not_have_panics() {
    let g = scratch("panic");
    let env = BTreeMap::from([("GENOME_DIR".to_owned(), g.to_string_lossy().into_owned())]);
    let c = Check::new(&root(), Vars::from_map(env), "").unwrap();
    let _ = c.table("kir-data", "kir/elsewhere.dat");
}

#[test]
fn academic_scores_are_the_prs_academic_row() {
    let tsv: BTreeSet<String> = pgs_rows(&root().join("assets/pgs_scores.tsv"))
        .unwrap()
        .into_iter()
        .filter(|(_, lic)| lic == "academic-research")
        .map(|(id, _)| format!("prs_scores/{id}.txt.gz"))
        .collect();
    let row: BTreeSet<String> = og_setup::components::by_key("prs-academic")
        .unwrap()
        .installed
        .iter()
        .map(|t| (*t).to_owned())
        .collect();
    assert!(!tsv.is_empty());
    assert_eq!(tsv, row);
}

#[test]
fn checks_cover_the_installed_data_files() {
    assert_eq!(
        DATA_FILES,
        [
            "delly_exclude",
            "cytoband",
            "hla_dat",
            "gencode_genes",
            "gencode_exons"
        ]
    );
}

/// Runs bash SCRIPT with common.sh sourced; its stdout and status.
fn bash(script: &str, args: &[&str]) -> (String, bool) {
    let common = root().join("scripts/lib/common.sh");
    let o = Command::new("bash")
        .arg("-c")
        .arg(format!(". \"$0\" >/dev/null 2>&1; {script}"))
        .arg(&common)
        .args(args)
        .env("GENOME_DIR", std::env::temp_dir())
        .output()
        .unwrap();
    (
        String::from_utf8_lossy(&o.stdout).into_owned(),
        o.status.success(),
    )
}

#[test]
fn sample_names_are_refused_as_common_sh_refuses_them() {
    for name in [
        "HG002", "sample_1", "a.b-c", "-x", "../up", "a/b", "a b", ".", "..", "x;y", "Ñ", "",
        "a\nb", ".hidden",
    ] {
        let (_, ok) = bash("( validate_sample \"$1\" ) 2>/dev/null", &[name]);
        assert_eq!(
            validate_sample(name).is_ok(),
            ok,
            "validate_sample {name:?}"
        );
    }
}

#[test]
fn vcf_samples_are_common_sh_s() {
    for header in [
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC",
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tone two\tx",
        "",
    ] {
        let (sh, _) = bash("printf '%s' \"$1\" | vcf_header_samples", &[header]);
        assert_eq!(
            vcf_header_samples(header),
            sh.trim_end_matches('\n'),
            "{header:?}"
        );
    }
}

#[test]
fn rounding_is_awk_s() {
    for x in [
        0.0,
        0.05,
        0.15,
        0.25,
        0.35,
        0.45,
        1.25,
        2.5,
        3.5,
        15.95,
        16.0,
        7.449_999,
        0.5,
        1.5,
        1023.75,
        3.149_999_999,
    ] {
        for n in [0usize, 1] {
            let o = Command::new("awk")
                .arg(format!("BEGIN {{ printf \"%.{n}f\", {x:?} }}"))
                .output()
                .unwrap();
            assert_eq!(fixed(x, n), String::from_utf8_lossy(&o.stdout), "{x} .{n}");
        }
    }
}

#[test]
fn clinvar_age_is_date_s() {
    assert_eq!(days_since("2024-02-30"), None);
    assert_eq!(days_since("2023-13-01"), None);
    let o = Command::new("date")
        .args(["-u", "+%Y-%m-%d"])
        .output()
        .unwrap();
    let today = String::from_utf8_lossy(&o.stdout).trim().to_owned();
    assert_eq!(days_since(&today), Some(0));
    assert!(days_since("2024-02-29").unwrap() > 0);
}

#[test]
fn help_is_on_stdout_and_exits_0() {
    let (mut out, mut err) = (Vec::new(), Vec::new());
    assert_eq!(check::cli(&["--help".into()], &mut out, &mut err), 0);
    assert!(String::from_utf8_lossy(&out).starts_with("usage: og setup check [SAMPLE]"));
    assert!(err.is_empty());
}

/// A Check over GENOME_DIR=/genome with REF_FASTA, as the scripts set them.
fn check_with_ref(reference: &str) -> Check {
    let env = BTreeMap::from([
        ("GENOME_DIR".to_owned(), "/genome".to_owned()),
        ("REF_FASTA".to_owned(), reference.to_owned()),
    ]);
    Check::new(&root(), Vars::from_map(env), "").unwrap()
}

/// The synthetic @PG
/// lines of minimap2 and bwa-mem2 on either reference, none, one without a
/// command line, merged ids, and _maskedGRC only in read names.
#[test]
fn masked_reference_detects_mismatched_and_mixed_bam_headers() {
    let stock = "/genome/reference/GRCh38_no_alt_analysis_set";
    let masked = format!("{stock}_maskedGRC");
    let sq = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr21\tLN:46709983";
    let mm2 = |r: &str| {
        format!(
            "{sq}\n@PG\tID:minimap2\tPN:minimap2\tVN:2.28\tCL:minimap2 -t 16 -a -x sr {r}.sr.mmi R1.fq.gz R2.fq.gz\n@PG\tID:samtools\tPN:samtools\tPP:minimap2\tCL:samtools sort -o x.bam"
        )
    };
    let bwa = |r: &str| {
        format!(
            "{sq}\n@PG\tID:bwa-mem2\tPN:bwa-mem2\tVN:2.2.1\tCL:bwa-mem2 mem -t 16 {r}.fasta R1.fq.gz R2.fq.gz"
        )
    };
    let none = format!("{sq}\n@PG\tID:DRAGEN\tPN:DRAGEN\tCL:dragen -r /ref");
    let nocl = format!("{sq}\n@PG\tID:minimap2\tPN:minimap2\tVN:2.28");
    let rgname = |r: &str| {
        format!(
            "{sq}\n@PG\tID:minimap2\tPN:minimap2\tCL:minimap2 -a -x sr -R @RG\\tID:s_maskedGRC\\tSM:s_maskedGRC {r}.sr.mmi s_maskedGRC_R1.fastq.gz s_maskedGRC_R2.fq.gz"
        )
    };
    let merged = |r: &str, id: &str| {
        mm2(r)
            .replacen("ID:minimap2", &format!("ID:{id}"), 1)
            .replacen("PN:minimap2", "PN:mm", 1)
    };
    let both = format!(
        "{}\n{}",
        mm2(stock),
        bwa(&masked)
            .lines()
            .filter(|l| l.starts_with("@PG"))
            .collect::<Vec<_>>()
            .join("\n")
    );
    let quoted = format!("{sq}\n@PG\tID:bwa\tPN:bwa\tCL:bwa mem  \"{masked}.fasta\" 'R1.fq.gz'");
    let headers = [
        (mm2(&masked), "OK", "FAIL"),
        (mm2(stock), "FAIL", ""),
        (bwa(&masked), "OK", "FAIL"),
        (bwa(stock), "FAIL", ""),
        (none, "WARN", ""),
        (nocl, "WARN", ""),
        (rgname(stock), "FAIL", ""),
        (rgname(&masked), "OK", "FAIL"),
        (merged(stock, "minimap2.1"), "FAIL", ""),
        (merged(&masked, "minimap2.1.1"), "OK", "FAIL"),
        (both, "FAIL", "FAIL"),
        (quoted, "OK", "FAIL"),
        (sq.to_owned(), "WARN", ""),
    ];
    let masked_check = check_with_ref(&format!("{masked}.fasta"));
    let stock_check = check_with_ref(&format!("{stock}.fasta"));
    for (header, masked_status, stock_status) in headers {
        for (check, status) in [(&masked_check, masked_status), (&stock_check, stock_status)] {
            let mut out = Vec::new();
            let mut report = Report::new(&mut out, Colors::default());
            check.check_bam_masked_reference(&mut report, &header, check::M5::Unknown);
            let got = String::from_utf8(out).unwrap();
            if status.is_empty() {
                assert!(got.is_empty(), "{header}\n{got}");
            } else {
                assert!(
                    got.trim_start().starts_with(&format!("[{status}]")),
                    "{header}\n{got}"
                );
            }
        }
    }
}

/// read_count_check of common.sh, run by bash, on the counts of
/// tests/test_read_count_gate.sh (with no table, as validate-setup.sh calls it).
#[test]
fn read_count_lines_are_common_sh_s() {
    let cases: &[(&str, &[&str], Option<&str>)] = &[
        ("10", &["5", "5"], None),
        ("6", &["5", "5"], None),
        ("6", &["5", "5"], Some("warn")),
        ("11", &["5", "5"], None),
        ("", &["5", "5"], None),
        ("10", &["5", "x"], None),
        ("10", &[], None),
        ("10", &["10"], Some("maybe")),
        ("0", &["0", "0"], None),
        ("3000000000", &["1500000000", "1500000000"], None),
        ("2999999999", &["1500000000", "1500000000"], None),
        ("007", &["7"], None),
        ("1", &["3"], Some("fail")),
    ];
    for (primary, counts, mode) in cases {
        let common = root().join("scripts/lib/common.sh");
        let mut c2 = Command::new("bash");
        c2.arg("-c")
            .arg(". \"$0\" >/dev/null 2>&1; p=$1; shift; read_count_check \"$p\" \"R1 + R2\" \"\" \"$@\" 2>&1; echo \"rc=$?\"")
            .arg(&common)
            .arg(primary)
            .args(counts.iter())
            .env("GENOME_DIR", std::env::temp_dir());
        match mode {
            Some(m) => c2.env("READ_COUNT_CHECK", m),
            None => c2.env_remove("READ_COUNT_CHECK"),
        };
        let o = c2.output().unwrap();
        let sh = String::from_utf8_lossy(&o.stdout).into_owned();
        let (rc, msg) = check::read_count_check(primary, "R1 + R2", counts, *mode);
        let ours = if msg.is_empty() {
            format!("rc={rc}\n")
        } else {
            format!("{msg}\nrc={rc}\n")
        };
        assert_eq!(ours, sh, "read_count_check {primary} {counts:?} {mode:?}");
    }
}

/// consumer_sites_current of common.sh, run by bash, on site-table headers:
/// the format line before and after `#rsid`, other formats, awk's field
/// splitting, a second gzip member, and a file that is not gzip.
#[test]
fn site_table_format_is_common_sh_s() {
    use std::io::Write;
    let d = scratch("sites");
    let gz = |text: &str| {
        let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        e.write_all(text.as_bytes()).unwrap();
        e.finish().unwrap()
    };
    let cases: Vec<(&str, Vec<u8>)> = vec![
        (
            "format 2",
            gz("## table_format: 2\n#rsid\tchrom\tpos\nrs1\tchr1\t1\n"),
        ),
        (
            "no format line",
            gz("##source=x\n#rsid\tchrom\tpos\nrs1\tchr1\t1\n"),
        ),
        ("format 1", gz("## table_format: 1\n#rsid\n")),
        ("format 20", gz("## table_format: 20\n#rsid\n")),
        ("after #rsid", gz("#rsid\tchrom\n## table_format: 2\n")),
        (
            "spaces and a word after",
            gz("##source=x\n## table_format:   2 extra\n#rsid\n"),
        ),
        ("a tab before 2", gz("## table_format: \t2\n#rsid\n")),
        ("no space after the colon", gz("## table_format:2\n#rsid\n")),
        ("a carriage return", gz("## table_format: 2\r\n#rsid\n")),
        ("no #rsid line", gz("## table_format: 2\n")),
        ("empty", gz("")),
        (
            "second gzip member",
            [gz("##source=x\n"), gz("## table_format: 2\n#rsid\n")].concat(),
        ),
        ("not gzip", b"## table_format: 2\n#rsid\n".to_vec()),
    ];
    let mut yes = 0;
    for (name, bytes) in &cases {
        let p = d.join("sites.tsv.gz");
        std::fs::write(&p, bytes).unwrap();
        let p = p.to_str().unwrap();
        let (_, sh) = bash("consumer_sites_current \"$1\"", &[p]);
        let ours = check::consumer_sites_current(p);
        assert_eq!(ours, sh, "consumer_sites_current, {name}");
        yes += usize::from(ours);
    }
    // Both answers occur, so a function that always says one cannot pass.
    assert!(
        yes >= 3 && yes <= cases.len() - 5,
        "{yes} of {} current",
        cases.len()
    );
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn consumer_sites_digest_rejects_a_truncated_stream() {
    use flate2::{Compression, write::GzEncoder};
    use std::io::Write;

    let d = scratch("consumer-digest");
    let p = d.join("sites.tsv.gz");
    let mut member = GzEncoder::new(Vec::new(), Compression::default());
    member
        .write_all(b"synthetic complete first member\n")
        .unwrap();
    let bytes = member.finish().unwrap();
    std::fs::write(&p, [&bytes[..], &bytes[..bytes.len() - 4]].concat()).unwrap();

    let result = check::consumer_sites_digest(p.to_str().unwrap());
    std::fs::remove_dir_all(d).unwrap();
    assert!(result.is_err(), "partial table returned {result:?}");
}

/// table_if_listed: a template its row lists is table()'s path and is seen;
/// one it does not list is None and is not seen, so the coverage test above
/// holds whether or not a row lists a file yet.
#[test]
fn table_if_listed_sees_only_what_the_row_lists() {
    let g = scratch("listed");
    let env = BTreeMap::from([("GENOME_DIR".to_owned(), g.to_string_lossy().into_owned())]);
    let c = Check::new(&root(), Vars::from_map(env), "").unwrap();
    assert_eq!(c.table_if_listed("kir-data", "kir/elsewhere.dat"), Ok(None));
    assert_eq!(c.table_if_listed("no-such-row", "x"), Ok(None));
    assert!(c.seen.borrow().is_empty());
    let t = "kir/IPD-KIR_${KIR_DB_RELEASE}/kir.dat";
    let p = c.table_if_listed("kir-data", t).unwrap();
    assert!(
        c.seen
            .borrow()
            .contains(&("kir-data".to_owned(), t.to_owned()))
    );
    assert_eq!(p.as_deref(), Some(c.table("kir-data", t).unwrap().as_str()));
    let _ = std::fs::remove_dir_all(&g);
}

/// A path a module lists in its Ported `unchecked` counts as listed, as one
/// in NOT_CHECKED does, so a slice that ports a flag edits no line of
/// check.rs. A path listed in both places is fine. Without the modules'
/// lists, exactly their paths that NOT_CHECKED does not list are uncovered.
#[test]
fn a_modules_unchecked_path_is_listed() {
    let g = scratch("unchecked");
    let seen = seen_over(&g);
    let mut planted = rows();
    planted.push(("planted-data", &["reference/planted/DONE"]));
    let none: [(&str, &str); 0] = [];
    let reg: Vec<(&str, &str)> = og_setup::install::registry()
        .flat_map(|p| p.unchecked.iter().map(move |(t, _)| (p.key, *t)))
        .collect();
    assert_eq!(
        check::uncovered_from(planted.clone(), &seen, reg.clone()),
        ["planted-data: reference/planted/DONE is read by no check and not in NOT_CHECKED"]
    );
    let mut with = reg.clone();
    with.push(("planted-data", "reference/planted/DONE"));
    assert_eq!(
        check::uncovered_from(planted, &seen, with),
        Vec::<String>::new()
    );
    let (k, t, _) = NOT_CHECKED[0];
    let mut twice = reg.clone();
    twice.push((k, t));
    assert_eq!(
        check::uncovered_from(rows(), &seen, twice),
        Vec::<String>::new()
    );
    let not_checked: BTreeSet<(&str, &str)> =
        NOT_CHECKED.iter().map(|(k, t, _)| (*k, *t)).collect();
    let want: BTreeSet<String> = og_setup::install::registry()
        .flat_map(|p| p.unchecked.iter().map(move |(t, _)| (p.key, *t)))
        .filter(|p| !not_checked.contains(p))
        .map(|(k, t)| format!("{k}: {t} is read by no check and not in NOT_CHECKED"))
        .collect();
    let got: BTreeSet<String> = check::uncovered_from(rows(), &seen, none)
        .into_iter()
        .collect();
    assert_eq!(got, want);
    assert!(check::uncovered(rows(), &seen).is_empty());
    let _ = std::fs::remove_dir_all(&g);
}

#[test]
fn checked_root_refuses_non_utf8_before_marker_probe() {
    use std::ffi::OsStr;
    use std::os::unix::ffi::OsStrExt;
    use std::path::PathBuf;

    let raw_exe = PathBuf::from(OsStr::from_bytes(b"/tmp/bad-\xff/bin/.og/og-linux-x86_64"));
    let mut probes = 0usize;
    let err = og_setup::fetch::checked_root_with(None, Some(&raw_exe), |_| {
        probes += 1;
        true
    })
    .unwrap_err();
    assert_eq!(
        probes, 0,
        "marker probe must not run on non-UTF-8 candidate"
    );
    assert!(err.contains("is not valid UTF-8"), "got: {err}");

    let ok_exe = PathBuf::from("/tmp/good-checkout/bin/.og/og-linux-x86_64");
    let mut ok_probes = 0usize;
    let found = og_setup::fetch::checked_root_with(None, Some(&ok_exe), |_| {
        ok_probes += 1;
        true
    })
    .unwrap();
    assert_eq!(ok_probes, 1);
    assert_eq!(found, PathBuf::from("/tmp/good-checkout"));
}

#[test]
fn settings_file_utf8_error_precedes_outside_ref_fasta() {
    let d = scratch("order-settings");
    let g = d.join("genome");
    std::fs::create_dir_all(&g).unwrap();
    let copy = d.join("checkout");
    std::fs::create_dir_all(&copy).unwrap();
    std::fs::write(copy.join("versions.env"), b"# bad: \xff\n").unwrap();

    let env = BTreeMap::from([
        ("GENOME_DIR".to_owned(), g.to_str().unwrap().to_owned()),
        ("REF_FASTA".to_owned(), "/outside/ref.fasta".to_owned()),
    ]);
    let (code, msg) = Check::new(&copy, Vars::from_map(env), "").err().unwrap();
    assert_eq!(
        code, 1,
        "expected config status 1 before outside REF_FASTA, got {code}: {msg}"
    );
    assert!(
        msg.contains("setup check configuration: cannot read"),
        "got: {msg}"
    );
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn non_utf8_resolved_work_dir_is_refused_up_front() {
    use std::ffi::OsStr;
    use std::os::unix::ffi::OsStrExt;
    use std::os::unix::fs::symlink;

    let d = scratch("work-dir-utf8");
    let g = d.join("genome");
    std::fs::create_dir_all(&g).unwrap();
    let mut raw = d.as_os_str().as_bytes().to_vec();
    raw.extend_from_slice(b"/work-\xff");
    let target = std::path::PathBuf::from(OsStr::from_bytes(&raw));
    std::fs::create_dir_all(&target).unwrap();
    let link = d.join("work-link");
    symlink(&target, &link).unwrap();

    let env = BTreeMap::from([
        ("GENOME_DIR".to_owned(), g.to_str().unwrap().to_owned()),
        ("NXF_WORK".to_owned(), link.to_str().unwrap().to_owned()),
    ]);
    let (code, msg) = Check::new(&root(), Vars::from_map(env), "sample1")
        .err()
        .unwrap();
    assert_eq!(code, 1, "expected status 1, got {code}: {msg}");
    assert!(
        msg.contains("work directory is not valid UTF-8"),
        "got: {msg}"
    );
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn stale_index_warns_for_raw_byte_filename() {
    use std::ffi::OsStr;
    use std::os::unix::ffi::OsStrExt;

    let d = scratch("stale-raw");
    let g = d.join("genome");
    let aligned = g.join("s1/aligned");
    std::fs::create_dir_all(&aligned).unwrap();

    let mut bai_bytes = aligned.as_os_str().as_bytes().to_vec();
    bai_bytes.extend_from_slice(b"/bad-\xff.bam.bai");
    let bai = std::path::PathBuf::from(OsStr::from_bytes(&bai_bytes));
    std::fs::write(&bai, b"idx").unwrap();

    // Ensure BAM mtime is strictly newer than BAI mtime.
    let mut bam_bytes = aligned.as_os_str().as_bytes().to_vec();
    bam_bytes.extend_from_slice(b"/bad-\xff.bam");
    let bam = std::path::PathBuf::from(OsStr::from_bytes(&bam_bytes));
    let _ = std::process::Command::new("touch")
        .args([
            OsStr::new("-d"),
            OsStr::new("2020-01-01 00:00:00 UTC"),
            bai.as_os_str(),
        ])
        .status();
    std::fs::write(&bam, b"bam").unwrap();

    let env = BTreeMap::from([("GENOME_DIR".to_owned(), g.to_str().unwrap().to_owned())]);
    let c = Check::new(&root(), Vars::from_map(env), "s1").unwrap();
    let mut out = Vec::new();
    let mut r = check::Report::new(&mut out, check::Colors::default());
    c.check_stale_indexes(&mut r, g.join("s1").to_str().unwrap());
    assert_eq!(
        r.warnings, 1,
        "expected stale-index warning for raw-byte BAM"
    );
    assert!(
        out.windows(b"s1/aligned/bad-\xff.bam.bai".len())
            .any(|w| w == b"s1/aligned/bad-\xff.bam.bai"),
        "missing raw-byte path in output: {:?}",
        out
    );
    let _ = std::fs::remove_dir_all(&d);
}
