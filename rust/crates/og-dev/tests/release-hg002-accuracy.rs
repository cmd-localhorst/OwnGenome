use sha2::{Digest, Sha256};
use std::fmt::Write as _;
use std::fs;
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};

struct Scratch(PathBuf);

impl Scratch {
    fn new() -> Self {
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        let path = std::env::temp_dir().join(format!(
            "og-hg002-accuracy-{}-{}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir(&path).unwrap();
        Self(path)
    }

    fn path(&self, name: &str) -> String {
        self.0.join(name).to_str().unwrap().to_owned()
    }

    fn file(&self, name: &str, text: &str) -> String {
        let path = self.path(name);
        fs::write(&path, text).unwrap();
        path
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn evidence(verb: &str, paths: &[&str]) -> (u8, String, String) {
    let args = std::iter::once(verb)
        .chain(paths.iter().copied())
        .map(str::to_owned)
        .collect::<Vec<_>>();
    let mut out = Vec::new();
    let mut err = Vec::new();
    let code = og_dev::evidence::cli(&args, &mut out, &mut err);
    (
        code,
        String::from_utf8(out).unwrap(),
        String::from_utf8(err).unwrap(),
    )
}

const Q100: &str = "Q100 v5.0q small";
const V421: &str = "GIAB v4.2.1 small";
const SV: &str = "Q100 v5.0q SV";
const REFERENCE: &str = "HG002_REFERENCE_SHA256";
const DIFFICULT: &str = "HG002_DIFFICULT_SHA256";
const OUTSIDE: &str = "HG002_OUTSIDE_DIFFICULT_SHA256";
const TANDEM: &str = "TANDEM_REPEATS_SHA256";

fn digest(text: &str) -> String {
    let mut hex = String::with_capacity(64);
    for byte in Sha256::digest(text) {
        write!(hex, "{byte:02x}").unwrap();
    }
    hex
}

fn prefix(benchmark: &str) -> &str {
    match benchmark {
        Q100 => "HG002_Q100_SMALL",
        V421 => "HG002_V421",
        SV => "HG002_Q100_SV",
        _ => panic!("unexpected benchmark {benchmark}"),
    }
}

fn test_pins(dir: &Scratch) -> String {
    let mut pins = String::new();
    for key in [REFERENCE, DIFFICULT, OUTSIDE, TANDEM] {
        writeln!(pins, "{key}=\"{}\"", digest(key)).unwrap();
    }
    for benchmark in [Q100, V421, SV] {
        for suffix in ["VCF", "BED"] {
            let key = format!("{}_{suffix}_SHA256", prefix(benchmark));
            writeln!(pins, "{key}=\"{}\"", digest(&key)).unwrap();
        }
    }
    dir.file("versions.env", &pins)
}

fn scored(dir: &Scratch, name: &str, text: &str, benchmark: &str) -> String {
    let prefix = prefix(benchmark);
    dir.file(
        &format!("{name}.provenance.json"),
        &format!(
            r#"{{
              "benchmark":"{benchmark}",
              "summary_sha256":"{}",
              "truth_vcf_sha256":"{}",
              "confident_bed_sha256":"{}",
              "reference_sha256":"{}",
              "difficult_sha256":"{}",
              "outside_difficult_sha256":"{}",
              "tandem_repeats_sha256":"{}"
            }}"#,
            digest(text),
            digest(&format!("{prefix}_VCF_SHA256")),
            digest(&format!("{prefix}_BED_SHA256")),
            digest(REFERENCE),
            digest(DIFFICULT),
            digest(OUTSIDE),
            digest(TANDEM),
        ),
    );
    dir.file(name, text)
}

fn small_summary(query_tp: u64, truth_tp: u64, fp: u64, fn_: u64) -> String {
    let mut csv = String::from(
        "Type,Subtype,Subset,Filter,Genotype,QQ.Field,QQ,TRUTH.TP,QUERY.TP,TRUTH.FN,QUERY.FP\n",
    );
    for subset in ["*", "Difficult", "OutsideDifficult", "TandemRepeats"] {
        for class in ["SNP", "INDEL"] {
            // An ALL row, subtype, and threshold must never drive the gate.
            writeln!(csv, "{class},*,{subset},ALL,*,QUAL,*,1,1,999,999").unwrap();
            writeln!(csv, "{class},OTHER,{subset},PASS,*,QUAL,*,1,1,999,999").unwrap();
            writeln!(csv, "{class},*,{subset},PASS,*,QUAL,99,1,1,999,999").unwrap();
            writeln!(
                csv,
                "{class},*,{subset},PASS,*,QUAL,*,{truth_tp},{query_tp},{fn_},{fp}"
            )
            .unwrap();
        }
    }
    csv
}

fn floors() -> String {
    let mut tsv = String::from("benchmark\tregion\tclass\tprecision\trecall\tf1\n");
    for set in ["Q100 v5.0q", "GIAB v4.2.1"] {
        for region in ["All", "Difficult", "Outside difficult", "Tandem repeats"] {
            for class in ["SNV", "Indel"] {
                writeln!(tsv, "{set}\t{region}\t{class}\t0.995\t0.995\t0.995").unwrap();
            }
        }
    }
    tsv.push_str("Q100 v5.0q\tAll\tSV\t0.44\t0.66\t0.52\n");
    tsv
}

#[test]
fn gate_reads_every_pass_row_and_fails_below_precision_or_recall() {
    let dir = Scratch::new();
    let sv = scored(
        &dir,
        "sv.json",
        r#"{"TP-base":2,"TP-comp":4,"FN":1,"FP":5}"#,
        SV,
    );
    let gate = dir.file("gate.tsv", &floors());
    let text = small_summary(1000, 1000, 0, 0);
    let q100 = scored(&dir, "q100.csv", &text, Q100);
    let v421 = scored(&dir, "v421.csv", &text, V421);
    let pins = test_pins(&dir);
    let (code, out, err) = evidence("accuracy", &[&q100, &v421, &sv, &gate, &pins]);
    assert_eq!(code, 0, "{err}");
    assert_eq!(out.lines().count(), 19);
    assert!(out.contains("| Q100 v5.0q | All | SV | 0.444444 | 0.666667 | 0.533333 |"));

    let remove = scored(&dir, "drop.csv", &small_summary(990, 990, 0, 10), V421);
    let add = scored(&dir, "add.csv", &small_summary(1000, 1000, 10, 0), V421);
    for (file, metric) in [(remove, "recall"), (add, "precision")] {
        let (code, table, err) = evidence("accuracy", &[&q100, &file, &sv, &gate, &pins]);
        assert_eq!(code, 1);
        assert_eq!(table.lines().count(), 19);
        assert!(err.contains("accuracy gate failed"));
        assert!(err.contains(&format!("GIAB v4.2.1 All SNV {metric}")));
    }
}

#[test]
fn gate_fails_on_incomplete_ambiguous_or_invalid_evidence() {
    let dir = Scratch::new();
    let baseline = small_summary(1000, 1000, 0, 0);
    let q100 = scored(&dir, "q100.csv", &baseline, Q100);
    let v421 = scored(&dir, "v421.csv", &baseline, V421);
    let pins = test_pins(&dir);
    let sv = scored(
        &dir,
        "sv.json",
        r#"{"TP-base":2,"TP-comp":4,"FN":1,"FP":5}"#,
        SV,
    );
    let gate = dir.file("gate.tsv", &floors());
    let empty_floor = dir.file("empty.tsv", floors().lines().next().unwrap());
    let bad_floor = dir.file("bad.tsv", &floors().replace("0.995", "NaN"));
    let no_sv = scored(
        &dir,
        "bad.json",
        r#"{"TP-base":0,"TP-comp":0,"FN":0,"FP":0}"#,
        SV,
    );
    let missing = scored(
        &dir,
        "missing.csv",
        &baseline.replace("TandemRepeats", "Other"),
        V421,
    );
    let duplicate = scored(
        &dir,
        "dupe.csv",
        &format!("{baseline}SNP,*,*,PASS,*,QUAL,*,1000,1000,0,0\n"),
        Q100,
    );

    for (paths, message) in [
        ([&q100, &v421, &sv, &empty_floor, &pins], "missing floor"),
        ([&q100, &v421, &sv, &bad_floor, &pins], "invalid threshold"),
        ([&q100, &v421, &no_sv, &gate, &pins], "empty truth"),
        ([&q100, &missing, &sv, &gate, &pins], "missing PASS row"),
        ([&duplicate, &v421, &sv, &gate, &pins], "duplicate PASS row"),
    ] {
        let args = paths.map(String::as_str);
        let (code, out, err) = evidence("accuracy", &args);
        assert_eq!(code, 1);
        assert!(out.is_empty());
        assert!(err.contains(message), "{err}");
    }
}

#[test]
fn gate_rejects_relabelled_or_altered_scoring_evidence() {
    let dir = Scratch::new();
    let q100_csv = small_summary(1000, 1000, 0, 0);
    let v421_csv = small_summary(999, 999, 0, 1);
    let q100 = scored(&dir, "q100.csv", &q100_csv, Q100);
    let v421 = scored(&dir, "v421.csv", &v421_csv, V421);
    let sv = scored(
        &dir,
        "sv.json",
        r#"{"TP-base":2,"TP-comp":4,"FN":1,"FP":5}"#,
        SV,
    );
    let gate = dir.file("gate.tsv", &floors());
    let pins = test_pins(&dir);

    let reject = |summary: &str, message: &str| {
        let (code, out, err) = evidence("accuracy", &[summary, &v421, &sv, &gate, &pins]);
        assert_eq!(code, 1, "{err}");
        assert!(out.is_empty());
        assert!(err.contains(message), "{err}");
    };
    reject(&v421, "expected benchmark Q100 v5.0q small");

    let sidecar = dir.path("q100.csv.provenance.json");
    let manifest = fs::read_to_string(&sidecar).unwrap();
    for (suffix, field) in [("VCF", "truth_vcf_sha256"), ("BED", "confident_bed_sha256")] {
        let q100_hash = digest(&format!("HG002_Q100_SMALL_{suffix}_SHA256"));
        let v421_hash = digest(&format!("HG002_V421_{suffix}_SHA256"));
        fs::write(&sidecar, manifest.replace(&q100_hash, &v421_hash)).unwrap();
        reject(&q100, &format!("{field} does not match"));
    }
    fs::write(&sidecar, manifest).unwrap();
    fs::write(&q100, &v421_csv).unwrap();
    reject(&q100, "summary_sha256 does not match the scored output");
    fs::remove_file(&sidecar).unwrap();
    reject(&q100, "q100.csv.provenance.json");
}

#[test]
fn controls_change_one_percent_and_preserve_other_records() {
    let dir = Scratch::new();
    let header = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
    let mut query = format!("{header}\tHG002\n");
    let mut annotated = format!("{header}\tTRUTH\tQUERY\n");
    for i in 1..=200 {
        let p = i * 100;
        writeln!(query, "chr20\t{p}\t.\tA\tT\t80\tPASS\t.\tGT\t0/1").unwrap();
        writeln!(
            annotated,
            "chr20\t{p}\t.\tA\tT\t.\t.\t.\tGT:BD\t0/1:TP\t1|0:TP"
        )
        .unwrap();
    }
    writeln!(query, "chr20\t40000\t.\tA\tT\t80\tPASS\t.\tGT\t0/1").unwrap();
    writeln!(
        annotated,
        "chr20\t40000\t.\tA\tT\t.\t.\t.\tGT:BD\t./.:.\t0/1:FP"
    )
    .unwrap();

    let reference = dir.file("ref.fa", &format!(">chr20\n{}\n", "A".repeat(50_000)));
    dir.file("ref.fa.fai", "chr20\t50000\t7\t50000\t50001\n");
    let bed = dir.file("regions.bed", "chr20\t0\t50000\n");
    let query_path = dir.file("query.vcf", &query);
    let truth = dir.file("truth.vcf", &query);
    let annotation = dir.file("annotated.vcf", &annotated);
    let removed = dir.path("removed.vcf");
    let added = dir.path("added.vcf");
    let args = [
        &query_path,
        &annotation,
        &truth,
        &bed,
        &reference,
        &removed,
        &added,
    ];
    let (code, out, err) = evidence("accuracy-controls", &args.map(String::as_str));
    assert_eq!(code, 0, "{err}");
    assert_eq!(
        out,
        "Removed 2 of 200 true calls. Added 2 false calls to 201 assessed calls.\n"
    );

    let removed_text = fs::read_to_string(&removed).unwrap();
    let added_text = fs::read_to_string(&added).unwrap();
    assert_eq!(query.lines().count() - removed_text.lines().count(), 2);
    assert!(removed_text.contains("chr20\t40000\t"));
    assert_eq!(added_text.lines().count() - query.lines().count(), 2);
    assert!(added_text.starts_with(&query));
    for row in added_text[query.len()..].lines() {
        let f = row.split('\t').collect::<Vec<_>>();
        let p = f[1].parse::<u64>().unwrap();
        assert!(p % 100 > 20 && p % 100 < 80 || p > 20_020 && p.abs_diff(40_000) > 20);
        assert_eq!(&f[3..5], &["A", "C"]);
    }

    let mut bad = args;
    bad[6] = &query_path;
    let (code, _, err) = evidence("accuracy-controls", &bad.map(String::as_str));
    assert_eq!(code, 1);
    assert!(err.contains("must differ"));
    assert_eq!(fs::read_to_string(&query_path).unwrap(), query);
}

#[test]
fn release_floors_reject_small_regressions_in_every_row_and_metric() {
    const BASELINE: &str = include_str!("data/hg002-accuracy-baseline.tsv");
    const FLOORS: &str = include_str!("../../../../assets/hg002-accuracy-full-genome.tsv");
    const CSV_HEADER: &str =
        "Type,Subtype,Subset,Filter,Genotype,QQ.Field,QQ,TRUTH.TP,QUERY.TP,TRUTH.FN,QUERY.FP\n";
    let dir = Scratch::new();
    let pins = test_pins(&dir);
    let floors = dir.file("gate.tsv", FLOORS);
    let mut q100 = String::from(CSV_HEADER);
    let mut v421 = String::from(CSV_HEADER);
    let mut q100_red = String::from(CSV_HEADER);
    let mut v421_red = String::from(CSV_HEADER);
    let mut names = Vec::new();
    let mut sv = None;

    let budget = |errors: u64| errors.div_ceil(20).clamp(5, 250);
    let harmonic = |p: f64, r: f64| 2.0 * p * r / (p + r);
    let round_down = |score: f64| (score * 1_000_000.0).floor() / 1_000_000.0;
    assert_eq!(BASELINE.lines().count(), 18);
    assert_eq!(FLOORS.lines().count(), 18);
    for (row, floor) in BASELINE.lines().skip(1).zip(FLOORS.lines().skip(1)) {
        let fields: Vec<_> = row.split('\t').collect();
        let [set, region, class, truth_tp, query_tp, fn_, fp] = fields.as_slice() else {
            panic!("invalid baseline row {row}");
        };
        let [truth_tp, query_tp, fn_, fp] =
            [truth_tp, query_tp, fn_, fp].map(|field| field.parse::<u64>().unwrap());
        let p = |added| query_tp as f64 / (query_tp + fp + added) as f64;
        let r = |lost| (truth_tp - lost) as f64 / (truth_tp + fn_) as f64;
        let (extra_fp, extra_fn) = (budget(fp), budget(fn_));
        let [precision, recall, f1] = [
            p(extra_fp),
            r(extra_fn),
            harmonic(p(extra_fp / 2), r(extra_fn / 2)),
        ]
        .map(round_down);
        assert_eq!(
            floor,
            format!("{set}\t{region}\t{class}\t{precision:.6}\t{recall:.6}\t{f1:.6}")
        );
        if *class == "SV" {
            sv = Some((truth_tp, query_tp, fn_, fp));
            continue;
        }

        let subset = match *region {
            "All" => "*",
            "Difficult" => "Difficult",
            "Outside difficult" => "OutsideDifficult",
            "Tandem repeats" => "TandemRepeats",
            _ => panic!("unexpected region {region}"),
        };
        let kind = if *class == "SNV" { "SNP" } else { "INDEL" };
        let (good, red) = if *set == "Q100 v5.0q" {
            (&mut q100, &mut q100_red)
        } else {
            (&mut v421, &mut v421_red)
        };
        writeln!(
            good,
            "{kind},*,{subset},PASS,*,QUAL,*,{truth_tp},{query_tp},{fn_},{fp}"
        )
        .unwrap();
        let lost = extra_fn + 8;
        let added = extra_fp + 8;
        writeln!(
            red,
            "{kind},*,{subset},PASS,*,QUAL,*,{},{query_tp},{},{}",
            truth_tp - lost,
            fn_ + lost,
            fp + added
        )
        .unwrap();
        names.push(format!("{set} {region} {class}"));
    }

    let (truth_tp, query_tp, fn_, fp) = sv.unwrap();
    let sv_summary = |name: &str, lost, false_positives| {
        scored(
            &dir,
            name,
            &format!(
                r#"{{"TP-base":{},"TP-comp":{query_tp},"FN":{},"FP":{false_positives}}}"#,
                truth_tp - lost,
                fn_ + lost
            ),
            SV,
        )
    };
    let base_sv = sv_summary("sv.json", 0, fp);
    let good_q100 = scored(&dir, "q100.csv", &q100, Q100);
    let good_v421 = scored(&dir, "v421.csv", &v421, V421);
    let red_q100 = scored(&dir, "q100-red.csv", &q100_red, Q100);
    let red_v421 = scored(&dir, "v421-red.csv", &v421_red, V421);
    let run = |q: &str, v: &str, sv: &str| evidence("accuracy", &[q, v, sv, &floors, &pins]);
    let (code, _, err) = run(&good_q100, &good_v421, &base_sv);
    assert_eq!(code, 0, "{err}");

    let (code, _, err) = run(&red_q100, &red_v421, &base_sv);
    assert_eq!(code, 1);
    assert_eq!(err.lines().count(), 49, "{err}");
    for row in names {
        for metric in ["precision", "recall", "F1"] {
            assert!(err.contains(&format!("{row} {metric} ")), "{err}");
        }
    }

    // The recall control gives back some FP errors to keep F1 over the old floor.
    // The F1 control stays above the new precision and recall floors.
    for (metric, lost, false_positives) in [
        ("precision", 0, fp + 50),
        ("recall", 258, fp - 600),
        ("F1", 135, fp + 25),
    ] {
        let red_sv = sv_summary(&format!("sv-{metric}.json"), lost, false_positives);
        let (code, _, err) = run(&good_q100, &good_v421, &red_sv);
        assert_eq!(code, 1);
        assert_eq!(err.lines().count(), 2, "{err}");
        assert!(
            err.contains(&format!("Q100 v5.0q All SV {metric} ")),
            "{err}"
        );
    }
}
