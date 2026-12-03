//! The annotation installers of og setup install against the bash they
//! replace: the gnomAD-SV adapter and the MANE reader against setup.sh's awk
//! programs (gawk and mawk) on public slices, the score preflight against
//! annotation_score_disk_ok, the merge run's probe VCF against its printf
//! lines, and the URLs og holds against setup.sh's. It is the test og's
//! registry names for the three flags (made): it ties their rows' installed
//! paths to what the installers write.
//!
//! The bash side is read from this checkout's scripts; each test that reads
//! setup.sh's text goes once setup.sh is a wrapper.

use og_setup::disk::Probe;
use og_setup::install::annotation::{self, BENIGN, Benign};
use og_setup::install::{Run, Vars};
use std::collections::BTreeMap;
use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../..")
        .canonicalize()
        .unwrap()
}

fn fixture(name: &str) -> PathBuf {
    root().join("tests/fixtures/setup-annotation").join(name)
}

fn scratch(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("og-setup-annot-{name}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    d.canonicalize().unwrap()
}

fn text(p: &Path) -> String {
    fs::read_to_string(p).unwrap_or_else(|e| panic!("{}: {e}", p.display()))
}

/// The awks on PATH, each once: gawk and mawk when there, else awk.
fn awks() -> Vec<String> {
    let mut found = Vec::new();
    for a in ["gawk", "mawk", "awk"] {
        let ok = Command::new(a)
            .args(["BEGIN { exit 0 }"])
            .status()
            .is_ok_and(|s| s.success());
        if ok && (a != "awk" || found.is_empty()) {
            found.push(a.to_owned());
        }
    }
    assert!(!found.is_empty(), "no awk on PATH");
    found
}

fn run_awk(awk: &str, args: &[&str], prog: &str, input: &Path) -> Vec<u8> {
    let o = Command::new(awk)
        .args(args)
        .arg(prog)
        .arg(input)
        .output()
        .unwrap();
    assert!(
        o.status.success(),
        "{awk}: {}",
        String::from_utf8_lossy(&o.stderr)
    );
    o.stdout
}

fn og_gnomad(input: &Path, th: &Benign) -> (Vec<u8>, u64) {
    let mut out = Vec::new();
    let f = std::io::BufReader::new(fs::File::open(input).unwrap());
    let n = annotation::gnomad_sv_filter(f, &mut out, "4.1", th).unwrap();
    (out, n)
}

/// The 40 records: gnomAD-SV v4.1's sites (CC0 1.0), their INFO cut to the
/// keys the adapter reads and a few that look like them. They hold a record
/// at each threshold and one just under it, every SV type, and non-PASS
/// records, so each threshold decides at least one row.
const GNOMAD_SLICE: &str = "gnomad.v4.1.sv.sites.40-records.vcf";

#[test]
fn the_gnomad_sv_adapter_gives_the_awk_rows() {
    let input = fixture(GNOMAD_SLICE);
    let records = text(&input).lines().filter(|l| !l.starts_with('#')).count();
    assert_eq!(records, 40, "the public slice holds 40 records");
    let (og, n) = og_gnomad(&input, &BENIGN);
    assert!(n > 5 && n < 35, "the slice keeps some and drops some: {n}");
    assert_eq!(
        std::str::from_utf8(&og)
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with('#'))
            .count() as u64,
        n
    );
}

#[test]
fn a_planted_threshold_turns_the_adapter_red() {
    let input = fixture(GNOMAD_SLICE);
    let (good, _) = og_gnomad(&input, &BENIGN);
    // Real records sit at AF 0.001 and N_HOMALT 5 and just under each. None
    // sits near AN 1000 (the_adapter_is_awk_on_made_up_boundaries plants it).
    let planted = [
        Benign {
            af: 0.0011,
            ..BENIGN
        },
        Benign {
            af: 0.0009,
            ..BENIGN
        },
        Benign {
            homalt: 6.0,
            ..BENIGN
        },
        Benign {
            homalt: 4.0,
            ..BENIGN
        },
    ];
    for th in planted {
        let (out, _) = og_gnomad(&input, &th);
        assert_ne!(
            String::from_utf8_lossy(&out),
            String::from_utf8_lossy(&good),
            "{th:?} keeps the same rows: the slice does not test it"
        );
    }
}

/// Records made up for the edges the public slice cannot hold: no PASS
/// record of gnomAD-SV v4.1 has an AN under 1000, so the AN threshold is
/// decided here, beside empty and repeated keys, flags, numbers awk reads
/// by their prefix and lines too short to be records.
const BOUNDARIES: &str = "\
chr1\t100\tan_999\tN\t<DEL>\t.\tPASS\tEND=200;SVTYPE=DEL;AN=999;AF=0.5;N_HOMALT=50
chr1\t110\tan_1000\tN\t<DEL>\t.\tPASS\tEND=210;SVTYPE=DEL;AN=1000;AF=0.5;N_HOMALT=50
chr1\t120\tan_1001\tN\t<DUP>\t.\tPASS\tEND=220;SVTYPE=DUP;AN=1001;AF=0.5;N_HOMALT=50
chr1\t130\taf_below\tN\t<INS>\t.\tPASS\tEND=131;SVTYPE=INS;AN=2000;AF=0.000999;N_HOMALT=9
chr1\t140\taf_at\tN\t<INS>\t.\tPASS\tEND=141;SVTYPE=INS;AN=2000;AF=0.001;N_HOMALT=9
chr1\t150\taf_exp\tN\t<INV>\t.\tPASS\tEND=900;SVTYPE=INV;AN=2000;AF=1e-03;N_HOMALT=9
chr1\t160\thom_4\tN\t<DEL>\t.\tPASS\tEND=260;SVTYPE=DEL;AN=2000;AF=0.2;N_HOMALT=4
chr1\t170\thom_5\tN\t<DEL>\t.\tPASS\tEND=270;SVTYPE=DEL;AN=2000;AF=0.2;N_HOMALT=5
chr1\t180\thom_6\tN\t<DEL>\t.\tPASS\tEND=280;SVTYPE=DEL;AN=2000;AF=0.2;N_HOMALT=6
chr1\t190\tprefix\tN\t<DEL>\t.\tPASS\tEND=290;SVTYPE=DEL;AN=1000x;AF=.5;N_HOMALT=+5
chr1\t200\trepeat\tN\t<DEL>\t.\tPASS\tEND=300;SVTYPE=DEL;AN=10;AF=0.5;N_HOMALT=50;AN=5000
chr1\t210\tempty_af\tN\t<DEL>\t.\tPASS\tEND=310;SVTYPE=DEL;AN=5000;AF=;N_HOMALT=50
chr1\t220\tno_end\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;AN=5000;AF=0.5;N_HOMALT=50
chr1\t230\tflags\tN\t<DEL>\t.\tPASS\tMULTIALLELIC;END=330;SVTYPE=DEL;BOTHSIDES_SUPPORT;AN=5000;AF=0.5;N_HOMALT=50;AN_afr=1;AF=0.25=x
chr1\t240\tdecoys\tN\t<DUP>\t.\tPASS\tEND=340;SVTYPE=DUP;AN_afr=5000;AF_afr=0.5;N_HOMALT_afr=50;XAN=1
chr1\t250\tlower\tN\t<del>\t.\tPASS\tEND=350;SVTYPE=del;AN=5000;AF=0.5;N_HOMALT=50
chr1\t260\tcnv\tN\t<CNV>\t.\tPASS\tEND=360;SVTYPE=CNV;AN=5000;AF=0.5;N_HOMALT=50
chr1\t270\tfail\tN\t<DEL>\t.\tHIGH_NCR\tEND=370;SVTYPE=DEL;AN=5000;AF=0.5;N_HOMALT=50
chr1\t280\tlowpass\tN\t<DEL>\t.\tpass\tEND=380;SVTYPE=DEL;AN=5000;AF=0.5;N_HOMALT=50
chr1\t290\tseven\tN\t<DEL>\t.\tPASS
chr1\t300\tnine\tN\t<DEL>\t.\tPASS\tEND=400;SVTYPE=DEL;AN=5000;AF=0.5;N_HOMALT=50\tGT

#comment\tafter\tthe\theader\t.\t.\tPASS\tEND=1;SVTYPE=DEL;AN=5000;AF=0.5;N_HOMALT=50
";

#[test]
fn the_adapter_is_awk_on_made_up_boundaries() {
    let dir = scratch("boundaries");
    let input = dir.join("b.vcf");
    fs::write(&input, BOUNDARIES).unwrap();
    let (og, _) = og_gnomad(&input, &BENIGN);
    let kept: Vec<&str> = std::str::from_utf8(&og)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').nth(2).unwrap())
        .collect();
    assert_eq!(
        kept,
        [
            "an_1000", "an_1001", "af_at", "af_exp", "hom_5", "hom_6", "prefix", "repeat", "flags",
            "nine"
        ],
        "the rows the thresholds keep"
    );
}

#[test]
fn awk_reads_numbers_as_og_does() {
    let words = [
        "1000",
        "999",
        "1e3",
        "1E+3",
        "0.001",
        ".001",
        "1.",
        "0.0009999",
        "+5",
        "-5",
        "  7",
        "5abc",
        "abc",
        "",
        ".",
        "-",
        "1e",
        "1e+",
        "4.9999999",
        "00012",
    ];
    // Awk implementations disagree on hexadecimal and bare inf/nan. The
    // gnomAD-SV fields are decimal, and og gives these other forms zero.
    for word in ["0x10", "inf", "nan"] {
        assert_eq!(annotation::awk_number(word.as_bytes()), 0.0, "{word}");
    }
    let dir = scratch("numbers");
    let input = dir.join("words");
    fs::write(&input, words.join("\n") + "\n").unwrap();
    for awk in awks() {
        for t in ["1000", "0.001", "5", "0", "16"] {
            let prog = format!("{{ print ($0 + 0 < {t}) ? 1 : 0 }}");
            let got = run_awk(&awk, &[], &prog, &input);
            let got: Vec<&str> = std::str::from_utf8(&got).unwrap().lines().collect();
            let th: f64 = t.parse().unwrap();
            for (w, g) in words.iter().zip(got) {
                let og = if annotation::awk_number(w.as_bytes()) < th {
                    "1"
                } else {
                    "0"
                };
                assert_eq!(og, g, "{awk}: '{w}' + 0 < {t}");
            }
        }
    }
    let _ = fs::remove_dir_all(dir);
}

#[test]
fn the_mane_list_gives_the_awk_rows() {
    let input = fixture("MANE.GRCh38.v1.5.summary.30-lines.txt");
    assert_eq!(
        text(&input).lines().count(),
        30,
        "the public slice is 30 lines"
    );
    let mut og = Vec::new();
    let f = std::io::BufReader::new(fs::File::open(&input).unwrap());
    let n = annotation::mane_select(f, &mut og).unwrap();
    assert!(
        n > 20 && n < 29,
        "the slice drops its Plus Clinical and NR_ rows: {n}"
    );
    // A summary whose columns move is read by name.
    let dir = scratch("mane-cols");
    let moved = dir.join("moved.txt");
    let mut w = fs::File::create(&moved).unwrap();
    for l in text(&input).lines() {
        let mut f: Vec<&str> = l.split('\t').collect();
        f.swap(5, 9);
        writeln!(w, "{}", f.join("\t")).unwrap();
    }
    drop(w);
    let mut og2 = Vec::new();
    annotation::mane_select(
        std::io::BufReader::new(fs::File::open(&moved).unwrap()),
        &mut og2,
    )
    .unwrap();
    assert_eq!(og2, og);
    let _ = fs::remove_dir_all(dir);
}

fn checkout(name: &str, extra: &str) -> PathBuf {
    let d = scratch(name);
    let v = text(&root().join("versions.env"));
    fs::write(d.join("versions.env"), format!("{v}\n{extra}\n")).unwrap();
    d
}

fn run_for(root: &Path, genome: &Path, script: &str, more: &[(&str, &str)]) -> Run {
    let mut m: BTreeMap<String, String> = BTreeMap::new();
    m.insert("PATH".into(), std::env::var("PATH").unwrap_or_default());
    for (k, v) in more {
        m.insert((*k).into(), (*v).into());
    }
    let mut err = Vec::new();
    Run::new(
        root,
        Vars::from_map(m),
        script,
        &genome.to_string_lossy(),
        true,
        &mut err,
    )
    .unwrap_or_else(|c| panic!("Run::new {c}: {}", String::from_utf8_lossy(&err)))
}

struct Free(Option<String>);
impl Probe for Free {
    fn free_kib(&self, _: &Path) -> Option<String> {
        self.0.clone()
    }
    fn used_kib(&self, _: &Path) -> Option<String> {
        None
    }
}

/// Small sizes for the preflight tests instead of the real ones: the four
/// data files hold 10241 bytes, one byte more than 10 KiB.
const SCORE_PINS: &str = r#"CADD_SNV_BYTES="4096"
CADD_INDEL_BYTES="2048"
SPLICEAI_MASKED_SNV_PIN="spliceai_scores.masked.snv.hg38.vcf.gz gzip-ends 3072:aa:bb"
SPLICEAI_MASKED_INDEL_PIN="spliceai_scores.masked.indel.hg38.vcf.gz gzip-ends 1025:cc:dd""#;

/// annotation_score_disk_ok DIR KEYS from setup.sh, with `df` answering
/// FREE as the free KiB: its exit code and stderr.
#[test]
fn the_score_preflight_is_annotation_score_disk_ok() {
    let root = checkout("preflight", SCORE_PINS);
    let g = root.join("my genome");
    let dir = g.join("annotations");
    fs::create_dir_all(&dir).unwrap();
    let script = "./scripts/my setup.sh";
    let r = run_for(&root, &g, script, &[]);
    let keys = format!(
        "{} {}",
        r.version("CADD_FILES"),
        r.version("SPLICEAI_MASKED_FILES")
    );
    const MARGIN: u64 = 5 * 1_048_576;
    let check = |name: &str, free: &str| {
        let mut err = Vec::new();
        let ok = annotation::annotation_score_disk_ok(
            &r,
            &Free(Some(free.to_owned())),
            &dir,
            &keys,
            &mut err,
        );
        let _ = name;
        (ok, String::from_utf8(err).unwrap())
    };
    let kib = |k: u64| (k + MARGIN).to_string();
    // 10241 bytes do not fit in 10 KiB: a disk one byte short is refused.
    let (ok, said) = check("one byte short", &kib(10));
    assert!(!ok);
    assert!(said.contains("needs 10241 more bytes"), "{said}");
    assert!(said.contains("my\\ setup.sh --annotation-scores"), "{said}");
    assert!(check("one KiB more", &kib(11)).0);
    assert!(!check("no margin", "11").0);
    // A partial download counts: one byte of the CADD SNVs is there.
    let part = dir.join("whole_genome_SNVs.tsv.gz.part");
    fs::write(&part, b"x").unwrap();
    assert!(check("a .part of one byte", &kib(10)).0);
    assert!(!check("a .part of one byte, a KiB short", &kib(9)).0);
    fs::remove_file(&part).unwrap();
    // A data file of its pinned size is credited (its index is fetched),
    // one of another size is not.
    let snv = dir.join("whole_genome_SNVs.tsv.gz");
    fs::File::create(&snv).unwrap().set_len(4096).unwrap();
    assert!(check("a whole file is credited", &kib(7)).0);
    assert!(!check("a whole file is credited, a byte short", &kib(6)).0);
    fs::File::create(&snv).unwrap().set_len(4095).unwrap();
    assert!(!check("a file of another size", &kib(7)).0);
    // A free space that is not a number is a refusal.
    assert!(!check("df gives no number", "x").0);
    assert!(!check("df gives nothing", "").0);
    // Every pair there needs nothing, and then no df at all.
    for f in [
        "whole_genome_SNVs.tsv.gz",
        "gnomad.genomes.r4.0.indel.tsv.gz",
        "spliceai_scores.masked.snv.hg38.vcf.gz",
        "spliceai_scores.masked.indel.hg38.vcf.gz",
    ] {
        fs::write(dir.join(f), b"x").unwrap();
        fs::write(dir.join(format!("{f}.tbi")), b"x").unwrap();
    }
    assert!(check("all there", "0").0);
    let mut err = Vec::new();
    assert!(annotation::annotation_score_disk_ok(
        &r,
        &Free(None),
        &dir,
        &keys,
        &mut err
    ));
    let _ = fs::remove_dir_all(root);
}

#[test]
fn raw_spliceai_names_replace_the_first_masked() {
    assert_eq!(
        annotation::raw_name("spliceai_scores.masked.snv.hg38.vcf.gz"),
        "spliceai_scores.raw.snv.hg38.vcf.gz"
    );
    assert_eq!(
        annotation::raw_name("a.masked.masked.gz"),
        "a.raw.masked.gz"
    );
    assert_eq!(annotation::raw_name("plain.gz"), "plain.gz");
}

#[test]
fn the_scores_row_names_what_step_30_reads() {
    let c = og_setup::components::by_flag("--annotation-scores").unwrap();
    assert_eq!(c.steps, "30");
    let step = text(&root().join("scripts/30-vcfanno.sh"));
    for p in c.installed {
        let name = p.strip_prefix("annotations/").expect("under annotations/");
        let data = name.strip_suffix(".tbi").unwrap_or(name);
        // Step 30 names SpliceAI's files through versions.env's pins.
        let named = step.contains(&format!("/genome/annotations/{data}"))
            || (data.starts_with("spliceai_scores.masked.")
                && text(&root().join("versions.env")).contains(&format!(
                    "SPLICEAI_MASKED_{}_PIN=\"{data} ",
                    if data.contains(".snv.") {
                        "SNV"
                    } else {
                        "INDEL"
                    }
                )));
        assert!(named, "step 30 does not read {data}");
    }
    assert_eq!(c.installed.len(), 12, "six score files and their indexes");
}

/// A zip of one stored member NAME holding BODY.
fn stored_zip(name: &str, body: &[u8]) -> Vec<u8> {
    let mut crc = flate2::Crc::new();
    crc.update(body);
    let (crc, len, n) = (crc.sum(), body.len() as u32, name.len() as u16);
    let mut z = Vec::new();
    let le32 = |z: &mut Vec<u8>, v: u32| z.extend_from_slice(&v.to_le_bytes());
    let le16 = |z: &mut Vec<u8>, v: u16| z.extend_from_slice(&v.to_le_bytes());
    le32(&mut z, 0x0403_4b50);
    for v in [20, 0, 0, 0, 0] {
        le16(&mut z, v);
    }
    le32(&mut z, crc);
    le32(&mut z, len);
    le32(&mut z, len);
    le16(&mut z, n);
    le16(&mut z, 0);
    z.extend_from_slice(name.as_bytes());
    z.extend_from_slice(body);
    let central = z.len() as u32;
    le32(&mut z, 0x0201_4b50);
    for v in [20, 20, 0, 0, 0, 0] {
        le16(&mut z, v);
    }
    le32(&mut z, crc);
    le32(&mut z, len);
    le32(&mut z, len);
    for v in [n, 0, 0, 0, 0] {
        le16(&mut z, v);
    }
    le32(&mut z, 0);
    le32(&mut z, 0);
    z.extend_from_slice(name.as_bytes());
    let size = z.len() as u32 - central;
    le32(&mut z, 0x0605_4b50);
    for v in [0, 0, 1, 1] {
        le16(&mut z, v);
    }
    le32(&mut z, size);
    le32(&mut z, central);
    le16(&mut z, 0);
    z
}

/// REVEL now converts on the host, so the host's sort orders it: on a Mac
/// BSD sort, where the container had GNU sort. Both give chromosomes in
/// version order and positions by number.
#[test]
fn revel_sorts_on_the_host_as_in_the_container() {
    let rows = [
        ("X", "500"),
        ("10", "7"),
        ("2", "100"),
        ("1", "20"),
        ("22", "3"),
        ("Y", "1"),
        ("1", "3"),
        ("2", "99"),
        ("10", "1000"),
        ("9", "5"),
        ("1", "100"),
        ("X", "60"),
    ];
    let mut csv =
        String::from("chr,hg19_pos,grch38_pos,ref,alt,aaref,aaalt,REVEL,Ensembl_transcriptid\n");
    for (c, p) in rows {
        csv.push_str(&format!("{c},1,{p},A,G,K,E,0.5,ENST1\n"));
    }
    csv.push_str("3,1,.,A,G,K,E,0.5,ENST1\n");
    let dir = scratch("revel");
    let zip = dir.join("revel.zip");
    fs::write(
        &zip,
        stored_zip("revel_with_transcript_ids", csv.as_bytes()),
    )
    .unwrap();
    let tsv = dir.join("revel.tsv");
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let args = [
        zip.to_string_lossy().into_owned(),
        tsv.to_string_lossy().into_owned(),
    ];
    assert_eq!(
        og_setup::revel::cli(&args, &mut out, &mut err),
        0,
        "{}",
        String::from_utf8_lossy(&err)
    );
    let got: Vec<String> = text(&tsv)
        .lines()
        .skip(1)
        .map(|l| l.split('\t').take(2).collect::<Vec<_>>().join(":"))
        .collect();
    let want = [
        "chr1:3",
        "chr1:20",
        "chr1:100",
        "chr2:99",
        "chr2:100",
        "chr9:5",
        "chr10:7",
        "chr10:1000",
        "chr22:3",
        "chrX:60",
        "chrX:500",
        "chrY:1",
    ];
    assert_eq!(got, want);
    let _ = fs::remove_dir_all(dir);
}

fn sha256_hex(b: &[u8]) -> String {
    use sha2::Digest;
    sha2::Sha256::digest(b)
        .iter()
        .map(|x| format!("{x:02x}"))
        .collect()
}

fn gzip(b: &[u8]) -> Vec<u8> {
    let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
    e.write_all(b).unwrap();
    e.finish().unwrap()
}

/// og's registry lists annotsv-data and exomiser-data as made (their
/// installers unpack, filter and write what they install), with this file
/// as the test that ties each installed path of their rows to what the
/// installer writes. Both run here on small archives in the downloads
/// folder, which fetch checks and keeps, so nothing is downloaded and no
/// container runs, and every path their rows install is there afterwards.
/// AnnotSV's gnomAD-SV merge runs in its container and is left to the
/// fake-docker cases; so are annotation-scores' bgzip and tabix, whose
/// paths the_scores_row_names_what_step_30_reads holds to what step 30
/// reads.
#[test]
fn the_annotsv_data_and_exomiser_data_rows_name_what_their_installers_write() {
    let base = scratch("made");
    let (g, dl) = (base.join("g"), base.join("dl"));
    fs::create_dir_all(&g).unwrap();
    fs::create_dir_all(dl.join("exomiser")).unwrap();
    let v = |k: &str| {
        let t = text(&root().join("versions.env"));
        t.lines()
            .find_map(|l| l.strip_prefix(&format!("{k}=\"")))
            .and_then(|l| l.strip_suffix('"'))
            .unwrap_or_else(|| panic!("versions.env has no {k}"))
            .to_owned()
    };
    // The AnnotSV bundle: a real tar.gz holding Genes/GRCh38.
    let tree = base.join("tree");
    fs::create_dir_all(tree.join("Annotations_Human/Genes/GRCh38")).unwrap();
    fs::write(tree.join("Annotations_Human/Genes/GRCh38/genes.tsv"), "g\n").unwrap();
    let bundle = dl.join(format!(
        "Annotations_Human_{}.tar.gz",
        v("ANNOTSV_ANNOTATIONS_VERSION")
    ));
    let tar = Command::new("tar")
        .arg("-czf")
        .arg(&bundle)
        .arg("-C")
        .arg(&tree)
        .arg("Annotations_Human")
        .status()
        .unwrap();
    assert!(tar.success());
    // The MANE summary, gzipped, under its pin given as setup.sh's override.
    let mane = gzip(text(&fixture("MANE.GRCh38.v1.5.summary.30-lines.txt")).as_bytes());
    let rel = v("MANE_RELEASE");
    fs::write(dl.join(format!("MANE.GRCh38.v{rel}.summary.txt.gz")), &mane).unwrap();
    // Exomiser's two zips, each one stored file in its release folder.
    let ev = v("EXOMISER_DATA_VERSION");
    let mut pins = String::new();
    for (part, var) in [
        ("hg38", "EXOMISER_HG38_SHA256"),
        ("phenotype", "EXOMISER_PHENOTYPE_SHA256"),
    ] {
        let z = stored_zip(
            &format!("{ev}_{part}/{ev}_{part}.mv.db"),
            format!("Exomiser {part}\n").as_bytes(),
        );
        fs::write(dl.join(format!("exomiser/{ev}_{part}.zip")), &z).unwrap();
        pins.push_str(&format!("{var}=\"{}\"\n", sha256_hex(&z)));
    }
    let ck = checkout("made-root", &pins);
    std::os::unix::fs::symlink(root().join("assets"), ck.join("assets")).unwrap();
    let r = run_for(
        &ck,
        &g,
        "setup.sh",
        &[
            ("OG_DOWNLOADS", &dl.to_string_lossy()),
            ("MANE_SUMMARY_SHA256", &sha256_hex(&mane)),
        ],
    );
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let said = |out: &[u8], err: &[u8]| {
        format!(
            "{}{}",
            String::from_utf8_lossy(out),
            String::from_utf8_lossy(err)
        )
    };
    assert_eq!(
        annotation::annotsv_bundle(&r, &mut out, &mut err),
        0,
        "{}",
        said(&out, &err)
    );
    assert_eq!(
        annotation::annotsv_mane(&r, &mut out, &mut err),
        0,
        "{}",
        said(&out, &err)
    );
    assert_eq!(
        annotation::exomiser_data(&r, &mut out, &mut err),
        0,
        "{}",
        said(&out, &err)
    );
    // fetch found each download in place and checked it.
    let s = said(&out, &err);
    assert!(s.contains("matches its gzip check; not downloaded"), "{s}");
    assert!(s.contains("matches its sha256; not downloaded"), "{s}");
    assert!(!s.contains("Downloading Exomiser"), "{s}");
    for key in ["annotsv-data", "exomiser-data"] {
        let c = og_setup::components::by_key(key).unwrap();
        assert!(!c.installed.is_empty(), "{key}");
        for p in c.installed {
            let p = p.replace("${EXOMISER_DATA_VERSION}", &ev);
            assert!(g.join(&p).exists(), "{key}: {p} is not written");
        }
    }
    let _ = fs::remove_dir_all(base);
    let _ = fs::remove_dir_all(ck);
}

fn stage_dirs(dir: &Path, prefix: &str) -> Vec<String> {
    let want = format!(".{prefix}.");
    let mut found = Vec::new();
    if let Ok(rd) = fs::read_dir(dir) {
        for entry in rd.flatten() {
            let name = entry.file_name().to_string_lossy().into_owned();
            if name.starts_with(&want) {
                found.push(name);
            }
        }
    }
    found.sort();
    found
}

fn seed_complete_cadd_and_spliceai(ann: &Path) {
    for f in [
        "whole_genome_SNVs.tsv.gz",
        "whole_genome_SNVs.tsv.gz.tbi",
        "gnomad.genomes.r4.0.indel.tsv.gz",
        "gnomad.genomes.r4.0.indel.tsv.gz.tbi",
        "spliceai_scores.masked.snv.hg38.vcf.gz",
        "spliceai_scores.masked.snv.hg38.vcf.gz.tbi",
        "spliceai_scores.masked.indel.hg38.vcf.gz",
        "spliceai_scores.masked.indel.hg38.vcf.gz.tbi",
    ] {
        fs::write(ann.join(f), b"ok\n").unwrap();
    }
}

fn wait_until(what: &str, limit: std::time::Duration, mut pred: impl FnMut() -> bool) {
    let start = std::time::Instant::now();
    while !pred() {
        assert!(
            start.elapsed() < limit,
            "timed out waiting for {what} after {limit:?}"
        );
        std::thread::sleep(std::time::Duration::from_millis(25));
    }
}

/// Signal cancellation during REVEL or AlphaMissense staging must remove
/// the stage before releasing `.setup-scores.lock`
/// and exiting 128 + signal, matching Bash's `trap 'rm -rf "$stage"' EXIT`.
#[test]
fn signal_during_score_stage_removes_staging_directory() {
    use std::os::unix::fs::PermissionsExt;
    const CHILD_ENV: &str = "OG_TEST_ANNOT_STAGE_SIGNAL_CHILD";

    if let Ok(spec) = std::env::var(CHILD_ENV) {
        let mut parts = spec.splitn(2, '|');
        let ck = PathBuf::from(parts.next().unwrap());
        let g = PathBuf::from(parts.next().unwrap());
        let dl = g.join("downloads");
        let eng = g.join("fake-docker");
        let r = run_for(
            &ck,
            &g,
            "setup.sh",
            &[
                ("OG_DOWNLOADS", &dl.to_string_lossy()),
                ("CONTAINER_ENGINE", &eng.to_string_lossy()),
                ("FETCH_TRIES", "1"),
                ("FETCH_WAIT", "0"),
            ],
        );
        let rc = annotation::annotation_scores(&r, &mut std::io::stdout(), &mut std::io::stderr());
        std::process::exit(i32::from(rc));
    }

    for (kind, sig, want_code) in [
        ("revel", rustix::process::Signal::TERM, 143),
        ("revel", rustix::process::Signal::INT, 130),
        ("alphamissense", rustix::process::Signal::TERM, 143),
    ] {
        let base = scratch(&format!("stage-sig-{kind}"));
        let g = base.join("g");
        let ann = g.join("annotations");
        let dl = g.join("downloads");
        fs::create_dir_all(&ann).unwrap();
        fs::create_dir_all(&dl).unwrap();
        seed_complete_cadd_and_spliceai(&ann);

        let csv = b"chr,hg19_pos,grch38_pos,ref,alt,aaref,aaalt,REVEL,Ensembl_transcriptid\n1,20,30,A,G,K,E,0.5,ENST1\n";
        let revel_zip = stored_zip("revel_with_transcript_ids", csv);
        let revel_sha = sha256_hex(&revel_zip);
        fs::write(dl.join("revel-v1.3_all_chromosomes.zip"), &revel_zip).unwrap();

        let am_bytes = b"alphamissense-stub\n";
        let am_sha = sha256_hex(am_bytes);
        fs::write(ann.join("AlphaMissense_hg38.tsv.gz"), am_bytes).unwrap();

        if kind == "alphamissense" {
            fs::write(ann.join("revel_grch38.tsv.gz"), b"ok\n").unwrap();
            fs::write(ann.join("revel_grch38.tsv.gz.tbi"), b"ok\n").unwrap();
        }

        let ck = checkout(
            &format!("stage-sig-ck-{kind}"),
            "CADD_BASE_URL=\"http://127.0.0.1:1\"\nSPLICEAI_MASKED_BASE_URL=\"http://127.0.0.1:1\"",
        );
        fs::create_dir_all(ck.join("assets")).unwrap();
        let table = format!(
            "id\tinstallers\tsteps\tpath\tparts\turl\tcheck\tvalue\tbytes\tlicence\tinstalled\n\
             revel\tannotation-scores\t30\tdownloads/revel-v1.3_all_chromosomes.zip\t\thttps://example.invalid/revel.zip\tsha256\t{revel_sha}\t100\tREVEL\tannotations/revel_grch38.tsv.gz annotations/revel_grch38.tsv.gz.tbi\n\
             alphamissense\tannotation-scores\t30\tannotations/AlphaMissense_hg38.tsv.gz\t\thttps://example.invalid/am.tsv.gz\tsha256\t{am_sha}\t100\tAM\t-\n"
        );
        fs::write(ck.join("assets/data-sources.tsv"), table).unwrap();

        let ready = base.join("ready");
        let eng = g.join("fake-docker");
        let script = format!(
            "#!/bin/sh\nif [ \"$1\" = image ] && [ \"$2\" = inspect ]; then exit 0; fi\nif [ \"$1\" = run ]; then\n  : > '{}'\n  exec sleep 60\nfi\nexit 0\n",
            ready.display()
        );
        fs::write(&eng, script).unwrap();
        fs::set_permissions(&eng, fs::Permissions::from_mode(0o755)).unwrap();

        let mut child = Command::new(std::env::current_exe().unwrap())
            .args([
                "--exact",
                "signal_during_score_stage_removes_staging_directory",
                "--nocapture",
            ])
            .env(CHILD_ENV, format!("{}|{}", ck.display(), g.display()))
            .spawn()
            .unwrap();

        wait_until(
            &format!("{kind} stage ready"),
            std::time::Duration::from_secs(15),
            || ready.exists(),
        );
        let before = stage_dirs(&ann, kind);
        assert!(
            !before.is_empty(),
            "expected a .{kind}.XXXXXX staging dir while running, found none"
        );

        let pid = rustix::process::Pid::from_raw(child.id() as i32).unwrap();
        rustix::process::kill_process(pid, sig).unwrap();
        let status = child.wait().unwrap();
        assert_eq!(
            status.code(),
            Some(want_code),
            "{kind}: expected exit {want_code}, got {status:?}"
        );
        assert!(
            !ann.join(".setup-scores.lock").exists(),
            "{kind}: .setup-scores.lock was not removed on signal"
        );
        let after = stage_dirs(&ann, kind);
        let _ = fs::remove_dir_all(&base);
        let _ = fs::remove_dir_all(&ck);
        assert!(
            after.is_empty(),
            "{kind}: signal exit leaked staging dir(s): {after:?}"
        );
    }
}

/// Reclaim released og stages and keep live, legacy, and unrelated paths.
#[test]
fn abandoned_score_stages_are_reclaimed_under_the_scores_lock() {
    let base = scratch("reclaim-stages");
    let g = base.join("g");
    let ann = g.join("annotations");
    fs::create_dir_all(&ann).unwrap();
    seed_complete_cadd_and_spliceai(&ann);
    for f in [
        "revel_grch38.tsv.gz",
        "revel_grch38.tsv.gz.tbi",
        "AlphaMissense_hg38.tsv.gz",
        "AlphaMissense_hg38.tsv.gz.tbi",
    ] {
        fs::write(ann.join(f), b"ok\n").unwrap();
    }

    let stale_revel = ann.join(".revel.og-Ab12Cd");
    let stale_am = ann.join(".alphamissense.og-Zy98Xw");
    let live_revel = ann.join(".revel.og-Live01");
    let legacy_revel = ann.join(".revel.Ab12Cd");
    let unrelated = ann.join(".revel.not-six");
    let keep_file = ann.join(".keep");
    fs::create_dir_all(&stale_revel).unwrap();
    fs::write(stale_revel.join("revel_grch38.tsv"), b"stale\n").unwrap();
    fs::create_dir_all(&stale_am).unwrap();
    fs::write(stale_am.join("AlphaMissense_hg38.tsv.gz"), b"stale\n").unwrap();
    fs::create_dir(&live_revel).unwrap();
    let live_owner = fs::File::open(&live_revel).unwrap();
    live_owner.lock().unwrap();
    fs::create_dir(&legacy_revel).unwrap();
    fs::create_dir_all(&unrelated).unwrap();
    fs::write(&keep_file, b"keep\n").unwrap();

    let ck = checkout(
        "reclaim-stages-ck",
        "CADD_BASE_URL=\"http://127.0.0.1:1\"\nSPLICEAI_MASKED_BASE_URL=\"http://127.0.0.1:1\"",
    );
    let r = run_for(&ck, &g, "setup.sh", &[]);
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let rc = annotation::annotation_scores(&r, &mut out, &mut err);
    assert_eq!(
        rc,
        0,
        "{}{}",
        String::from_utf8_lossy(&out),
        String::from_utf8_lossy(&err)
    );
    assert!(
        !stale_revel.exists(),
        "abandoned .revel stage was not reclaimed"
    );
    assert!(
        !stale_am.exists(),
        "abandoned .alphamissense stage was not reclaimed"
    );
    assert!(live_revel.exists(), "a stage with a live owner was removed");
    assert!(
        legacy_revel.exists(),
        "a stage with unknown ownership was removed"
    );
    assert!(unrelated.exists(), "unrelated dir was removed");
    assert!(keep_file.exists(), "unrelated file was removed");

    let _ = fs::remove_dir_all(&base);
    let _ = fs::remove_dir_all(&ck);
}

#[cfg(all(target_os = "linux", target_env = "gnu"))]
#[path = "annotation/score_races.rs"]
mod score_races;
