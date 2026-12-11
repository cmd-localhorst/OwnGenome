use super::*;
use rustix::process::{Pid, Signal, kill_process};
use std::os::unix::fs::PermissionsExt;
use std::process::{Child, ExitStatus};
use std::time::Duration;

struct Fixture {
    base: PathBuf,
    checkout: PathBuf,
    genome: PathBuf,
}

impl Fixture {
    fn new(name: &str) -> Self {
        let base = scratch(name);
        let genome = base.join("genome");
        let ann = genome.join("annotations");
        let dl = genome.join("downloads");
        fs::create_dir_all(&ann).unwrap();
        fs::create_dir_all(&dl).unwrap();
        seed_complete_cadd_and_spliceai(&ann);
        for file in ["AlphaMissense_hg38.tsv.gz", "AlphaMissense_hg38.tsv.gz.tbi"] {
            fs::write(ann.join(file), b"installed\n").unwrap();
        }

        let csv = b"chr,hg19_pos,grch38_pos,ref,alt,aaref,aaalt,REVEL,Ensembl_transcriptid\n1,20,30,A,G,K,E,0.5,ENST1\n";
        let zip = stored_zip("revel_with_transcript_ids", csv);
        fs::write(dl.join("revel-v1.3_all_chromosomes.zip"), &zip).unwrap();
        let checkout = checkout(&format!("{name}-checkout"), "");
        fs::create_dir_all(checkout.join("assets")).unwrap();
        fs::write(
            checkout.join("assets/data-sources.tsv"),
            format!(
                "id\tinstallers\tsteps\tpath\tparts\turl\tcheck\tvalue\tbytes\tlicence\tinstalled\n\
                 revel\tannotation-scores\t30\tdownloads/revel-v1.3_all_chromosomes.zip\t\thttps://example.invalid/revel.zip\tsha256\t{}\t100\tREVEL\tannotations/revel_grch38.tsv.gz annotations/revel_grch38.tsv.gz.tbi\n",
                sha256_hex(&zip)
            ),
        )
        .unwrap();
        let engine = genome.join("fake-docker");
        fs::write(
            &engine,
            "#!/bin/sh\nif [ \"$1\" = image ] && [ \"$2\" = inspect ]; then exit 0; fi\n\
             if [ \"$1\" = ps ]; then exit 0; fi\n\
             [ \"$1\" = run ] || exit 2\nprintf '%s\\n' \"$$\" > \"$OG_ANNOTATION_WRITER\"\n\
             exec sleep 60\n",
        )
        .unwrap();
        fs::set_permissions(&engine, fs::Permissions::from_mode(0o755)).unwrap();
        assert!(
            Command::new("cc")
                .args(["-shared", "-fPIC", "-Wall", "-Wextra", "-Werror", "-o"])
                .arg(base.join("gates.so"))
                .arg(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/annotation/score_gates.c"))
                .arg("-ldl")
                .status()
                .unwrap()
                .success()
        );
        Self {
            base,
            checkout,
            genome,
        }
    }

    fn spawn(&self, name: &str, action: &str) -> Installer {
        let child = Command::new(std::env::current_exe().unwrap())
            .args([
                "--exact",
                "signal_during_score_stage_removes_staging_directory",
                "--nocapture",
            ])
            .env(
                "OG_TEST_ANNOT_STAGE_SIGNAL_CHILD",
                format!("{}|{}", self.checkout.display(), self.genome.display()),
            )
            .env("LD_PRELOAD", self.base.join("gates.so"))
            .env("OG_ANNOTATION_GATE_ACTION", action)
            .env("OG_ANNOTATION_GATE", self.base.join(format!("{name}.gate")))
            .env(
                "OG_ANNOTATION_WRITER",
                self.base.join(format!("{name}.writer")),
            )
            .stdout(fs::File::create(self.base.join(format!("{name}.out"))).unwrap())
            .spawn()
            .unwrap();
        Installer(child)
    }

    fn wait(&self, file: &str) {
        wait_until(file, Duration::from_secs(12), || {
            self.base.join(file).exists()
        });
    }

    fn writer(&self, name: &str) -> Pid {
        let marker = self.base.join(format!("{name}.writer"));
        let mut pid = None;
        wait_until("writer PID", Duration::from_secs(12), || {
            pid = fs::read_to_string(&marker)
                .ok()
                .and_then(|s| s.trim().parse().ok())
                .and_then(Pid::from_raw);
            pid.is_some()
        });
        pid.unwrap()
    }

    fn resume(&self, name: &str) {
        fs::write(self.base.join(format!("{name}.gate.resume")), b"").unwrap();
    }
}

impl Drop for Fixture {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.base);
        let _ = fs::remove_dir_all(&self.checkout);
    }
}

struct Installer(Child);

impl Installer {
    fn signal(&self, sig: Signal) {
        kill_process(Pid::from_raw(self.0.id() as i32).unwrap(), sig).unwrap();
    }

    fn wait(&mut self) -> ExitStatus {
        let mut status = None;
        wait_until("installer exit", Duration::from_secs(12), || {
            status = self.0.try_wait().unwrap();
            status.is_some()
        });
        status.unwrap()
    }
}

impl Drop for Installer {
    fn drop(&mut self) {
        let _ = self.0.kill();
        let _ = self.0.wait();
    }
}

#[test]
fn a_second_scores_waiter_cannot_replace_a_live_lock_or_stage() {
    let fixture = Fixture::new("score-waiters");
    let ann = fixture.genome.join("annotations");
    let scores = ann.join(".setup-scores.lock.flock");

    // The first installer holds the scores locks and stops right after it
    // made its REVEL stage.
    let mut first = fixture.spawn("first", "mkdir");
    fixture.wait("first.gate");
    let live = stage_dirs(&ann, "revel").pop().unwrap();
    let mut second = fixture.spawn("second", "");
    let second_writer = fixture.base.join("second.writer");
    wait_until(
        "second installer to block or reach its writer",
        Duration::from_secs(12),
        || {
            second_writer.exists()
                || text(&fixture.base.join("second.out")).contains("Waiting for ")
        },
    );
    assert!(
        !second_writer.exists(),
        "both installers reached their writers"
    );
    assert!(
        ann.join(&live).is_dir(),
        "the waiter removed live REVEL stage {live}"
    );

    fixture.resume("first");
    fixture.wait("first.writer");
    assert!(ann.join(&live).is_dir());
    assert!(
        !second_writer.exists(),
        "the second installer started writing"
    );
    let first_writer = fixture.writer("first");
    first.signal(Signal::KILL);
    assert!(!first.wait().success());
    kill_process(first_writer, Signal::KILL).unwrap();
    fixture.writer("second");
    assert!(
        !ann.join(&live).exists(),
        "SIGKILL left an owned stage on retry"
    );
    second.signal(Signal::TERM);
    assert_eq!(second.wait().code(), Some(143));
    // The kernel lock file stays, empty, for the next installer; the old
    // PID folder is never made.
    assert_eq!(fs::metadata(&scores).unwrap().len(), 0);
    assert!(!ann.join(".setup-scores.lock").exists());
}

#[test]
fn term_after_stage_mkdir_cannot_drain_cleanup_before_registration() {
    let fixture = Fixture::new("score-mkdir-signal");
    let ann = fixture.genome.join("annotations");
    let mut installer = fixture.spawn("installer", "mkdir");
    fixture.wait("installer.gate");
    assert_eq!(stage_dirs(&ann, "revel").len(), 1);
    let tasks = PathBuf::from(format!("/proc/{}/task", installer.0.id()));
    let watcher = fs::read_dir(tasks)
        .unwrap()
        .flatten()
        .map(|entry| entry.path())
        .find(|task| text(&task.join("comm")).trim() == "og-lock-signals")
        .unwrap();
    installer.signal(Signal::TERM);

    // Resume mkdir only once the signal watcher tried to drain cleanup. The
    // old watcher exits before this happens; with the fix it waits on CLEANUP.
    wait_until(
        "signal watcher exit or cleanup mutex wait",
        Duration::from_secs(12),
        || {
            installer.0.try_wait().unwrap().is_some()
                || fs::read_to_string(watcher.join("wchan")).is_ok_and(|w| w.contains("futex"))
        },
    );
    fixture.resume("installer");
    assert_eq!(installer.wait().code(), Some(143));
    assert!(
        stage_dirs(&ann, "revel").is_empty(),
        "SIGTERM left a stage created before cleanup registration"
    );
    assert!(!ann.join(".setup-scores.lock").exists());
}
