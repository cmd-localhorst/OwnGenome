//! Installer locks use flock on persistent files. Closing the last
//! descriptor releases the lock, even if its owner is killed. Never unlink
//! a lock file: waiters may already have its inode open.
//!
//! The scores installer also holds a flock on its annotations directory,
//! which Bash shares through `og setup lock-scores`. Staging folders made
//! with [`create_cleanup_dir`] are removed when SIGINT, SIGTERM or SIGHUP
//! ends og, after its children stop ([`crate::child`]).

use rustix::fs::{FlockOperation, flock};
use rustix::io::Errno;
use std::fs::{self, File, TryLockError};
use std::io::{self, Write};
use std::os::fd::AsFd;
use std::path::{Path, PathBuf};
use std::sync::{Mutex, MutexGuard, OnceLock};

use rustix::fs::{Mode, OFlags};

/// Owns the open file description that holds the lock.
#[derive(Debug)]
pub struct Lock(File);

impl Lock {
    /// A descriptor to give to a child whose writes must stay locked if
    /// the installer dies while waiting for it.
    pub(crate) fn duplicate(&self) -> io::Result<File> {
        self.0.try_clone()
    }
}

/// Temporary staging paths this process owns, removed by [`on_signals`] after
/// children stop and before held locks are released.
static CLEANUP: Mutex<Vec<PathBuf>> = Mutex::new(Vec::new());

fn cleanup_paths() -> MutexGuard<'static, Vec<PathBuf>> {
    CLEANUP
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
}

/// Serialize local stage entry changes with signal cleanup. The operation
/// must finish without starting or waiting for a managed child, since the
/// signal watcher stops and reaps those children before removing stages.
pub(crate) fn with_stage_write<T>(operation: impl FnOnce() -> T) -> T {
    let _cleanup = cleanup_paths();
    operation()
}

/// Creates and registers a stage while the signal watcher cannot drain the
/// registry. Keep the returned directory lock open until the stage is removed.
pub(crate) fn create_cleanup_dir(path: &Path) -> io::Result<File> {
    let mut paths = cleanup_paths();
    fs::create_dir(path)?;
    match try_lock_directory(path) {
        Ok(owner) => {
            paths.push(path.to_owned());
            Ok(owner)
        }
        Err(e) => {
            let _ = fs::remove_dir(path);
            Err(e)
        }
    }
}

pub(crate) fn try_lock_directory(path: &Path) -> io::Result<File> {
    let file = File::open(path)?;
    flock(&file, FlockOperation::NonBlockingLockExclusive)?;
    Ok(file)
}

/// Unregisters PATH after normal cleanup in Drop.
pub(crate) fn unregister_cleanup(path: &Path) {
    let mut c = cleanup_paths();
    if let Some(i) = c.iter().rposition(|p| p == path) {
        c.remove(i);
    }
}

/// Once per process, before the first lock is made: on SIGINT, SIGTERM or
/// SIGHUP, stop and reap every child og started, then exit to release the
/// locks. As in the shell, the exit status is 128 + the signal (130, 143,
/// 129). Signals ignored at startup stay ignored, including SIGHUP under
/// nohup and SIGINT for a command started in the shell with `&`.
fn on_signals() -> std::io::Result<()> {
    use signal_hook::consts::{SIGHUP, SIGINT, SIGTERM};
    static ARMED: OnceLock<Result<(), String>> = OnceLock::new();
    ARMED
        .get_or_init(|| {
            let ignored = ignored_at_start();
            let watch: Vec<i32> = [SIGINT, SIGTERM, SIGHUP]
                .into_iter()
                .filter(|s| !ignored.contains(s))
                .collect();
            if watch.is_empty() {
                return Ok(());
            }
            let mut signals =
                signal_hook::iterator::Signals::new(watch).map_err(|e| e.to_string())?;
            std::thread::Builder::new()
                .name("og-lock-signals".to_owned())
                .spawn(move || {
                    if let Some(sig) = signals.forever().next() {
                        // No child is left to write under a lock that goes.
                        crate::child::stop_all(sig);
                        // Held to the end, so no stage is made after the
                        // list is emptied.
                        let mut c = cleanup_paths();
                        for p in c.drain(..) {
                            let _ = std::fs::remove_dir_all(&p);
                        }
                        std::process::exit(128 + sig);
                    }
                })
                .map(|_| crate::child::own_groups())
                .map_err(|e| e.to_string())
        })
        .clone()
        .map_err(|e| std::io::Error::other(format!("cannot watch for signals: {e}")))
}

/// The signals this process ignores (SIG_IGN), read before og sets any
/// handler, so they are the ones it started with. Linux lists them in
/// /proc/self/status (`SigIgn:`, a hex mask, bit N-1 for signal N).
/// Elsewhere a child bash inherits them and `trap -p` prints each as
/// `trap -- '' SIGHUP` (bash 4.2 or later, and setup needs 4.4; the 3.2 of
/// macOS's /bin/bash, or no bash, lists none).
pub(super) fn ignored_at_start() -> Vec<i32> {
    if let Ok(status) = std::fs::read_to_string("/proc/self/status") {
        return status
            .lines()
            .find_map(|l| l.strip_prefix("SigIgn:"))
            .and_then(|m| u64::from_str_radix(m.trim(), 16).ok())
            .map(|mask| (1..=64).filter(|n| mask >> (n - 1) & 1 == 1).collect())
            .unwrap_or_default();
    }
    let Ok(o) = crate::child::output(
        std::process::Command::new("bash")
            .args(["-c", "trap -p"])
            .stdin(std::process::Stdio::null())
            .stderr(std::process::Stdio::null()),
    ) else {
        return Vec::new();
    };
    String::from_utf8_lossy(&o.stdout)
        .lines()
        .filter_map(|l| l.strip_prefix("trap -- '' "))
        .filter_map(|name| {
            [
                signal_hook::consts::SIGINT,
                signal_hook::consts::SIGTERM,
                signal_hook::consts::SIGHUP,
            ]
            .into_iter()
            .find(|&s| signal_hook::low_level::signal_name(s) == Some(name.trim()))
        })
        .collect()
}

/// Hold the annotations directory while checking, taking over, or releasing
/// its PID lock. Waiters cannot rename a replacement PID lock, and the stable
/// directory inode needs no lock file to create or unlink.
pub(crate) fn scores_guard(dir: &Path, out: &mut dyn Write) -> io::Result<File> {
    directory_guard(dir, &dir.join(".setup-scores.lock"), out)
}

/// Serialize installers on an existing directory inode without creating a lock file.
pub(crate) fn directory_guard(dir: &Path, label: &Path, out: &mut dyn Write) -> io::Result<File> {
    on_signals()?;
    let file = File::open(dir)?;
    lock_directory(&file, label, out, false)?;
    Ok(file)
}

fn lock_directory(
    fd: impl AsFd,
    label: &Path,
    out: &mut dyn Write,
    shared: bool,
) -> io::Result<()> {
    let (try_lock, wait_lock) = if shared {
        (
            FlockOperation::NonBlockingLockShared,
            FlockOperation::LockShared,
        )
    } else {
        (
            FlockOperation::NonBlockingLockExclusive,
            FlockOperation::LockExclusive,
        )
    };
    match flock(&fd, try_lock) {
        Ok(()) => return Ok(()),
        Err(Errno::WOULDBLOCK) => {
            let holder = if label.file_name().is_some_and(|name| name == "roh_af") {
                "process"
            } else {
                "installer"
            };
            let _ = writeln!(
                out,
                "  Waiting for {} (held by another {holder})...",
                label.display()
            );
            let _ = out.flush();
        }
        Err(e) => return Err(e.into()),
    }
    loop {
        match flock(&fd, wait_lock) {
            Err(Errno::INTR) => continue,
            result => return result.map_err(Into::into),
        }
    }
}

/// Bash passes an open directory descriptor as stdin. The advisory lock
/// stays held by the shell when this command closes its copy.
pub fn scores_lock_cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let [dir] = args else {
        let _ = writeln!(err, "Usage: og setup lock-scores DIR <&FD");
        return 2;
    };
    match lock_directory(
        io::stdin(),
        &Path::new(dir).join(".setup-scores.lock"),
        out,
        false,
    ) {
        Ok(()) => 0,
        Err(e) => {
            let _ = writeln!(err, "ERROR: cannot lock annotation scores in {dir}: {e}");
            1
        }
    }
}

/// Hold a shared lock on the already-open ROH panel directory. The host
/// reader retains its descriptor through the last use of the panel.
pub fn roh_lock_cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let [dir] = args else {
        let _ = writeln!(err, "Usage: og setup lock-roh DIR <&FD");
        return 2;
    };
    match lock_directory(io::stdin(), Path::new(dir), out, true) {
        Ok(()) => 0,
        Err(e) => {
            let _ = writeln!(err, "ERROR: cannot lock the ROH panel directory {dir}: {e}");
            1
        }
    }
}

/// Wait for the installer lock and report contention on OUT. The suffix
/// keeps the persistent file separate from the old Bash lock directory,
/// which some existing installations may still have.
pub fn acquire(lock: &Path, out: &mut dyn Write) -> io::Result<Lock> {
    on_signals()?;
    let mut path = lock.as_os_str().to_os_string();
    path.push(".flock");
    let path = Path::new(&path);
    let file = rustix::fs::open(
        path,
        OFlags::RDWR | OFlags::CREATE | OFlags::CLOEXEC | OFlags::NOFOLLOW | OFlags::NONBLOCK,
        Mode::RUSR | Mode::WUSR,
    )
    .map(File::from)
    .map_err(io::Error::from)
    .map_err(|e| {
        io::Error::new(
            e.kind(),
            format!("cannot create the lock {}: {e}", path.display()),
        )
    })?;
    if !file.metadata()?.is_file() {
        return Err(io::Error::other(format!(
            "lock {} must be a regular file",
            path.display()
        )));
    }
    let result = match file.try_lock() {
        Ok(()) => Ok(()),
        Err(TryLockError::WouldBlock) => {
            let _ = writeln!(
                out,
                "  Waiting for {} (held by another process)...\n  To see which process holds it: fuser -v {} (or lsof {}). Do not delete the file while a process holds it; stop that process instead.",
                path.display(),
                path.display(),
                path.display()
            );
            let _ = out.flush();
            file.lock()
        }
        Err(TryLockError::Error(e)) => Err(e),
    };
    result
        .map(|()| Lock(file))
        .map_err(|e| io::Error::new(e.kind(), format!("cannot lock {}: {e}", path.display())))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;
    use std::time::Duration;

    fn can_lock(path: &Path) -> bool {
        let file = File::options().read(true).write(true).open(path).unwrap();
        file.try_lock().is_ok()
    }

    fn tmp(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("og-lock-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    #[test]
    fn a_kernel_lock_excludes_other_processes_and_survives_on_disk() {
        use std::io::BufRead;
        use std::process::{Command, Stdio};

        const NAME: &str =
            "lock::tests::a_kernel_lock_excludes_other_processes_and_survives_on_disk";
        const OWNER: &str = "OG_LOCK_TEST_KERNEL_OWNER";
        if let Some(path) = std::env::var_os(OWNER) {
            let _held = acquire(Path::new(&path), &mut std::io::sink()).unwrap();
            println!("kernel-test-lock-held");
            let _ = std::io::stdout().flush();
            std::thread::sleep(Duration::from_secs(20));
            std::process::exit(9);
        }

        let d = tmp("kernel");
        let lock = d.join("x.lock");
        let mut owner = Command::new(std::env::current_exe().unwrap())
            .args(["--exact", NAME, "--nocapture"])
            .env(OWNER, &lock)
            .stdin(Stdio::null())
            .stdout(Stdio::piped())
            .spawn()
            .unwrap();
        let ready = std::io::BufReader::new(owner.stdout.take().unwrap())
            .lines()
            .map_while(Result::ok)
            .any(|line| line.contains("kernel-test-lock-held"));
        let file = File::options()
            .read(true)
            .write(true)
            .open(d.join("x.lock.flock"));
        let blocked = file
            .as_ref()
            .is_ok_and(|f| matches!(f.try_lock(), Err(TryLockError::WouldBlock)));
        owner.kill().unwrap();
        owner.wait().unwrap();
        assert!(ready, "owner never reached its critical section");
        assert!(
            blocked,
            "a second process could not observe the owner's kernel lock"
        );
        let file = file.unwrap();
        file.try_lock()
            .expect("SIGKILL must release the kernel lock");
        file.unlock().unwrap();
        let guard = acquire(&lock, &mut std::io::sink()).unwrap();
        assert!(matches!(file.try_lock(), Err(TryLockError::WouldBlock)));
        drop(guard);
        file.try_lock()
            .expect("dropping the guard must release the same inode");
        let _ = std::fs::remove_dir_all(&d);
    }

    /// A folder this user may not write into is no contention: acquire
    /// says so at once instead of trying again (it spun with no message).
    #[test]
    fn a_lock_that_cannot_be_made_is_an_error() {
        use std::os::unix::fs::PermissionsExt;
        if rustix::process::geteuid().is_root() {
            return; // root writes into a read-only folder
        }
        let d = tmp("readonly");
        let ro = d.join("ro");
        std::fs::create_dir(&ro).unwrap();
        std::fs::set_permissions(&ro, std::fs::Permissions::from_mode(0o555)).unwrap();
        let lock = ro.join("x.lock");
        let (tx, rx) = std::sync::mpsc::channel();
        let l = lock.clone();
        std::thread::spawn(move || {
            let _ = tx.send(acquire(&l, &mut std::io::sink()).map(drop));
        });
        let got = rx.recv_timeout(Duration::from_secs(20));
        std::fs::set_permissions(&ro, std::fs::Permissions::from_mode(0o755)).unwrap();
        let _ = std::fs::remove_dir_all(&d);
        let e = got
            .expect("acquire did not return for a folder it may not write into")
            .expect_err("acquire took a lock it could not make");
        assert_eq!(e.kind(), std::io::ErrorKind::PermissionDenied, "{e}");
        assert_eq!(
            e.to_string(),
            format!(
                "cannot create the lock {}: Permission denied (os error 13)",
                ro.join("x.lock.flock").display()
            )
        );
    }

    /// A signal stops the child og is waiting for (a download, a container
    /// run) and releases the lock only once that child is gone, as the
    /// shell's EXIT trap runs only after its command: a child left running
    /// would write under a lock the next run takes. The thread that waited
    /// for the child goes no further. This test runs itself as og.
    #[test]
    fn a_signal_stops_the_children_before_the_lock_goes() {
        use std::io::BufRead;
        use std::process::{Command, Stdio};
        const CHILD: &str = "OG_LOCK_TEST_CHILDREN";
        if let Some(dir) = std::env::var_os(CHILD) {
            let dir = PathBuf::from(dir);
            let _held = acquire(&dir.join("x.lock"), &mut std::io::sink()).unwrap();
            println!("lock-held");
            let _ = std::io::stdout().flush();
            let _ = crate::child::status(
                Command::new("bash")
                    .args([
                        "-c",
                        "echo $$ > \"$0.tmp\" && mv \"$0.tmp\" \"$0\" && exec sleep 60",
                    ])
                    .arg(dir.join("child.pid"))
                    // Its own stdio: a child holding og's stdout open
                    // would keep the test reading until it ends by itself.
                    .stdin(Stdio::null())
                    .stdout(Stdio::null())
                    .stderr(Stdio::null()),
            );
            println!("went on after its child");
            let _ = std::io::stdout().flush();
            std::process::exit(9);
        }
        if ignored_at_start().contains(&rustix::process::Signal::TERM.as_raw()) {
            return;
        }
        let d = tmp("children");
        let mut og = Command::new(std::env::current_exe().unwrap())
            .args([
                "--exact",
                "lock::tests::a_signal_stops_the_children_before_the_lock_goes",
                "--nocapture",
                "--test-threads=1",
            ])
            .env(CHILD, &d)
            .stdin(Stdio::null())
            .stdout(Stdio::piped())
            .stderr(Stdio::null())
            .spawn()
            .unwrap();
        let mut lines = std::io::BufReader::new(og.stdout.take().unwrap()).lines();
        assert!(lines.any(|l| l.is_ok_and(|l| l.contains("lock-held"))));
        let pid_file = d.join("child.pid");
        let start = std::time::Instant::now();
        while !pid_file.exists() && start.elapsed() < Duration::from_secs(20) {
            std::thread::sleep(Duration::from_millis(50));
        }
        let child: i32 = std::fs::read_to_string(&pid_file)
            .expect("the child never started")
            .trim()
            .parse()
            .unwrap();
        let child = rustix::process::Pid::from_raw(child).unwrap();
        let og_pid = rustix::process::Pid::from_raw(og.id() as i32).unwrap();
        rustix::process::kill_process(og_pid, rustix::process::Signal::TERM).unwrap();
        let status = og.wait().unwrap();
        // Looked at the moment og is gone: its child must be gone already.
        let left = rustix::process::test_kill_process(child).is_ok();
        if left {
            let _ = rustix::process::kill_process(child, rustix::process::Signal::KILL);
        }
        let rest: Vec<String> = lines.map_while(Result::ok).collect();
        let lock_released = can_lock(&d.join("x.lock.flock"));
        let _ = std::fs::remove_dir_all(&d);
        assert!(!left, "og exited and left its child running");
        assert_eq!(status.code(), Some(143), "{status}");
        assert!(lock_released, "the lock stayed held");
        assert!(
            !rest.iter().any(|l| l.contains("went on after its child")),
            "the waiting thread went on: {rest:?}"
        );
    }

    /// A child's own children are stopped too before the lock goes: a
    /// wrapper that dies on the signal must not leave its curl writing.
    /// The child here is a shell that starts a writer in the background and
    /// waits; on SIGTERM the shell ends at once, and the writer, its child,
    /// would write a second later. This test runs itself as og.
    #[test]
    fn a_signal_stops_a_child_s_children_before_the_lock_goes() {
        use std::io::BufRead;
        use std::process::{Command, Stdio};
        const CHILD: &str = "OG_LOCK_TEST_GRANDCHILD";
        if let Some(dir) = std::env::var_os(CHILD) {
            // On Linux, take responsibility for the orphaned writer just as
            // og does when it is the PID 1 process in a container.
            #[cfg(target_os = "linux")]
            rustix::process::set_child_subreaper(Some(rustix::process::getpid())).unwrap();
            let dir = PathBuf::from(dir);
            let _held = acquire(&dir.join("x.lock"), &mut std::io::sink()).unwrap();
            println!("lock-held");
            let _ = std::io::stdout().flush();
            let _ = crate::child::status(
                Command::new("bash")
                    .args([
                        "-c",
                        "( while :; do echo late >> \"$0/written\"; sleep 0.2; done ) & echo $! > \"$0/w.tmp\" && mv \"$0/w.tmp\" \"$0/writer.pid\"; wait",
                    ])
                    .arg(&dir)
                    .stdin(Stdio::null())
                    .stdout(Stdio::null())
                    .stderr(Stdio::null()),
            );
            std::process::exit(9);
        }
        if ignored_at_start().contains(&rustix::process::Signal::TERM.as_raw()) {
            return;
        }
        let d = tmp("grandchild");
        let mut og = Command::new(std::env::current_exe().unwrap())
            .args([
                "--exact",
                "lock::tests::a_signal_stops_a_child_s_children_before_the_lock_goes",
                "--nocapture",
                "--test-threads=1",
            ])
            .env(CHILD, &d)
            .stdin(Stdio::null())
            .stdout(Stdio::piped())
            .stderr(Stdio::null())
            .spawn()
            .unwrap();
        let mut lines = std::io::BufReader::new(og.stdout.take().unwrap()).lines();
        assert!(lines.any(|l| l.is_ok_and(|l| l.contains("lock-held"))));
        let pid_file = d.join("writer.pid");
        let start = std::time::Instant::now();
        while !(pid_file.exists() && d.join("written").exists())
            && start.elapsed() < Duration::from_secs(20)
        {
            std::thread::sleep(Duration::from_millis(50));
        }
        let writer = std::fs::read_to_string(&pid_file)
            .ok()
            .and_then(|text| text.trim().parse().ok())
            .and_then(rustix::process::Pid::from_raw);
        let og_pid = rustix::process::Pid::from_raw(og.id() as i32).unwrap();
        rustix::process::kill_process(og_pid, rustix::process::Signal::TERM).unwrap();
        let deadline = std::time::Instant::now() + Duration::from_secs(10);
        let status = loop {
            if let Some(status) = og.try_wait().unwrap() {
                break status;
            }
            if std::time::Instant::now() >= deadline {
                og.kill().unwrap();
                break og.wait().unwrap();
            }
            std::thread::sleep(Duration::from_millis(20));
        };
        let Some(writer) = writer else {
            let _ = std::fs::remove_dir_all(&d);
            panic!("the writer never started; shutdown returned {status}");
        };
        // Looked at the moment og is gone: the writer must be gone already.
        let left = rustix::process::test_kill_process(writer).is_ok();
        let lock_released = can_lock(&d.join("x.lock.flock"));
        let before = std::fs::read_to_string(d.join("written")).unwrap_or_default();
        std::thread::sleep(Duration::from_millis(600));
        let after = std::fs::read_to_string(d.join("written")).unwrap_or_default();
        if left {
            let _ = rustix::process::kill_process(writer, rustix::process::Signal::KILL);
        }
        let _ = std::fs::remove_dir_all(&d);
        assert!(!left, "og exited and left its child's writer running");
        assert_eq!(before, after, "the writer wrote after the lock went");
        assert_eq!(
            status.code(),
            Some(143),
            "shutdown did not finish: {status}"
        );
        assert!(lock_released, "the lock stayed held");
    }

    /// Ctrl-C, a kill or a closed terminal releases the lock and exits
    /// 128 + the signal, as setup.sh's `trap 'lock_release ...' EXIT` does.
    /// This test runs itself as the child that holds the lock.
    #[test]
    fn a_signal_releases_the_held_lock() {
        use std::io::BufRead;
        use std::process::{Command, Stdio};
        const CHILD: &str = "OG_LOCK_TEST_HOLD";
        if let Some(lock) = std::env::var_os(CHILD) {
            let _held = acquire(Path::new(&lock), &mut std::io::sink()).unwrap();
            println!("lock-held");
            let _ = std::io::stdout().flush();
            std::thread::sleep(Duration::from_secs(60));
            std::process::exit(9);
        }
        let d = tmp("signal");
        // The child, started by bash after IGNORE (a `trap '' SIG` that
        // ignores signals, as nohup or a script's `&` does); it says when
        // it holds LOCK.
        let hold = |lock: &Path, ignore: &str| {
            let mut child = Command::new("bash")
                .args(["-c", &format!("{ignore}exec \"$0\" \"$@\"")])
                .arg(std::env::current_exe().unwrap())
                .args([
                    "--exact",
                    "lock::tests::a_signal_releases_the_held_lock",
                    "--nocapture",
                    "--test-threads=1",
                ])
                .env(CHILD, lock)
                .stdin(Stdio::null())
                .stdout(Stdio::piped())
                .stderr(Stdio::null())
                .spawn()
                .unwrap();
            let mut lines = std::io::BufReader::new(child.stdout.take().unwrap()).lines();
            assert!(
                lines.any(|l| l.is_ok_and(|l| l.contains("lock-held"))),
                "the child never held {}",
                lock.display()
            );
            assert!(!can_lock(&lock.with_extension("lock.flock")));
            let pid = rustix::process::Pid::from_raw(child.id() as i32).unwrap();
            (child, pid)
        };
        for (sig, code) in [
            (rustix::process::Signal::INT, 130),
            (rustix::process::Signal::TERM, 143),
            (rustix::process::Signal::HUP, 129),
        ] {
            // A signal this test itself started with ignored (under nohup)
            // is ignored in the child too, which is the case below.
            if ignored_at_start().contains(&sig.as_raw()) {
                continue;
            }
            let lock = d.join(format!("{code}.lock"));
            let (mut child, pid) = hold(&lock, "");
            rustix::process::kill_process(pid, sig).unwrap();
            let status = child.wait().unwrap();
            assert_eq!(status.code(), Some(code), "after {sig:?}: {status}");
            assert!(
                can_lock(&lock.with_extension("lock.flock")),
                "{sig:?} left {}",
                lock.display()
            );
        }
        // Ignored when og started: still ignored, and the lock stays held.
        // Without /proc, only a bash that lists inherited ignores (4.2 or
        // later; macOS's /bin/bash 3.2 does not) tells og about them.
        let told = Path::new("/proc/self/status").exists()
            || Command::new("bash")
                .args(["-c", "trap '' HUP; bash -c 'trap -p'"])
                .output()
                .is_ok_and(|o| String::from_utf8_lossy(&o.stdout).contains("SIGHUP"));
        if !told {
            let _ = std::fs::remove_dir_all(&d);
            return;
        }
        let lock = d.join("nohup.lock");
        let (mut child, pid) = hold(&lock, "trap '' HUP INT; ");
        for sig in [rustix::process::Signal::HUP, rustix::process::Signal::INT] {
            rustix::process::kill_process(pid, sig).unwrap();
        }
        std::thread::sleep(Duration::from_millis(500));
        let gone = child.try_wait().unwrap();
        assert!(
            gone.is_none(),
            "an ignored signal ended the child: {gone:?}"
        );
        assert!(
            !can_lock(&lock.with_extension("lock.flock")),
            "an ignored signal released the lock"
        );
        rustix::process::kill_process(pid, rustix::process::Signal::TERM).unwrap();
        assert_eq!(child.wait().unwrap().code(), Some(143));
        assert!(can_lock(&lock.with_extension("lock.flock")));
        let _ = std::fs::remove_dir_all(&d);
    }
}
