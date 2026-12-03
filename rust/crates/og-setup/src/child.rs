//! Every process og's setup starts goes through here, so a signal that ends
//! og can stop them before an installer lock goes ([`crate::lock`]).
//!
//! The shell runs its `trap 'lock_release ...' EXIT` only after the
//! command it is waiting for has exited, so a curl killed with setup never
//! writes into a `.part` file a new run has locked. og goes further. Once
//! og watches for signals (its first lock), each child starts in a process
//! group of its own, so what that child starts (a wrapper's curl, a shell
//! pipeline) is in the group too. On SIGINT, SIGTERM or SIGHUP no new child
//! starts, every group gets the signal, and the locks go once every child
//! has been reaped and every group is empty. After 30 seconds og sends
//! SIGKILL to groups still present. It reaps orphaned descendants it has
//! adopted, for example as PID 1 in a container, and waits at most 10
//! seconds more before reporting a timeout and releasing the locks.
//! A process that leaves its group (setsid) is outside this supervision,
//! and so is a background job a command leaves when it exits before the
//! signal. Plain shell background (`&`) jobs and SIGTERM have the same
//! outcome in `setup.sh`. On terminal Ctrl-C, `setup.sh` kills a leftover
//! child that keeps the default SIGINT action in its foreground process
//! group, while og leaves it running. og forgets the finished command's
//! group because its number may later name an unrelated process group.
//! A child in a group of its own is outside the
//! terminal's foreground group. This module supplies null stdin or an
//! explicit pipe so it cannot read the terminal. When og is stopping, the
//! thread that waited for a child parks until og exits with the signal status.

use std::io;
use std::os::unix::process::CommandExt;
use std::process::{Child, Command, ExitStatus, Output, Stdio};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Condvar, Mutex, MutexGuard, PoisonError};
use std::time::{Duration, Instant};

struct Running {
    /// A signal is ending og: nothing starts any more.
    stopping: bool,
    /// The children started and not yet reaped.
    pids: Vec<u32>,
    /// The process groups of the children started in one of their own
    /// (each one's id is its first child's pid), until that child is
    /// reaped. Once og is stopping, until the group is empty.
    groups: Vec<u32>,
}

static RUNNING: Mutex<Running> = Mutex::new(Running {
    stopping: false,
    pids: Vec::new(),
    groups: Vec::new(),
});
/// og forwards the signals that end it: children start in groups of their
/// own ([`own_groups`]).
static GROUPS: AtomicBool = AtomicBool::new(false);

/// From now on each child starts in a process group of its own. The lock
/// calls it once it watches SIGINT, SIGTERM and SIGHUP, so a signal from
/// the terminal, which reaches only og's own group, still reaches every
/// child: og forwards it ([`stop_all`]).
pub(crate) fn own_groups() {
    GROUPS.store(true, Ordering::SeqCst);
}

fn pid_of(p: u32) -> Option<rustix::process::Pid> {
    i32::try_from(p)
        .ok()
        .and_then(rustix::process::Pid::from_raw)
}

/// Whether a process is still in group G.
fn group_alive(g: u32) -> bool {
    pid_of(g).is_some_and(|p| rustix::process::test_kill_process_group(p).is_ok())
}
/// Notified each time a child leaves the list.
static LEFT: Condvar = Condvar::new();

fn running() -> MutexGuard<'static, Running> {
    RUNNING.lock().unwrap_or_else(PoisonError::into_inner)
}

/// Wait here until og exits (the signal thread ends the process).
fn hold_forever() -> ! {
    loop {
        std::thread::park();
    }
}

/// A child in the list, until [`Ticket::done`] after its wait.
#[derive(Debug)]
pub struct Ticket(u32);

impl Ticket {
    /// The child has been reaped: take it off the list. When a signal is
    /// ending og, this thread goes no further.
    pub fn done(self) {
        drop(self);
        if running().stopping {
            hold_forever();
        }
    }
}

impl Drop for Ticket {
    fn drop(&mut self) {
        let mut r = running();
        r.pids.retain(|&p| p != self.0);
        // The command has finished, so its group goes, even with a
        // background job still in it: once that job ends, the number may
        // name another process group, which a later signal must not reach.
        // While og is stopping, a group stays as long as a process is in
        // it, so a wrapper that died on the signal leaves no curl running.
        if !r.stopping || !group_alive(self.0) {
            r.groups.retain(|&g| g != self.0);
        }
        LEFT.notify_all();
    }
}

/// Start a child with stdin closed off from og's terminal. The child stays
/// listed until its [`Ticket`] is done.
pub fn spawn(cmd: &mut Command) -> io::Result<(Child, Ticket)> {
    start(cmd.stdin(Stdio::null()))
}

/// Start a child with a pipe for its stdin. The caller writes to and closes
/// the pipe before waiting for the child.
pub fn spawn_piped(cmd: &mut Command) -> io::Result<(Child, Ticket)> {
    start(cmd.stdin(Stdio::piped()))
}

fn start(cmd: &mut Command) -> io::Result<(Child, Ticket)> {
    let mut r = running();
    if r.stopping {
        drop(r);
        hold_forever();
    }
    let grouped = GROUPS.load(Ordering::SeqCst);
    if grouped {
        cmd.process_group(0);
    }
    let child = cmd.spawn()?;
    let pid = child.id();
    r.pids.push(pid);
    if grouped {
        r.groups.push(pid);
    }
    Ok((child, Ticket(pid)))
}

/// Wait for a child with null stdin. Stdout and stderr retain the caller's
/// settings and otherwise inherit og's.
pub fn status(cmd: &mut Command) -> io::Result<ExitStatus> {
    status_with_stdin(cmd, Stdio::null())
}

/// Start a command with caller-supplied stdin and wait for it.
pub(crate) fn status_with_stdin(cmd: &mut Command, stdin: Stdio) -> io::Result<ExitStatus> {
    let (mut child, ticket) = start(cmd.stdin(stdin))?;
    let status = child.wait();
    ticket.done();
    status
}

/// Wait for a child with null stdin and capture stdout. Stderr retains
/// the caller's setting and otherwise inherits og's.
pub fn output(cmd: &mut Command) -> io::Result<Output> {
    cmd.stdout(Stdio::piped());
    let (child, ticket) = spawn(cmd)?;
    let output = child.wait_with_output();
    ticket.done();
    output
}

/// Stop the managed processes and reap any adopted descendants. Give them
/// 30 seconds to exit after the initial signal and up to 10 seconds after
/// SIGKILL.
pub(crate) fn stop_all(sig: i32) {
    let mut r = running();
    r.stopping = true;
    send(&r, sig);
    r = wait_for_none(r, Duration::from_secs(30));
    if busy(&mut r) {
        send(&r, signal_hook::consts::SIGKILL);
        r = wait_for_none(r, Duration::from_secs(10));
        if busy(&mut r) {
            eprintln!(
                "og: timed out waiting for its processes after SIGKILL. Releasing setup locks."
            );
        }
    }
}

fn busy(r: &mut Running) -> bool {
    use rustix::process::{WaitOptions, waitpgid};

    if !r.pids.is_empty() {
        return true;
    }
    // Wait for each Ticket's owner to reap its direct child before calling
    // waitpgid. Any children still in these groups belong to us only if
    // they were adopted as orphans, such as when running as PID 1.
    r.groups.retain(|&g| {
        if let Some(group) = pid_of(g) {
            while let Ok(Some(_)) = waitpgid(group, WaitOptions::NOHANG) {}
        }
        group_alive(g)
    });
    !r.groups.is_empty()
}

fn send(r: &Running, sig: i32) {
    let Some(sig) = rustix::process::Signal::from_named_raw(sig) else {
        return;
    };
    for &g in &r.groups {
        if let Some(p) = pid_of(g) {
            let _ = rustix::process::kill_process_group(p, sig);
        }
    }
    for &p in &r.pids {
        if let Some(pid) = pid_of(p) {
            let _ = rustix::process::kill_process(pid, sig);
        }
    }
}

fn wait_for_none(
    mut r: MutexGuard<'static, Running>,
    limit: Duration,
) -> MutexGuard<'static, Running> {
    let end = Instant::now() + limit;
    while busy(&mut r) {
        let left = end.saturating_duration_since(Instant::now());
        if left.is_zero() {
            break;
        }
        // A group empties without a word: look again at least every 50 ms.
        r = LEFT
            .wait_timeout(r, left.min(Duration::from_millis(50)))
            .unwrap_or_else(PoisonError::into_inner)
            .0;
    }
    r
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::{BufRead, Write};
    use std::path::{Path, PathBuf};

    const ROLE_OG: &str = "OG_CHILD_TEST_REUSE_OG";
    const ROLE_OTHER: &str = "OG_CHILD_TEST_REUSE_OTHER";
    const NAME: &str = "child::tests::a_finished_group_s_number_is_not_signalled_once_reused";

    fn wait_for(what: &str, limit: Duration, mut done: impl FnMut() -> bool) {
        let end = Instant::now() + limit;
        while !done() {
            assert!(Instant::now() < end, "timed out waiting for {what}");
            std::thread::sleep(Duration::from_millis(10));
        }
    }

    fn read_pid(path: &Path) -> u32 {
        wait_for(&path.display().to_string(), Duration::from_secs(20), || {
            path.exists()
        });
        std::fs::read_to_string(path)
            .unwrap()
            .trim()
            .parse()
            .unwrap()
    }

    /// The unrelated process: it writes `hit` if a SIGTERM reaches it,
    /// whatever its parent's signal settings were.
    fn other(dir: &Path) -> ! {
        let mut term = signal_hook::iterator::Signals::new([signal_hook::consts::SIGTERM]).unwrap();
        std::fs::write(dir.join("ready"), "").unwrap();
        std::thread::spawn(|| {
            std::thread::sleep(Duration::from_secs(60));
            std::process::exit(3);
        });
        if term.forever().next().is_some() {
            std::fs::write(dir.join("hit"), "").unwrap();
        }
        std::process::exit(0);
    }

    /// Start the unrelated process in a process group of its own, so its
    /// group id is its pid. On Linux, when og may set the next pid through a
    /// writable `/proc/sys/kernel/ns_last_pid` (root in a pid namespace of
    /// its own, or a privileged container), the kernel gives it number G
    /// itself. On macOS, and on Linux without that file or without write
    /// access, the caller simulates PID reuse by putting the unrelated
    /// process's group id where G was on og's list.
    fn start_other(dir: &Path, g: u32) -> (Child, bool) {
        let start = || {
            Command::new(std::env::current_exe().unwrap())
                .args(["--exact", NAME, "--nocapture", "--test-threads=1"])
                .env(ROLE_OTHER, dir)
                .env_remove(ROLE_OG)
                .process_group(0)
                .stdin(Stdio::null())
                .stdout(Stdio::null())
                .stderr(Stdio::null())
                .spawn()
                .unwrap()
        };
        if cfg!(target_os = "linux") {
            for _ in 0..50 {
                if std::fs::write("/proc/sys/kernel/ns_last_pid", (g - 1).to_string()).is_err() {
                    break;
                }
                let mut c = start();
                if c.id() == g {
                    return (c, true);
                }
                let _ = c.kill();
                let _ = c.wait();
            }
        }
        (start(), false)
    }

    /// og's side: a command leaves a background job and exits 0, the job
    /// ends, an unrelated process group takes the number, then a signal
    /// stops og.
    fn og_side(dir: &Path) -> ! {
        // Orphans come to og, as when it is PID 1 in a container, so the
        // test can reap the job wherever it runs.
        #[cfg(target_os = "linux")]
        rustix::process::set_child_subreaper(Some(rustix::process::getpid())).unwrap();
        own_groups();
        let ran = status(
            Command::new("sh")
                .args([
                    "-c",
                    "( while [ ! -e \"$0/go\" ]; do sleep 0.05; done ) & \
                     echo $! > \"$0/job.tmp\" && mv \"$0/job.tmp\" \"$0/job.pid\" && \
                     echo $$ > \"$0/g.tmp\" && mv \"$0/g.tmp\" \"$0/g.pid\"; exit 0",
                ])
                .arg(dir)
                .stdout(Stdio::null())
                .stderr(Stdio::null()),
        )
        .unwrap();
        assert!(ran.success(), "{ran}");
        let g = read_pid(&dir.join("g.pid"));
        let job = read_pid(&dir.join("job.pid"));
        assert!(
            group_alive(g),
            "the job ended before the command was reaped"
        );
        std::fs::write(dir.join("go"), "").unwrap();
        #[cfg(target_os = "linux")]
        {
            let job = pid_of(job).unwrap();
            let _ = rustix::process::waitpid(Some(job), rustix::process::WaitOptions::empty());
        }
        #[cfg(not(target_os = "linux"))]
        let _ = job;
        wait_for("group G to empty", Duration::from_secs(20), || {
            !group_alive(g)
        });
        let (mut unrelated, reused) = start_other(dir, g);
        wait_for("the unrelated process", Duration::from_secs(20), || {
            dir.join("ready").exists()
        });
        if !reused {
            for x in &mut running().groups {
                if *x == g {
                    *x = unrelated.id();
                }
            }
        }
        stop_all(signal_hook::consts::SIGTERM);
        std::thread::sleep(Duration::from_millis(300));
        let hit = dir.join("hit").exists();
        let _ = unrelated.kill();
        let _ = unrelated.wait();
        println!(
            "unrelated-signalled={hit} reuse={}",
            if reused { "real" } else { "simulated" }
        );
        let _ = std::io::stdout().flush();
        std::process::exit(0);
    }

    /// A group leaves og's list once its command has been reaped, so a
    /// signal that ends og later never reaches the process group that has
    /// been given the number since. The command here leaves a background
    /// job and exits, then the job ends. This test runs itself as og.
    #[test]
    fn a_finished_group_s_number_is_not_signalled_once_reused() {
        if let Some(dir) = std::env::var_os(ROLE_OTHER) {
            other(Path::new(&dir));
        }
        if let Some(dir) = std::env::var_os(ROLE_OG) {
            og_side(Path::new(&dir));
        }
        let d: PathBuf =
            std::env::temp_dir().join(format!("og-child-reuse-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        let mut og = Command::new(std::env::current_exe().unwrap())
            .args(["--exact", NAME, "--nocapture", "--test-threads=1"])
            .env(ROLE_OG, &d)
            .stdin(Stdio::null())
            .stdout(Stdio::piped())
            .stderr(Stdio::inherit())
            .spawn()
            .unwrap();
        let lines: Vec<String> = std::io::BufReader::new(og.stdout.take().unwrap())
            .lines()
            .map_while(Result::ok)
            .collect();
        let ran = og.wait().unwrap();
        let _ = std::fs::remove_dir_all(&d);
        let result = lines
            .iter()
            // libtest prints the test's name on the same line first.
            .find_map(|l| l.find("unrelated-signalled=").map(|i| &l[i..]))
            .unwrap_or_else(|| panic!("og's side did not finish ({ran}): {lines:?}"));
        eprintln!("{result}");
        assert!(
            result.starts_with("unrelated-signalled=false"),
            "og signalled a process group it did not start: {result}"
        );
    }
}
