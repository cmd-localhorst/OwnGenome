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
//! SIGKILL to groups still present. On Linux, setup registers as a child
//! subreaper before starting groups, so it can reap its orphans when the
//! container has a separate init. If a process is still alive after
//! SIGKILL, setup keeps the locks until it exits.
//! A registered container can keep writing after its engine CLI exits.
//! og keeps the locks until the engine confirms the container is gone.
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

use std::ffi::OsString;
use std::io::{self, Read};
use std::os::fd::OwnedFd;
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
    /// Containers that can write to installer data outside the CLI group.
    containers: Vec<(u32, Container)>,
}

#[derive(Clone)]
struct Container {
    engine: OsString,
    name: String,
}

static RUNNING: Mutex<Running> = Mutex::new(Running {
    stopping: false,
    pids: Vec::new(),
    groups: Vec::new(),
    containers: Vec::new(),
});
/// og forwards the signals that end it: children start in groups of their
/// own ([`own_groups`]).
static GROUPS: AtomicBool = AtomicBool::new(false);

/// From now on each child starts in a process group of its own. The lock
/// calls it once it watches SIGINT, SIGTERM and SIGHUP, so a signal from
/// the terminal, which reaches only og's own group, still reaches every
/// child: og forwards it ([`stop_all`]).
pub(crate) fn own_groups() {
    #[cfg(target_os = "linux")]
    {
        // Orphans need to reach setup even when its namespace has a
        // separate init. An unreaped zombie still occupies its group.
        // If the sandbox denies prctl, keep the same group checks.
        let _ = rustix::process::set_child_subreaper(Some(rustix::process::getpid()));
    }
    GROUPS.store(true, Ordering::SeqCst);
}

fn pid_of(p: u32) -> Option<rustix::process::Pid> {
    i32::try_from(p)
        .ok()
        .and_then(rustix::process::Pid::from_raw)
}

/// The group is empty only when the kernel reports it no longer exists.
fn group_alive(g: u32) -> bool {
    pid_of(g).is_some_and(|p| {
        rustix::process::test_kill_process_group(p) != Err(rustix::io::Errno::SRCH)
    })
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

/// A child in the list until it is reaped under the registry lock.
#[derive(Debug)]
pub struct Ticket(Option<u32>);

impl Ticket {
    /// Reap and unlist together so shutdown never sees a reaped child's
    /// PID. Poll without blocking shutdown from taking the registry lock.
    pub fn wait(mut self, child: &mut Child) -> io::Result<ExitStatus> {
        drop(child.stdin.take());
        let mut r = running();
        loop {
            if let Some(status) = child.try_wait()? {
                let managed = r
                    .containers
                    .iter()
                    .rfind(|(pid, _)| Some(*pid) == self.0)
                    .cloned();
                self.remove(&mut r);
                if r.stopping {
                    drop(r);
                    hold_forever();
                }
                drop(r);
                finish_container(managed);
                if running().stopping {
                    hold_forever();
                }
                return Ok(status);
            }
            r = LEFT
                .wait_timeout(r, Duration::from_millis(20))
                .unwrap_or_else(PoisonError::into_inner)
                .0;
        }
    }

    fn remove(&mut self, r: &mut Running) {
        let Some(pid) = self.0.take() else { return };
        r.pids.retain(|&p| p != pid);
        // The command has finished, so its group goes, even with a
        // background job still in it: once that job ends, the number may
        // name another process group, which a later signal must not reach.
        // While og is stopping, a group stays as long as a process is in
        // it, so a wrapper that died on the signal leaves no curl running.
        if !r.stopping || !group_alive(pid) {
            r.groups.retain(|&g| g != pid);
        }
        LEFT.notify_all();
    }
}

impl Drop for Ticket {
    fn drop(&mut self) {
        if self.0.is_some() {
            self.remove(&mut running());
        }
    }
}

/// Start a child with stdin closed off from og's terminal. The child stays
/// listed until its [`Ticket`] is done.
pub fn spawn(cmd: &mut Command) -> io::Result<(Child, Ticket)> {
    start(cmd.stdin(Stdio::null()), None)
}

/// Start a child with a pipe for its stdin. The caller writes to and closes
/// the pipe before waiting for the child.
pub fn spawn_piped(cmd: &mut Command) -> io::Result<(Child, Ticket)> {
    start(cmd.stdin(Stdio::piped()), None)
}

fn start(cmd: &mut Command, container: Option<Container>) -> io::Result<(Child, Ticket)> {
    start_with_fd(cmd, container, None)
}

fn start_with_fd(
    cmd: &mut Command,
    container: Option<Container>,
    inherited: Option<OwnedFd>,
) -> io::Result<(Child, Ticket)> {
    let mut r = running();
    if r.stopping {
        drop(r);
        hold_forever();
    }
    let grouped = GROUPS.load(Ordering::SeqCst);
    if grouped {
        cmd.process_group(0);
    }
    let child = {
        // Drop the inheritable duplicate before the spawn mutex releases.
        // The caller's original descriptor stays CLOEXEC.
        let child_fd = inherited;
        if let Some(fd) = &child_fd {
            rustix::io::fcntl_setfd(fd, rustix::io::FdFlags::empty())?;
        }
        cmd.spawn()?
    };
    let pid = child.id();
    r.pids.push(pid);
    if grouped {
        r.groups.push(pid);
    }
    if let Some(container) = container {
        r.containers.push((pid, container));
    }
    Ok((child, Ticket(Some(pid))))
}

/// Wait for a child with null stdin. Stdout and stderr retain the caller's
/// settings and otherwise inherit og's.
pub fn status(cmd: &mut Command) -> io::Result<ExitStatus> {
    status_with_stdin(cmd, Stdio::null())
}

/// Start a command with caller-supplied stdin and wait for it.
pub(crate) fn status_with_stdin(cmd: &mut Command, stdin: Stdio) -> io::Result<ExitStatus> {
    status_with_fd(cmd, stdin, None)
}

/// Wait for a child with caller-supplied stdin and a reserved CLOEXEC
/// descriptor inherited at its existing number. Stdout and stderr are intact.
pub(crate) fn status_with_fd(
    cmd: &mut Command,
    stdin: Stdio,
    inherited: Option<OwnedFd>,
) -> io::Result<ExitStatus> {
    let (mut child, ticket) = start_with_fd(cmd.stdin(stdin), None, inherited)?;
    ticket.wait(&mut child)
}

/// Run an attached, named container whose daemon-side process must stop
/// before the installer releases its locks on a signal.
pub(crate) fn container_status(cmd: &mut Command, name: String) -> io::Result<ExitStatus> {
    let (mut child, ticket) = spawn_container(cmd, name)?;
    ticket.wait(&mut child)
}

pub(crate) fn spawn_container(cmd: &mut Command, name: String) -> io::Result<(Child, Ticket)> {
    let container = Container {
        engine: cmd.get_program().to_owned(),
        name,
    };
    start(cmd.stdin(Stdio::null()), Some(container))
}

pub(crate) fn container_output(cmd: &mut Command, name: String) -> io::Result<Output> {
    cmd.stdout(Stdio::piped());
    let (child, ticket) = spawn_container(cmd, name)?;
    wait_with_output(child, ticket)
}

/// Wait for a child with null stdin and capture stdout. Stderr retains
/// the caller's setting and otherwise inherits og's.
pub fn output(cmd: &mut Command) -> io::Result<Output> {
    cmd.stdout(Stdio::piped());
    let (child, ticket) = spawn(cmd)?;
    wait_with_output(child, ticket)
}

/// Drain the pipes without delaying reaping. A detached grandchild may
/// keep a pipe open even after the managed child exits.
pub(crate) fn wait_with_output(mut child: Child, ticket: Ticket) -> io::Result<Output> {
    fn read_pipe(pipe: Option<impl Read>) -> io::Result<Vec<u8>> {
        let mut buf = Vec::new();
        if let Some(mut pipe) = pipe {
            pipe.read_to_end(&mut buf)?;
        }
        Ok(buf)
    }
    let stdout = child.stdout.take();
    let stderr = child.stderr.take();
    std::thread::scope(|scope| {
        let stdout = scope.spawn(|| read_pipe(stdout));
        let stderr = stderr.map(|pipe| scope.spawn(|| read_pipe(Some(pipe))));
        let status = ticket.wait(&mut child);
        let stdout = stdout.join().expect("read child stdout");
        let stderr = stderr.map_or_else(
            || Ok(Vec::new()),
            |task| task.join().expect("read child stderr"),
        );
        Ok(Output {
            status: status?,
            stdout: stdout?,
            stderr: stderr?,
        })
    })
}

/// Stop the managed processes and reap any adopted descendants. Give them
/// 30 seconds to exit after the initial signal and up to 10 seconds after
/// SIGKILL before explaining why setup still holds its locks.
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
                "og: waiting for processes after SIGKILL. Setup locks remain held until they exit."
            );
            // Wait for the CLI before checking the container in the daemon,
            // so it cannot issue a late start request during cleanup.
            while busy(&mut r) {
                r = wait_for_none(r, Duration::from_secs(10));
            }
        }
    }
    let containers = std::mem::take(&mut r.containers);
    drop(r);
    for (_, container) in containers {
        stop_container(&container);
    }
}

// Keep the daemon-side container registered until the engine confirms it is gone.
fn finish_container(managed: Option<(u32, Container)>) {
    let Some((pid, container)) = managed else {
        return;
    };
    if !container_absent(&container) {
        stop_container(&container);
    }
    running()
        .containers
        .retain(|(owner, registered)| *owner != pid || registered.name != container.name);
}

fn container_absent(container: &Container) -> bool {
    let filter = format!("name={}", container.name);
    container_command(container, &["ps", "--all", "--quiet", "--filter", &filter])
        .is_ok_and(|o| o.status.success() && o.stdout.is_empty())
}

fn stop_container(container: &Container) {
    let name = &container.name;
    let mut reported = false;
    loop {
        // Podman can wait out its normal stop timeout even under rm --force.
        // Send SIGKILL directly before asking either engine to remove it.
        let _ = container_command(container, &["kill", "--signal", "KILL", name]);
        // Force removal stops and waits for a live container. An attached
        // run with --rm may already be gone, which a successful list can confirm.
        if container_command(container, &["rm", "--force", "--volumes", name])
            .is_ok_and(|o| o.status.success())
            || container_absent(container)
        {
            return;
        }
        if !reported {
            let engine = crate::install::shell_quote(&container.engine.to_string_lossy());
            eprintln!(
                "og: cannot confirm that container {name} stopped. Setup locks remain held. Restore access to {engine}, or run `{engine} rm --force --volumes {name}` in another terminal. Setup exits once the engine confirms removal."
            );
            reported = true;
        }
        std::thread::sleep(Duration::from_secs(1));
    }
}

// The signal watcher cannot use spawn/status once the managed children are
// stopping. Bound each cleanup call in case the engine stops responding.
fn container_command(container: &Container, args: &[&str]) -> io::Result<Output> {
    let mut child = {
        // Cleanup bypasses child registration, but shares the spawn
        // mutex so it cannot inherit another child's archive lock.
        let _guard = running();
        Command::new(&container.engine)
            .args(args)
            .stdin(Stdio::null())
            .stdout(Stdio::piped())
            .stderr(Stdio::null())
            .spawn()?
    };
    let end = Instant::now() + Duration::from_secs(10);
    while child.try_wait()?.is_none() {
        if Instant::now() >= end {
            let _ = child.kill();
            let _ = child.wait();
            return Err(io::Error::new(
                io::ErrorKind::TimedOut,
                "container engine did not respond",
            ));
        }
        std::thread::sleep(Duration::from_millis(50));
    }
    child.wait_with_output()
}

fn busy(r: &mut Running) -> bool {
    use rustix::process::{WaitOptions, waitpgid};

    // A Ticket's owner reaps the direct child. Reap adopted descendants in
    // every other group, even while another direct child is still running.
    let pids = &r.pids;
    r.groups.retain(|&g| {
        if pids.contains(&g) {
            return true;
        }
        if let Some(group) = pid_of(g) {
            while let Ok(Some(_)) = waitpgid(group, WaitOptions::NOHANG) {}
        }
        group_alive(g)
    });
    !r.pids.is_empty() || !r.groups.is_empty()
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

    #[test]
    fn busy_removes_empty_groups_while_other_children_are_pending() {
        let mut children = Running {
            stopping: true,
            pids: vec![std::process::id()],
            groups: vec![i32::MAX as u32],
            containers: Vec::new(),
        };
        assert!(busy(&mut children));
        assert!(children.groups.is_empty());
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn a_detached_pipe_holder_does_not_block_setup_shutdown() {
        if crate::lock::ignored_at_start().contains(&rustix::process::Signal::TERM.as_raw()) {
            return;
        }
        const THIS_TEST: &str =
            "child::tests::a_detached_pipe_holder_does_not_block_setup_shutdown";
        const ROLE: &str = "OG_CHILD_TEST_DETACHED_DIR";
        if let Some(dir) = std::env::var_os(ROLE) {
            let dir = Path::new(&dir);
            let _held = crate::lock::acquire(&dir.join("setup.lock"), &mut io::sink()).unwrap();
            let _ = output(
                Command::new("sh")
                    .args(["-c", "setsid sh -c 'echo $$ > \"$1/pid.tmp\"; mv \"$1/pid.tmp\" \"$1/pid\"; exec sleep 30' _ \"$1\" &", "_"])
                    .arg(dir)
                    .stderr(Stdio::piped()),
            );
            panic!("the capture returned before shutdown");
        }
        use std::os::unix::fs::DirBuilderExt;
        use std::time::{SystemTime, UNIX_EPOCH};

        struct Scratch(PathBuf);

        impl Drop for Scratch {
            fn drop(&mut self) {
                let _ = std::fs::remove_dir_all(&self.0);
            }
        }

        let nonce = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let dir =
            std::env::temp_dir().join(format!("og-child-detached-{}-{nonce}", std::process::id()));
        std::fs::DirBuilder::new().mode(0o700).create(&dir).unwrap();
        let scratch = Scratch(dir);
        let dir = &scratch.0;
        let mut command = Command::new(std::env::current_exe().unwrap())
            .args(["--exact", THIS_TEST, "--nocapture"])
            .env(ROLE, dir)
            .spawn()
            .unwrap();
        let until = Instant::now() + Duration::from_secs(5);
        let escaped = loop {
            if let Ok(pid) = std::fs::read_to_string(dir.join("pid")) {
                break pid
                    .trim()
                    .parse()
                    .ok()
                    .and_then(rustix::process::Pid::from_raw);
            }
            if Instant::now() >= until {
                break None;
            }
            std::thread::sleep(Duration::from_millis(20));
        };
        let managed = pid_of(command.id()).unwrap();
        let _ = rustix::process::kill_process(managed, rustix::process::Signal::TERM);
        let until = Instant::now() + Duration::from_secs(5);
        let status = loop {
            if let Some(status) = command.try_wait().unwrap() {
                break Some(status);
            }
            if Instant::now() >= until {
                let _ = command.kill();
                let _ = command.wait();
                break None;
            }
            std::thread::sleep(Duration::from_millis(20));
        };
        if let Some(pid) = escaped {
            let _ = rustix::process::kill_process(pid, rustix::process::Signal::KILL);
        }
        assert!(escaped.is_some(), "the detached process did not start");
        assert_eq!(status.and_then(|status| status.code()), Some(143));
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn setup_reaps_orphans_instead_of_waiting_for_init() {
        use rustix::process::{Signal, WaitOptions, getpid, set_child_subreaper, waitpid};

        const TEST: &str = "child::tests::setup_reaps_orphans_instead_of_waiting_for_init";
        const ROLE: &str = "OG_CHILD_TEST_ORPHAN_ROLE";
        let command = |role: &str| {
            let mut cmd = Command::new(std::env::current_exe().unwrap());
            cmd.args(["--exact", TEST, "--nocapture"]).env(ROLE, role);
            cmd
        };
        match std::env::var(ROLE).as_deref() {
            Ok("setup") => {
                own_groups();
                let (mut child, ticket) = spawn(
                    Command::new("sh")
                        .args([
                            "-c",
                            "job=$(sh -c 'sleep 10 > /dev/null 2>&1 & echo $!'); \
                             echo \"$job\"; exec sleep 10",
                        ])
                        .stdout(Stdio::piped()),
                )
                .unwrap();
                let group = child.id();
                // The command substitution has exited, leaving the job
                // orphaned while the managed group leader is still alive.
                let mut pid = String::new();
                std::io::BufReader::new(child.stdout.take().unwrap())
                    .read_line(&mut pid)
                    .unwrap();
                let job = pid_of(pid.trim().parse().unwrap()).unwrap();
                assert!(rustix::process::test_kill_process(job).is_ok());
                std::thread::spawn(move || ticket.wait(&mut child).unwrap());
                stop_all(Signal::KILL.as_raw());
                assert!(!group_alive(group));
            }
            Ok("init") => {
                // Act like a container init that does not reap descendants
                // while setup is waiting for its process group.
                set_child_subreaper(Some(getpid())).unwrap();
                let mut setup = command("setup").spawn().unwrap();
                let until = Instant::now() + Duration::from_secs(5);
                let status = loop {
                    if let Some(status) = setup.try_wait().unwrap() {
                        break Some(status);
                    }
                    if Instant::now() >= until {
                        setup.kill().unwrap();
                        setup.wait().unwrap();
                        break None;
                    }
                    std::thread::sleep(Duration::from_millis(20));
                };
                while let Ok(Some(_)) = waitpid(None, WaitOptions::empty()) {}
                assert!(
                    status.is_some_and(|status| status.success()),
                    "setup did not finish while its group had an unreaped orphan: {status:?}"
                );
            }
            _ => assert!(command("init").status().unwrap().success()),
        }
    }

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

    #[test]
    fn reaped_container_cli_cannot_leave_its_container_running() {
        use std::os::unix::fs::PermissionsExt;

        let dir = std::env::temp_dir().join(format!("og-child-cli-{}", std::process::id()));
        std::fs::create_dir(&dir).unwrap();
        let engine = dir.join("engine");
        std::fs::write(
            &engine,
            r#"#!/bin/sh
set -eu
cd "$(dirname "$0")"
case "$1" in
  run)
    if [ "$2" = failed ]; then touch running; exit 125; fi
    if [ "$2" = capture ]; then touch running; echo captured; exit 125; fi
    ;;
  ps) test "$5" = name=og-test-cli; if [ -e running ]; then echo og-test-cli; fi ;;
  kill) test "$4" = og-test-cli; touch killed ;;
  rm) test "$4" = og-test-cli; test -e killed; rm running; touch removed ;;
  *) exit 1 ;;
esac
"#,
        )
        .unwrap();
        std::fs::set_permissions(&engine, std::fs::Permissions::from_mode(0o700)).unwrap();

        let run = |mode| {
            container_status(
                Command::new(&engine).current_dir(&dir).args(["run", mode]),
                "og-test-cli".into(),
            )
            .unwrap()
        };
        assert!(run("success").success());
        assert!(!dir.join("killed").exists());
        assert_eq!(run("failed").code(), Some(125));
        assert!(dir.join("removed").is_file() && !dir.join("running").exists());
        std::fs::remove_file(dir.join("removed")).unwrap();
        std::fs::remove_file(dir.join("killed")).unwrap();

        let output = container_output(
            Command::new(&engine)
                .current_dir(&dir)
                .args(["run", "capture"]),
            "og-test-cli".into(),
        )
        .unwrap();
        assert_eq!(output.status.code(), Some(125));
        assert_eq!(output.stdout, b"captured\n");
        let removed = dir.join("removed").is_file() && !dir.join("running").exists();
        std::fs::remove_dir_all(&dir).unwrap();
        assert!(removed, "the daemon-side process survived the engine CLI");
    }

    #[test]
    fn shutdown_waits_for_daemon_side_container_removal() {
        use std::os::unix::fs::PermissionsExt;

        const ROLE: &str = "OG_CHILD_TEST_CONTAINER";
        const TEST: &str = "child::tests::shutdown_waits_for_daemon_side_container_removal";
        if let Some(dir) = std::env::var_os(ROLE) {
            let dir = PathBuf::from(dir);
            let engine = dir.join("engine");
            own_groups();
            std::thread::spawn(move || {
                container_status(Command::new(engine).arg("run"), "og-test".into()).unwrap();
            });
            wait_for("fake container to start", Duration::from_secs(5), || {
                dir.join("running").exists()
            });
            stop_all(signal_hook::consts::SIGTERM);
            assert!(dir.join("removed").is_file());
            assert!(!dir.join("running").exists());
            return;
        }
        let dir = std::env::temp_dir().join(format!("og-child-container-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let engine = dir.join("engine");
        std::fs::write(
            &engine,
            r#"#!/bin/sh
set -eu
cd "$OG_CHILD_TEST_CONTAINER"
case "$1" in
  run) touch running; exec sleep 60 ;;
  kill) test "$4" = og-test; touch killed ;;
  rm)
    test "$4" = og-test && test -e killed
    if [ ! -e first_attempt ]; then touch first_attempt; exit 1; fi
    rm running; touch removed
    ;;
  ps) if [ -e running ]; then echo og-test; fi ;;
  *) exit 1 ;;
esac
"#,
        )
        .unwrap();
        std::fs::set_permissions(&engine, std::fs::Permissions::from_mode(0o700)).unwrap();
        let status = Command::new(std::env::current_exe().unwrap())
            .args(["--exact", TEST, "--nocapture", "--test-threads=1"])
            .env(ROLE, &dir)
            .status()
            .unwrap();
        std::fs::remove_dir_all(&dir).unwrap();
        assert!(status.success(), "{status}");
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

    /// Start an unrelated process in its own group. The caller simulates
    /// reuse in its local registry without changing the host PID allocator.
    fn start_other(dir: &Path) -> Child {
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
        let mut unrelated = start_other(dir);
        wait_for("the unrelated process", Duration::from_secs(20), || {
            dir.join("ready").exists()
        });
        for x in &mut running().groups {
            if *x == g {
                *x = unrelated.id();
            }
        }
        stop_all(signal_hook::consts::SIGTERM);
        std::thread::sleep(Duration::from_millis(300));
        let hit = dir.join("hit").exists();
        let _ = unrelated.kill();
        let _ = unrelated.wait();
        println!("unrelated-signalled={hit} reuse=simulated");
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
