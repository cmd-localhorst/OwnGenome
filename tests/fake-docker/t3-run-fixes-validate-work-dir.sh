#!/usr/bin/env bash
# validate-setup.sh and a Nextflow work directory on another disk (-w).
# run-all.sh hands validate-setup.sh the work directory its run gives
# Nextflow, as NXF_WORK: -w or -work-dir, else NXF_WORK, else
# <sample>/nextflow/work, a relative one under <sample>/nextflow. Before,
# validate-setup.sh looked for a resume only at <sample>/nextflow/work and
# measured free space only where GENOME_DIR is, so:
#   1. a resume whose work directory is elsewhere, with GENOME_DIR under the
#      200 GB minimum, was a FAIL and stopped run-all.sh; it is a WARN. A
#      resume needs the sample's own Nextflow cache too, and its last log
#      (<sample>/nextflow/.nextflow.log) must name that work directory, so a
#      shared work directory that holds only other samples' tasks is no resume;
#   2. a work disk under the minimum was never seen; it is a FAIL on a fresh
#      run and a WARN on a resume, and a work directory on GENOME_DIR's disk
#      adds no second line. A disk with 0 free, either one, is a FAIL, on a
#      resume too;
#   3. run-all.sh passes -w (absolute or relative) and NXF_WORK on, so the
#      resume of case 1 starts Nextflow instead of stopping at validation.
# A df in front of the fake one answers per path: the work disk's paths get
# FAKE_FREE_WORK_GB on mount /work-disk, every other path FAKE_FREE_GB on /.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
G=$GENOME_DIR
WDISK="${CASE_WORK}/workdisk"
seed_reference "$G"
seed_clinvar "$G"
seed_sample "$G" sample1
mkdir -p "$WDISK"

mkdir -p "${CASE_WORK}/df-bin"
cat > "${CASE_WORK}/df-bin/df" <<SHIM
#!/usr/bin/env bash
p=\${*: -1}
echo "Filesystem 1024-blocks Used Available Capacity Mounted on"
case "\$p" in
  ${WDISK}|${WDISK}/*) echo "workfs 4294967296 0 \$(( \${FAKE_FREE_WORK_GB:?} * 1048576 )) 0% /work-disk" ;;
  *) echo "fakefs 4294967296 0 \$(( \${FAKE_FREE_GB:?} * 1048576 )) 0% /" ;;
esac
SHIM
chmod +x "${CASE_WORK}/df-bin/df"
# with_free GENOME_GB WORK_GB COMMAND...: run COMMAND with that much free on each disk.
with_free() { local g=$1 w=$2; shift 2; PATH="${CASE_WORK}/df-bin:${PATH}" FAKE_FREE_GB=$g FAKE_FREE_WORK_GB=$w "$@"; }
# nf_log DIR [LOG]: the sample's last Nextflow log (default .nextflow.log) names DIR as its work directory,
# in the line Nextflow 26.10.5 writes at the start of every run.
nf_log() {
  printf 'Nov-27 04:40:42.300 [main] DEBUG nextflow.Session - Work-dir: %s [ext2/ext3]\n' "$1" > "${G}/sample1/nextflow/${2:-.nextflow.log}"
}

# 1. GENOME_DIR under the minimum, the run's work directory elsewhere and there: a resume.
WD="${WDISK}/owngenome/sample1"
mkdir -p "${WD}/ab"
# A -w directory that several samples share holds another sample's tasks, so it
# is never empty. Without this sample's own Nextflow cache it is no resume of
# this sample: a fresh run under the minimum on both disks fails.
SHARED="${WDISK}/shared"
mkdir -p "${SHARED}/cd/0123"
with_free 150 150 run_expect 1 shared-fresh env NXF_WORK="$SHARED" "${SCRIPTS}/validate-setup.sh" sample1
output_has shared-fresh '\[FAIL\].*Free disk space: 150 GB, under the 200 GB minimum \(500 GB'
output_has shared-fresh "\[FAIL\].*Free disk space for Nextflow's work directory ${SHARED}: 150 GB, under the 200 GB minimum"
output_lacks shared-fresh 'a resume'
# A resume is the work directory's tasks plus the cache that run-all.sh's
# Nextflow keeps in the sample's launch directory, which -resume reads.
mkdir -p "${G}/sample1/nextflow/.nextflow/cache/5e55-10n/db"
nf_log "$WD"
with_free 150 600 run_expect 0 resume-elsewhere env NXF_WORK="$WD" "${SCRIPTS}/validate-setup.sh" sample1
output_has resume-elsewhere "\[WARN\].*Free disk space: 150 GB, under the 200 GB minimum, but ${WD} exists: a resume"
output_lacks resume-elsewhere '\[FAIL\].*Free disk space'
output_has resume-elsewhere "\[OK\].*Free disk space for Nextflow's work directory ${WD}: 600 GB in /work-disk"
# A full disk (0 free) fails on a resume too: it cannot write what the unfinished tasks need.
with_free 0 600 run_expect 1 resume-genome-full env NXF_WORK="$WD" "${SCRIPTS}/validate-setup.sh" sample1
output_has resume-genome-full '\[FAIL\].*Free disk space: 0 GB, under the 200 GB minimum \(500 GB'
with_free 600 0 run_expect 1 resume-work-full env NXF_WORK="$WD" "${SCRIPTS}/validate-setup.sh" sample1
output_has resume-work-full "\[FAIL\].*Free disk space for Nextflow's work directory ${WD}: 0 GB, under the 200 GB minimum"
# A sample that ran before in its own work directory, now run with a shared -w
# directory, reuses nothing from it: its last log names the other directory, so
# this is a fresh run. An older, rotated log (.nextflow.log.1) that names the
# shared directory does not count: -resume continues the last session.
nf_log "$SHARED" .nextflow.log.1
with_free 150 150 run_expect 1 stale-shared env NXF_WORK="$SHARED" "${SCRIPTS}/validate-setup.sh" sample1
output_has stale-shared '\[FAIL\].*Free disk space: 150 GB, under the 200 GB minimum \(500 GB'
output_has stale-shared "\[FAIL\].*Free disk space for Nextflow's work directory ${SHARED}: 150 GB, under the 200 GB minimum"
output_lacks stale-shared 'a resume'
rm -f "${G}/sample1/nextflow/.nextflow.log.1"
# Without the log nothing names the session's work directory: no resume.
rm -f "${G}/sample1/nextflow/.nextflow.log"
with_free 150 600 run_expect 1 no-log env NXF_WORK="$WD" "${SCRIPTS}/validate-setup.sh" sample1
output_has no-log '\[FAIL\].*Free disk space: 150 GB, under the 200 GB minimum \(500 GB'
nf_log "$WD"
# The same directory reached through a link is the same work directory: Nextflow
# logs an absolute -w as given and a relative one from the physical launch directory.
ln -s "$WDISK" "${CASE_WORK}/wlink"
with_free 150 600 run_expect 0 resume-via-link env NXF_WORK="${CASE_WORK}/wlink/owngenome/sample1" "${SCRIPTS}/validate-setup.sh" sample1
output_has resume-via-link "\[WARN\].*Free disk space: 150 GB, under the 200 GB minimum, but ${CASE_WORK}/wlink/owngenome/sample1 exists: a resume"
# Each part of the rule guards a real input. A deleted <sample>/nextflow/.nextflow
# leaves no cache, so -resume reuses nothing: no resume.
mv "${G}/sample1/nextflow/.nextflow/cache" "${G}/sample1/nextflow/.nextflow/cache.off"
with_free 150 600 run_expect 1 no-cache env NXF_WORK="$WD" "${SCRIPTS}/validate-setup.sh" sample1
output_has no-cache '\[FAIL\].*Free disk space: 150 GB, under the 200 GB minimum \(500 GB'
output_lacks no-cache 'a resume'
mv "${G}/sample1/nextflow/.nextflow/cache.off" "${G}/sample1/nextflow/.nextflow/cache"
# A user who frees space by deleting work/'s contents keeps the cache and a log
# that names work/: an empty work directory holds no task to reuse, so no resume.
E="${WDISK}/owngenome/emptied"
mkdir -p "$E"
nf_log "$E"
with_free 150 600 run_expect 1 work-emptied env NXF_WORK="$E" "${SCRIPTS}/validate-setup.sh" sample1
output_has work-emptied '\[FAIL\].*Free disk space: 150 GB, under the 200 GB minimum \(500 GB'
output_lacks work-emptied 'a resume'
rmdir "$E"
# The same symlinked -w on every run: Nextflow logs an absolute -w as given, so
# the log names the link path, and the run is a resume.
nf_log "${CASE_WORK}/wlink/owngenome/sample1"
with_free 150 600 run_expect 0 resume-link-as-given env NXF_WORK="${CASE_WORK}/wlink/owngenome/sample1" "${SCRIPTS}/validate-setup.sh" sample1
output_has resume-link-as-given "\[WARN\].*Free disk space: 150 GB, under the 200 GB minimum, but ${CASE_WORK}/wlink/owngenome/sample1 exists: a resume"
nf_log "$WD"
# Control: without NXF_WORK the same run is not a resume, so the old FAIL stands.
with_free 150 600 run_expect 1 resume-unseen "${SCRIPTS}/validate-setup.sh" sample1
output_has resume-unseen '\[FAIL\].*Free disk space: 150 GB, under the 200 GB minimum \(500 GB'

# 2. The work disk under the minimum: a FAIL on a fresh run, a WARN on a resume.
FRESH="${WDISK}/owngenome/fresh"
with_free 600 150 run_expect 1 work-low env NXF_WORK="$FRESH" "${SCRIPTS}/validate-setup.sh" sample1
output_has work-low "\[FAIL\].*Free disk space for Nextflow's work directory ${FRESH}: 150 GB, under the 200 GB minimum"
output_has work-low '\[OK\].*Free disk space: 600 GB in /'
# A full work disk (0 free) is measured too, not skipped.
with_free 600 0 run_expect 1 work-full env NXF_WORK="$FRESH" "${SCRIPTS}/validate-setup.sh" sample1
output_has work-full "\[FAIL\].*Free disk space for Nextflow's work directory ${FRESH}: 0 GB, under the 200 GB minimum"
# An empty work directory, made ahead of a first run, is no resume.
mkdir -p "$FRESH"
with_free 600 150 run_expect 1 work-empty env NXF_WORK="$FRESH" "${SCRIPTS}/validate-setup.sh" sample1
output_has work-empty "\[FAIL\].*Free disk space for Nextflow's work directory ${FRESH}: 150 GB, under the 200 GB minimum"
rmdir "$FRESH"
with_free 600 150 run_expect 0 work-low-resume env NXF_WORK="$WD" "${SCRIPTS}/validate-setup.sh" sample1
output_has work-low-resume "\[WARN\].*Free disk space for Nextflow's work directory ${WD}: 150 GB, under the 200 GB minimum, but ${WD} exists"
# The default work directory sits on GENOME_DIR's disk: one line, as before.
with_free 600 150 run_expect 0 same-disk "${SCRIPTS}/validate-setup.sh" sample1
output_lacks same-disk "work directory"
# A full GENOME_DIR disk (0 free) is measured too, not skipped.
with_free 0 600 run_expect 1 genome-full "${SCRIPTS}/validate-setup.sh" sample1
output_has genome-full '\[FAIL\].*Free disk space: 0 GB, under the 200 GB minimum'
# A relative NXF_WORK is under <sample>/nextflow, where run-all.sh starts Nextflow.
mkdir -p "${G}/sample1/nextflow/rel/ab"
nf_log "${G}/sample1/nextflow/rel"
with_free 150 600 run_expect 0 relative env NXF_WORK=rel "${SCRIPTS}/validate-setup.sh" sample1
output_has relative "but ${G}/sample1/nextflow/rel exists"

# 3. run-all.sh resolves the work directory once (the last nonempty -w or
# -work-dir, else NXF_WORK, else work; a relative one under <sample>/nextflow,
# . and .. dropped as text) and gives that one absolute path to validate-setup.sh
# as NXF_WORK and to Nextflow as its only -w. Nextflow then resolves nothing, so
# NXF_FILE_ROOT, -Duser.dir in NXF_OPTS, a symlinked launch folder or link/..
# cannot send its tasks anywhere but the folder validation checked.
use_output_hook
cat > "${CASE_WORK}/tools-hook" <<'HOOK'
#!/usr/bin/env bash
case "${*:2}" in
  "cat /usr/local/share/ExpansionHunter/variant_catalog/grch38/variant_catalog.json") echo '[{"LocusId": "HTT"}]' ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/tools-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/tools-hook"
# nf_run NAME: the `nextflow run` line the fake nextflow logged; it must hold
# exactly one -w or -work-dir.
nf_run() {
  local line
  line=$(grep '^nextflow :: .* :: run ' "$FAKE_DOCKER_LOG") || fail "$1: nextflow did not run"
  [ "$(grep -o -E ' -(w|work-dir) ' <<< "$line" | wc -l)" -eq 1 ] || fail "$1: not exactly one -w: ${line}"
  printf '%s\n' "$line"
}
# launch_case NAME WORK COMMAND...: with a resume at WORK and GENOME_DIR's disk
# under the minimum, validation must call WORK a resume (the folder it checked),
# and Nextflow must get -w WORK (the folder it writes to).
launch_case() {
  local name=$1 work=$2 line
  shift 2
  mkdir -p "${work}/ab"
  nf_log "$work"
  : > "$FAKE_DOCKER_LOG"
  with_free 150 600 run_expect 0 "$name" "$@"
  output_has "$name" "\[WARN\].*Free disk space: 150 GB, under the 200 GB minimum, but ${work} exists: a resume"
  line=$(nf_run "$name") || exit 1
  [[ "$line" == *" -w $(printf '%q' "$work") "* ]] || fail "${name}: validation checked ${work}, nextflow got: ${line}"
}
# Each case runs in a subshell, so on an old run-all.sh every failing case
# reports, not only the first.
launch_rc=0
case_() { ( "$@" ) || launch_rc=1; }
run_all="${SCRIPTS}/run-all.sh"
N="${G}/sample1/nextflow"

case_ launch_case run-all-w "$WD" "$run_all" sample1 male -w "$WD"
case_ launch_case run-all-w-relative "${N}/w2" "$run_all" sample1 male -work-dir w2
case_ launch_case run-all-env "$WD" env NXF_WORK="$WD" "$run_all" sample1 male
# The last nonempty -w wins; an empty -w does not hide NXF_WORK (Nextflow
# skips an empty one too). Nextflow refuses an option given twice, so the
# ones given are replaced, not added to.
case_ launch_case run-all-w-twice "$WD" "$run_all" sample1 male -w "${N}/first" -work-dir "$WD"
case_ launch_case run-all-empty-w-env "$WD" env NXF_WORK="$WD" "$run_all" sample1 male -w ''
# link/.. is dropped as text, as Nextflow does, before any link is followed.
mkdir -p "${WDISK}/other/child"
ln -s "${WDISK}/other/child" "${N}/link"
case_ launch_case run-all-link-parent "${N}/rel" "$run_all" sample1 male -w link/../rel
# What Nextflow alone would resolve against something else gets the folder
# validation checked: a relative -w with NXF_FILE_ROOT, the default work with
# the JVM's user.dir moved by NXF_OPTS.
mkdir -p "${WDISK}/file-root" "${WDISK}/user-dir"
case_ launch_case run-all-file-root "${N}/tasks" env NXF_FILE_ROOT="${WDISK}/file-root" "$run_all" sample1 male -w ./tasks
case_ launch_case run-all-user-dir "${N}/work" env NXF_OPTS="-Duser.dir=${WDISK}/user-dir" "$run_all" sample1 male
rm -rf "${N}/work"

# The work disk decides: a fresh run there under the minimum stops before
# Nextflow; a resume there is a WARN and runs.
check_disk() {
  : > "$FAKE_DOCKER_LOG"
  with_free 600 150 run_expect 1 run-all-work-low "$run_all" sample1 male -w "${WDISK}/fresh-run"
  output_has run-all-work-low "\[FAIL\].*Free disk space for Nextflow's work directory ${WDISK}/fresh-run: 150 GB, under the 200 GB minimum"
  output_has run-all-work-low 'setup validation failed'
  ! grep -q '^nextflow :: .* :: run ' "$FAKE_DOCKER_LOG" || fail 'run-all-work-low started nextflow'
  [ ! -e "${WDISK}/fresh-run" ] || fail 'run-all-work-low made the work directory before validation'
  nf_log "$WD"
  : > "$FAKE_DOCKER_LOG"
  with_free 600 150 run_expect 0 run-all-work-low-resume "$run_all" sample1 male -w "$WD"
  output_has run-all-work-low-resume "\[WARN\].*Free disk space for Nextflow's work directory ${WD}: 150 GB, under the 200 GB minimum, but ${WD} exists"
  [[ "$(nf_run run-all-work-low-resume)" == *" -w $(printf '%q' "$WD") "* ]] || fail "run-all-work-low-resume: nextflow did not get -w ${WD}"
}
case_ check_disk
# A work directory that is not on this computer is refused before validation.
check_uri() {
  : > "$FAKE_DOCKER_LOG"
  run_expect 2 run-all-uri "$run_all" sample1 male -w s3://bucket/work
  output_has run-all-uri 'give -w or NXF_WORK a local folder'
  [ ! -s "$FAKE_DOCKER_LOG" ] || fail 'run-all-uri reached the engine or nextflow'
}
case_ check_uri
# The folder a retained link leads to is still checked: one that is not UTF-8
# stops the run in validation.
check_raw_target() {
  raw=$(printf '\377')
  mkdir -p "${WDISK}/raw-${raw}"
  ln -s "${WDISK}/raw-${raw}" "${N}/raw-target"
  : > "$FAKE_DOCKER_LOG"
  run_expect 1 run-all-raw-target "$run_all" sample1 male -w raw-target
  output_has run-all-raw-target 'work directory is not valid UTF-8'
  ! grep -q '^nextflow :: .* :: run ' "$FAKE_DOCKER_LOG" || fail 'run-all-raw-target started nextflow'
  rm -f "${N}/raw-target"
}
case_ check_raw_target
# Control: the same run without -w is no resume (no <sample>/nextflow/work), so validation stops it.
rm -rf "${N}/rel" "${N}/w2" "${N}/tasks"
case_ with_free 150 600 run_expect 1 run-all-no-w "$run_all" sample1 male
case_ output_has run-all-no-w 'setup validation failed'
# A symlinked launch folder: ../work is <sample>/work, as text, and the
# default work is <sample>/nextflow/work through the link, for both sides.
launch="${WDISK}/physical/deep/launch"
mkdir -p "${launch%/*}"
mv "$N" "$launch"
ln -s "$launch" "$N"
case_ launch_case run-all-symlink-launch-parent "${G}/sample1/work" "$run_all" sample1 male -w ../work
case_ launch_case run-all-symlink-launch "${N}/work" "$run_all" sample1 male
[ "$launch_rc" -eq 0 ] || fail 'run-all.sh gives validation and Nextflow one work directory'

echo "PASS validate-setup.sh sees a -w work directory: a resume there is a WARN, its disk is checked, run-all.sh passes the same absolute -w to Nextflow"
