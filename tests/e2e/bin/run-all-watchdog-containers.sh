#!/usr/bin/env bash
set -euo pipefail
REPO=$(cd "$(dirname "$0")/../../.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export CASE_DIR="$work" PATH="$work:$PATH"
export OUTER INNER OTHER
OUTER=$(printf 'a%.0s' {1..64})
INNER=$(printf 'b%.0s' {1..64})
OTHER=$(printf 'c%.0s' {1..64})

cat > "$work/docker" <<'ENGINE'
#!/usr/bin/env bash
set -euo pipefail
printf '%s\n' "$*" >> "$CASE_DIR/commands"
context=default
while [ "$#" -gt 0 ]; do
  case "$1" in
    --debug) shift ;;
    --context) context=$2; shift 2 ;;
    *) break ;;
  esac
done
mode=${WATCHDOG_FAKE_CASE:-}
operation=${1:-}
if [[ "$mode" = hang-* && "$operation" = "${mode#hang-}" ]]; then
  # Distinguish task lookup from the final run-label cleanup query.
  if [[ "$operation" != ps || " $* " == *' --filter label=org.owngenome.task='* ]]; then
    exec sleep 60
  fi
fi
if [[ "$mode" = cleanup-failure && "$operation" = ps ]]; then exit 2; fi
if [[ "$mode" = cleanup-multi && "$operation" = ps ]]; then
  case "$context" in
    unavailable|broken) exit 2 ;;
    healthy) [ -e "$CASE_DIR/removed-healthy" ] || printf '%s\n' "$OUTER"; exit 0 ;;
  esac
fi
if [[ "$mode" = cleanup-multi && "$operation" = rm && "$context" = healthy ]]; then
  [[ "${@: -1}" = "$OUTER" ]]
  touch "$CASE_DIR/removed-healthy"
  exit 0
fi
case "${1:-}" in
  run) ;;
  ps)
    if [[ " $* " == *' --filter label=org.owngenome.task=12/345678 '* ]]; then
      printf '%s\n' "$OUTER"
    elif [[ " $* " == *' --filter label=org.owngenome.run=control '* ]]; then
      if [ ! -f "$CASE_DIR/removed-outer" ]; then printf '%s\n' "$OUTER"; fi
      if [ -e "$CASE_DIR/late" ] && [ ! -f "$CASE_DIR/removed-inner" ]; then printf '%s\n' "$INNER"; fi
    else
      printf '%s nxf-unrelated\n' "$OTHER"
    fi ;;
  inspect)
    case "$3" in
      *State.Running*) echo 'true nxf-race' ;;
      *) echo nxf-race ;;
    esac ;;
  kill)
    [[ "${@: -1}" == "$OUTER" ]] || exit 2
    touch "$CASE_DIR/finished-before-kill"
    exit 1 ;;
  rm)
    case "${@: -1}" in
      "$OUTER") touch "$CASE_DIR/removed-outer" "$CASE_DIR/late" ;;
      "$INNER") touch "$CASE_DIR/removed-inner" ;;
      "$OTHER") touch "$CASE_DIR/removed-unrelated" ;;
    esac ;;
esac
ENGINE
chmod +x "$work/docker"
mkdir -p "$work/task/work/cc/${OTHER:2:30}"
touch -t 200001010000 "$work/start"
touch "$work/task/work/cc/${OTHER:2:30}/.command.run"
printf '%s\n' "$work/task" > "$work/docker-workdirs"
: > "$work/daemon.default"

# shellcheck source=scripts/lib/nextflow-watchdog.sh
. "$REPO/scripts/lib/nextflow-watchdog.sh"
failed=0
remove_nextflow_containers control "$work"
if [ -f "$work/removed-unrelated" ]; then
  echo "cleanup removed the unlabelled container" >&2
  failed=1
fi
if [ ! -f "$work/removed-inner" ]; then
  echo "cleanup missed the labelled container created during removal" >&2
  failed=1
fi
OWNGENOME_NEXTFLOW_RUN=control OWNGENOME_DOCKER_BIN="$work/docker" OWNGENOME_DOCKER_RUN_DIR="$work" \
  bash "$REPO/scripts/lib/nextflow-docker.sh" --debug --context guarded run example/tool:1.0
if ! grep -Fq -- '--debug --context guarded run --label=org.owngenome.run=control example/tool:1.0' "$work/commands"; then
  echo "Docker global context bypassed the launch label" >&2
  failed=1
fi
# The e2e engine is itself a wrapper that looks up docker on PATH. Started
# from a task with the guarded wrapper first on PATH, the task must reach the
# real engine once, with one launch label.
guarded="$work/guarded" task_dir="$work/task/work/ab/${INNER:2:30}"
mkdir -p "$guarded" "$task_dir"
cp "$REPO/scripts/lib/nextflow-docker.sh" "$guarded/docker"
touch "$task_dir/.command.run"
: > "$work/commands"
rc=0
(
  cd "$task_dir"
  PATH="$guarded:$REPO/tests/e2e/bin:$PATH" E2E_LAZY_IMAGES='' OWNGENOME_NEXTFLOW_RUN=control OWNGENOME_DOCKER_RUN_DIR="$guarded" \
    OWNGENOME_DOCKER_BIN="$REPO/tests/e2e/bin/docker" NXF_TASK_WORKDIR="$task_dir" NXF_BOXID=nxf-shim \
    timeout -k 1 5 docker run --name nxf-shim example/tool:1.0
) || rc=$?
if [ "$rc" -ne 0 ] || [ "$(wc -l < "$work/commands")" -ne 1 ] ||
  ! grep -Fxq -- "run --label=org.owngenome.run=control --label=org.owngenome.task=ab/bbbbbb --label=org.owngenome.task-attempt=nxf-shim --name nxf-shim example/tool:1.0" "$work/commands"; then
  echo "A PATH-searching engine wrapper did not reach the engine once (exit $rc)." >&2
  failed=1
else
  echo 'A PATH-searching engine wrapper reached the engine once with the task labels.'
fi
remove_nextflow_containers control "$work"
grep -Fq -- "--debug --context guarded ps --all --quiet --no-trunc --filter label=org.owngenome.run=control" "$work/commands" || failed=1
if [ "$failed" -eq 0 ]; then echo "Cleanup selected only the exact label, caught the late worker and reused the launch context."; fi
if nextflow_task_container control "$work" 12/345678 2> "$work/race.log" ||
  [ ! -e "$work/finished-before-kill" ] || [ -e "$work/stalled" ] ||
  grep -Eq 'Stopp(ed|ing)' "$work/race.log"; then
  echo 'A task that finished before kill was recorded as stopped.' >&2
  failed=1
else
  echo 'A task that finished before kill did not mark the run stalled.'
fi
many="$work/many"
mkdir "$many"
printf '%s\0' --context unavailable > "$many/daemon.0"
printf '%s\0' --context healthy > "$many/daemon.1"
printf '%s\0' --context broken > "$many/daemon.2"
printf '%s\0' --context healthy > "$many/daemon.3"
if WATCHDOG_FAKE_CASE=cleanup-multi remove_nextflow_containers control "$many" 2> "$work/cleanup-multi.log" ||
  [ ! -e "$work/removed-healthy" ] || ! grep -Fq 'unavailable' "$work/cleanup-multi.log" ||
  ! grep -Fq 'broken' "$work/cleanup-multi.log" ||
  [ "$(grep -c '^--context healthy rm ' "$work/commands")" -ne 1 ]; then
  echo 'Cleanup did not try all distinct daemons and report each failure.' >&2
  failed=1
else
  echo 'Cleanup removed the healthy worker and reported both failed daemon selectors.'
fi

cat > "$work/nextflow" <<'DRIVER'
#!/usr/bin/env bash
set -euo pipefail
docker run example/tool:1.0
if [ "$WATCHDOG_FAKE_CASE" = cleanup-failure ]; then
  # Model the receipt left by a successful task-level stop.
  : > "$OWNGENOME_DOCKER_RUN_DIR/stalled"
  exit 0
fi
printf 'Jan-01 00:00:00.000 [Task submitter] INFO nextflow.Session - [12/345678] Submitted process > HELD\n' > .nextflow.log
trap 'exit 0' TERM
while :; do sleep 1; done
DRIVER
chmod +x "$work/nextflow"
for mode in cleanup-failure hang-ps hang-inspect hang-kill; do
  mkdir "$work/$mode"
  rc=0
  # shellcheck disable=SC2016 # bash -c expands its own $1 and $2
  WATCHDOG_FAKE_CASE="$mode" timeout --preserve-status -k 16 14 bash -c '
    export GENOME_DIR=$2
    . "$1/scripts/lib/common.sh"
    . "$1/scripts/lib/nextflow-launch.sh"
    . "$1/scripts/lib/nextflow-watchdog.sh"
    run_nextflow "$2" 3 "$2" sample 2 run
  ' _ "$REPO" "$work/$mode" > "$work/$mode.log" 2>&1 || rc=$?
  if [ "$rc" -ne 124 ] || [ ! -s "$work/$mode/sample/.owngenome-incomplete" ] ||
    { [ "$mode" != cleanup-failure ] && ! grep -Fq 'Docker request timed out' "$work/$mode.log"; }; then
    printf '%s did not produce the guarded stop (launcher exit %s).\n' "$mode" "$rc" >&2
    cat "$work/$mode.log" >&2
    failed=1
  else
    echo "$mode fenced outputs on the bounded shutdown path."
  fi
done
exit "$failed"
