#!/usr/bin/env bash
set -euo pipefail
REPO=$(cd "$(dirname "$0")/../../.." && pwd)
work=$(mktemp -d)
export CASE_DIR="$work" PATH="$work:$PATH"
sibling=""
trap 'if [ -n "$sibling" ]; then kill "$sibling" 2>/dev/null || true; fi; rm -rf "$work"' EXIT

cat > "$work/nextflow" <<'DRIVER'
#!/usr/bin/env bash
case "$1" in
  resistant)
    trap '' TERM
    sleep 65 &
    echo "$!" > "$CASE_DIR/worker"
    docker run --name nxf-outer example/tool:1.0
    wait
    ;;
  late-worker)
    # A task can start another worker while handling the group's TERM.
    bash -c 'trap "sleep 65 & echo \$! > \"\$CASE_DIR/late-worker\"; exit" TERM; touch "$CASE_DIR/trap-ready"; while :; do sleep 0.2; done' &
    echo "$!" > "$CASE_DIR/worker"
    wait
    ;;
  *)
    exec sleep 25
    ;;
esac
DRIVER
cat > "$work/docker" <<'ENGINE'
#!/usr/bin/env bash
set -euo pipefail
outer=$(printf 'a%.0s' {1..64})
inner=$(printf 'b%.0s' {1..64})
case "$1" in
  run)
    for arg in "$@"; do
      case "$arg" in --label=org.owngenome.run=*) printf '%s\n' "${arg#--label=}" > "$CASE_DIR/label" ;; esac
    done
    ;;
  ps)
    [ -f "$CASE_DIR/label" ] || exit 0
    if [[ " $* " == *" --filter label=$(cat "$CASE_DIR/label") "* ]]; then
      if [ ! -f "$CASE_DIR/removed-outer" ]; then printf '%s\n' "$outer"; fi
      if [ -f "$CASE_DIR/removed-outer" ] && [ ! -f "$CASE_DIR/removed-inner" ]; then printf '%s\n' "$inner"; fi
    fi
    ;;
  rm)
    case "${@: -1}" in
      "$outer") touch "$CASE_DIR/removed-outer" ;;
      "$inner") touch "$CASE_DIR/removed-inner" ;;
      *) exit 1 ;;
    esac ;;
esac
ENGINE
cat > "$work/launcher" <<'LAUNCHER'
#!/usr/bin/env bash
set -euo pipefail
# shellcheck source=scripts/lib/nextflow-watchdog.sh
. "$1/scripts/lib/nextflow-watchdog.sh"
# shellcheck source=scripts/lib/common.sh
. "$1/scripts/lib/common.sh"
# shellcheck source=scripts/lib/nextflow-launch.sh
. "$1/scripts/lib/nextflow-launch.sh"
owner=$BASHPID
mode=$2
if [[ "$mode" == before-* ]]; then
  wait() {
    if [ "$BASHPID" = "$owner" ] && [ ! -e "$CASE_DIR/before-wait" ]; then
      touch "$CASE_DIR/before-wait"
      if [ "$mode" = before-watchdog ]; then sleep 8; else sleep 3; fi
    fi
    builtin wait "$@"
  }
fi
limit=20
case "$mode" in *watchdog|resistant|late-worker) limit=1 ;; esac
run_nextflow "$CASE_DIR" "$limit" "$CASE_DIR" controls 2 "$mode"
LAUNCHER
chmod +x "$work/nextflow" "$work/launcher" "$work/docker"
mkdir -p "$work/controls"

alive() {
  local state
  state=$(ps -o stat= -p "$1") || return 1
  [[ "$state" != *Z* ]]
}

failed=0
sleep 90 &
sibling=$!
for mode in before-term after-term before-watchdog after-watchdog resistant late-worker; do
  rm -f "$work/before-wait" "$work/worker" "$work/controls/.owngenome-incomplete"
  started=$SECONDS
  "$work/launcher" "$REPO" "$mode" > "$work/$mode.log" 2>&1 &
  launcher=$!
  want=124
  case "$mode" in
    before-term)
      for ((i=0; i<50; i++)); do [ ! -e "$work/before-wait" ] || break; sleep 0.1; done
      kill -TERM "$launcher"
      want=143 ;;
    after-term)
      sleep 2
      kill -TERM "$launcher"
      want=143 ;;
    resistant|late-worker)
      for ((i=0; i<50; i++)); do [ ! -s "$work/worker" ] || break; sleep 0.1; done
      if [ "$mode" = late-worker ]; then
        for ((i=0; i<50; i++)); do [ ! -e "$work/trap-ready" ] || break; sleep 0.1; done
      fi
      kill -TERM "$launcher"
      want=143 ;;
  esac
  status=0
  wait "$launcher" || status=$?
  if [ "$status" -ne "$want" ] || { [[ "$mode" != resistant && "$mode" != late-worker ]] && (( SECONDS - started >= 18 )); }; then
    printf '%s: exit %s, expected %s before natural exit (%ss)\n' "$mode" "$status" "$want" "$((SECONDS - started))" >&2
    cat "$work/$mode.log" >&2
    failed=1
  elif [ ! -s "$work/controls/.owngenome-incomplete" ]; then
    echo "$mode: the driver stop left no incomplete-output sentinel" >&2
    cat "$work/$mode.log" >&2
    failed=1
  elif [ "$mode" = resistant ] && { [ ! -s "$work/worker" ] || alive "$(cat "$work/worker")"; }; then
    echo "resistant: worker still running after launcher exited" >&2
    failed=1
  elif [ "$mode" = resistant ] && { [ ! -f "$work/removed-outer" ] || [ ! -f "$work/removed-inner" ]; }; then
    echo "resistant: labelled Docker worker survived cleanup" >&2
    cat "$work/$mode.log" >&2
    failed=1
  elif [ "$mode" = late-worker ] && { [ ! -s "$work/late-worker" ] || alive "$(cat "$work/late-worker")"; }; then
    echo "late-worker: the group TERM did not reach the task or its new worker was left running" >&2
    cat "$work/$mode.log" >&2
    failed=1
  elif ! alive "$sibling"; then
    echo "$mode: unrelated sibling was stopped" >&2
    failed=1
  else
    echo "$mode: exit $status and unrelated sibling still running"
  fi
  if [ -s "$work/late-worker" ] && alive "$(cat "$work/late-worker")"; then
    kill -KILL "$(cat "$work/late-worker")"
  fi
  if [ -s "$work/worker" ]; then
    worker=$(cat "$work/worker")
    if alive "$worker"; then kill -KILL "$worker"; fi
  fi
done
exit "$failed"
