# shellcheck shell=bash

# The short hash in a submission line is the first eight digits of the work
# directory hash, with a slash after digit two. A completion carries the full
# work directory. Keep the hash as the identity even when task names coincide.
nextflow_progress() {
  awk '
    BEGIN {
      # Some Linux installations use mawk without interval expressions.
      hex = "[a-f0-9]"
      short_hash = hex hex "/" hex hex hex hex hex hex
      work_hash = short_hash
      for (i=6; i<30; i++) work_hash = work_hash hex
      submitted = " - \\[" short_hash "\\] (Submitted|Re-submitted) process > "
    }
    function name_pending(name) {
      if (name in named) return
      names = names (names == "" ? "" : ", ") name
      named[name] = 1
    }
    / - %% executor .* > tasks in the submission queue: / {
      executor = $0
      sub(/^.* - %% executor /, "", executor)
      sub(/ > tasks in the submission queue: .*$/, "", executor)
      for (key in queued) {
        split(key, task, SUBSEP)
        if (task[1] == executor) delete queued[key]
      }
      next
    }
    executor != "" && /^~> .*; name: .*; status: NEW;/ {
      name = $0
      sub(/^~> .*; name: /, "", name)
      sub(/; status: .*$/, "", name)
      queued[executor, name]++
      next
    }
    { executor = "" }
    match($0, submitted) {
      hash = substr($0, RSTART + 4, 9)
      name = substr($0, RSTART + RLENGTH)
      active[hash] = name
      for (key in queued) {
        split(key, task, SUBSEP)
        if (task[2] == name && queued[key] > 0) { queued[key]--; break }
      }
      progress++
    }
    / - \[[^]]+\] Cached process > / { progress++ }
    / - Task (completed|timed-out) > TaskHandler\[/ {
      if (match($0, "/" work_hash)) {
        delete active[substr($0, RSTART+1, 9)]
      }
      progress++
    }
    / - OwnGenome max_time milliseconds: [0-9]+$/ { task_time_ms = $NF; progress++ }
    / - Waiting for file transfers to complete/ {
      if (!publishing++) progress++
    }
    / - Thread pool .PublishDir. shutdown completed/ { progress++ }
    END {
      for (hash in active) name_pending(active[hash])
      for (key in queued) if (queued[key] > 0) {
        split(key, task, SUBSEP)
        name_pending(task[2])
      }
      print progress + 0
      print names == "" ? "none recorded" : names
      print task_time_ms == "" ? "0" : task_time_ms
      for (hash in active) print hash
    }' "$1"
}

docker_watchdog_request() {
  local request=$1 timeout_bin rc=0
  shift
  if timeout_bin=$(type -P timeout || type -P gtimeout); then
    "$timeout_bin" -k 1 3 docker "$@" || rc=$?
  else
    # macOS without GNU coreutils. Bound the Docker client and any remote
    # transport it starts by placing them in a group owned by this request.
    (
      set -m
      (set +m; exec docker "$@") &
      local client=$! timer status=0
      (set +m; command -p sleep 3; kill -KILL -- "-$client" 2>/dev/null || true) &
      timer=$!
      wait "$client" 2>/dev/null || status=$?
      kill -TERM -- "-$timer" 2>/dev/null || true
      wait "$timer" 2>/dev/null || true
      exit "$status"
    ) || rc=$?
  fi
  if (( rc == 124 || rc == 137 )); then
    printf 'ERROR: Docker request timed out (%s).\n' "$request" >&2
    return 124
  fi
  return "$rc"
}

# Require one exact id across all engine selectors. A context alias can show
# the same id twice. Different ids are ambiguous.
nextflow_task_container() (
  local run_id=$1 runtime=$2 hash=$3 receipt key ids id target="" attempt rc
  local -a options route=() filters=(--filter "label=org.owngenome.run=$run_id" --filter "label=org.owngenome.task=$hash")
  local -A seen=()
  shopt -s nullglob
  for receipt in "$runtime"/daemon.*; do
    mapfile -d '' -t options < "$receipt"
    printf -v key '%q ' "${options[@]}"
    [ -z "${seen[$key]:-}" ] || continue
    seen[$key]=1
    ids=$(docker_watchdog_request ps "${options[@]}" ps --quiet --no-trunc "${filters[@]}") || return $?
    while IFS= read -r id; do
      [ -n "$id" ] || continue
      [[ "$id" =~ ^[0-9a-f]{64}$ && ( -z "$target" || "$target" == "$id" ) ]] || return 1
      target=$id
      route=("${options[@]}")
    done <<< "$ids"
  done
  [ -n "$target" ] || return 1
  attempt=$(docker_watchdog_request inspect "${route[@]}" inspect --format '{{.State.Running}} {{index .Config.Labels "org.owngenome.task-attempt"}}' "$target") || return $?
  [[ "$attempt" =~ ^true\ nxf-[[:alnum:]]+$ ]] || return 1
  [ "${4:-kill}" != check ] || return 0
  attempt=${attempt#true }
  local pending="$runtime/stopping.$attempt"
  (set -o noclobber; : > "$pending") || return 1
  docker_watchdog_request kill "${route[@]}" kill "$target" </dev/null >/dev/null || {
    rc=$?
    rm -f "$pending"
    return "$rc"
  }
  : > "$runtime/stalled" || return 1
  mv -f "$pending" "$runtime/stopped.$attempt" || return 1
  printf 'Stopped Nextflow task [%s] in container %s.\n' "$hash" "$target" >&2
)

watch_nextflow() {
  local pid=$1 owner=$2 log=$3 started=$4 limit=$5 margin=$6 runtime=$7 run_id=$8
  local last_progress=$SECONDS seen_progress=0 last_stop=0 sleep_pid="" poll=1
  local snapshot=$'0\nnone recorded\n0' current warned=0 elapsed stop_rc
  local fallback_grace=$(( margin < 600 ? margin : 600 ))
  local -a status
  trap 'if [ -n "$sleep_pid" ]; then
    kill "$sleep_pid" 2>/dev/null || true
    wait "$sleep_pid" 2>/dev/null || true
  fi; exit 0' TERM
  while kill -0 "$pid" 2>/dev/null; do
    command -p sleep "$poll" &
    sleep_pid=$!
    wait "$sleep_pid"
    sleep_pid=""
    # Ignore an earlier run's log until Nextflow rotates it.
    if [ -f "$log" ] && [ "$log" -nt "$started" ] && current=$(nextflow_progress "$log"); then
      snapshot=$current
    fi
    mapfile -t status <<< "$snapshot"
    if (( status[2] > 0 )); then
      limit=$(( (status[2] - 1) / 1000 + 1 + margin ))
    fi
    poll=$(( (limit + 3) / 4 ))
    (( poll <= 10 )) || poll=10
    if (( status[0] != seen_progress )); then
      last_progress=$SECONDS seen_progress=${status[0]} warned=0 last_stop=0
    fi
    elapsed=$((SECONDS - last_progress))
    if (( elapsed < limit )) || ! kill -0 "$pid" 2>/dev/null; then continue; fi
    if (( ! warned )); then
      printf 'ERROR: Nextflow made no task progress for %s seconds. Unfinished tasks: %s. See %s.\n' \
        "$limit" "${status[1]}" "$log" >&2
      warned=1
    fi
    stop_rc=0
    stop_nextflow_tasks "$run_id" "$runtime" kill "${status[@]:3}" || stop_rc=$?
    if (( stop_rc == 0 )); then
      last_stop=$SECONDS
    # Give publishing time to enter its logged wait on the ordinary fallback.
    elif (( stop_rc == 124 || (elapsed >= limit + fallback_grace && elapsed >= 6 &&
            (! last_stop || SECONDS - last_stop >= fallback_grace)) )); then
      printf '%s\n%s\n' "$stop_rc" "$snapshot" > "$runtime/fallback"
      kill -USR1 "$owner"
    fi
  done
}

stop_nextflow_tasks() {
  local run_id=$1 runtime=$2 action=$3 hash stopped=1 rc
  shift 3
  for hash in "$@"; do
    rc=0
    nextflow_task_container "$run_id" "$runtime" "$hash" "$action" || rc=$?
    if (( rc == 124 )); then return 124; fi
    if (( rc == 0 )); then stopped=0; fi
  done
  return "$stopped"
}

remove_nextflow_daemon_workers() {
  local run_id=$1 pass=0 ids id remaining deadline=$((SECONDS + 15))
  shift
  while (( pass < 2 )); do
    ((++pass))
    (( SECONDS < deadline )) || return 1
    ids=$(docker_watchdog_request ps "$@" ps --all --quiet --no-trunc --filter "label=org.owngenome.run=$run_id") || return 1
    while IFS= read -r id; do
      [ -n "$id" ] || continue
      [[ "$id" =~ ^[a-f0-9]{64}$ ]] || return 1
      (( SECONDS < deadline )) || return 1
      if ! docker_watchdog_request rm "$@" rm -f "$id" </dev/null >/dev/null; then
        (( SECONDS < deadline )) || return 1
        remaining=$(docker_watchdog_request ps "$@" ps --all --quiet --no-trunc --filter "id=$id") || return 1
        [ -z "$remaining" ] || return 1
      fi
    done <<< "$ids"
  done
  (( SECONDS < deadline )) || return 1
  remaining=$(docker_watchdog_request ps "$@" ps --all --quiet --no-trunc --filter "label=org.owngenome.run=$run_id") || return 1
  [ -z "$remaining" ]
}

remove_nextflow_containers() (
  local run=$1 run_dir=$2 receipt key rc=0
  local -a options
  local -A seen=()
  shopt -s nullglob
  for receipt in "$run_dir"/daemon.*; do
    mapfile -d '' -t options < "$receipt"
    printf -v key '%q ' "${options[@]}"
    [ -z "${seen[$key]:-}" ] || continue
    seen[$key]=1
    if ! remove_nextflow_daemon_workers "$run" "${options[@]}"; then
      printf 'ERROR: Could not confirm Docker worker shutdown for selector %s.\n' "$key" >&2
      rc=1
    fi
  done
  return "$rc"
)

# Keep the current launcher and all later reports behind the same fence.
fence_nextflow_outputs() {
  NEXTFLOW_OUTPUTS_UNSAFE=true
  if ! mark_incomplete_pipeline_outputs "$outdir" "$sample" "$run_id"; then
    printf 'ERROR: Could not record incomplete outputs in %s/%s.\n' "$outdir" "$sample" >&2
  fi
  printf 'ERROR: Outputs may be incomplete. Rerun this sample without -resume.\n' >&2
}

# This runs after the driver has exited, including after a task-level stop.
# Cancel any remaining owned workers, including ones created by a TERM trap.
cleanup_nextflow_workers() {
  local deadline=$((SECONDS + 15))
  kill -TERM -- "-$nextflow_pid" 2>/dev/null || true
  while kill -0 -- "-$nextflow_pid" 2>/dev/null && (( SECONDS < deadline )); do
    command -p sleep 1
  done
  if kill -0 -- "-$nextflow_pid" 2>/dev/null; then
    kill -KILL -- "-$nextflow_pid" 2>/dev/null || true
    command -p sleep 1
    kill -KILL -- "-$nextflow_pid" 2>/dev/null || true
  fi
  if ! remove_nextflow_containers "$run_id" "$runtime"; then
    fence_nextflow_outputs
  fi
}

# Traps run synchronously. A signal can precede PID assignment or arrive just
# before wait, so shutdown cannot depend on wait waking up.
stop_nextflow() {
  (( stop != 0 )) || stop=$1
  [ -n "$nextflow_pid" ] && (( ! stopping )) || return 0
  if (( stop == 124 )); then
    # Recheck after crossing from the watcher to the launcher. A task or
    # publisher may have progressed, or an image pull may have finished.
    watchdog_interrupt=1
    local observed=$'0\nnone recorded\n0' requested stop_rc
    local -a status
    requested=$(cat "$runtime/fallback") || { stop=0; return 0; }
    if [ -f "$log" ] && [ "$log" -nt "$started" ]; then
      observed=$(nextflow_progress "$log") || { stop=0; return 0; }
    fi
    stop_rc=${requested%%$'\n'*}
    if [ "$observed" != "${requested#*$'\n'}" ] || ! kill -0 "$nextflow_pid" 2>/dev/null; then
      stop=0
      return 0
    fi
    mapfile -t status <<< "$observed"
    if [ "$stop_rc" != 124 ] && stop_nextflow_tasks "$run_id" "$runtime" check "${status[@]:3}"; then
      stop=0
      return 0
    fi
  fi
  stopping=1
  fence_nextflow_outputs
  kill -TERM "$nextflow_pid" 2>/dev/null || true
  local deadline=$((SECONDS + 4))
  while kill -0 "$nextflow_pid" 2>/dev/null && (( SECONDS < deadline )); do
    command -p sleep 1
  done
  if kill -0 "$nextflow_pid" 2>/dev/null; then
    # Give worker TERM handlers a chance before the forced group cleanup.
    kill -TERM -- "-$nextflow_pid" 2>/dev/null || true
    command -p sleep 1
    kill -KILL -- "-$nextflow_pid" 2>/dev/null || true
  fi
}

run_nextflow() {
  local launch_dir=$1 limit=$2 outdir=$3 sample=$4 grace=$5 log=${NXF_LOG_FILE:-.nextflow.log} started runtime run_id docker_bin
  local nextflow_pid="" watchdog_pid="" owner=$BASHPID stop=0 stopping=0 rc=0 watchdog_interrupt=0 driver_interrupted=0 job_flags=$-
  shift 5
  NEXTFLOW_OUTPUTS_UNSAFE=false
  launch_dir=$(cd "$launch_dir" && pwd -P) || return 1
  case "$log" in /*) ;; *) log="${launch_dir}/${log}" ;; esac
  runtime=$(mktemp -d "${launch_dir}/.watchdog.XXXXXX") || return 1
  started="$runtime/start"
  : > "$started"
  run_id="${runtime##*.}-$owner"
  docker_bin=$(type -P docker || true)
  if [ -n "$docker_bin" ] && ! cp -p "${BASH_SOURCE[0]%/*}/nextflow-docker.sh" "$runtime/docker"; then
    rm -rf "$runtime"
    return 1
  fi
  trap 'stop_nextflow 130' INT
  trap 'stop_nextflow 143' TERM
  trap 'stop_nextflow 124' USR1
  # Bash job control assigns a separate process group even in a script,
  # on both Linux and macOS. Its group ID is the PID returned in $!.
  set -m
  (
    cd "$launch_dir" || exit 1
    launch_nextflow "$runtime" "$run_id" "$docker_bin" "$@"
  ) </dev/null &
  nextflow_pid=$!
  if (( stop != 0 )); then
    stop_nextflow "$stop"
  else
    (
      set +m
      watch_nextflow "$nextflow_pid" "$owner" "$log" "$started" "$limit" "$grace" "$runtime" "$run_id"
    ) &
    watchdog_pid=$!
  fi
  [[ "$job_flags" == *m* ]] || set +m
  while :; do
    rc=0 watchdog_interrupt=0
    wait "$nextflow_pid" 2>/dev/null || rc=$?
    if (( stop != 0 )); then
      wait "$nextflow_pid" 2>/dev/null || true
      rc=$stop
    elif (( watchdog_interrupt && rc > 128 )); then
      # Bash wait can return for a USR1 that the recheck declined to act on.
      continue
    fi
    break
  done
  # Nextflow can catch SIGTERM or SIGINT and exit 1 after logging the signal.
  if (( stop == 0 )) && { (( rc > 128 )) ||
    { (( rc != 0 )) && [ -f "$log" ] && [ "$log" -nt "$started" ] &&
      grep -qE ' - Session aborted -- Cause: SIG(INT|TERM|HUP|QUIT)$' "$log"; }; }; then
    driver_interrupted=1
    fence_nextflow_outputs
  fi
  if [ -n "$watchdog_pid" ]; then
    kill -TERM -- "-$watchdog_pid" 2>/dev/null || true
    wait "$watchdog_pid" 2>/dev/null || true
  fi
  trap - INT TERM USR1
  if (( stop != 0 || driver_interrupted )) || [ -f "$runtime/stalled" ]; then
    cleanup_nextflow_workers
    if (( stop == 0 && ! driver_interrupted )); then
      printf 'Nextflow exited with status %s after task cancellation.\n' "$rc" >&2
      rc=124
    fi
  fi
  rm -rf "$runtime"
  if "$NEXTFLOW_OUTPUTS_UNSAFE" && (( rc == 0 )); then rc=1; fi
  return "$rc"
}
