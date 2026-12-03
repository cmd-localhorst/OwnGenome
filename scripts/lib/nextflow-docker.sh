#!/usr/bin/env bash
# Run only inside the guarded launcher. Capture the actual daemon selectors
# from the Docker argv, after the task shell has expanded them.
set -euo pipefail
engine=${OWNGENOME_DOCKER_BIN:?}
# The engine can be another wrapper that looks up docker on PATH. Drop this
# wrapper's directory first, or that lookup would call this script again.
rest="$PATH:" search=""
while [ -n "$rest" ]; do
  entry=${rest%%:*} rest=${rest#*:}
  [ "$entry" = "${OWNGENOME_DOCKER_RUN_DIR:?}" ] || search+="$entry:"
done
PATH=${search%:}
declare -a prefix=() args=("$@")
while [ "$#" -gt 0 ]; do
  case "$1" in
    --context|--host|--config|--tlscacert|--tlscert|--tlskey|--log-level|-c|-H|-l)
      [ "$#" -gt 1 ] || exec "$engine" "${args[@]}"
      prefix+=("$1" "$2"); shift 2 ;;
    --context=*|--host=*|--config=*|--tlscacert=*|--tlscert=*|--tlskey=*|--log-level=*|--tls*|--debug*|-D|-H?*|-c?*|-l?*)
      prefix+=("$1"); shift ;;
    *) break ;;
  esac
done

if [ "${1:-}" = run ]; then
  shift
  receipt=$(mktemp "${OWNGENOME_DOCKER_RUN_DIR:?}/daemon.XXXXXX")
  if [ "${#prefix[@]}" -gt 0 ]; then printf '%s\0' "${prefix[@]}" > "$receipt"; fi
  labels=("--label=org.owngenome.run=${OWNGENOME_NEXTFLOW_RUN:?}")
  task_box=""
  # Native Nextflow names containers nxf-<random>. Its work directory, not
  # that name, carries the task hash shown in the driver's submission log.
  task_path=${NXF_TASK_WORKDIR:-}
  bucket=${task_path%/*}
  bucket=${bucket##*/}
  hash=${task_path##*/}
  if [[ "$task_path" == "$PWD" && -f "$task_path/.command.run" &&
        "$bucket" =~ ^[a-f0-9]{2}$ && "$hash" =~ ^[a-f0-9]{30}$ &&
        "${NXF_BOXID:-}" =~ ^nxf-[[:alnum:]]+$ ]]; then
    previous=""
    for arg in "$@"; do
      if [[ "$previous" == --name && "$arg" == "$NXF_BOXID" ]]; then
        task_box=$NXF_BOXID
        labels+=("--label=org.owngenome.task=$bucket/${hash:0:6}" "--label=org.owngenome.task-attempt=$task_box")
        break
      fi
      previous=$arg
    done
  fi
  if [ -z "$task_box" ]; then
    exec "$engine" "${prefix[@]}" run "${labels[@]}" "$@"
  fi
  rc=0
  "$engine" "${prefix[@]}" run "${labels[@]}" "$@" || rc=$?
  # A watchdog timeout should follow the pipeline's timeout policy. A kill
  # with status 137 would otherwise trigger the same retry as an OOM.
  if [ "$rc" -eq 137 ]; then
    deadline=$((SECONDS + 5))
    while [ -f "$OWNGENOME_DOCKER_RUN_DIR/stopping.$task_box" ] && (( SECONDS < deadline )); do
      sleep 0.1
    done
    if [ -f "$OWNGENOME_DOCKER_RUN_DIR/stopped.$task_box" ]; then exit 124; fi
  fi
  exit "$rc"
fi
exec "$engine" "${args[@]}"
