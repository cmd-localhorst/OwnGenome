#!/usr/bin/env bash
# Sourced by steps with a configurable container limit.
check_step_memory() {
  local engine=$1 step=$2 setting=$3 required=$4 bytes available
  if [[ ! "$required" =~ ^[1-9][0-9]*$ ]]; then
    printf 'ERROR: %s: %s must be a positive number of whole GiB.\n' "$step" "$setting" >&2
    return 2
  fi
  if ! bytes=$(container_memory_bytes "$engine"); then
    printf 'ERROR: %s needs %s GiB (%s). Could not read available memory from %s.\n' "$step" "$required" "$setting" "$engine" >&2
    return 2
  fi
  if ! awk -v required="$required" -v bytes="$bytes" 'BEGIN {exit !(bytes >= required * 1e9)}'; then
    available=$(awk -v bytes="$bytes" 'BEGIN {printf "%.2f", bytes / 1e9}')
    printf 'ERROR: %s requests %s GiB and requires the engine to report at least %s GB. %s reports %s GB (%s bytes). Increase engine memory or set %s to a limit that fits your input.\n' \
      "$step" "$required" "$required" "$engine" "$available" "$bytes" "$setting" >&2
    return 2
  fi
}
