# shellcheck shell=bash
# Shared by the run launcher and standalone CPSR.

secondary_findings_setting() {
  local dir=$1 explicit=$2 file=$1/.owngenome-secondary-findings value
  if [ -n "$explicit" ]; then
    printf '%s\n' "$explicit"
    return
  fi
  if [ -e "$file" ]; then
    value=$(cat "$file") || return
  elif [ -f "$dir/logs/run_status.tsv" ]; then
    value=$(awk -F '\t' '
      $1 == "meta" && $2 == "cpsr_secondary_findings" { setting = $3 }
      $1 == "meta" && $2 == "command" {
        n = split($3, words, /[[:space:]]+/)
        legacy = ""
        for (i = 4; i <= n && words[i] !~ /(^|\/)run-all\.sh\047?$/; i++)
          if (words[i] == "CPSR_SECONDARY_FINDINGS=false") legacy = "false"
        if (i > n) legacy = ""
        for (i += 3; i <= n; i++) {
          if (words[i] == "--cpsr_secondary_findings" && i < n) legacy = words[++i]
          else if (words[i] ~ /^--cpsr_secondary_findings=/) {
            legacy = words[i]
            sub(/^--cpsr_secondary_findings=/, "", legacy)
          }
        }
      }
      END { print (setting != "" ? setting : legacy) }
    ' "$dir/logs/run_status.tsv") || return
  fi
  printf '%s\n' "${value:-true}"
}

# Writers take this short lock only while saving. A long-running pipeline
# must leave standalone opt-outs free to take effect immediately.
with_secondary_findings_lock() (
  local sample_dir=$1 lock=$1/.owngenome-secondary-findings.lock
  shift
  [ -d "$sample_dir" ] && [ -w "$sample_dir" ] && lock_acquire "$lock" || return 1
  trap 'lock_release "$lock"' EXIT
  "$@"
)

secondary_findings_revision() {
  local file=$1/.owngenome-secondary-findings
  if [[ -e "$file" || -L "$file" ]]; then
    stat -c '%d:%i:%s:%y:%z' "$file" 2>/dev/null || stat -f '%d:%i:%z:%.9Fm:%.9Fc' "$file"
  else
    printf 'absent\n'
  fi
}

save_secondary_findings_setting() {
  with_secondary_findings_lock "$1" write_secondary_findings_setting "$@"
}

migrate_secondary_findings_opt_out() {
  with_secondary_findings_lock "$1" write_legacy_secondary_findings_opt_out "$1"
}

write_legacy_secondary_findings_opt_out() {
  local dir=$1 file=$1/.owngenome-secondary-findings current
  if [[ -e "$file" || -L "$file" ]]; then
    return 0
  fi
  current=$(secondary_findings_setting "$dir" "") || return
  if [ "$current" = false ]; then
    write_secondary_findings_setting "$dir" false ""
  fi
}

write_secondary_findings_setting() {
  local dir=$1 setting=$2 explicit=$3 force=${4:-false} file=$1/.owngenome-secondary-findings temp current
  # An inherited opt-out already on disk does not supersede an in-flight
  # explicit choice. A new explicit opt-out still changes the revision.
  if [ "$force" = false ] && [ "$setting" = false ] && [ -z "$explicit" ] && [ -f "$file" ]; then
    current=$(cat "$file") || return
    if [ "$current" = false ]; then
      return 0
    fi
  fi
  # The default needs no file. Keep true on disk when it replaces a
  # preference, so an older run_status.tsv cannot turn that preference back.
  if [ "$force" = false ] && [ "$setting" = true ] && { [ -z "$explicit" ] || [ "$(secondary_findings_setting "$dir" "")" = true ]; }; then
    return 0
  fi
  temp=$(mktemp "$file.XXXXXXXX") || return
  if printf '%s\n' "$setting" > "$temp" && chmod 644 "$temp" && mv -f "$temp" "$file"; then
    return 0
  fi
  rm -f "$temp"
  return 1
}
