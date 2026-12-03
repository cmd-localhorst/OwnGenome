#!/usr/bin/env bash
# fast-gate.sh — stop an E2E shard when a fast check already failed on the
# commit it tests.
#
# Usage: scripts/ci/fast-gate.sh
#        scripts/ci/fast-gate.sh --self-test
#
# A shard holds a runner for one to two hours, and a commit with a red fast
# check cannot land as it is: it needs a fix (a new commit, so a new E2E) or
# a re-run of the check. So each shard asks first. It reads the newest run of
# each workflow in FAST on the same commit, and exits 1, naming each job,
# when a job of one ended failure or timed_out. A job that still runs or
# waits, passed, was skipped or was cancelled never stops the shard: E2E runs
# beside the fast checks as before. A failed read of the API is a warning and
# exits 0, so the gate can only save runner time, never block a run.
#
# FAST holds the workflows of the required checks that do not depend on the
# network: Freshness and Container Test fail on upstream outages, and a
# re-run fixes those, so they never stop a shard.
#
# Env: GH_TOKEN  a token that can read the repository's Actions runs
#      REPO      owner/name
#      SHA       the commit the shards test (a pull request's head)
#      RUN_ID    this E2E run, which the gate never reads
#      FAST_GATE_API  a directory of canned API answers instead of gh api
#                     (runs.json, jobs-<run id>.json), for the self-test
set -euo pipefail
export LC_ALL=C

REPO=${REPO:-} SHA=${SHA:-} RUN_ID=${RUN_ID:-}

FAST=(.github/workflows/guard.yml .github/workflows/lint.yml .github/workflows/docs.yml
  .github/workflows/nextflow.yml .github/workflows/personal-data.yml)

# api NAME URL: the JSON of one API page, three tries (or the canned file NAME).
api() {
  local try out
  if [ -n "${FAST_GATE_API:-}" ]; then cat "${FAST_GATE_API}/$1"; return; fi
  for try in 1 2 3; do
    if out=$(gh api "$2"); then printf '%s\n' "$out"; return 0; fi
    [ "$try" -eq 3 ] || sleep 5
  done
  return 1
}

# The newest run of each FAST workflow on SHA, other than RUN_ID: id<TAB>name.
newest_runs() {
  jq -r --argjson fast "$(printf '%s\n' "${FAST[@]}" | jq -R . | jq -sc .)" --arg self "$RUN_ID" '
    [.workflow_runs[] | select((.path | IN($fast[])) and (.id | tostring) != $self)]
    | group_by(.path) | map(max_by(.id)) | .[] | "\(.id)\t\(.name)"'
}

# The failed jobs of one run's latest attempt: name<TAB>conclusion<TAB>url.
failed_jobs() {
  jq -r '.jobs[] | select(.conclusion == "failure" or .conclusion == "timed_out")
    | "\(.name)\t\(.conclusion)\t\(.html_url)"'
}

gate() {
  [ -n "$REPO" ] && [ -n "$SHA" ] && [ -n "$RUN_ID" ] || { echo "ERROR: REPO, SHA and RUN_ID must be set" >&2; exit 2; }
  local runs id name jobs red="" n=0
  if ! runs=$(api runs.json "repos/${REPO}/actions/runs?head_sha=${SHA}&per_page=100" | newest_runs); then
    echo "::warning::fast-gate: could not read the runs on ${SHA}; the shard runs"
    return 0
  fi
  while IFS=$'\t' read -r id name; do
    [ -n "$id" ] || continue
    n=$((n + 1))
    if ! jobs=$(api "jobs-${id}.json" "repos/${REPO}/actions/runs/${id}/jobs?per_page=100" | failed_jobs); then
      echo "::warning::fast-gate: could not read the jobs of ${name} run ${id}; it does not stop the shard"
      continue
    fi
    if [ -n "$jobs" ]; then
      red+=$(while IFS=$'\t' read -r job concl url; do printf '%s / %s: %s %s\n' "$name" "$job" "$concl" "$url"; done <<< "$jobs")$'\n'
    fi
  done <<< "$runs"
  if [ -n "$red" ]; then
    {
      echo "Stopped before the cases: a fast check already failed on ${SHA}, so this commit cannot land as it is."
      printf '%s' "$red" | sed 's/^/- /'
      echo "After a fix, a new commit runs a new E2E. After a re-run turns the check green, re-run the failed jobs of this E2E run."
      echo "A dispatched run with fast_gate=false runs the shards regardless."
    } | tee -a "${GITHUB_STEP_SUMMARY:-/dev/null}"
    return 1
  fi
  echo "fast-gate: no fast check failed on ${SHA} (${n} workflow runs read); the shard runs."
}

self_test() {
  local dir rc fails=0
  dir=$(mktemp -d)
  trap 'rm -rf "$dir"' RETURN
  # run_case NAME WANT RUNS JOBS...: canned runs.json and jobs-<id>.json
  # (id=json pairs), then the exit the gate must give.
  run_case() {
    local name=$1 want=$2 runs=$3 pair
    shift 3
    rm -f "$dir"/*.json
    printf '%s\n' "$runs" > "${dir}/runs.json"
    for pair in "$@"; do printf '%s\n' "${pair#*=}" > "${dir}/jobs-${pair%%=*}.json"; done
    rc=0
    FAST_GATE_API=$dir REPO=o/r SHA=abc RUN_ID=9 GITHUB_STEP_SUMMARY=/dev/null gate > "${dir}/out" 2>&1 || rc=$?
    if [ "$rc" -eq "$want" ]; then echo "ok:   ${name} (exit ${rc})"; else echo "FAIL: ${name}: exit ${rc}, want ${want}"; cat "${dir}/out"; fails=$((fails + 1)); fi
  }
  run1() { printf '{"id":%s,"name":"%s","path":".github/workflows/%s"}' "$1" "$2" "$3"; }
  runs() { local IFS=,; printf '{"workflow_runs":[%s]}' "$*"; }
  job() { printf '{"name":"%s","conclusion":%s,"html_url":"u"}' "$1" "$2"; }
  jobs() { local IFS=,; printf '{"jobs":[%s]}' "$*"; }
  local guard lint
  guard=$(run1 5 Guard guard.yml); lint=$(run1 6 Lint lint.yml)
  run_case 'a failed Guard job stops the shard' 1 "$(runs "$guard" "$lint")" \
    "5=$(jobs "$(job rust '"failure"')" "$(job og '"success"')")" "6=$(jobs "$(job shellcheck null)")"
  run_case 'a timed-out job stops the shard' 1 "$(runs "$lint")" "6=$(jobs "$(job shellcheck '"timed_out"')")"
  run_case 'running, passed, skipped and cancelled jobs do not' 0 "$(runs "$guard")" \
    "5=$(jobs "$(job a null)" "$(job b '"success"')" "$(job c '"skipped"')" "$(job d '"cancelled"')")"
  run_case 'an older failed run is replaced by the newest run of the workflow' 0 \
    "$(runs "$(run1 4 Guard guard.yml)" "$guard")" "4=$(jobs "$(job rust '"failure"')")" "5=$(jobs "$(job rust null)")"
  run_case 'a workflow outside FAST (Freshness, E2E, Rust) does not' 0 \
    "$(runs "$(run1 7 Freshness freshness.yml)" "$(run1 8 Rust rust.yml)" "$(run1 9 E2E e2e.yml)")" \
    "7=$(jobs "$(job self-tests '"failure"')")" "8=$(jobs "$(job images '"failure"')")" "9=$(jobs "$(job x '"failure"')")"
  run_case 'no run on the commit yet' 0 "$(runs)"
  run_case 'an unreadable runs answer does not' 0 'not json'
  run_case 'an unreadable jobs answer does not, a red one beside it does' 1 "$(runs "$guard" "$lint")" \
    "5=not json" "6=$(jobs "$(job shellcheck '"failure"')")"
  [ "$fails" -eq 0 ] || { echo "fast-gate self-test: ${fails} failed"; return 1; }
  echo "fast-gate self-test: every case gave the exit it must."
}

case "${1:-}" in
  --self-test) self_test ;;
  "") gate ;;
  *) echo "usage: $0 [--self-test]" >&2; exit 2 ;;
esac
