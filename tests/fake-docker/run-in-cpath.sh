#!/usr/bin/env bash
# shellcheck source=scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="$CASE_WORK/genome" CONTAINER_ENGINE="$CASE_WORK/engine"
mkdir "$GENOME_DIR"
cat > "$CONTAINER_ENGINE" <<'ENGINE'
#!/usr/bin/env bash
printf 'last argument <%s>\n' "${@: -1}" >> "${CASE_WORK}/calls"
ENGINE
chmod +x "$CONTAINER_ENGINE"

failed=0
for mode in direct nested; do
  rm -f "$CASE_WORK/calls"
  status=0
  bash -c '
    . "$1/scripts/lib/common.sh"
    if [ "$2" = direct ]; then
      run_in example/tool:1.0 tool "input=$(cpath /outside/input)"
    else
      result=$(run_in example/tool:1.0 tool "$(cpath /outside/input)") || exit "$?"
      printf "%s\n" "$result"
    fi
  ' _ "$REPO_ROOT" "$mode" > "$CASE_WORK/$mode.log" 2>&1 || status=$?
  if [ "$status" -ne 2 ] || [ -e "$CASE_WORK/calls" ]; then
    cat "$CASE_WORK/$mode.log" "$CASE_WORK/calls" 2>/dev/null || true
    echo "ASSERT FAIL: $mode dispatched the engine or exited $status (expected 2)" >&2
    failed=1
  fi
  grep -Fq 'is outside GENOME_DIR' "$CASE_WORK/$mode.log" || fail "missing cpath error for $mode"
done
[ "$failed" -eq 0 ] || exit 1
# Empty arguments can be intentional and valid path conversions still work.
. "$REPO_ROOT/scripts/lib/common.sh"
run_in example/tool:1.0 tool ""
run_in example/tool:1.0 tool "$(cpath "$GENOME_DIR/input")"
grep -Fxq 'last argument <>' "$CASE_WORK/calls"
grep -Fxq 'last argument </genome/input>' "$CASE_WORK/calls"
