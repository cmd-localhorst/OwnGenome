#!/usr/bin/env bash
# Every pgsc_calc task gets 'terminate' from the config PRS writes for it.
#
# PRS (modules/local/prs/main.nf) and step 25 (scripts/25-prs.sh) run
# pgsc_calc with images.config, whose generic errorStrategy gives
# 'terminate' to a failure it does not retry. With pgsc_calc's 'finish' a
# memory kill let it wait for its pending tasks, and in its ancestry branch
# that wait could last for ever, so PRS never ended. A process that sets
# errorStrategy itself outranks a generic config line, and at v2.3.0
# MATCH_VARIANTS and PLINK2_SCORE set 'finish'. So both entry points add a
# withName line, which outranks the directive, for the processes that
# modules/local/prs/pgsc_error_override.sh finds in the pgsc_calc copy.
#
#   bash tests/test_pgsc_error_strategy.sh [PGSC_DIR]
#       PGSC_DIR: a pgsc_calc folder. Default: the pinned release
#       (versions.env PGSC_CALC_VERSION), fetched from GitHub and checked
#       against PGSC_CALC_SHA256.
#
# 1. The audit: every errorStrategy in the release's .nf, .config and
#    .groovy files must be one of
#      - a directive of a process that the withName line names, as each
#        entry point's "own errorStrategy" block writes it for that folder;
#      - a generic line of a config's process block: images.config's
#        generic line is read later, so it wins;
#      - a withLabel or withName line that gives 'retry' or 'ignore' (never
#        'finish'; Nextflow ends a retried task with 'terminate' once its
#        retries are spent).
#    Anything else fails, with its file and line: an errorStrategy the
#    audit cannot place may be a new way for pgsc_calc to wait.
# 2. Each entry point puts the line into images.config's process block.
# 3. Controls on a copy of the release: a planted process with its own
#    errorStrategy 'finish' is named by both blocks and passes the audit;
#    the audit with the v2.3.0 list written out by hand reports it (the
#    audit can fail); a planted withName 'finish' in pgsc_calc's conf/ is
#    reported, also on one line, inside a one-line process block and across
#    lines (a closure opened on the selector's line, a brace or a "//" in a
#    string), while a one-line or multi-line 'retry' or 'ignore' (with or
#    without ';') passes; a module without the block fails.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
MODULE="${REPO}/modules/local/prs/main.nf"
STEP="${REPO}/scripts/25-prs.sh"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
FAILS=0
ok()  { echo "PASS: $*"; }
bad() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }

# --- the pgsc_calc folder -----------------------------------------------------
if [ $# -ge 1 ]; then
  PGSC=$(cd "$1" && pwd)
else
  VER=$(sed -n 's/^PGSC_CALC_VERSION="\(.*\)"$/\1/p' "${REPO}/versions.env")
  SHA=$(sed -n 's/^PGSC_CALC_SHA256="\(.*\)"$/\1/p' "${REPO}/versions.env")
  [ -n "$VER" ] && [ -n "$SHA" ] || { echo "FAIL: no PGSC_CALC_VERSION or PGSC_CALC_SHA256 in versions.env"; exit 1; }
  curl -sS --fail -L --retry 4 --retry-delay 5 --max-time 120 -o "${WORK}/pgsc.tar.gz" \
    "https://github.com/PGScatalog/pgsc_calc/archive/refs/tags/${VER}.tar.gz"
  if command -v sha256sum >/dev/null; then SUM=(sha256sum); else SUM=(shasum -a 256); fi
  echo "${SHA}  ${WORK}/pgsc.tar.gz" | "${SUM[@]}" -c - >/dev/null \
    || { echo "FAIL: pgsc_calc ${VER} does not match PGSC_CALC_SHA256"; exit 1; }
  mkdir "${WORK}/pgsc"
  tar -xzf "${WORK}/pgsc.tar.gz" -C "${WORK}/pgsc" --strip-components 1
  PGSC="${WORK}/pgsc"
  echo "pgsc_calc ${VER}, sha256 checked"
fi

# --- the two entry points' blocks ---------------------------------------------
# block FILE: the lines between "# >>> own errorStrategy" and
# "# <<< own errorStrategy", with Groovy's \$ and \\ undone (a no-op for the
# bash step). Empty when FILE has no block.
block() {
  awk '
    /# >>> own errorStrategy/ { on = 1; next }
    /# <<< own errorStrategy/ { on = 0 }
    on { gsub(/\\\$/, "$"); gsub(/\\\\/, "\\"); print }' "$1"
}
# module_line DIR [MODULE]: the line the module's block writes for DIR. The
# block names the folder by ${pipeline} (its main.nf) and the script by
# ${moduleDir}, which Groovy fills in; they are filled in here as text.
module_line() {
  # shellcheck disable=SC2016  # the Groovy placeholders, as text
  local b m='${moduleDir}' p='${pipeline}'
  b=$(block "${2:-$MODULE}")
  [ -n "$b" ] || { echo "no own errorStrategy block" >&2; return 1; }
  b=${b//"$m"/${REPO}/modules/local/prs}
  b=${b//"$p"/${1}/main.nf}
  bash -c 'set -euo pipefail; '"$b"$'\nprintf "%s\\n" "$OWN_LINE"'
}
# step_line DIR: the line step 25's block writes for DIR.
step_line() {
  local b
  b=$(block "$STEP")
  [ -n "$b" ] || { echo "no own errorStrategy block" >&2; return 1; }
  PGP_ROOT="$REPO" PGSC_CALC_DIR="$1" \
    bash -c 'set -euo pipefail; '"$b"$'\nprintf "%s\\n" "$OWN_LINE"'
}
# names LINE: the process names of a withName line, one per line.
names() {
  sed -n "s/^ *withName: '\([^']*\)' { errorStrategy = 'terminate' }\$/\1/p" <<< "$1" | tr '|' '\n' | sed '/^$/d'
}

# --- the audit ----------------------------------------------------------------
# audit DIR NAMES: every errorStrategy of DIR placed (see the header); NAMES
# is the covered processes, one per line. Prints one line per problem.
audit() {
  local dir=$1 covered=$2
  # shellcheck disable=SC2016  # the dollar signs are awk's
  find -L "$dir" -type f \( -name '*.nf' -o -name '*.config' -o -name '*.groovy' \) | sort | while IFS= read -r f; do
    awk -v covered="$(paste -sd'|' - <<< "$covered")" -v rel="${f#"$dir"/}" '
      # safe CODE: every errorStrategy of the line is a literal retry or ignore
      # that ends there (with ";", "}" or the line end), so no value can follow.
      function safe(s,   rest) {
        while (match(s, /errorStrategy/)) {
          rest = substr(s, RSTART)
          if (!match(rest, /^errorStrategy[[:space:]]*=[[:space:]]*["\047](retry|ignore)["\047][[:space:]]*(;|\}|$)/)) return 0
          s = substr(rest, RLENGTH + 1)
        }
        return 1
      }
      BEGIN { n = split(covered, c, "|"); for (i = 1; i <= n; i++) if (c[i] != "") ok[c[i]] = 1
              nf = rel ~ /\.nf$/ }
      {
        line = $0
        code = line; sub(/\/\/.*$/, "", code)
        if (nf && code ~ /^[[:space:]]*process[[:space:]]+[A-Za-z_][A-Za-z0-9_]*/) {
          split(code, w, /[[:space:]]+/); proc = (w[1] == "" ? w[3] : w[2]); sub(/[^A-Za-z0-9_].*$/, "", proc)
        }
        if (code ~ /errorStrategy/) {
          if (nf) {
            if (code !~ /^[[:space:]]*errorStrategy([^A-Za-z0-9_]|$)/)
              print rel ":" FNR ": an errorStrategy that is not a process directive: " line
            else if (proc == "")
              print rel ":" FNR ": an errorStrategy outside a process: " line
            else if (!(proc in ok))
              print rel ":" FNR ": " proc " sets its own errorStrategy and the withName line does not name it"
          } else {
            top = depth ? head[depth] : ""
            # A one-line selector (withLabel:x { errorStrategy = ... }) balances
            # its braces, so depth never enters it: the line is the context. The
            # selector is read where withLabel or withName starts, so a one-line
            # process { withLabel:x { ... } } is the selector, not "process".
            if (match(code, /with(Label|Name)[[:space:]]*:[^{]*\{/)) { top = substr(code, RSTART, RLENGTH - 1); sub(/[[:space:]]+$/, "", top) }
            if (top == "process") { }
            else if (top ~ /^with(Label|Name)[[:space:]]*:/ && safe(code)) { }
            else print rel ":" FNR ": an errorStrategy under \"" top "\" that may be finish: " line
          }
        }
        if (!nf) {
          # Braces and "//" inside a quoted string do not count, so strings
          # go first, then the comment. Depth moves by the net count: the first
          # brace the line leaves open gets the text before it as its head, any
          # further one gets "", which no withLabel/withName or "process" test
          # matches (fail-closed).
          s = line; gsub(/\047[^\047]*\047|"[^"]*"/, "", s); sub(/\/\/.*$/, "", s)
          opens = gsub(/\{/, "{", s); closes = gsub(/\}/, "}", s)
          h = s; sub(/\{.*$/, "", h); gsub(/^[[:space:]]+|[[:space:]]+$/, "", h)
          for (k = opens - closes; k > 0; k--) { depth++; head[depth] = (k == opens - closes ? h : "") }
          for (k = closes - opens; k > 0 && depth > 0; k--) depth--
        }
      }' "$f"
  done
}

LINE=$(module_line "$PGSC") || LINE=''
SLINE=$(step_line "$PGSC") || SLINE=''
echo "module: ${LINE:-<none>}"
echo "step 25: ${SLINE:-<none>}"
COVERED=$(names "$LINE")
if [ -n "$COVERED" ]; then ok "the module's block names $(paste -sd, - <<< "$COVERED")"; else bad "the module's block writes no withName line"; fi
if [ "$SLINE" = "$LINE" ]; then ok "step 25's block writes the same line"; else bad "step 25 writes '${SLINE}', the module '${LINE}'"; fi
PROBLEMS=$(audit "$PGSC" "$COVERED")
if [ -z "$PROBLEMS" ]; then
  ok "the audit places every errorStrategy of the release"
else
  bad "the audit of the release:"; while IFS= read -r l; do echo "  $l"; done <<< "$PROBLEMS"
fi
# A module whose line misses one process must fail the audit too.
if [ -n "$COVERED" ] && [ -n "$(audit "$PGSC" "$(sed 1d <<< "$COVERED")")" ]; then
  ok "the audit reports a process left out of the line"
else
  bad "the audit passes with a process left out of the line"
fi

# --- 2. images.config gets the line --------------------------------------------
# The module prints its process block with one printf; step 25 echoes the line
# inside its { ... } > images.config group.
MOD_WANT="\"\\\$OWN_LINE\" '}' > images.config"
if grep -F "printf '%s\\\\n' 'process {'" "$MODULE" | grep -qF "$MOD_WANT"; then
  ok "the module puts OWN_LINE into images.config's process block"
else
  bad "the module does not put OWN_LINE into images.config's process block"
fi
# shellcheck disable=SC2016  # the dollar signs are the step's, read as text
if awk -v own='[ -z "$OWN_LINE" ] || echo "$OWN_LINE"' '
    $0 == "{" { g = 1; next }
    g && index($0, own) { f = 1 }
    g && $0 == "  echo '\''}'\''" { found = f; exit }
    END { exit !found }' "$STEP"; then
  ok "step 25 puts OWN_LINE into images.config's process block"
else
  bad "step 25 does not put OWN_LINE into images.config's process block"
fi

# --- 3. controls ----------------------------------------------------------------
P="${WORK}/planted"
mkdir -p "$P"
cp -R "${PGSC}/." "$P/"
cat > "${P}/modules/local/planted_task.nf" <<'NF'
process PLANTED_TASK {
    label 'process_low'
    errorStrategy 'finish'

    script:
    """
    true
    """
}
NF
PL=$(module_line "$P") || PL=''
if names "$PL" | grep -qx PLANTED_TASK && [ "$(step_line "$P" || true)" = "$PL" ]; then
  ok "a planted process with its own 'finish' is named by both blocks"
else
  bad "a planted process with its own 'finish' is not named: '${PL}'"
fi
if [ -z "$(audit "$P" "$(names "$PL")")" ]; then ok "the audit passes with the planted process named"; else bad "the audit fails with the planted process named"; fi
HAND=$(audit "$P" "$(printf 'MATCH_VARIANTS\nPLINK2_SCORE\n')")
if grep -q 'PLANTED_TASK sets its own errorStrategy' <<< "$HAND"; then
  ok "the audit with the v2.3.0 list by hand reports the planted process"
else
  bad "the audit with the v2.3.0 list by hand misses the planted process: ${HAND:-nothing}"
fi
rm -f "${P}/modules/local/planted_task.nf"
printf "process {\n    withName: 'PLANTED_TASK' {\n        errorStrategy = 'finish'\n    }\n}\n" > "${P}/conf/planted.config"
if grep -q 'conf/planted.config:3: an errorStrategy under "withName:' <<< "$(audit "$P" "$(names "$PL")")"; then
  ok "the audit reports a planted withName 'finish' in pgsc_calc's conf/"
else
  bad "the audit misses a planted withName 'finish' in pgsc_calc's conf/"
fi
# The one-line selector form: its braces balance on the line, so the line itself
# is the context. A 'finish' must be reported, a 'retry' must not.
printf "process {\n    withLabel:planted { errorStrategy = 'finish' }\n    withLabel:planted_ok { errorStrategy = 'retry' }\n}\n" > "${P}/conf/planted_one_line.config"
ONE=$(audit "$P" "$(names "$PL")")
if grep -q 'conf/planted_one_line.config:2: an errorStrategy under "withLabel:planted"' <<< "$ONE" \
  && ! grep -q 'conf/planted_one_line.config:3:' <<< "$ONE"; then
  ok "the audit reports a one-line withLabel 'finish' and accepts a one-line 'retry'"
else
  bad "the audit misreads one-line selectors: ${ONE:-nothing}"
fi
# A one-line process block that holds a one-line selector: the selector, not
# "process", is the context, so its 'finish' is reported. A selector whose
# value ends with ';' or with more than one '}' is still a 'retry'. A value
# that goes on after the 'retry' is reported, and so is a second errorStrategy
# on a line whose first one is a 'retry'.
{
  echo "process { withLabel: planted_nested { errorStrategy = 'finish' } }"
  echo "process {"
  echo "    withLabel: planted_semi { errorStrategy = 'retry'; }"
  echo "}"
  echo "process { withName: 'PLANTED_OK' { errorStrategy = 'ignore' } }"
  echo "process {"
  echo "    withLabel: planted_expr { errorStrategy = 'retry' ?: 'finish' }"
  echo "    withLabel: planted_two { errorStrategy = 'retry' }; withLabel: planted_two_b { errorStrategy = 'finish' }"
  echo "}"
} > "${P}/conf/planted_nested.config"
NEST=$(audit "$P" "$(names "$PL")" | grep 'conf/planted_nested.config:' || true)
if [ "$(grep -c . <<< "$NEST")" = 3 ] \
  && grep -q 'conf/planted_nested.config:1: an errorStrategy under "withLabel: planted_nested"' <<< "$NEST" \
  && grep -q 'conf/planted_nested.config:7: ' <<< "$NEST" \
  && grep -q 'conf/planted_nested.config:8: ' <<< "$NEST"; then
  ok "the audit reports a selector inside a one-line process block, a value after 'retry' and a second errorStrategy, and accepts ';' and '} }'"
else
  bad "the audit misreads one-line process blocks: ${NEST:-nothing}"
fi
# Multi-line selectors, one file each so that one misread cannot hide another.
# Depth moves by the line's net brace count, and braces or a "//" inside a
# quoted string do not count. So a selector that opens a closure on its own
# line (a), a lone '}' in a string (b) and a URL before a selector on one line
# (c) keep the selector as the context, and their 'finish' is reported; a '{'
# in a string does not hide a 'retry' (d). Each file ends with a generic line,
# which must be read under "process" again.
multi() {
  { echo "process {"; printf '    %s\n' "${@:2}"; echo "    errorStrategy = 'finish'"; echo "}"; } \
    > "${P}/conf/planted_multi_$1.config"
}
multi a "withName: 'PLANTED_A' { ext.when = {" "    true" "}" "    errorStrategy = 'finish'" "}"
multi b "withLabel: planted_b {" "    ext.args = '--sep }'" "    errorStrategy = 'finish'" "}"
multi c "ext.args = 'http://example.org'; withLabel: planted_c {" "    errorStrategy = 'finish'" "}"
multi d "withLabel: planted_d {" "    ext.args = '--x {'" "    errorStrategy = 'retry'" "}"
MULTI=$(audit "$P" "$(names "$PL")" | grep 'conf/planted_multi_' || true)
if [ "$(grep -c . <<< "$MULTI")" = 3 ] \
  && grep -q 'conf/planted_multi_a.config:5: an errorStrategy under "withName:' <<< "$MULTI" \
  && grep -q 'conf/planted_multi_b.config:4: an errorStrategy under "withLabel: planted_b"' <<< "$MULTI" \
  && grep -q 'conf/planted_multi_c.config:3: ' <<< "$MULTI"; then
  ok "the audit reports a 'finish' after a closure opened on the selector's line, after a '}' in a string and after a URL, and accepts a 'retry' after a '{' in a string and each generic line after them"
else
  bad "the audit misreads multi-line selectors: ${MULTI:-nothing}"
fi
grep -v 'own errorStrategy' "$MODULE" > "${WORK}/noblock.nf"
if module_line "$PGSC" "${WORK}/noblock.nf" >/dev/null 2>&1; then
  bad "a module without the block still gives a line"
else
  ok "a module without the block fails"
fi

if [ "$FAILS" -ne 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "All checks passed"
