#!/usr/bin/env bash
# The Java heap of every JVM the pipeline starts inside a container: at most
# the rule of scripts/lib/jvm-heap.sh (75% of the container's memory, less
# 256 MiB), and no JVM in a container under 1 GiB. The Bash steps get it from
# jvm_xmx; the fake-docker suite refuses a step's `docker run` of a JVM with
# no heap or one over the rule. The Nextflow modules get it from jvmXmx in
# modules/local/jvm_heap.nf, and this test checks them:
#
#   1. The rule itself, from scripts/lib/jvm-heap.sh, at caps from 512 MiB to
#      64 GiB, and its errors (a cap under 1 GiB, a malformed size).
#   2. Every process in modules/local/*/main.nf whose script starts a JVM
#      (java, gatk, beagle, hap-ibd, haplogrep3, haplocheck, gridss or
#      exomiser at the start of a command, as the fake docker reads one)
#      calls jvmXmx(task.memory) and is in the table below, so part 3
#      renders it.
#   3. With nextflow on PATH: the pinned Nextflow renders the real script of
#      each of those processes, not the stub, at task memory of 1, 2, 4, 8, 16,
#      32 and 64 GB (process.shell is `true`, so nothing runs). Each
#      .command.sh must hold exactly one heap, -Xmx<N>m, with N what the Bash
#      rule gives for that memory. At 512 MB every task must stop with the
#      rule's error. Then two planted faults must be reported: MOCHA_PHASE's
#      Beagle with no heap, and a jvm_heap.nf that takes 80% where Bash takes
#      75%. Without nextflow part 3 is skipped; JVM_HEAP_REQUIRE=1 (the
#      Nextflow workflow) makes that a failure.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
# shellcheck source=../scripts/lib/jvm-heap.sh
. "${REPO}/scripts/lib/jvm-heap.sh"

FAILS=0
bad() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }

# --- 1. The rule -------------------------------------------------------------
want="1g=512 1536m=896 2g=1280 4g=2816 8g=5888 10g=7424 16g=12032 32g=24320 64g=48896"
got=""
for c in 1g 1536m 2g 4g 8g 10g 16g 32g 64g; do got+="${c}=$(jvm_heap_mib "$c") "; done
[ "${got% }" = "$want" ] || bad "jvm_heap_mib gives '${got% }', want '${want}'"
[ "$(jvm_xmx 8g)" = "-Xmx5888m" ] || bad "jvm_xmx 8g gives '$(jvm_xmx 8g)', want -Xmx5888m"
[ "$(jvm_opts 8g)" = "-Xmx5888m -XX:+ExitOnOutOfMemoryError" ] || bad "jvm_opts 8g gives '$(jvm_opts 8g)', want -Xmx5888m -XX:+ExitOnOutOfMemoryError"
for c in 1023m 512m; do
  rc=0; err=$(jvm_heap_mib "$c" 2>&1) || rc=$?
  { [ "$rc" -eq 1 ] && [[ $err == *"too small for a Java tool"* ]]; } || bad "jvm_heap_mib ${c}: exit ${rc} '${err}', want exit 1 and the too-small error"
done
rc=0; out=$(jvm_xmx 512m 2>/dev/null) || rc=$?
{ [ "$rc" -ne 0 ] && [ -z "$out" ]; } || bad "jvm_xmx 512m printed '${out}' with exit ${rc}"
for c in 8 8gb x ''; do
  rc=0; jvm_heap_mib "$c" > /dev/null 2>&1 || rc=$?
  [ "$rc" -eq 2 ] || bad "jvm_heap_mib '${c}': exit ${rc}, want 2 (not a size)"
done
echo "rule: ${got% } (MiB)"

# --- 2. Every JVM process calls jvmXmx and is rendered below -----------------
# PROCS: process, module directory, and the arguments of its call in the
# rendered workflow (in, a to k: distinct empty input files; [] an absent
# optional input).
PROCS='MOCHA_PHASE|mocha|channel.of([meta, a, b, c]), d
ANCESTRY_FINE_PHASE|ancestry_fine|channel.of([meta, a, b, c]), d
FAMILY_IBD_PHASE|ibd|a, b
FAMILY_IBD_SEGMENTS|ibd|a, b, c
EXOMISER|exomiser|channel.of([meta, a, b]), c
PHARMCAT|pharmcat|channel.of([meta, a, [], [], [], []])
MITO_HAPLOGROUP|mito_haplogroup|channel.of([meta, a, b])
HAPLOCHECK|mito_haplogroup|channel.of([meta, a, b])
MITO_VARIANTS|mito_variants|channel.of([meta, a, b, [], []]), c, d, e
CHIP_MUTECT2|chip|channel.of([meta, a, b]), c, d, e, f, [], [], [], [], [], []'

# jvm_procs MODULES_DIR: "process<TAB>calls jvmXmx (0/1)" for every process
# whose script (not stub) starts a JVM.
jvm_procs() {
  local f
  for f in "$1"/*/main.nf; do
    awk -v OFS='\t' '
      function flush() { if (proc != "" && jvm) print proc, xmx }
      /^process [A-Z0-9_]+ \{/ { flush(); proc = $2; jvm = 0; xmx = 0; part = ""; next }
      /^    (script|stub|output|input|when|exec):/ { part = $1; next }
      part == "stub:" { next }
      /^[[:space:]]*(\/\/|#)/ { next }
      /jvmXmx\(task\.memory\)/ { xmx = 1 }
      part == "script:" && /(^|[;|&(])[[:space:]]*([A-Za-z_][A-Za-z0-9_]*=[^[:space:]]*[[:space:]]+)*(java|gatk|beagle|hap-ibd|haplogrep3|haplocheck|gridss|exomiser)([[:space:]]|$)/ { jvm = 1 }
      END { flush() }' "$f"
  done
}
found=$(jvm_procs "${REPO}/modules/local")
[ "$(printf '%s\n' "$found" | grep -c .)" -ge 10 ] || bad "found fewer than 10 JVM processes in modules/local: ${found}"
while IFS=$'\t' read -r p x; do
  [ -n "$p" ] || continue
  [ "$x" = 1 ] || bad "${p} starts a JVM but does not call jvmXmx(task.memory)"
  grep -q "^${p}|" <<<"$PROCS" || bad "${p} starts a JVM but is not in this test's PROCS table"
done <<<"$found"
# The control: a module that starts Java with no jvmXmx is reported.
mkdir -p "${WORK}/ctl/x"
printf 'process X_JAVA {\n    script:\n    """\n    java -jar x.jar\n    """\n}\n' > "${WORK}/ctl/x/main.nf"
[ "$(jvm_procs "${WORK}/ctl")" = $'X_JAVA\t0' ] || bad "the static check missed a process that starts Java with no jvmXmx"
echo "JVM processes, each calling jvmXmx: $(cut -f1 <<<"$found" | tr '\n' ' ')"

# --- 3. Render the real scripts with Nextflow ---------------------------------
if ! command -v nextflow > /dev/null 2>&1; then
  if [ "${JVM_HEAP_REQUIRE:-0}" = 1 ]; then bad "nextflow is not on PATH (JVM_HEAP_REQUIRE=1)"; else echo "SKIP render: no nextflow on PATH"; fi
  [ "$FAILS" -eq 0 ] || { echo "test_jvm_heap: ${FAILS} failure(s)"; exit 1; }
  echo "PASS test_jvm_heap (rule and static check; render skipped)"
  exit 0
fi

# render NAME MODULES_DIR CAPS PROCS: render every PROCS process at every cap
# (Nextflow memory such as '8 GB') into ${WORK}/NAME; prints "process cap
# heap-tokens" per task, then the Nextflow log's ERROR lines.
render() {
  local mods=$2 caps=$3 procs=$4 d="${WORK}/$1" p m args cap tag i=0
  mkdir -p "${d}/in" "${d}/modules"
  ln -s "$mods" "${d}/modules/local"
  for i in in a b c d e f g h i j k; do : > "${d}/in/${i}.txt"; done
  {
    while IFS='|' read -r p m args; do
      for cap in $caps; do printf "include { %s as %s_C%s } from './modules/local/%s/main'\n" "$p" "$p" "${cap%% *}" "$m"; done
    done <<<"$procs"
    echo 'workflow {'
    echo '    def meta = [id: "s1"]'
    for i in a b c d e f; do echo "    def ${i} = file(\"\${projectDir}/in/${i}.txt\")"; done
    while IFS='|' read -r p m args; do
      for cap in $caps; do echo "    ${p}_C${cap}(${args})"; done
    done <<<"$procs"
    echo '}'
  } > "${d}/main.nf"
  {
    echo 'params.outdir = "out"'
    echo "params.publish_dir_mode = 'copy'"
    echo "params.exomiser_assembly = 'hg38'"
    echo "params.tools = ''"
    echo "executor { name = 'local'; cpus = 4; memory = '1 TB' }"
    echo 'process {'
    echo "    shell = ['true']"
    echo "    container = 'example/none:1.0'"
    echo "    errorStrategy = 'ignore'"
    echo '    cpus = 1'
    while IFS='|' read -r p m args; do
      for cap in $caps; do
        tag=$cap
        echo "    withName: '${p}_C${tag}' { memory = '${tag%[GM]} ${tag: -1}B' }"
      done
    done <<<"$procs"
    echo '}'
  } > "${d}/nextflow.config"
  ( cd "$d" && NXF_ANSI_LOG=false nextflow -log "${d}/nf.log" run main.nf -c nextflow.config -work-dir work > "${d}/run.out" 2>&1 ) || true
  local run
  for run in "${d}"/work/*/*/.command.run; do
    [ -f "$run" ] || continue
    p=$(sed -n "s/^### name: [\"']\(.*\)[\"']\$/\1/p" "$run")
    p=${p%% *}
    local sh oom=0
    sh="$(dirname "$run")/.command.sh"
    grep -qF -- '-XX:+ExitOnOutOfMemoryError' "$sh" && oom=1
    printf '%s %s %s\n' "$p" "$(grep -oE -- '-Xmx[0-9]+[kKmMgG]?' "$sh" | sort -u | tr '\n' ',' )" "$oom"
  done | sort
}

# check OUT CAPS PROCS: 0 when every process rendered at every cap with
# exactly the Bash rule's heap; prints what differs.
check() {
  local out=$1 caps=$2 procs=$3 p m args cap tag mib want line rc=0
  while IFS='|' read -r p m args; do
    for cap in $caps; do
      tag=$cap
      mib=$(( ${tag%[GM]} * $( [ "${tag: -1}" = G ] && echo 1024 || echo 1) ))
      want="-Xmx$(jvm_heap_mib "${mib}m")m,"
      local oom
      line=$(awk -v n="${p}_C${tag}" '$1 == n { print $2 }' <<<"$out")
      oom=$(awk -v n="${p}_C${tag}" '$1 == n { print $3 }' <<<"$out")
      if [ -z "$line" ]; then
        echo "  ${p} at ${tag}B: no rendered script"; rc=1
      elif [ "$line" != "$want" ]; then
        echo "  ${p} at ${tag}B: heap '${line%,}', want '${want%,}'"; rc=1
      elif [ "$oom" != 1 ]; then
        echo "  ${p} at ${tag}B: missing -XX:+ExitOnOutOfMemoryError"; rc=1
      fi
    done
  done <<<"$procs"
  return "$rc"
}

nf_version=$(nextflow -version 2>&1 | sed -n 's/.*version \([0-9][0-9.]*\).*/\1/p' | head -1)
CAPS="1G 2G 4G 8G 16G 32G 64G"
# cause RUN_OUT: Nextflow's reason for a failed run, else the end of its output.
cause() { grep -m1 -A2 'Caused by:' "$1" || tail -n 20 "$1"; }
out=$(render ok "${REPO}/modules/local" "$CAPS" "$PROCS")
if msg=$(check "$out" "$CAPS" "$PROCS"); then
  echo "rendered with Nextflow ${nf_version}: $(grep -c . <<<"$out") tasks, each with the Bash rule's heap"
  awk '$1 ~ /_C(2G|8G|32G)$/' <<<"$out" | sed 's/^/  /'
else
  bad "the rendered heaps differ from the Bash rule:"$'\n'"${msg}"$'\n'"$(cause "${WORK}/ok/run.out")"
fi

# 512 MB: every task stops with the rule's error and renders no script.
out=$(render small "${REPO}/modules/local" "512M" "$PROCS")
[ -z "$out" ] || bad "a 512 MB task rendered a script: ${out}"
grep -q 'too small for a Java tool' "${WORK}/small/nf.log" \
  || bad "a 512 MB task did not stop with the too-small error: $(cause "${WORK}/small/run.out")"

# Planted faults, on a copy of the modules.
cp -R "${REPO}/modules/local" "${WORK}/mut-noheap"
# shellcheck disable=SC2016  # ${xmx} is Groovy, not this shell's
sed -i.bak 's/beagle \${xmx} gt=\${phase_in}/beagle gt=${phase_in}/' "${WORK}/mut-noheap/mocha/main.nf"
# shellcheck disable=SC2016  # ${xmx} is Groovy, not this shell's
grep -qF 'beagle ${xmx} gt=' "${WORK}/mut-noheap/mocha/main.nf" && bad "could not plant the no-heap fault in mocha/main.nf"
MOCHA=$(grep '^MOCHA_PHASE|' <<<"$PROCS")
out=$(render noheap "${WORK}/mut-noheap" "8G" "$MOCHA")
if check "$out" "8G" "$MOCHA" > /dev/null; then bad "MOCHA_PHASE with no heap passed the check"; fi
cp -R "${REPO}/modules/local" "${WORK}/mut-pct"
sed -i.bak 's/(mib \* 75)/(mib * 80)/' "${WORK}/mut-pct/jvm_heap.nf"
grep -qF '(mib * 75)' "${WORK}/mut-pct/jvm_heap.nf" && bad "could not plant the 80% fault in jvm_heap.nf"
out=$(render pct "${WORK}/mut-pct" "8G" "$MOCHA")
if check "$out" "8G" "$MOCHA" > /dev/null; then bad "a jvm_heap.nf out of step with the Bash rule passed the check"; fi
cp -R "${REPO}/modules/local" "${WORK}/mut-nooom"
sed -i.bak 's/ -XX:+ExitOnOutOfMemoryError//' "${WORK}/mut-nooom/jvm_heap.nf"
grep -qF -- '-XX:+ExitOnOutOfMemoryError' "${WORK}/mut-nooom/jvm_heap.nf" && bad "could not plant the missing-OOM-flag fault in jvm_heap.nf"
out=$(render nooom "${WORK}/mut-nooom" "8G" "$MOCHA")
if check "$out" "8G" "$MOCHA" > /dev/null; then bad "a jvm_heap.nf without -XX:+ExitOnOutOfMemoryError passed the check"; fi

# The 4 Beagle/hap-ibd loops must preserve the JVM exit code (e.g. 3) instead of overwriting it with exit 1.
for f in "${REPO}/modules/local/mocha/main.nf" "${REPO}/modules/local/ancestry_fine/main.nf" "${REPO}/modules/local/ibd/main.nf"; do
  if grep -E 'tail -n 20 [^;]+; exit 1' "$f" > /dev/null; then
    bad "${f} overwrites JVM exit code with exit 1 in a Beagle/hap-ibd loop"
  fi
done

[ "$FAILS" -eq 0 ] || { echo "test_jvm_heap: ${FAILS} failure(s)"; exit 1; }
echo "PASS test_jvm_heap: every JVM process renders the Bash rule's heap and -XX:+ExitOnOutOfMemoryError from 1 to 64 GB, stops under 1 GB, and all three planted faults are reported"
