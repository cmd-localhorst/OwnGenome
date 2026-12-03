#!/usr/bin/env bash
# Nextflow module tests for three pipeline fixes:
#   1. VNTYPER retries exit 137/143 on attempt 1 (2x memory) instead of
#      swallowing the kill and exiting 0; attempt 2 (and non-kill exits)
#      write the report table.
#   2. ARCHAIC_IBDMIX runs up to task.cpus chromosomes in parallel and fails
#      when a background ibdmix job exits non-zero.
#   3. MANTA passes -g <GB> (from task.memory) to runWorkflow.py.
#
# Runs each module's real script (no -stub, no Docker) with stand-ins on PATH.
# Needs nextflow on PATH; skips cleanly when absent unless
# HUNT_PIPELINE_REQUIRE_NF=1.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
if ! command -v nextflow > /dev/null 2>&1; then
  if [ "${HUNT_PIPELINE_REQUIRE_NF:-}" = 1 ]; then
    echo "FAIL: nextflow is not on PATH and HUNT_PIPELINE_REQUIRE_NF=1" >&2
    exit 1
  fi
  echo "SKIP: nextflow is not on PATH"
  exit 0
fi

WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
fails=0
ok()  { echo "PASS $*"; }
bad() { echo "FAIL $*" >&2; fails=$((fails + 1)); }

# ==============================================================================
# 1. VNTYPER retry on exit 137 (SIGKILL) and 143 (SIGTERM)
# ==============================================================================
if [ -d /opt/vntyper ] || mkdir -p /opt/vntyper 2>/dev/null; then
  T="${WORK}/vntyper"
  NP="${T}/project"
  mkdir -p "${NP}/bin" "${T}/marks" "${T}/out"

  cat > "${NP}/bin/vntyper" <<STANDIN
#!/usr/bin/env bash
sample="" out=""
while [ \$# -gt 0 ]; do
  case "\$1" in
    --sample-name) sample=\$2; shift ;;
    -o) out=\$2; shift ;;
  esac
  shift
done
mkdir -p "\$out"
case "\$sample" in
  once)   [ -e "${T}/marks/once" ] || { touch "${T}/marks/once"; kill -9 \$\$; } ;;
  term)   [ -e "${T}/marks/term" ] || { touch "${T}/marks/term"; kill -15 \$\$; } ;;
  always) kill -9 \$\$ ;;
  fail1)  exit 1 ;;
  ok)     ;;
esac
STANDIN

  cat > "${NP}/bin/og" <<'STANDIN'
#!/usr/bin/env bash
[ "$1 $2" = "vntyper report" ] || { echo "unexpected og $*" >&2; exit 2; }
shift 2; rc="" out=""
while [ $# -gt 0 ]; do
  case "$1" in
    --exit-code) rc=$2; shift ;;
    --out) out=$2; shift ;;
  esac
  shift
done
printf 'exit_code\t%s\n' "$rc" > "$out"
STANDIN
  chmod +x "${NP}/bin/vntyper" "${NP}/bin/og"

  for s in once term always fail1 ok; do
    : > "${T}/${s}.bam"
    : > "${T}/${s}.bam.bai"
  done

  cat > "${NP}/main.nf" <<NF
include { VNTYPER } from '${REPO}/modules/local/vntyper/main'
workflow {
    def samples = ['once', 'term', 'always', 'fail1', 'ok']
    VNTYPER(channel.fromList(samples).map { s -> [[id: s], file("${T}/\${s}.bam"), file("${T}/\${s}.bam.bai")] })
}
NF

  cat > "${T}/run.config" <<CFG
params.outdir = '${T}/out'
params.publish_dir_mode = 'copy'
params.max_cpus = 16
params.max_memory = '64.GB'
params.max_time = '48.h'
includeConfig '${REPO}/conf/base.config'
process {
    container = 'vntyper:test'
    withName: 'VNTYPER' {
        errorStrategy = { task.exitStatus in [143,137,104,134,139,247] && task.attempt == 1 ? 'retry' : 'ignore' }
    }
}
executor.\$local.cpus = 32
executor.\$local.memory = '256.GB'
trace {
    enabled = true
    file = '${T}/trace.tsv'
    overwrite = true
    fields = 'task_id,name,status,exit,attempt,memory'
}
CFG

  ( cd "$T" && NXF_HOME="${WORK}/nxf-home" nextflow run "${NP}/main.nf" -c "${T}/run.config" -work-dir "${T}/work" -ansi-log false > "${T}/nf.log" 2>&1 ) \
    || bad "VNTYPER Nextflow run failed: $(tail -n 20 "${T}/nf.log")"

  # Deduplicate trace by task_id (keep last row per task_id)
  awk -F'\t' 'NR==1{next} {row[$1]=$0} END{for (k in row) print row[k]}' "${T}/trace.tsv" > "${T}/trace.dedup.tsv"

  check_vntyper() {
    local s=$1 want_attempts=$2 want_rc=$3 want_max_mem=$4
    local n_att max_mem got_rc
    n_att=$(awk -F'\t' -v pat="(${s})" 'index($2, pat) { n++ } END { print n + 0 }' "${T}/trace.dedup.tsv")
    max_mem=$(awk -F'\t' -v pat="(${s})" 'index($2, pat) && $5 == 2 { print $6 }' "${T}/trace.dedup.tsv")
    got_rc=$(awk -F'\t' '$1 == "exit_code" { print $2 }' "${T}/out/${s}/vntyper/${s}_vntyper.tsv" 2>/dev/null || echo MISSING)
    if [ "$n_att" -eq "$want_attempts" ] && [ "$got_rc" = "$want_rc" ]; then
      if [ -n "$want_max_mem" ] && [ "$max_mem" != "$want_max_mem" ]; then
        bad "VNTYPER ${s}: attempt 2 memory was '${max_mem}', expected '${want_max_mem}'"
      else
        ok "VNTYPER ${s}: attempts=${n_att} exit_code=${got_rc}${want_max_mem:+ attempt2_mem=${max_mem}}"
      fi
    else
      bad "VNTYPER ${s}: got attempts=${n_att} exit_code=${got_rc}, expected attempts=${want_attempts} exit_code=${want_rc}"
    fi
  }

  check_vntyper once   2 0   "16 GB"
  check_vntyper term   2 0   "16 GB"
  check_vntyper always 2 137 "16 GB"
  check_vntyper fail1  1 1   ""
  check_vntyper ok     1 0   ""
else
  if [ "${HUNT_PIPELINE_REQUIRE_NF:-}" = 1 ]; then
    bad "VNTYPER: cannot create /opt/vntyper and HUNT_PIPELINE_REQUIRE_NF=1"
  else
    echo "SKIP: cannot create /opt/vntyper for VNTYPER stand-in test"
  fi
fi

# ==============================================================================
# 2. ARCHAIC_IBDMIX parallelizes across task.cpus and fails on child error
# ==============================================================================
T="${WORK}/archaic"
NP="${T}/project"
mkdir -p "${NP}/bin" "${T}/gt" "${T}/state" "${T}/out"
printf 'chrom\tfirst\tlast\tsites\nchr1\t1\t2\t1\n' > "${T}/gt/spans.tsv"
printf 'SAMPLE\n' > "${T}/gt/samples.txt"
for c in chr1 chr2 chr3 chr4; do
  printf 'header\n' | gzip -c > "${T}/gt/${c}.gt.gz"
  for a in Altai Vindija Denisova; do
    : > "${T}/gt/${c}.${a}.mask.bed"
  done
done

cat > "${NP}/bin/ibdmix" <<STANDIN
#!/usr/bin/env bash
set -euo pipefail
out=""
while [ \$# -gt 0 ]; do
  case "\$1" in
    -o) out=\$2; shift ;;
  esac
  shift
done
# Track concurrent ibdmix processes using mkdir lock
lock="${T}/state/lock"
while ! mkdir "\$lock" 2>/dev/null; do sleep 0.01; done
cur=\$(cat "${T}/state/cur" 2>/dev/null || echo 0)
max=\$(cat "${T}/state/max" 2>/dev/null || echo 0)
cur=\$((cur + 1))
printf '%s\n' "\$cur" > "${T}/state/cur"
if [ "\$cur" -gt "\$max" ]; then printf '%s\n' "\$cur" > "${T}/state/max"; fi
rmdir "\$lock"

sleep_wait() {
  local spid
  sleep "\$1" &
  spid=\$!
  trap 'kill "\$spid" 2>/dev/null || true; wait "\$spid" 2>/dev/null || true; exit 143' TERM
  wait "\$spid"
  trap - TERM
}

if [ -n "\${FAIL_ON_OUT:-}" ] && [[ "\$out" == *"\${FAIL_ON_OUT}"* ]]; then
  sleep_wait "\${FAIL_SLEEP:-0.3}"
  while ! mkdir "\$lock" 2>/dev/null; do sleep 0.01; done
  cur=\$(cat "${T}/state/cur" 2>/dev/null || echo 1)
  printf '%s\n' "\$((cur - 1))" > "${T}/state/cur"
  rmdir "\$lock"
  if [ -n "\${FAIL_TIME_FILE:-}" ]; then date +%s > "\${FAIL_TIME_FILE}"; fi
  exit 1
fi
sleep_wait "\${SIBLING_SLEEP:-0.3}"
if [ -n "\${SURVIVED_DIR:-}" ]; then
  : > "\${SURVIVED_DIR}/\$(basename "\$out")"
fi
printf 'ID\tchrom\tstart\tend\tslod\n' > "\$out"

while ! mkdir "\$lock" 2>/dev/null; do sleep 0.01; done
cur=\$(cat "${T}/state/cur" 2>/dev/null || echo 1)
printf '%s\n' "\$((cur - 1))" > "${T}/state/cur"
rmdir "\$lock"
STANDIN
chmod +x "${NP}/bin/ibdmix"

cat > "${NP}/main.nf" <<NF
include { ARCHAIC_IBDMIX } from '${REPO}/modules/local/archaic/main'
workflow {
    ARCHAIC_IBDMIX(channel.of([[id: 's1'], file('${T}/gt')]))
}
NF

cat > "${T}/run.config" <<CFG
params.outdir = '${T}/out'
params.publish_dir_mode = 'copy'
params.max_cpus = 8
params.max_memory = '16.GB'
params.max_time = '48.h'
includeConfig '${REPO}/conf/base.config'
process {
    container = 'ibdmix:test'
    withName: 'ARCHAIC_IBDMIX' {
        cpus = 4
        publishDir = [path: '${T}/out', mode: 'copy']
    }
}
executor.\$local.cpus = 8
executor.\$local.memory = '16.GB'
CFG

if ( cd "$T" && NXF_HOME="${WORK}/nxf-home" nextflow run "${NP}/main.nf" -c "${T}/run.config" -work-dir "${T}/work" -ansi-log false > "${T}/nf.log" 2>&1 ); then
  MAX_PAR=$(cat "${T}/state/max" 2>/dev/null || echo 0)
  shopt -s nullglob
  _out_files=("${T}/out/ibdmix"/chr*.txt)
  shopt -u nullglob
  N_OUT=${#_out_files[@]}
  if [ "$MAX_PAR" -ge 2 ] && [ "$N_OUT" -eq 12 ]; then
    ok "ARCHAIC_IBDMIX parallel: max_concurrent=${MAX_PAR} outputs=${N_OUT}"
  else
    bad "ARCHAIC_IBDMIX parallel: expected max_concurrent>=2 and 12 outputs, got max_concurrent=${MAX_PAR} outputs=${N_OUT}"
  fi
else
  bad "ARCHAIC_IBDMIX run failed: $(tail -n 20 "${T}/nf.log")"
fi

# Verify a failing background ibdmix job fails the task and stops sibling jobs
rm -rf "${T}/state/cur" "${T}/state/max" "${T}/work-fail" "${T}/survived" "${T}/fail-time"
mkdir -p "${T}/survived"
if ( cd "$T" && FAIL_ON_OUT="chr2.Altai" FAIL_SLEEP=0.2 SIBLING_SLEEP=3 SURVIVED_DIR="${T}/survived" FAIL_TIME_FILE="${T}/fail-time" NXF_HOME="${WORK}/nxf-home" nextflow run "${NP}/main.nf" -c "${T}/run.config" -work-dir "${T}/work-fail" -ansi-log false > "${T}/nf-fail.log" 2>&1 ); then
  bad "ARCHAIC_IBDMIX exited 0 despite a failing ibdmix background job"
else
  END_TS=$(date +%s)
  FAIL_TS=$(cat "${T}/fail-time" 2>/dev/null || echo 0)
  AFTER_FAIL=$((END_TS - FAIL_TS))
  shopt -s nullglob
  _survived=("${T}/survived"/*)
  shopt -u nullglob
  N_SURVIVED=${#_survived[@]}
  if [ "$N_SURVIVED" -eq 0 ] && [ "$FAIL_TS" -gt 0 ] && [ "$AFTER_FAIL" -lt 6 ]; then
    ok "ARCHAIC_IBDMIX propagates failing ibdmix job and stops siblings (survived=${N_SURVIVED} after_fail=${AFTER_FAIL}s)"
  else
    bad "ARCHAIC_IBDMIX did not stop sibling jobs on failure (survived=${N_SURVIVED} after_fail=${AFTER_FAIL}s; expected survived=0 and after_fail<6s)"
  fi
fi

# ==============================================================================
# 3. MANTA passes -g <GB> to runWorkflow.py
# ==============================================================================
T="${WORK}/manta"
NP="${T}/project"
mkdir -p "${NP}/bin" "${NP}/libexec" "${T}/out"
: > "${T}/s1.bam"
: > "${T}/s1.bam.bai"
printf '>chr1\nACGT\n' > "${T}/ref.fa"
printf 'chr1\t4\t6\t4\t5\n' > "${T}/ref.fa.fai"

cat > "${NP}/bin/configManta.py" <<STANDIN
#!/usr/bin/env bash
set -euo pipefail
run_dir=""
while [ \$# -gt 0 ]; do
  case "\$1" in
    --runDir) run_dir=\$2; shift ;;
  esac
  shift
done
mkdir -p "\$run_dir"
cat > "\$run_dir/runWorkflow.py" <<RW
#!/usr/bin/env bash
set -euo pipefail
printf '%s\n' "\\\$*" > "${T}/manta-args.txt"
mkdir -p manta_run/results/variants
for f in diploidSV candidateSV; do
  printf '##fileformat=VCFv4.1\n' | gzip -c > "manta_run/results/variants/\\\${f}.vcf.gz"
  : > "manta_run/results/variants/\\\${f}.vcf.gz.tbi"
done
RW
chmod +x "\$run_dir/runWorkflow.py"
STANDIN

cat > "${NP}/libexec/convertInversion.py" <<'STANDIN'
#!/usr/bin/env bash
printf '##fileformat=VCFv4.1\n'
STANDIN
cat > "${NP}/libexec/samtools" <<'STANDIN'
#!/usr/bin/env bash
exit 0
STANDIN
cat > "${NP}/libexec/bgzip" <<'STANDIN'
#!/usr/bin/env bash
gzip -c
STANDIN
cat > "${NP}/libexec/tabix" <<'STANDIN'
#!/usr/bin/env bash
target="${*: -1}"
: > "${target}.tbi"
STANDIN
cat > "${NP}/bin/og" <<'STANDIN'
#!/usr/bin/env bash
cat "$4"
STANDIN
chmod +x "${NP}/bin/configManta.py" "${NP}/bin/og" \
  "${NP}/libexec/convertInversion.py" "${NP}/libexec/samtools" "${NP}/libexec/bgzip" "${NP}/libexec/tabix"

cat > "${NP}/main.nf" <<NF
include { MANTA } from '${REPO}/modules/local/manta/main'
params.model_type = 'WGS'
workflow {
    MANTA(
        channel.of([[id: 's1'], file('${T}/s1.bam'), file('${T}/s1.bam.bai')]),
        file('${T}/ref.fa'),
        file('${T}/ref.fa.fai'),
        [],
        []
    )
}
NF

cat > "${T}/run.config" <<CFG
params.outdir = '${T}/out'
params.publish_dir_mode = 'copy'
params.max_cpus = 8
params.max_memory = '32.GB'
params.max_time = '48.h'
includeConfig '${REPO}/conf/base.config'
process {
    container = 'manta:test'
}
executor.\$local.cpus = 8
executor.\$local.memory = '32.GB'
CFG

if ( cd "$T" && NXF_HOME="${WORK}/nxf-home" nextflow run "${NP}/main.nf" -c "${T}/run.config" -work-dir "${T}/work" -ansi-log false > "${T}/nf.log" 2>&1 ); then
  GOT_ARGS=$(cat "${T}/manta-args.txt" 2>/dev/null || true)
  case " ${GOT_ARGS} " in
    *" -g 16 "*) ok "MANTA passes -g 16 (${GOT_ARGS})" ;;
    *) bad "MANTA did not pass -g 16 to runWorkflow.py (got: ${GOT_ARGS})" ;;
  esac
else
  bad "MANTA Nextflow run failed: $(tail -n 20 "${T}/nf.log")"
fi

if [ "$fails" -gt 0 ]; then
  echo "FAILED: ${fails} check(s) failed" >&2
  exit 1
fi
echo "ALL PASSED"
