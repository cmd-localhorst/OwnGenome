#!/usr/bin/env bash
# lib.sh: helpers for the case files in tests/fake-docker/*.sh.
#
# scripts/ci/run-fake-docker-suite.sh runs each case in a clean environment
# (env -i) with:
#   REPO_ROOT        the repository checkout
#   CASE_WORK        an empty temp directory owned by this case
#   FAKE_DOCKER_LOG  the log the fake docker, wget and curl append to
#   PATH             scripts/ci/fake-docker first, then the system paths
# A case passes when it exits 0. The runner also fails it when the docker log
# shows an empty image name, a missing image or an unknown docker option.
set -euo pipefail

: "${REPO_ROOT:?run cases through scripts/ci/run-fake-docker-suite.sh}"
: "${CASE_WORK:?run cases through scripts/ci/run-fake-docker-suite.sh}"
: "${FAKE_DOCKER_LOG:?run cases through scripts/ci/run-fake-docker-suite.sh}"

# shellcheck disable=SC2034  # read by the case files
SCRIPTS="${REPO_ROOT}/scripts"

# setup.sh checks the reference against the md5 recorded for the real file.
# The fake download is a placeholder, so the cases download from a made-up
# URL and expect the md5 of its placeholder (see download-body.sh).
# shellcheck source=download-body.sh
. "${REPO_ROOT}/scripts/ci/fake-docker/download-body.sh"
export REF_FASTA_URL="https://fake.invalid/reference/GRCh38_no_alt_analysis_set.fasta"
REF_FASTA_MD5=$(fake_body "$REF_FASTA_URL" | fake_md5)
REF_FAI_MD5=$(fake_body "${REF_FASTA_URL}.fai" | fake_md5)
export REF_FASTA_MD5 REF_FAI_MD5
# The fake downloads are placeholders, not the sizes assets/data-sources.tsv
# records: setup.sh's disk check of the kept downloads is off here.
export SETUP_DISK_CHECK=false

# Clinical setup uses real archive layouts, served by the existing fake curl
# and wget. CHECKSUMS is shared by basename, so it lists both VEP archives.
seed_clinical_downloads() {
  local rel name
  export FAKE_DOWNLOAD_DIR="${CASE_WORK}/downloads"
  mkdir -p "$FAKE_DOWNLOAD_DIR"
  for rel in 116 115; do
    mkdir -p "${CASE_WORK}/cache/homo_sapiens/${rel}_GRCh38"
    printf 'fake VEP cache\n' > "${CASE_WORK}/cache/homo_sapiens/${rel}_GRCh38/info.txt"
    tar -czf "${FAKE_DOWNLOAD_DIR}/homo_sapiens_vep_${rel}_GRCh38.tar.gz" -C "${CASE_WORK}/cache" "homo_sapiens/${rel}_GRCh38"
  done
  for rel in 116 115; do
    name="homo_sapiens_vep_${rel}_GRCh38.tar.gz"
    printf '%s %s\n' "$(sum -r "${FAKE_DOWNLOAD_DIR}/${name}" | awk '{print $1, $2}')" "$name"
  done > "${FAKE_DOWNLOAD_DIR}/CHECKSUMS"
  mkdir -p "${CASE_WORK}/bundle/data/grch38"
  printf 'fake PCGR data\n' > "${CASE_WORK}/bundle/data/grch38/README"
  tar -czf "${FAKE_DOWNLOAD_DIR}/pcgr_ref_data.20260620.grch38.tgz" -C "${CASE_WORK}/bundle" data
  if command -v sha256sum >/dev/null 2>&1; then
    PCGR_DATA_SHA256=$(sha256sum "${FAKE_DOWNLOAD_DIR}/pcgr_ref_data.20260620.grch38.tgz" | awk '{print $1}')
  else
    PCGR_DATA_SHA256=$(shasum -a 256 "${FAKE_DOWNLOAD_DIR}/pcgr_ref_data.20260620.grch38.tgz" | awk '{print $1}')
  fi
  export PCGR_DATA_SHA256
}

# stored_zip MEMBER BODY ZIP: a zip that stores the file BODY as MEMBER, for
# the cases whose installers read a zip (og's reader takes it as a release).
# The CRC-32 is the one gzip's trailer carries.
stored_zip() {
  local member=$1 body=$2 n crc
  n=$(wc -c < "$body")
  crc=$(mktemp "${CASE_WORK}/crc.XXXXXX")
  gzip -nc < "$body" | tail -c 8 | head -c 4 > "$crc"
  {
    printf 'PK\003\004'; _le 20 2; _le 0 8; cat "$crc"; _le "$n" 4; _le "$n" 4; _le "${#member}" 2; _le 0 2
    printf '%s' "$member"; cat "$body"
    printf 'PK\001\002'; _le 20 2; _le 20 2; _le 0 8; cat "$crc"; _le "$n" 4; _le "$n" 4; _le "${#member}" 2; _le 0 16
    printf '%s' "$member"
    printf 'PK\005\006'; _le 0 4; _le 1 2; _le 1 2; _le $((46 + ${#member})) 4; _le $((30 + ${#member} + n)) 4; _le 0 2
  } > "$3"
  rm -f "$crc"
}
# _le VALUE BYTES: VALUE as BYTES little-endian bytes.
_le() {
  local i
  for ((i = 0; i < $2; i++)); do
    # shellcheck disable=SC2059  # the format is the byte
    printf "\\$(printf '%03o' $(( ($1 >> (8 * i)) & 255 )))"
  done
}

fail() {
  echo "ASSERT FAIL: $*" >&2
  exit 1
}

# seed_reference GENOME_DIR: placeholder GRCh38 FASTA and .fai. The FASTA is a
# sparse file with an apparent size of 3.2 GB (no disk used) because
# validate-setup.sh rejects a reference smaller than 3 GB.
seed_reference() {
  mkdir -p "$1/reference"
  truncate -s 3200000000 "$1/reference/GRCh38_no_alt_analysis_set.fasta"
  printf 'chr1\t248956422\t6\t60\t61\n' > "$1/reference/GRCh38_no_alt_analysis_set.fasta.fai"
}

# seed_clinvar GENOME_DIR: the raw ClinVar download and the two files setup.sh
# derives from it, each with its index.
seed_clinvar() {
  mkdir -p "$1/clinvar"
  local f
  for f in clinvar clinvar_chr clinvar_pathogenic_chr; do
    printf 'placeholder\n' > "$1/clinvar/${f}.vcf.gz"
    printf 'placeholder\n' > "$1/clinvar/${f}.vcf.gz.tbi"
  done
}

# seed_sample GENOME_DIR SAMPLE: placeholder sorted BAM and VCF with indexes,
# so run-all.sh skips alignment and variant calling.
seed_sample() {
  local g=$1 s=$2
  mkdir -p "${g}/${s}/aligned" "${g}/${s}/vcf"
  printf 'placeholder\n' > "${g}/${s}/aligned/${s}_sorted.bam"
  printf 'placeholder\n' > "${g}/${s}/aligned/${s}_sorted.bam.bai"
  printf 'placeholder\n' > "${g}/${s}/vcf/${s}.vcf.gz"
  printf 'placeholder\n' > "${g}/${s}/vcf/${s}.vcf.gz.tbi"
}

# Host resources before the fake engine's memory cap.
host_cpus() { getconf _NPROCESSORS_ONLN; }
host_mem_gb() {
  awk '/^MemTotal:/ {print int($2 / 1048576)}' /proc/meminfo 2>/dev/null || echo $(( $(sysctl -n hw.memsize) / 1073741824 ))
}

# The fake Docker engine reports 16 GiB. run-all.sh uses that value when
# the host has more RAM or cannot report its RAM.
default_nextflow_mem_gb() {
  local host_memory
  host_memory=$(host_mem_gb)
  if [ "$host_memory" -ge 1 ] && [ "$host_memory" -le 16 ]; then
    echo "$host_memory"
  else
    echo 16
  fi
}

# run_expect CODE NAME COMMAND [ARGS...]: run COMMAND, keep its output in
# ${CASE_WORK}/NAME.out, print it, and fail unless it exited with CODE.
run_expect() {
  local want=$1 name=$2 rc=0
  shift 2
  echo "--- ${name}: $* (expect exit ${want})"
  "$@" > "${CASE_WORK}/${name}.out" 2>&1 || rc=$?
  cat "${CASE_WORK}/${name}.out"
  echo "--- ${name}: exit ${rc}"
  [ "$rc" -eq "$want" ] || fail "${name} exited ${rc}, expected ${want}"
}

# run_rc NAME COMMAND [ARGS...]: like run_expect, but only records the exit
# code in RC, so a case can check what the command did before its exit code.
# expect_rc NAME CODE: fail unless the last run_rc exited with CODE.
RC=0
run_rc() {
  local name=$1
  shift
  RC=0
  echo "--- ${name}: $*"
  "$@" > "${CASE_WORK}/${name}.out" 2>&1 || RC=$?
  cat "${CASE_WORK}/${name}.out"
  echo "--- ${name}: exit ${RC}"
}
expect_rc() {
  [ "$RC" -eq "$2" ] || fail "$1 exited ${RC}, expected $2"
}

# docker_log_has AWK_REGEX MESSAGE: fail with MESSAGE unless a line of the
# docker/wget/curl log matches. One awk process, so no pipe can lose a match.
# The regex reaches awk through the environment, as it is. awk -v would read
# its backslashes as string escapes first, and gawk, the runner's awk, turns an
# escape it does not know (\( or \.) into the bare character, so the same
# pattern would match other lines under gawk than under mawk.
docker_log_has() {
  DOCKER_LOG_RE="$1" awk 'BEGIN { re = ENVIRON["DOCKER_LOG_RE"] } $0 ~ re { found = 1 } END { exit !found }' "$FAKE_DOCKER_LOG" || fail "$2"
}

# hide_commands NAME...: point PATH at one directory of links to every command
# on the current PATH except NAME..., so `command -v NAME` fails.
hide_commands() {
  local bin="${CASE_WORK}/path-without" d f n h skip
  # A fresh directory each call: links left by an earlier call would keep a
  # command this call hides.
  rm -rf "$bin"
  mkdir -p "$bin"
  local -a dirs
  IFS=: read -r -a dirs <<<"$PATH"
  for d in "${dirs[@]}"; do
    for f in "$d"/*; do
      n=${f##*/}
      if [ -d "$f" ] || [ ! -x "$f" ] || [ -e "${bin}/${n}" ] || [ -L "${bin}/${n}" ]; then continue; fi
      skip=false
      for h in "$@"; do [ "$n" != "$h" ] || skip=true; done
      $skip || ln -s "$f" "${bin}/${n}"
    done
  done
  export PATH="$bin"
  hash -r
  for h in "$@"; do
    if command -v "$h" >/dev/null 2>&1; then fail "hide_commands: ${h} is still on PATH"; fi
  done
}

# use_output_hook: make every `docker run` create the files its command
# writes (after -o, -O, --output or >, quoted or not), plus the .tbi of every
# `index` or `index -t` target, on the host side of the call's -v mounts.
# A write under a read-only mount fails the call with exit 30, as it would in
# a real container.
# Paths outside every mount (/tmp, /dev/null) and existing directories are
# left alone; a path ending in / is created as a directory. For scripts that check a step's output.
# It also writes ${CASE_WORK}/host-path.sh, which defines host_path
# CONTAINER_PATH (prints the host path, fails when no mount covers it), for
# case hooks that write a tool's outputs themselves.
use_output_hook() {
  cat > "${CASE_WORK}/host-path.sh" <<'HELPER'
host_path() {
  local p=$1 best="" host="" v h c
  while IFS= read -r v; do
    [ -n "$v" ] || continue
    h=${v%%:*} c=${v#*:}
    c=${c%%:*}
    case "$p" in
      "$c"|"$c"/*) if [ "${#c}" -gt "${#best}" ]; then best=$c host=$h; fi ;;
    esac
  done <<<"${FAKE_DOCKER_VOLUMES:-}"
  [ -n "$best" ] || return 1
  printf '%s%s' "$host" "${p#"$best"}"
}
# mount_is_ro CONTAINER_PATH: true when the innermost mount that covers the
# path is read-only (host:container:ro).
mount_is_ro() {
  local p=$1 best="" mode="" v c rest
  while IFS= read -r v; do
    [ -n "$v" ] || continue
    rest=${v#*:} c=${rest%%:*}
    case "$p" in
      "$c"|"$c"/*)
        if [ "${#c}" -gt "${#best}" ]; then
          best=$c mode=""
          case "$rest" in *:ro|*:ro,*) mode=ro ;; esac
        fi ;;
    esac
  done <<<"${FAKE_DOCKER_VOLUMES:-}"
  [ "$mode" = ro ]
}
HELPER
  cat > "${CASE_WORK}/hook-outputs" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
shift   # the image
args="$*"
mk() {
  local h
  h=$(host_path "$1") || return 0
  [ ! -d "$h" ] || return 0
  # Like the real container: a write to a read-only mount fails the command.
  if mount_is_ro "$1"; then
    echo "fake docker: cannot write $1: Read-only file system (the mount is :ro; the script needs run_in --rw for that directory)" >&2
    exit 30
  fi
  case "$h" in
    */) mkdir -p "$h" ;;
    *.gz) mkdir -p "$(dirname "$h")"; printf '##fileformat=VCFv4.2\n' | gzip -c > "$h" ;;
    *) mkdir -p "$(dirname "$h")"; : > "$h" ;;
  esac
}
# A tracked report is promoted by the real publisher, which reads its JSON.
if [ "$#" -ge 3 ] && [ "$1 $2 $3" = '/pgp-bin/og report render' ]; then
  run_id= summary= search= charts=
  while [ "$#" -ge 2 ]; do
    case "$1" in
      --run-id) run_id=$2 ;;
      --json) summary=$2 ;;
      --search-index) search=$2 ;;
      --charts-json) charts=$2 ;;
    esac
    shift
  done
  if [ -n "$run_id" ] && [ -n "$summary" ]; then
    mk "$summary"
    printf '{"run_id":"%s","sections":{}}\n' "$run_id" > "$(host_path "$summary")"
    for output in "$search" "$charts"; do
      [ -n "$output" ] || continue
      mk "$output"
      printf '{}\n' > "$(host_path "$output")"
    done
  fi
fi
q="['\"]?"
path='/[^[:space:];&|"'\'']+'
while read -r p; do
  [ -n "$p" ] && mk "$p"
done < <(grep -oE -- "(-o|-O|--output|>)[[:space:]]*${q}${path}" <<<"$args" | grep -oE -- "${path}" || true)
while read -r p; do
  [ -n "$p" ] && mk "${p}.tbi"
done < <(grep -oE -- "index[[:space:]]+(-f[[:space:]]+)?(-t[[:space:]]+)?${q}${path}" <<<"$args" | grep -oE -- "${path}" || true)
exit 0
HOOK
  chmod +x "${CASE_WORK}/hook-outputs"
  export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook-outputs"
}

# output_has NAME REGEX / output_lacks NAME REGEX: check a run_expect output.
output_has() {
  grep -qE -- "$2" "${CASE_WORK}/$1.out" || fail "$1 output has no line matching: $2"
}
output_lacks() {
  local hit
  if hit=$(grep -nE -- "$2" "${CASE_WORK}/$1.out"); then
    fail "$1 output matches '$2': ${hit}"
  fi
}
