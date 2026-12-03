#!/usr/bin/env bash
# TIDDIT — Alternative SV caller (large structural variants)
# Alternative to step 04 (Manta). Outputs to sv_tiddit/ to avoid conflicts.
# Input: sorted BAM + GRCh38 reference
# Output: SV VCF in $GENOME_DIR/<sample>/sv_tiddit/
# Runtime: ~30-60 minutes per 30X genome (with --skip_assembly)
# TIDDIT_MEM: container memory limit in GiB (default 16).
# TIDDIT_KEEP_WORK=true: keep a failed call's private workspace for debugging.
# NOTE: TIDDIT's local assembly realigns contigs with classic `bwa mem`, so it
# needs the classic BWA index next to the reference (.amb .ann .bwt .pac .sa,
# the files GRIDSS needs too). BWA-MEM2's index (.bwt.2bit.64) does not count.
# Without the classic index the step runs with --skip_assembly.
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name>}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
case "$GENOME_DIR" in /*) ;; *) GENOME_DIR="${PWD}/${GENOME_DIR}" ;; esac
THREADS=${THREADS:-4}   # common.sh defaults to 8
TIDDIT_MEM=${TIDDIT_MEM:-16}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
validate_sample "$SAMPLE"
# shellcheck source=lib/resource-preflight.sh
. "$(dirname "$0")/lib/resource-preflight.sh"
check_step_memory "$CONTAINER_ENGINE" TIDDIT TIDDIT_MEM "$TIDDIT_MEM"
SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
ALIGN_DIR=${ALIGN_DIR:-aligned}
BAM="${SAMPLE_DIR}/${ALIGN_DIR}/${SAMPLE}_sorted.bam"
REF="$REF_FASTA"
OUTPUT_DIR="${SAMPLE_DIR}/sv_tiddit"

echo "=== TIDDIT SV Calling: ${SAMPLE} ==="
echo "Input BAM: ${BAM}"
echo "Reference: ${REF}"
echo "Output: ${OUTPUT_DIR}"

# Validate inputs
for f in "$BAM" "${BAM}.bai" "$REF" "${REF}.fai"; do
  if [ ! -f "$f" ]; then
    echo "ERROR: File not found: ${f}" >&2
    exit 1
  fi
done

# Anchor relative workspace and publication paths in the real output directory.
# Reject sample and output symlinks before creating anything inside them.
genome_root=$(cd -P -- "$GENOME_DIR" && pwd -P)
if [ -L "${genome_root}/${SAMPLE}" ] || ! cd -P -- "${genome_root}/${SAMPLE}" || [ "$PWD" != "${genome_root}/${SAMPLE}" ]; then
  echo "ERROR: refusing a symlinked sample directory: ${SAMPLE_DIR}" >&2
  exit 2
fi
if [ ! -e sv_tiddit ] && [ ! -L sv_tiddit ]; then
  mkdir -- sv_tiddit 2>/dev/null || [ -d sv_tiddit ] || {
    echo "ERROR: could not create TIDDIT output directory: ${OUTPUT_DIR}" >&2
    exit 2
  }
fi
if [ -L sv_tiddit ] || ! cd -P -- sv_tiddit || [ "$PWD" != "${genome_root}/${SAMPLE}/sv_tiddit" ]; then
  echo "ERROR: refusing a symlinked or inaccessible TIDDIT output directory: ${OUTPUT_DIR}" >&2
  exit 2
fi
publish_lock=.tiddit-publish.lock
publish_lock_error() {
  echo "ERROR: cannot acquire TIDDIT publication lock ${OUTPUT_DIR}/${publish_lock}. Remove this lock directory only if no other TIDDIT call is running." >&2
  return 1
}
check_publish_lock() {
  local attempt owner pid_file="${publish_lock}/pid"
  # Give a publisher time to record its PID after mkdir. A live publisher
  # can finish while this call is still working in its private directory.
  for ((attempt=0; attempt<=10; attempt++)); do
    if [ -L "$publish_lock" ]; then break; fi
    if [ ! -e "$publish_lock" ]; then return 0; fi
    if [ ! -d "$publish_lock" ]; then break; fi
    if [ -f "$pid_file" ] && [ ! -L "$pid_file" ] && IFS= read -r owner 2>/dev/null < "$pid_file" \
      && [[ "$owner" =~ ^[1-9][0-9]*$ ]] && kill -0 "$owner" 2>/dev/null; then
      return 0
    fi
    [ "$attempt" -eq 10 ] || sleep 0.1
  done
  publish_lock_error
}
check_publish_lock

WORK=$(mktemp -d ./.tiddit.XXXXXXXX)
cleanup_workspace() {
  local status=$?
  if [ "$status" -ne 0 ] && [[ "${TIDDIT_KEEP_WORK:-}" =~ ^(true|1)$ ]]; then
    echo "TIDDIT kept its failed workspace at ${OUTPUT_DIR}/${WORK#./}." >&2
  else
    rm -rf -- "$WORK"
  fi
}
trap cleanup_workspace EXIT
WORK_C=/tiddit-work
MOUNT="${PWD}/${WORK#./}:${WORK_C}"
# With SAMPLE unset, run_in mounts the genome read-only. Only the workspace is writable.
run_sample=$SAMPLE
unset SAMPLE

# Local assembly only with the classic BWA index: with BWA-MEM2's index alone
# TIDDIT's bwa call fails and the run stops with "file does not contain
# alignment data".
TIDDIT_EXTRA_ARGS=()
BWA_MISSING=""
for ext in amb ann bwt pac sa; do
  [ -f "${REF}.${ext}" ] || BWA_MISSING="${BWA_MISSING} .${ext}"
done
if [ -z "$BWA_MISSING" ]; then
  echo "Classic BWA index found: local assembly enabled for breakpoint refinement."
else
  echo "No classic BWA index (missing:${BWA_MISSING}): assembly skipped (--skip_assembly)."
  if [ -f "${REF}.bwt.2bit.64" ]; then
    echo "  The BWA-MEM2 index next to the reference is not one TIDDIT can use."
  fi
  TIDDIT_EXTRA_ARGS+=(--skip_assembly)
fi

# TIDDIT exits 0 when one of its own checks fails, so its output is checked
# below and its log kept for the error message.
TIDDIT_LOG="${WORK}/${run_sample}_tiddit.log"
echo "[1/3] Running TIDDIT SV caller..."
run_in -v "$MOUNT" --cpus "$THREADS" --memory "${TIDDIT_MEM}g" \
  "$TIDDIT_IMAGE" \
  tiddit --sv \
    --bam "/genome/${run_sample}/${ALIGN_DIR}/${run_sample}_sorted.bam" \
    --ref "${REF_FASTA_C}" \
    --threads "$THREADS" \
    ${TIDDIT_EXTRA_ARGS[@]+"${TIDDIT_EXTRA_ARGS[@]}"} \
    -o "${WORK_C}/${run_sample}" 2>&1 | tee "$TIDDIT_LOG"

if ! have_output "${WORK}/${run_sample}.vcf"; then
  printf '%s\n' 'ERROR: TIDDIT wrote no VCF. By default, TIDDIT removes the workspace.' \
    'Set TIDDIT_KEEP_WORK=true to keep it and its full log. Last log lines:' >&2
  tail -n 20 "$TIDDIT_LOG" >&2
  exit 1
fi

VCF="${run_sample}_sv.vcf.gz"
echo "[2/3] Compressing VCF with bcftools..."
run_in -v "$MOUNT" "$BCFTOOLS_IMAGE" \
  bcftools view "${WORK_C}/${run_sample}.vcf" -Oz -o "${WORK_C}/${VCF}"

echo "[3/3] Indexing VCF..."
run_in -v "$MOUNT" "$BCFTOOLS_IMAGE" bcftools index -f -t "${WORK_C}/${VCF}"

SV_COUNT=$(run_in -v "$MOUNT" "$BCFTOOLS_IMAGE" bcftools stats "${WORK_C}/${VCF}" \
  | grep '^SN' | grep 'number of records' | awk '{print $NF}')
SV_COUNT=${SV_COUNT:-unknown}

# Hold the lock only while publishing. Each rename stays on this filesystem,
# and concurrent publishers cannot mix a VCF and index from different calls.
publish_tiddit() (
  for ((attempt=0; attempt<100; attempt++)); do
    if mkdir -m 700 -- "$publish_lock" 2>/dev/null; then
      trap 'rm -f -- "${publish_lock}/pid"; rmdir -- "$publish_lock"' EXIT
      printf '%s\n' "$BASHPID" > "${publish_lock}/pid"
      files=("${run_sample}.vcf" "${run_sample}.ploidies.tab" "${run_sample}.signals.tab" "${run_sample}_tiddit.log" "$VCF" "${VCF}.tbi")
      if [ ! -s "${WORK}/${VCF}" ] || [ ! -f "${WORK}/${VCF}.tbi" ]; then
        echo "ERROR: TIDDIT has no VCF and index to publish." >&2
        return 1
      fi
      for file in "${files[@]}"; do
        if [ -L "${WORK}/${file}" ] || [ -d "./${file}" ]; then
          echo "ERROR: cannot publish TIDDIT output: ${OUTPUT_DIR}/${file}" >&2
          return 1
        fi
      done
      for file in "${files[@]}"; do
        if [ -f "${WORK}/${file}" ]; then mv -f -- "${WORK}/${file}" "./${file}"; fi
      done
      return 0
    fi
    if [ -L "$publish_lock" ] || { [ -e "$publish_lock" ] && [ ! -d "$publish_lock" ]; }; then break; fi
    sleep 0.1
  done
  publish_lock_error
)
publish_tiddit

echo "=== TIDDIT complete ==="
echo "Total SVs called: ${SV_COUNT}"
echo "Results: ${OUTPUT_DIR}/${run_sample}_sv.vcf.gz"
echo "Auxiliary files: ${OUTPUT_DIR}/${run_sample}.ploidies.tab, ${OUTPUT_DIR}/${run_sample}.signals.tab"
echo ""
echo "Count by SV type:"
printf '  bcftools query -f "%%INFO/SVTYPE\\n" %s/%s_sv.vcf.gz | sort | uniq -c\n' "${OUTPUT_DIR}" "${run_sample}"
