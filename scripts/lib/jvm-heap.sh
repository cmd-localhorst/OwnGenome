# shellcheck shell=bash
# jvm-heap.sh: the Java heap for a JVM inside a memory-capped container.
# Sourced by scripts/lib/common.sh and by the fake docker of the CI suite
# (scripts/ci/fake-docker/docker), which refuses a JVM launch over this rule.
# modules/local/jvm_heap.nf applies the same rule in Nextflow, and
# tests/test_jvm_heap.sh checks both sides give the same heap at every cap.
# Keep it bash 3.2 compatible: macOS runs setup.sh with /bin/bash.
#
# The rule: at most JVM_HEAP_PCT percent of the container's memory, less
# JVM_NATIVE_MIB for what the JVM needs outside its heap at any size
# (metaspace, code cache, thread stacks, GC tables). The rest of the cap holds
# the JVM's native memory, the tool's child processes and the page cache,
# which the container's memory limit also counts. A JVM given no -Xmx sizes
# its heap from the host's RAM when it does not read the container's limit,
# and wrappers such as HaploGrep's hard-code one (-Xmx10G) whatever the cap.
#   cap      2 GiB  4 GiB  8 GiB  16 GiB  32 GiB  64 GiB
#   heap ≤   1280   2816   5888   12032   24320   48896 MiB
# A step with a measured need may ask for less (chip-to-vcf.sh's Picard: 4 GiB
# of 8), never more. Under JVM_MIN_CAP_MIB no JVM is started: the step stops
# with an error naming the cap and the minimum, as a heap that small cannot
# run these tools.
JVM_HEAP_PCT=75
JVM_NATIVE_MIB=256
JVM_MIN_CAP_MIB=1024

# jvm_cap_mib CAP: CAP (docker's --memory form: 8g, 512m, 2G) in MiB.
jvm_cap_mib() {
  local cap=${1:-} n
  case "$cap" in
    *[gG]) n=${cap%?}; [[ "$n" =~ ^[0-9]+$ ]] && { echo $((10#$n * 1024)); return 0; } ;;
    *[mM]) n=${cap%?}; [[ "$n" =~ ^[0-9]+$ ]] && { echo $((10#$n)); return 0; } ;;
  esac
  echo "ERROR: '${cap}' is not a container memory limit like 8g or 512m" >&2
  return 2
}

# jvm_heap_mib CAP: the largest heap, in MiB, for a JVM in a container of CAP.
# Fails (exit 1, an ERROR line on stderr) when CAP is under JVM_MIN_CAP_MIB.
jvm_heap_mib() {
  local mib
  mib=$(jvm_cap_mib "${1:-}") || return 2
  if [ "$mib" -lt "$JVM_MIN_CAP_MIB" ]; then
    echo "ERROR: a ${mib} MiB container is too small for a Java tool: it needs at least ${JVM_MIN_CAP_MIB} MiB (a $(( JVM_MIN_CAP_MIB * JVM_HEAP_PCT / 100 - JVM_NATIVE_MIB )) MiB heap). Give the step more memory." >&2
    return 1
  fi
  echo $(( mib * JVM_HEAP_PCT / 100 - JVM_NATIVE_MIB ))
}

# jvm_xmx CAP: the -Xmx flag for that heap, -Xmx<N>m. Assign it before the
# call (XMX=$(jvm_xmx 8g)) so a failure stops a set -e script.
jvm_xmx() {
  local h
  h=$(jvm_heap_mib "${1:-}") || return
  echo "-Xmx${h}m"
}

# jvm_opts CAP: the -Xmx flag plus -XX:+ExitOnOutOfMemoryError so a Java heap
# OOM exits 3 (which Nextflow retries with double memory) instead of 1. Use
# this for option-string env vars (JAVA_TOOL_OPTIONS, _JAVA_OPTIONS, JAVA_OPTS);
# callers that pass -Xmx as a single argv token pass -XX:+ExitOnOutOfMemoryError
# as the next argument.
jvm_opts() {
  local xmx
  xmx=$(jvm_xmx "${1:-}") || return
  echo "${xmx} -XX:+ExitOnOutOfMemoryError"
}
