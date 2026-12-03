#!/usr/bin/env bash
# A worker that cannot fit must never start, and overriding the count can
# lower it within the memory and thread limits.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../scripts/lib/common.sh
. "${SCRIPTS}/lib/common.sh"

FAKE_DOCKER_MEM_BYTES=6198562816 THREADS=4 run_expect 2 six-gib-engine scatter_jobs 8
output_has six-gib-engine 'docker reports 6198562816 bytes.*8 GiB.*8589934592 bytes'
FAKE_DOCKER_MEM_BYTES=8589934591 THREADS=16 SCATTER_JOBS=1 run_expect 2 one-byte-short scatter_jobs 8
output_has one-byte-short 'docker reports 8589934591 bytes.*8 GiB.*8589934592 bytes'
jobs=$(FAKE_DOCKER_MEM_BYTES=8589934592 THREADS=8 scatter_jobs 8)
[ "$jobs" -eq 1 ] || fail "one 8 GiB worker must fit at the exact byte boundary"
jobs=$(FAKE_DOCKER_MEM_BYTES=34359738368 THREADS=8 SCATTER_JOBS=2 scatter_jobs 8)
[ "$jobs" -eq 2 ] || fail "SCATTER_JOBS cannot lower a valid worker count"
jobs=$(FAKE_DOCKER_MEM_BYTES=17179869184 THREADS=8 SCATTER_JOBS=3 scatter_jobs 8)
[ "$jobs" -eq 2 ] || fail "SCATTER_JOBS exceeded the engine memory limit"
jobs=$(FAKE_DOCKER_MEM_BYTES=68719476736 THREADS=4 SCATTER_JOBS=3 scatter_jobs 8)
[ "$jobs" -eq 2 ] || fail "SCATTER_JOBS exceeded the thread limit"
