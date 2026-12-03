#!/usr/bin/env bash
# Standalone preflight uses decimal GB to assess nominal engine capacity.
# Include readings from small VMs and Linux hosts.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../scripts/lib/common.sh
. "${SCRIPTS}/lib/common.sh"
# shellcheck source=../../scripts/lib/resource-preflight.sh
. "${SCRIPTS}/lib/resource-preflight.sh"

bad=0
memory_fits() {
  local label=$1 gib=$2 bytes=$3
  FAKE_DOCKER_MEM_BYTES=$bytes run_rc "$label" check_step_memory "$CONTAINER_ENGINE" TIDDIT TIDDIT_MEM "$gib"
  if [ "$RC" -ne 0 ]; then
    echo "FAIL: $label refused its configured $gib GiB"
    bad=1
  fi
}
memory_fits colima-15.58 16 16734240768
memory_fits colima-7.74 8 8308289536
memory_fits colima-5.77 6 6198562816
memory_fits bare-metal-32 32 33252012032
memory_fits bare-metal-64 64 67024510976
memory_fits exact-decimal-16 16 16000000000
FAKE_DOCKER_MEM_BYTES=15999999999 run_expect 2 below-decimal-16 check_step_memory "$CONTAINER_ENGINE" TIDDIT TIDDIT_MEM 16
FAKE_DOCKER_MEM_BYTES=16734240768 run_expect 2 larger-than-engine check_step_memory "$CONTAINER_ENGINE" TIDDIT TIDDIT_MEM 32
[ "$bad" -eq 0 ] || fail "an engine-memory check did not use decimal GB"
