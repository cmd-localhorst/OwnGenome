#!/usr/bin/env bash
# Both check paths probe the selected engine and read memory from docker.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_clinvar "$GENOME_DIR"

mkdir -p "${CASE_WORK}/engine-bin"
cat > "${CASE_WORK}/engine-bin/podman" <<'PODMAN'
#!/usr/bin/env bash
case "$*" in
  'info --format {{.MemTotal}}') exit 125 ;;
  'info --format {{.Host.MemTotal}}') echo "$PODMAN_BYTES"; exit 0 ;;
esac
exec docker "$@"
PODMAN
cat > "${CASE_WORK}/engine-bin/docker" <<'DOCKER'
#!/usr/bin/env bash
if [ "$*" = 'info --format {{.MemTotal}}' ]; then
  echo "$DOCKER_BYTES"
  exit 0
fi
exec "${REPO_ROOT}/scripts/ci/fake-docker/docker" "$@"
DOCKER
chmod +x "${CASE_WORK}/engine-bin/"*
export PATH="${CASE_WORK}/engine-bin:${PATH}" CONTAINER_ENGINE=podman

mode=og
  DOCKER_BYTES=17179869184 PODMAN_BYTES=4294967296 \
    run_expect 0 "$mode-docker-16" "${SCRIPTS}/validate-setup.sh"
  output_has "$mode-docker-16" '\[OK\].*Docker memory: 16\.0 GB'

  DOCKER_BYTES=4294967296 PODMAN_BYTES=17179869184 \
    run_expect 1 "$mode-docker-4" "${SCRIPTS}/validate-setup.sh"
  output_has "$mode-docker-4" '\[FAIL\].*Docker memory: 4\.0 GB'
