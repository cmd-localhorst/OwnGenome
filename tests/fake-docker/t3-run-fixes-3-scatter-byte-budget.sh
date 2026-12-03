#!/usr/bin/env bash
# The aggregate limit of 8 GiB workers must fit in the engine's reported bytes.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../scripts/lib/common.sh
. "${SCRIPTS}/lib/common.sh"

cat > "${CASE_WORK}/podman" <<'PODMAN'
#!/usr/bin/env bash
case "$*" in
  'info --format {{.Host.MemTotal}}') printf '%s\n' "$FAKE_DOCKER_MEM_BYTES" ;;
  *) exit 1 ;;
esac
PODMAN
chmod +x "${CASE_WORK}/podman"

bad=0
for engine in docker "${CASE_WORK}/podman"; do
  for row in '33252012032 8 3' '67024510976 16 7' '16734240768 8 1' '17179869184 8 2' '67024510976 4 2'; do
    read -r bytes threads expected <<<"$row"
    jobs=$(CONTAINER_ENGINE="$engine" THREADS="$threads" FAKE_DOCKER_MEM_BYTES="$bytes" scatter_jobs 8)
    if [ "$jobs" -ne "$expected" ] || [ "$((jobs * 8589934592))" -gt "$bytes" ] || [ "$jobs" -gt "$((threads / 2))" ]; then
      echo "FAIL: ${engine##*/} scheduled $jobs workers for $bytes bytes and $threads threads, expected $expected"
      bad=1
    fi
  done
done
[ "$bad" -eq 0 ] || fail "a scatter schedule exceeds the memory or thread budget"
