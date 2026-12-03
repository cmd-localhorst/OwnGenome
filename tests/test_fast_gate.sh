#!/usr/bin/env bash
# scripts/ci/fast-gate.sh stops an E2E shard when a fast check already failed
# on its commit. Its self-test feeds it canned API answers: a failed or
# timed-out job must stop the shard; a running, passed, skipped or cancelled
# job, an older run the newest replaced, a workflow outside its list and an
# unreadable answer must not.
set -euo pipefail
REPO=$(cd "$(dirname "$0")/.." && pwd)
"${REPO}/scripts/ci/fast-gate.sh" --self-test
