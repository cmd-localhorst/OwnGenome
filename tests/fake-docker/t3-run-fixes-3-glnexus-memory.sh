#!/usr/bin/env bash
# Step 38 must set the container limit and reserve most of it for the allele
# and site tables outside GLnexus's RocksDB budget.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=variant-pair-fixture.bash
. "${REPO_ROOT}/tests/fake-docker/variant-pair-fixture.bash"

export GENOME_DIR="${CASE_WORK}/genome" GLNEXUS_PRESET=DeepVariantWGS
seed_reference "$GENOME_DIR"
mkdir -p "${GENOME_DIR}/reference/somalier" "${GENOME_DIR}/family"
printf 'sites\n' > "${GENOME_DIR}/reference/somalier/sites.hg38.vcf.gz"
printf 'sample\tsex\nparent1\tfemale\nparent2\tmale\nchild\tfemale\n' > "${GENOME_DIR}/family/pedigree.tsv"
for member in parent1 parent2 child; do
  seed_sample "$GENOME_DIR" "$member"
  seed_fixture_pair "$GENOME_DIR" "$member"
  chmod a-w "${GENOME_DIR}/${member}/vcf"
done
trap 'chmod u+w "${GENOME_DIR}"/{parent1,parent2,child}/vcf' EXIT
use_output_hook
cat > "${CASE_WORK}/glnexus-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
# shellcheck source=variant-pair-fixture.bash
. "${REPO_ROOT}/tests/fake-docker/variant-pair-fixture.bash"
if [ "${2:-}" = bash ] && [ "${3:-}" = /pgp-input-validation.sh ]; then
  shift 3
  fake_input_check "$@"
  exit
fi
# Stop at the joint call. We only need its Docker and CLI arguments.
if [ "${2:-}" = glnexus_cli ]; then exit 33; fi
HOOK
chmod +x "${CASE_WORK}/glnexus-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/glnexus-hook"

run_expect 2 glnexus-preflight env -u GLNEXUS_MEM "${SCRIPTS}/38-family.sh" family
output_has glnexus-preflight 'GLnexus.*32 GiB.*reports 17\.18 GB.*GLNEXUS_MEM'
FAKE_DOCKER_MEM_BYTES=33252012032 run_expect 33 glnexus-default env -u GLNEXUS_MEM "${SCRIPTS}/38-family.sh" family
docker_log_has '^run image=[^ ]*glnexus.* --memory 32g .* glnexus_cli --config DeepVariantWGS .* --mem-gbytes 8 ' \
  "step 38 did not pass the 32 GB default to Docker and the 8 GB budget to GLnexus"
: > "$FAKE_DOCKER_LOG"
FAKE_DOCKER_MEM_BYTES=68719476736 GLNEXUS_MEM=20 run_expect 33 glnexus-custom "${SCRIPTS}/38-family.sh" family
docker_log_has '^run image=[^ ]*glnexus.* --memory 20g .* glnexus_cli .* --mem-gbytes 5 ' \
  "step 38 did not pass GLNEXUS_MEM=20 to Docker and one quarter of it to GLnexus"
: > "$FAKE_DOCKER_LOG"
GLNEXUS_MEM=12 run_expect 33 glnexus-override-within-engine "${SCRIPTS}/38-family.sh" family
docker_log_has '^run image=[^ ]*glnexus.* --memory 12g .* glnexus_cli .* --mem-gbytes 3 ' \
  "a GLNEXUS_MEM override that fits the engine did not reach GLnexus"

: > "$FAKE_DOCKER_LOG"
GLNEXUS_PRESET=DeepVariantWES GLNEXUS_MEM=12 run_expect 33 glnexus-wes "${SCRIPTS}/38-family.sh" family
docker_log_has ' glnexus_cli --config DeepVariantWES ' "step 38 did not use the exome preset"

: > "$FAKE_DOCKER_LOG"
run_expect 2 glnexus-unknown env -u GLNEXUS_PRESET MODEL_TYPE=WGS "${SCRIPTS}/38-family.sh" family
output_has glnexus-unknown 'Set GLNEXUS_PRESET to DeepVariantWES or DeepVariantWGS'
GLNEXUS_PRESET=DeepVariant GLNEXUS_MEM=12 run_expect 2 glnexus-invalid "${SCRIPTS}/38-family.sh" family
output_has glnexus-invalid 'Set GLNEXUS_PRESET to DeepVariantWES or DeepVariantWGS'
if grep -q ' glnexus_cli ' "$FAKE_DOCKER_LOG"; then
  fail "step 38 started GLnexus without a valid explicit preset"
fi
