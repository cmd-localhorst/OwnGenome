#!/usr/bin/env bash
# Step 38 must set the container limit and reserve most of it for the allele
# and site tables outside GLnexus's RocksDB budget.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
mkdir -p "${GENOME_DIR}/reference/somalier" "${GENOME_DIR}/family"
printf 'sites\n' > "${GENOME_DIR}/reference/somalier/sites.hg38.vcf.gz"
printf 'sample\tsex\nparent1\tfemale\nparent2\tmale\nchild\tfemale\n' > "${GENOME_DIR}/family/pedigree.tsv"
for member in parent1 parent2 child; do
  seed_sample "$GENOME_DIR" "$member"
  touch "${GENOME_DIR}/${member}/vcf/${member}.g.vcf.gz"{,.tbi}
done
cat > "${CASE_WORK}/glnexus-hook" <<'HOOK'
#!/usr/bin/env bash
# Stop at the joint call. We only need its Docker and CLI arguments.
if [ "${2:-}" = glnexus_cli ]; then exit 33; fi
HOOK
chmod +x "${CASE_WORK}/glnexus-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/glnexus-hook"

run_expect 2 glnexus-preflight env -u GLNEXUS_MEM "${SCRIPTS}/38-family.sh" family
output_has glnexus-preflight 'GLnexus.*32 GiB.*reports 17\.18 GB.*GLNEXUS_MEM'
FAKE_DOCKER_MEM_BYTES=33252012032 run_expect 33 glnexus-default env -u GLNEXUS_MEM "${SCRIPTS}/38-family.sh" family
docker_log_has '^run image=[^ ]*glnexus.* --memory 32g .* glnexus_cli .* --mem-gbytes 8 ' \
  "step 38 did not pass the 32 GB default to Docker and the 8 GB budget to GLnexus"
: > "$FAKE_DOCKER_LOG"
FAKE_DOCKER_MEM_BYTES=68719476736 GLNEXUS_MEM=20 run_expect 33 glnexus-custom "${SCRIPTS}/38-family.sh" family
docker_log_has '^run image=[^ ]*glnexus.* --memory 20g .* glnexus_cli .* --mem-gbytes 5 ' \
  "step 38 did not pass GLNEXUS_MEM=20 to Docker and one quarter of it to GLnexus"
: > "$FAKE_DOCKER_LOG"
GLNEXUS_MEM=12 run_expect 33 glnexus-override-within-engine "${SCRIPTS}/38-family.sh" family
docker_log_has '^run image=[^ ]*glnexus.* --memory 12g .* glnexus_cli .* --mem-gbytes 3 ' \
  "a GLNEXUS_MEM override that fits the engine did not reach GLnexus"
