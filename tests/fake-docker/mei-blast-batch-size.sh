#!/usr/bin/env bash
# Step 50 must run MEGAnE with BLAST's query batch capped (BATCH_SIZE=10000),
# in the bash step and in the MEI process alike. This reduces peak memory
# during the search of unmapped reads.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
mkdir -p "${GENOME_DIR}/reference/megane"
printf 'kmers\n' > "${GENOME_DIR}/reference/megane/GRCh38_no_alt_analysis_set.mk"
printf '1\n' > "${GENOME_DIR}/reference/megane/GRCh38_no_alt_analysis_set.mi"
cat > "${CASE_WORK}/mei-hook" <<HOOK
#!/usr/bin/env bash
# The samtools pass writes the chromosomes MEGAnE reads; stop at MEGAnE itself.
case " \$* " in
  *" call_genotype_38 "*) exit 33 ;;
  *_mei_mainchr.txt*) printf 'chr1\nchrX\n' > "${GENOME_DIR}/sample1/mei/sample1_mei_mainchr.txt" ;;
esac
HOOK
chmod +x "${CASE_WORK}/mei-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/mei-hook"

run_expect 33 mei-bash "${SCRIPTS}/50-mei.sh" sample1 male
docker_log_has '^run image=[^ ]*megane[^ ]* :: .* --memory 16g -e BATCH_SIZE=10000 [^ ]*megane[^ ]* call_genotype_38 ' \
  "step 50 did not run MEGAnE under 16 GB with BATCH_SIZE=10000"

# The MEI process runs the same command inside its task.
grep -qE '^ +export BATCH_SIZE=10000$' "${REPO_ROOT}/modules/local/mei/main.nf" \
  || fail "the MEI process does not export BATCH_SIZE=10000 before call_genotype_38"
