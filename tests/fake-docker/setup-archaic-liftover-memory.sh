#!/usr/bin/env bash
# setup.sh --archaic lifts each chromosome with Picard LiftoverVcf inside a
# 10 GiB container. With -Xmx8g and Picard's default 500,000-record sort
# buffer, chromosome 1 grew past the container's headroom and was OOM-killed.
# This case stops at Picard LiftoverVcf and checks the container cap, the 5 GiB
# heap, the 50,000-record sort buffer and TMP_DIR on the work folder.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

COPY="${CASE_WORK}/checkout" S="${CASE_WORK}/served" G="${CASE_WORK}/genome"
mkdir -p "${COPY}/scripts" "${COPY}/rust" "$S"
for d in scripts/lib scripts/ci bin assets; do ln -s "${REPO_ROOT}/${d}" "${COPY}/${d}"; done
cp "${SCRIPTS}/setup.sh" "${COPY}/scripts/setup.sh"
printf '#!/usr/bin/env bash\nexit 0\n' > "${COPY}/rust/og.sh"
chmod +x "${COPY}/rust/og.sh"
sha() { sha256sum "$1" | cut -d' ' -f1; }
printf 'chain\n' | gzip -c > "${S}/hg19ToHg38.over.chain.gz"
printf 'chr22\t0\t100\n' > "${S}/20160622.allChr.mask.bed"
for i in $(seq 1 120); do printf '0\tchr22\t%d\t%d\n' "$((i * 1000))" "$((i * 1000 + 10))"; done | gzip -c > "${S}/genomicSuperDups.txt.gz"
printf '##fileformat=VCFv4.2\n' | gzip -c > "${S}/ALL.wgs.phase3_shapeit2_mvncall_integrated_v5c.20130502.sites.vcf.gz"
printf '##fileformat=VCFv4.2\n' | gzip -c > "${S}/chr22_mq25_mapab100.vcf.gz"
printf '22\t0\t1000\n' | gzip -c > "${S}/chr22_mask.bed.gz"
printf '%s  chr22_mq25_mapab100.vcf.gz\n' "$(md5sum < "${S}/chr22_mq25_mapab100.vcf.gz" | cut -d' ' -f1)" > "${S}/md5sums.txt"
{ grep -v '^ARCHAIC_' "${REPO_ROOT}/versions.env"
  grep '^ARCHAIC_DATA_VERSION=' "${REPO_ROOT}/versions.env"
  for g in ALTAI VINDIJA DENISOVA; do
    echo "ARCHAIC_${g}_MD5SUMS_SHA256=\"$(sha "${S}/md5sums.txt")\""
    echo "ARCHAIC_FILTERBED_SHA256_${g}=\"22:$(sha "${S}/chr22_mask.bed.gz")\""
  done
  echo "ARCHAIC_1KG_SITES_MD5=\"$(md5sum < "${S}/ALL.wgs.phase3_shapeit2_mvncall_integrated_v5c.20130502.sites.vcf.gz" | cut -d' ' -f1)\""
  echo "ARCHAIC_CHAIN_SHA256=\"$(sha "${S}/hg19ToHg38.over.chain.gz")\""
  echo "ARCHAIC_STRICT_MASK_SHA256=\"$(sha "${S}/20160622.allChr.mask.bed")\""
  echo "ARCHAIC_SEGDUPS_SHA256=\"$(sha "${S}/genomicSuperDups.txt.gz")\""
} > "${COPY}/versions.env"
V=$(sed -n 's/^ARCHAIC_DATA_VERSION="\(.*\)"/\1/p' "${COPY}/versions.env")

seed_reference "$G"
printf '@HD\tVN:1.6\n' > "${G}/reference/GRCh38_no_alt_analysis_set.dict"
printf '22\t0\t50000000\n' > "${CASE_WORK}/regions.bed"
use_output_hook
cat > "${CASE_WORK}/hook" <<'HOOK'
#!/usr/bin/env bash
. "${CASE_WORK:?}/host-path.sh"
case "$*" in
  *indels.tsv*) while [ "$1" != _ ]; do shift; done
    h=$(host_path "$4") && : > "${h}/indels.tsv" && printf '100\tA\tG\t0.1\t0.1\t0.1\t0.1\t0.1\t0.1\n' > "${h}/modern.tsv" ;;
  *nonref.pos*) while [ "$1" != _ ]; do shift; done
    h=$(host_path "$4") && : > "${h}/Altai.tsv" && : > "${h}/Vindija33.19.tsv" && : > "${h}/Denisova.tsv" ;;
  *"og archaic table"*)
    prev=""
    for a in "$@"; do
      if [ "$prev" = --out ]; then
        h=$(host_path "$a") && printf '##fileformat=VCFv4.2\n' > "$h"
        break
      fi
      prev=$a
    done ;;
  *LiftoverVcf*)
    printf '%s\n' "$@" > "${CASE_WORK}/liftover-args"
    exit 1 ;;
esac
exit 0
HOOK
chmod +x "${CASE_WORK}/hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook" FAKE_DOWNLOAD_DIR="$S" ARCHAIC_REGIONS="${CASE_WORK}/regions.bed" \
  SETUP_DISK_CHECK=false FETCH_TRIES=1 FETCH_WAIT=0 OG="${REPO_ROOT}/bin/og"

run_expect 1 archaic "${COPY}/scripts/setup.sh" --archaic "$G"
output_has archaic '\[WARN\] Picard could not lift chr22'
[ -s "${CASE_WORK}/liftover-args" ] || fail "LiftoverVcf was not invoked"

docker_log_has "run image=.*picard.* --cpus 2 --memory 10g .* LiftoverVcf " \
  "Picard LiftoverVcf did not run with --cpus 2 --memory 10g"
grep -qxF -- '-Xmx5g' "${CASE_WORK}/liftover-args" \
  || fail "Picard LiftoverVcf did not pass -Xmx5g (got: $(tr '\n' ' ' < "${CASE_WORK}/liftover-args"))"
if grep -qxF -- '-Xmx8g' "${CASE_WORK}/liftover-args"; then
  fail "Picard LiftoverVcf still passes -Xmx8g"
fi
grep -qxF -- 'MAX_RECORDS_IN_RAM=50000' "${CASE_WORK}/liftover-args" \
  || fail "Picard LiftoverVcf did not pass MAX_RECORDS_IN_RAM=50000"
grep -qxF -- "TMP_DIR=/genome/reference/archaic/${V}/work/22" "${CASE_WORK}/liftover-args" \
  || fail "Picard LiftoverVcf did not place TMP_DIR in the chromosome work folder"
echo "PASS setup.sh --archaic runs Picard LiftoverVcf with -Xmx5g and MAX_RECORDS_IN_RAM=50000 inside --memory 10g"
