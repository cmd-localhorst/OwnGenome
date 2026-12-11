#!/usr/bin/env bash
# Steps 13 and 20 against an incomplete ClinVar refresh (the
# clinvar/.refresh-incomplete marker setup.sh writes before it replaces any
# shared ClinVar file):
#   - step 20 stops before any engine starts, and a rerun whose inputs are
#     all there first removes the copy-number and deletion tables, the
#     filtered chrM calls with their index and the annotation table of the
#     earlier run, so the report, step 07 and step 12 cannot read them as
#     this run's (one that cannot go does not keep the others);
#   - step 20 with an input missing still stops on that input;
#   - step 13 stops before any engine starts while the custom ClinVar file or
#     its index is there (a dangling link too), so VEP never reads a
#     half-replaced pair, and keeps the previous result;
#   - step 13 without the custom ClinVar file runs VEP on the cache alone, as
#     when the file was never installed, and says the refresh is incomplete;
#     what appears or changes in clinvar/ after its one look at it is not
#     used, a refresh that starts during the look never gets it --custom, a
#     dangling link replaced there still stops it, and so does
#     a clinvar/ it cannot list or that is not a folder (it lists the folder
#     the system resolves, even through link/..); on a case-insensitive
#     filesystem it finds the marker and the pair under another case;
#   - once the marker is gone both steps run as before, step 13 with --custom.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"

export GENOME_DIR="${CASE_WORK}/genome"
C="${GENOME_DIR}/clinvar"
seed_reference "$GENOME_DIR"
seed_clinvar "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
mkdir -p "${GENOME_DIR}/vep_cache/homo_sapiens/${VEP_CACHE_RELEASE}_GRCh38"
echo "species homo_sapiens" > "${GENOME_DIR}/vep_cache/homo_sapiens/${VEP_CACHE_RELEASE}_GRCh38/info.txt"
use_output_hook
MITO="${GENOME_DIR}/sample1/mito"
V="${GENOME_DIR}/sample1/vep"
mkdir -p "$MITO" "$V"
no_engine() {
  if grep -q '^run ' "$FAKE_DOCKER_LOG"; then fail "$1 started an engine: $(grep '^run ' "$FAKE_DOCKER_LOG" | head -n 1)"; fi
}
# What a completed earlier step 20 left: its tables, and its calls (m.1555A>G
# in MT-RNR1, which step 07 reads, and m.3243A>G) with their annotation.
old_results() {
  printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\nchrM\t1555\t.\tA\tG\t50\tPASS\t.\tGT:AF\t1:0.99\nchrM\t3243\t.\tA\tG\t50\tPASS\t.\tGT:AF\t0/1:0.40\n' \
    | gzip -n -c > "${MITO}/sample1_chrM_filtered.vcf.gz"
  printf 'old index\n' > "${MITO}/sample1_chrM_filtered.vcf.gz.tbi"
  printf 'chrom\tpos\tref\talt\tfilter\taf\tclinvar_id\tclinvar_significance\nchrM\t3243\tA\tG\tPASS\t0.40\t9589\tPathogenic\n' \
    > "${MITO}/sample1_chrM_annotated.tsv"
  printf 'metric\tvalue\nstatus\testimated\nmtdna_copies\t999\n' > "${MITO}/sample1_mtdna_copies.tsv"
  printf 'bkp5\tbkp3\tlength\tlevel_pct\n8469\t13447\t4977\t42.0\n' > "${MITO}/sample1_chrM_deletions.tsv"
}
no_old_tables() {
  local f
  for f in sample1_mtdna_copies.tsv sample1_chrM_deletions.tsv; do
    if [ -e "${MITO}/${f}" ] && grep -q '999\|42\.0' "${MITO}/${f}"; then fail "$1 left the earlier run's ${f}"; fi
  done
}
# After a stop on the marker none of the earlier run's results is there.
results_gone() {
  local f
  for f in sample1_mtdna_copies.tsv sample1_chrM_deletions.tsv sample1_chrM_filtered.vcf.gz \
           sample1_chrM_filtered.vcf.gz.tbi sample1_chrM_annotated.tsv; do
    [ ! -e "${MITO}/${f}" ] || fail "$1 left ${f} in place"
  done
}

: > "${C}/.refresh-incomplete"

# --- step 20 ---------------------------------------------------------------------------
old_results
: > "$FAKE_DOCKER_LOG"
run_expect 1 mito-marker "${SCRIPTS}/20-mtoolbox.sh" sample1
output_has mito-marker 'ClinVar refresh is incomplete.*--refresh clinvar'
no_engine mito-marker
results_gone mito-marker
# A dangling link at the marker counts as the marker.
rm "${C}/.refresh-incomplete"
ln -s "${CASE_WORK}/nowhere" "${C}/.refresh-incomplete"
old_results
: > "$FAKE_DOCKER_LOG"
run_expect 1 mito-marker-link "${SCRIPTS}/20-mtoolbox.sh" sample1
output_has mito-marker-link 'ClinVar refresh is incomplete.*--refresh clinvar'
no_engine mito-marker-link
results_gone mito-marker-link
rm "${C}/.refresh-incomplete"
: > "${C}/.refresh-incomplete"
# A file that cannot go (a folder at the copy-number table) does not keep the
# others: the step still stops, and the rest of the earlier run is gone.
old_results
rm "${MITO}/sample1_mtdna_copies.tsv"
mkdir -p "${MITO}/sample1_mtdna_copies.tsv/kept"
: > "$FAKE_DOCKER_LOG"
run_expect 1 mito-marker-stuck "${SCRIPTS}/20-mtoolbox.sh" sample1
for f in sample1_chrM_deletions.tsv sample1_chrM_filtered.vcf.gz sample1_chrM_filtered.vcf.gz.tbi sample1_chrM_annotated.tsv; do
  [ ! -e "${MITO}/${f}" ] || fail "mito-marker-stuck left ${f} in place"
done
output_has mito-marker-stuck 'ClinVar refresh is incomplete.*--refresh clinvar'
no_engine mito-marker-stuck
rm -rf "${MITO}/sample1_mtdna_copies.tsv"
# An input missing stops the step on that input, as without the marker,
# before it removes anything.
mv "${GENOME_DIR}/sample1/aligned/sample1_sorted.bam.bai" "${CASE_WORK}/bai"
old_results
: > "$FAKE_DOCKER_LOG"
run_expect 1 mito-marker-no-bai "${SCRIPTS}/20-mtoolbox.sh" sample1
output_has mito-marker-no-bai 'ERROR: File not found: .*sample1_sorted\.bam\.bai'
no_engine mito-marker-no-bai
for f in sample1_mtdna_copies.tsv sample1_chrM_deletions.tsv sample1_chrM_filtered.vcf.gz \
         sample1_chrM_filtered.vcf.gz.tbi sample1_chrM_annotated.tsv; do
  [ -e "${MITO}/${f}" ] || fail "mito-marker-no-bai removed ${f} before it checked its inputs"
done
mv "${CASE_WORK}/bai" "${GENOME_DIR}/sample1/aligned/sample1_sorted.bam.bai"

# --- step 13 ---------------------------------------------------------------------------
printf 'from the previous VEP run\n' > "${V}/sample1_vep.vcf.gz"
printf 'from the previous VEP run\n' > "${V}/sample1_annotated.vcf.gz"
: > "$FAKE_DOCKER_LOG"
run_expect 1 vep-marker "${SCRIPTS}/13-vep-annotation.sh" sample1
output_has vep-marker 'ClinVar refresh is incomplete.*--refresh clinvar'
no_engine vep-marker
[ "$(cat "${V}/sample1_vep.vcf.gz")" = 'from the previous VEP run' ] || fail "step 13 stopped on the marker but changed the previous result"
[ -e "${V}/sample1_annotated.vcf.gz" ] || fail "step 13 stopped on the marker but removed the files built from the previous result"
# Either file of the pair alone is a pair the refresh may have half replaced.
mv "${C}/clinvar_pathogenic_chr.vcf.gz" "${CASE_WORK}/pathogenic.vcf.gz"
: > "$FAKE_DOCKER_LOG"
run_expect 1 vep-marker-index-only "${SCRIPTS}/13-vep-annotation.sh" sample1
output_has vep-marker-index-only 'ClinVar refresh is incomplete.*--refresh clinvar'
no_engine vep-marker-index-only
mv "${C}/clinvar_pathogenic_chr.vcf.gz.tbi" "${CASE_WORK}/pathogenic.vcf.gz.tbi"
mv "${CASE_WORK}/pathogenic.vcf.gz" "${C}/clinvar_pathogenic_chr.vcf.gz"
: > "$FAKE_DOCKER_LOG"
run_expect 1 vep-marker-file-only "${SCRIPTS}/13-vep-annotation.sh" sample1
output_has vep-marker-file-only 'ClinVar refresh is incomplete.*--refresh clinvar'
no_engine vep-marker-file-only
mv "${C}/clinvar_pathogenic_chr.vcf.gz" "${CASE_WORK}/pathogenic.vcf.gz"
# A dangling link in place of the file counts too.
ln -s "${CASE_WORK}/nowhere" "${C}/clinvar_pathogenic_chr.vcf.gz"
: > "$FAKE_DOCKER_LOG"
run_expect 1 vep-marker-file-link "${SCRIPTS}/13-vep-annotation.sh" sample1
output_has vep-marker-file-link 'ClinVar refresh is incomplete.*--refresh clinvar'
no_engine vep-marker-file-link
rm "${C}/clinvar_pathogenic_chr.vcf.gz"
# Without the custom file VEP reads the cache alone, which the marker does not cover.
: > "$FAKE_DOCKER_LOG"
run_expect 0 vep-marker-cache-only "${SCRIPTS}/13-vep-annotation.sh" sample1
output_has vep-marker-cache-only 'WARNING: ClinVar refresh is incomplete.*--refresh clinvar'
docker_log_has '^run image=[^ ]*ensembl-vep.* vep .*--cache ' "step 13 without the custom ClinVar file did not run VEP on the cache"
if grep -q -- '--custom' "$FAKE_DOCKER_LOG"; then fail "step 13 passed --custom without the custom ClinVar file"; fi
[ -s "${V}/sample1_vep.vcf.gz" ] && [ -f "${V}/sample1_vep.vcf.gz.tbi" ] \
  || fail "step 13 on the cache alone wrote no sample1_vep.vcf.gz with its index"
[ "$(cat "${V}/sample1_vep.vcf.gz")" != 'from the previous VEP run' ] || fail "step 13 on the cache alone did not replace the previous result"
# The pair that appears while the step runs (a refresh publishing it) is not
# used: the step chose the cache when it started. Here the pair appears when
# the step creates its output folder, right after that choice.
LATE="${CASE_WORK}/late-bin"
mkdir -p "$LATE"
cat > "${LATE}/mkdir" <<SHIM
#!/usr/bin/env bash
case " \$* " in *"/sample1/vep "*)
  printf 'published during the run\n' > "${C}/clinvar_pathogenic_chr.vcf.gz"
  printf 'published during the run\n' > "${C}/clinvar_pathogenic_chr.vcf.gz.tbi" ;;
esac
exec $(command -v mkdir) "\$@"
SHIM
chmod +x "${LATE}/mkdir"
: > "$FAKE_DOCKER_LOG"
PATH="${LATE}:${PATH}" run_expect 0 vep-marker-late-pair "${SCRIPTS}/13-vep-annotation.sh" sample1
[ -f "${C}/clinvar_pathogenic_chr.vcf.gz.tbi" ] || fail "the hook did not publish the pair during the run"
docker_log_has '^run image=[^ ]*ensembl-vep.* vep .*--cache ' "step 13 did not run VEP after the pair appeared"
if grep -q -- '--custom' "$FAKE_DOCKER_LOG"; then fail "step 13 passed --custom for a pair that appeared during the run, with the marker there"; fi
rm "${C}/clinvar_pathogenic_chr.vcf.gz" "${C}/clinvar_pathogenic_chr.vcf.gz.tbi"
# A failed marker probe must stop even when a partial refresh left both
# paths present. Start the refresh after the file probe and interrupt the
# marker probe. The same shim also supports a clean, marker-free run.
LOOKUP="${CASE_WORK}/lookup-bin"
LOOKUP_REAL_FIND=$(command -v find)
mkdir -p "$LOOKUP"
cat > "${LOOKUP}/find" <<'SHIM'
#!/usr/bin/env bash
if [ -n "${LOOKUP_INTERRUPTED:-}" ]; then
  case "$1" in
    ./clinvar_pathogenic_chr.vcf.gz.tbi)
      : > .refresh-incomplete
      printf 'new VCF beside old index\n' > "${LOOKUP_INTERRUPTED}.vcf"
      mv -f "${LOOKUP_INTERRUPTED}.vcf" ./clinvar_pathogenic_chr.vcf.gz
      ;;
    ./.refresh-incomplete)
      : > "$LOOKUP_INTERRUPTED"
      exit 143
      ;;
  esac
fi
exec "$LOOKUP_REAL_FIND" "$@"
SHIM
chmod +x "${LOOKUP}/find"
P="${C}/clinvar_pathogenic_chr.vcf.gz"
rm "${C}/.refresh-incomplete"
cp "${CASE_WORK}/pathogenic.vcf.gz" "$P"
cp "${CASE_WORK}/pathogenic.vcf.gz.tbi" "${P}.tbi"
: > "$FAKE_DOCKER_LOG"
PATH="${LOOKUP}:${PATH}" LOOKUP_REAL_FIND="$LOOKUP_REAL_FIND" \
  run_expect 0 vep-lookup-ready "${SCRIPTS}/13-vep-annotation.sh" sample1
docker_log_has '^run image=[^ ]*ensembl-vep.* --custom file=/genome/clinvar/clinvar_pathogenic_chr\.vcf\.gz' \
  'vep-lookup-ready: a clean marker-free ClinVar pair did not annotate'
: > "$FAKE_DOCKER_LOG"
PATH="${LOOKUP}:${PATH}" LOOKUP_REAL_FIND="$LOOKUP_REAL_FIND" LOOKUP_INTERRUPTED="${CASE_WORK}/lookup-interrupted" \
  run_rc vep-lookup-interrupted "${SCRIPTS}/13-vep-annotation.sh" sample1
[ -f "${CASE_WORK}/lookup-interrupted" ] || fail 'vep-lookup-interrupted: the marker lookup did not exit 143'
expect_rc vep-lookup-interrupted 1
output_has vep-lookup-interrupted 'ERROR: .*lookup exit 143.*ClinVar refresh as interrupted.*VEP will not run'
no_engine vep-lookup-interrupted
rm "$P" "${P}.tbi"

# The look at clinvar/ is the moment step 13 decides. A DEBUG trap, set
# through BASH_ENV in step 13 alone, runs a change just before command K of
# the step (counted from validate_sample to the first engine call, commands
# in functions and in $(...) too, so K lands inside the look), for every K:
#   pair:   the pair appears, the marker staying: never --custom;
#   relink: a dangling link at the file becomes a regular file, the marker
#           staying: the path is there throughout, so the step always stops;
#   finish: the pair appears and the marker goes (a refresh ending): --custom,
#           or the cache with the warning; inside the look, also a stop;
#   start:  from the old index alone, no marker, the marker appears and the
#           new file is published, the old index staying (a refresh
#           starting): never --custom; from the old pair under another case,
#           the same change: never --custom when it came inside the look.
cat > "${CASE_WORK}/sweep.sh" <<'TRAP'
case "$0" in */13-vep-annotation.sh) ;; *) return 0 ;; esac
# Ignore an inherited test variable. The step sets marker when it has decided.
unset marker
# -T: functions and $(...) run the trap too. The count is in a file, so the
# commands a $(...) runs count in the step's own count. Each change records
# its $(...) depth, whether the step had decided (set marker) and the command.
set -T
__armed=false
printf '0\n' > "${SWEEP_COUNT}.n"
trap '
  if ! $__armed; then
    case "$BASH_COMMAND" in validate_sample*) __armed=true ;; esac
  else
    read -r __n < "${SWEEP_COUNT}.n"
    if [ "$__n" -ge 0 ]; then
      case "$BASH_COMMAND" in
        run_in*) printf "%s\n" "$__n" > "$SWEEP_COUNT"; printf "%s\n" -1 > "${SWEEP_COUNT}.n" ;;
        *) __n=$((__n + 1)); printf "%s\n" "$__n" > "${SWEEP_COUNT}.n"
           if [ "$__n" -eq "$SWEEP_AT" ]; then
             __st=open; [ -z "${marker+x}" ] || __st=decided
             printf "%s %s %s\n" "$BASH_SUBSHELL" "$__st" "$BASH_COMMAND" >> "$SWEEP_FIRED"; "$SWEEP_ACTION"
           fi ;;
      esac
    fi
  fi' DEBUG
TRAP
for a in pair relink finish start; do
  {
    echo '#!/usr/bin/env bash'
    case $a in
      pair | finish)
        printf 'echo new > %q; echo new > %q; mv -f %q %q; mv -f %q %q\n' \
          "$CASE_WORK/new.vcf.gz" "$CASE_WORK/new.tbi" "$CASE_WORK/new.tbi" "${P}.tbi" "$CASE_WORK/new.vcf.gz" "$P" ;;
      relink)
        printf 'echo new > %q; mv -f %q %q\n' "$CASE_WORK/new.vcf.gz" "$CASE_WORK/new.vcf.gz" "$P" ;;
      start)
        printf ': > %q; echo new > %q; mv -f %q %q\n' \
          "$C/.refresh-incomplete" "$CASE_WORK/new.vcf.gz" "$CASE_WORK/new.vcf.gz" "$P" ;;
    esac
    [ "$a" != finish ] || printf 'rm -f %q\n' "$C/.refresh-incomplete"
  } > "${CASE_WORK}/act-${a}"
  chmod +x "${CASE_WORK}/act-${a}"
done
F="${CASE_WORK}/sweep-fired"
sweep() {  # sweep NAME K ACTION: step 13 with ACTION before command K
  : > "$FAKE_DOCKER_LOG"
  : > "$F"
  BASH_ENV="${CASE_WORK}/sweep.sh" SWEEP_COUNT="${CASE_WORK}/sweep-count" SWEEP_FIRED="$F" SWEEP_AT=$2 SWEEP_ACTION=$3 \
    run_rc "$1" "${SCRIPTS}/13-vep-annotation.sh" sample1
}
fired() {  # fired NAME: the change ran in this run
  [ -s "$F" ] || fail "$1: the change did not run"
}
in_look() {  # the change came inside the look at clinvar/ before the step set marker
  local lvl st
  read -r lvl st _ < "$F"
  [ "$lvl" -ge 1 ] && [ "$st" = open ]
}
stopped() {  # stopped NAME: exit 1 on the marker, no engine started
  expect_rc "$1" 1
  output_has "$1" 'ClinVar refresh is incomplete.*--refresh clinvar'
  no_engine "$1"
}
cache_only() {  # cache_only NAME: exit 0, VEP on the cache, the warning
  expect_rc "$1" 0
  docker_log_has '^run image=[^ ]*ensembl-vep.* vep .*--cache ' "$1 did not run VEP on the cache"
  if grep -q -- '--custom' "$FAKE_DOCKER_LOG"; then fail "$1 passed --custom with the marker there"; fi
  output_has "$1" 'WARNING: ClinVar refresh is incomplete.*--refresh clinvar'
}
rm -f "$P" "${P}.tbi"
sweep vep-sweep-count 0 true
cache_only vep-sweep-count
N=$(cat "${CASE_WORK}/sweep-count")
[ "$N" -ge 5 ] || fail "the sweep counted ${N} commands between validate_sample and the first engine call"
relinked=0 inlook=0 startlook=0 startuplook=0
for k in $(seq 1 "$N"); do
  rm -f "$P" "${P}.tbi"
  sweep "vep-sweep-pair-$k" "$k" "${CASE_WORK}/act-pair"
  fired "vep-sweep-pair-$k"
  [ -f "${P}.tbi" ] || fail "vep-sweep-pair-$k: the pair did not appear"
  if [ "$RC" -eq 1 ]; then stopped "vep-sweep-pair-$k"; else cache_only "vep-sweep-pair-$k"; fi
  if in_look; then inlook=$((inlook + 1)); fi
  rm -f "$P" "${P}.tbi"
  ln -s "${CASE_WORK}/nowhere" "$P"
  sweep "vep-sweep-relink-$k" "$k" "${CASE_WORK}/act-relink"
  stopped "vep-sweep-relink-$k"
  # The change ran when command K came before the stop: the link is a file now.
  if [ ! -L "$P" ]; then
    [ -f "$P" ] || fail "vep-sweep-relink-$k: neither the link nor the regular file is at ${P}"
    relinked=$((relinked + 1))
  elif [ "$k" -eq 1 ]; then
    fail "vep-sweep-relink-1: the link was not replaced before the first command"
  fi
  rm -f "$P"
  sweep "vep-sweep-finish-$k" "$k" "${CASE_WORK}/act-finish"
  fired "vep-sweep-finish-$k"
  [ ! -e "${C}/.refresh-incomplete" ] || fail "vep-sweep-finish-$k: the refresh did not end"
  # Inside the look the listing can see the marker and a name test the pair.
  # The marker probe can also fail if the refresh removes it during lookup.
  # Both stop the step. A refresh that finishes outside the look lets it run.
  if [ "$RC" -eq 1 ] && in_look; then
    output_has "vep-sweep-finish-$k" 'ClinVar refresh is incomplete.*--refresh clinvar|lookup exit 1[)].*ClinVar refresh as interrupted'
    no_engine "vep-sweep-finish-$k"
  else
    expect_rc "vep-sweep-finish-$k" 0
    if ! grep -q -- '--custom' "$FAKE_DOCKER_LOG"; then cache_only "vep-sweep-finish-$k"; fi
  fi
  : > "${C}/.refresh-incomplete"
  # The start runs need not reach command K (their path from the old index
  # alone is shorter): those whose change ran are counted.
  rm -f "$P" "${P}.tbi" "${C}/.refresh-incomplete"
  echo old > "${P}.tbi"
  sweep "vep-sweep-start-$k" "$k" "${CASE_WORK}/act-start"
  if grep -q -- '--custom' "$FAKE_DOCKER_LOG"; then fail "vep-sweep-start-$k passed --custom for a refresh that started during the step"; fi
  if [ -s "$F" ]; then
    [ -e "${C}/.refresh-incomplete" ] || fail "vep-sweep-start-$k: the refresh did not start"
    if in_look; then startlook=$((startlook + 1)); fi
  fi
  if [ "$RC" -eq 1 ]; then stopped "vep-sweep-start-$k"; else expect_rc "vep-sweep-start-$k" 0; fi
  rm -f "$P" "${P}.tbi" "${C}/.refresh-incomplete"
  # From a complete old pair under another case (one name lookup per name
  # finds it where case does not count). After the look the old pair is
  # chosen and the refresh then runs under it, which only a lock between the
  # two can stop.
  cp "${CASE_WORK}/pathogenic.vcf.gz" "${C}/CLINVAR_PATHOGENIC_CHR.VCF.GZ"
  cp "${CASE_WORK}/pathogenic.vcf.gz.tbi" "${C}/CLINVAR_PATHOGENIC_CHR.VCF.GZ.TBI"
  sweep "vep-sweep-start-up-$k" "$k" "${CASE_WORK}/act-start"
  if [ -s "$F" ] && in_look; then
    startuplook=$((startuplook + 1))
    if grep -q -- '--custom' "$FAKE_DOCKER_LOG"; then fail "vep-sweep-start-up-$k passed --custom for a refresh that started during the look (before: $(cat "$F"))"; fi
  fi
  if [ "$RC" -eq 1 ]; then stopped "vep-sweep-start-up-$k"; else expect_rc "vep-sweep-start-up-$k" 0; fi
  rm -f "$P" "${P}.tbi" "${C}/CLINVAR_PATHOGENIC_CHR.VCF.GZ" "${C}/CLINVAR_PATHOGENIC_CHR.VCF.GZ.TBI"
  : > "${C}/.refresh-incomplete"
done
echo "relink: the link became a regular file in ${relinked} of ${N} runs (those whose command K came before the stop)"
echo "pair: the change came inside the look at clinvar/ in ${inlook} of ${N} runs"
[ "$inlook" -ge 1 ] || fail "the sweep never came inside the look at clinvar/"
echo "start: the change came inside the look at clinvar/ in ${startlook} of ${N} runs"
[ "$startlook" -ge 1 ] || fail "the start sweep never came inside the look at clinvar/"
echo "start-up: the change came inside the look at clinvar/ in ${startuplook} of ${N} runs"
[ "$startuplook" -ge 1 ] || fail "the start-up sweep never came inside the look at clinvar/"
rm -f "$P" "${P}.tbi"
# A clinvar/ the step can enter but not list hides the marker: the step stops.
printf 'new\n' > "$P"; printf 'new\n' > "${P}.tbi"
(
  trap 'chmod 755 "$C"' EXIT
  chmod 311 "$C"
  if ls "$C" > /dev/null 2>&1; then
    echo "NOTE: this user lists a folder without read permission (root?): the unlistable clinvar/ case is skipped"
  else
    : > "$FAKE_DOCKER_LOG"
    run_rc vep-unlistable "${SCRIPTS}/13-vep-annotation.sh" sample1
    expect_rc vep-unlistable 1
    output_has vep-unlistable 'ERROR: cannot list .*/clinvar'
    no_engine vep-unlistable
  fi
)
[ -r "$C" ] || fail "the unlistable clinvar/ case did not give clinvar/ its permissions back"
rm -f "$P" "${P}.tbi"
# Names in another case: where the filesystem finds a file under either case
# (macOS, a casefold folder), step 13 finds the marker and the pair as the
# file tests and steps 06 and 20 do; where it does not (most Linux), those
# names are other files, as for steps 06 and 20.
: > "${C}/.case-probe"
if [ -e "${C}/.CASE-PROBE" ]; then fold=true; else fold=false; fi
rm "${C}/.case-probe"
echo "case: clinvar/ is $($fold && echo case-insensitive || echo case-sensitive)"
UP="${C}/CLINVAR_PATHOGENIC_CHR.VCF.GZ"
cp "${CASE_WORK}/pathogenic.vcf.gz" "$P"; cp "${CASE_WORK}/pathogenic.vcf.gz.tbi" "${P}.tbi"
rm "${C}/.refresh-incomplete"
: > "${C}/.REFRESH-INCOMPLETE"
: > "$FAKE_DOCKER_LOG"
run_rc vep-case-marker "${SCRIPTS}/13-vep-annotation.sh" sample1
if $fold; then
  stopped vep-case-marker
else
  expect_rc vep-case-marker 0
  docker_log_has '^run image=[^ ]*ensembl-vep.* --custom file=/genome/clinvar/clinvar_pathogenic_chr\.vcf\.gz' \
    "vep-case-marker: a .REFRESH-INCOMPLETE that is another file kept the custom file out"
fi
rm "${C}/.REFRESH-INCOMPLETE" "$P" "${P}.tbi"
cp "${CASE_WORK}/pathogenic.vcf.gz" "$UP"; cp "${CASE_WORK}/pathogenic.vcf.gz.tbi" "${UP}.TBI"
: > "$FAKE_DOCKER_LOG"
run_expect 0 vep-case-pair "${SCRIPTS}/13-vep-annotation.sh" sample1
output_lacks vep-case-pair 'refresh is incomplete'
if $fold; then
  docker_log_has '^run image=[^ ]*ensembl-vep.* --custom file=/genome/clinvar/clinvar_pathogenic_chr\.vcf\.gz' \
    "vep-case-pair: the pair under another case was not used"
elif grep -q -- '--custom' "$FAKE_DOCKER_LOG"; then
  fail "vep-case-pair: --custom for files that are not the pair"
fi
: > "${C}/.refresh-incomplete"
: > "$FAKE_DOCKER_LOG"
run_rc vep-case-pair-marker "${SCRIPTS}/13-vep-annotation.sh" sample1
if $fold; then stopped vep-case-pair-marker; else cache_only vep-case-pair-marker; fi
rm "$UP" "${UP}.TBI"

# --- the marker gone --------------------------------------------------------------------
rm "${C}/.refresh-incomplete"
mv "${CASE_WORK}/pathogenic.vcf.gz" "${C}/clinvar_pathogenic_chr.vcf.gz"
mv "${CASE_WORK}/pathogenic.vcf.gz.tbi" "${C}/clinvar_pathogenic_chr.vcf.gz.tbi"
: > "$FAKE_DOCKER_LOG"
run_expect 0 vep-ready "${SCRIPTS}/13-vep-annotation.sh" sample1
docker_log_has '^run image=[^ ]*ensembl-vep.* --custom file=/genome/clinvar/clinvar_pathogenic_chr\.vcf\.gz[^ ]*short_name=ClinVar' \
  "step 13 with a complete ClinVar did not annotate with the custom file"
output_lacks vep-ready 'refresh is incomplete'
old_results
: > "$FAKE_DOCKER_LOG"
run_expect 0 mito-ready "${SCRIPTS}/20-mtoolbox.sh" sample1
docker_log_has "^run image=${OG_IMAGE//./\\.} :: .* /pgp-bin/og mito copies " "step 20 with a complete ClinVar did not count mtDNA copies"
docker_log_has "^run image=${OG_IMAGE//./\\.} :: .* /pgp-bin/og mito annotate .*--clinvar /genome/clinvar/clinvar_chr\.vcf\.gz " \
  "step 20 with a complete ClinVar did not annotate with it"
no_old_tables mito-ready

# --- where clinvar/ is ------------------------------------------------------------------
# The listing is of the folder the file tests resolve to. Through hop/.. the
# system reaches phys/genome, while a logical cd would reach the genome above
# (no marker there now): the marker in phys/genome stops the step.
R="${CASE_WORK}/phys"
mkdir -p "${R}/sub"
ln -s "${R}/sub" "${CASE_WORK}/hop"
seed_reference "${R}/genome"
seed_clinvar "${R}/genome"
seed_sample "${R}/genome" sample1
mkdir -p "${R}/genome/vep_cache/homo_sapiens/${VEP_CACHE_RELEASE}_GRCh38"
cp "${GENOME_DIR}/vep_cache/homo_sapiens/${VEP_CACHE_RELEASE}_GRCh38/info.txt" "${R}/genome/vep_cache/homo_sapiens/${VEP_CACHE_RELEASE}_GRCh38/"
: > "${R}/genome/clinvar/.refresh-incomplete"
[ ! -e "${C}/.refresh-incomplete" ] && [ -f "$P" ] || fail "the logical genome should hold the pair without the marker here"
: > "$FAKE_DOCKER_LOG"
GENOME_DIR="${CASE_WORK}/hop/../genome" run_rc vep-dotdot "${SCRIPTS}/13-vep-annotation.sh" sample1
stopped vep-dotdot
# A clinvar that is not a folder (a file, a dangling link) cannot be listed: the step stops.
for kind in file link; do
  rm -rf "${R}/genome/clinvar"
  if [ "$kind" = file ]; then printf 'not a folder\n' > "${R}/genome/clinvar"; else ln -s "${CASE_WORK}/nowhere" "${R}/genome/clinvar"; fi
  : > "$FAKE_DOCKER_LOG"
  GENOME_DIR="${R}/genome" run_rc "vep-clinvar-$kind" "${SCRIPTS}/13-vep-annotation.sh" sample1
  expect_rc "vep-clinvar-$kind" 1
  output_has "vep-clinvar-$kind" 'ERROR: cannot list .*/clinvar'
  no_engine "vep-clinvar-$kind"
done
