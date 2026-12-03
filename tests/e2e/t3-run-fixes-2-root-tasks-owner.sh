#!/usr/bin/env bash
# CNVPYTOR and MITO_VARIANTS return control of their work directories to the
# caller. CPSR runs as the caller and lets its sorter create a temporary
# sibling of the output directory inside the task mount. Check with
# docker.fixOwnership enabled and disabled.
#
# The modules run their real scripts in CNVpytor's image, whose BusyBox chown
# refuses Nextflow's GNU --from option. Stand-ins write the files expected
# from CNVpytor and GATK. The CPSR stand-in creates a sibling directory like
# bcftools sort, writes a partial output and kills the first attempt, then
# finishes on the retry. ROOT_CONTROL leaves root-owned files. Two staged
# inputs belong to root and must keep their original owner.
. "$(dirname "$0")/lib.sh"

command -v nextflow >/dev/null || { fail "nextflow is not on PATH"; finish; }
if [ "$(id -u)" -eq 0 ]; then
  NO_CHECKS_REASON="this runner runs as root, so a root-owned file cannot be told from its own"
  finish
fi

ME=$(id -u)
T="${CASE_TMP}/nf"
NP="${T}/project"
rm -rf "$T"
mkdir -p "${NP}/bin" "${T}/res" "${T}/pcgr" "${T}/vep115" "${T}/ref"
cp "${REPO}/bin/cpsr_sample_id" "${NP}/bin/"

cat > "${NP}/bin/cpsr" <<'STANDIN'
#!/bin/bash
id="" dir=""
while [ $# -gt 0 ]; do case "$1" in --sample_id) id=$2; shift ;; --output_dir) dir=$2; shift ;; esac; shift; done
set -e
sort_dir=$(mktemp -d "$dir.sort.XXXXXX")
rmdir "$sort_dir"
id -u > cpsr.uid
echo partial > "$dir/$id.cpsr.partial.tsv"
[ -e /marks/cpsr-once ] || { touch /marks/cpsr-once; kill -9 $$; }
touch "$dir/$id.cpsr.grch38.html" "$dir/$id.cpsr.grch38.classification.tsv.gz"
STANDIN
cat > "${T}/cnvpytor" <<'STANDIN'
#!/bin/bash
# The module's five cnvpytor calls: -rd, -his, -partition, -call, -view.
root=$2 op=$3
case "$op" in
  -rd) echo pytor > "$root" ;;
  -call) printf 'deletion\tchr1:1-1000\t1000\t0.5\n' ;;
  -view) f=$(sed -n 's/^set print_filename //p'); echo '##fileformat=VCFv4.2' > "$f" ;;
esac
STANDIN
cat > "${T}/gatk" <<'STANDIN'
#!/bin/bash
# Each gatk call of MITO_VARIANTS writes the file its -O names (Mutect2 its
# .stats beside it too) and the uid it ran as.
tool="" out=""
while [ $# -gt 0 ]; do
  case "$1" in
    --java-options) shift ;;
    -O) out=$2; shift ;;
    -*) ;;
    *) [ -n "$tool" ] || tool=$1 ;;
  esac
  shift
done
[ -z "$out" ] || echo x > "$out"
[ "$tool" != Mutect2 ] || echo x > "${out}.stats"
id -u > gatk.uid
STANDIN
chmod +x "${NP}/bin/cpsr" "${T}/cnvpytor" "${T}/gatk"
: > "${T}/res/gc_hg38.pytor"
: > "${T}/res/mask_hg38.pytor"
for f in once.vcf.gz s1.bam m1.bam m1.bam.bai m1.summary.txt m1.dist.txt ref/r.fasta ref/r.fasta.fai ref/r.dict; do : > "${T}/${f}"; done
# One staged input of each of CPSR and CNVPYTOR belongs to root, as a shared
# reference can. The give-back must change the staged links, never what they
# point to, so these two stay root's.
docker run --rm --user 0:0 -v "${T}:/t" "$CNVPYTOR_IMAGE" sh -c ': > /t/once.vcf.gz.tbi && : > /t/s1.bam.bai' >/dev/null 2>&1
check_eq "two staged inputs are root's before the run" "$(stat -c %u "${T}/once.vcf.gz.tbi" "${T}/s1.bam.bai" 2>/dev/null | paste -sd' ' -)" "0 0"

cat > "${NP}/main.nf" <<NF
include { CPSR } from '${REPO}/modules/local/cpsr/main'
include { CNVPYTOR } from '${REPO}/modules/local/cnvpytor/main'
include { MITO_VARIANTS } from '${REPO}/modules/local/mito_variants/main'

process ROOT_CONTROL {
    containerOptions '--network none --user 0:0'
    output:
    path 'o'
    script:
    """
    mkdir d
    echo x > o
    echo y > d/f
    """
}

workflow {
    CPSR(channel.of([[id: 'once'], file('${T}/once.vcf.gz'), file('${T}/once.vcf.gz.tbi'), true]), file('${T}/pcgr'), file('${T}/vep115'))
    CNVPYTOR(channel.of([[id: 's1'], file('${T}/s1.bam'), file('${T}/s1.bam.bai')]), file('${T}/res'))
    MITO_VARIANTS(channel.of([[id: 'm1'], file('${T}/m1.bam'), file('${T}/m1.bam.bai'),
                                file('${T}/m1.summary.txt'), file('${T}/m1.dist.txt')]),
                  file('${T}/ref/r.fasta'), file('${T}/ref/r.fasta.fai'), file('${T}/ref/r.dict'))
    ROOT_CONTROL()
}
NF

# workdir LEG TASK ATTEMPT: the work directory of that attempt of the task
# named TASK in that leg's run (a plain string, not a regex: in a -v value
# gawk turns "\(" into "(").
workdir() {
  awk -F'\t' -v task="$2" -v a="$3" 'NR > 1 && $2 == task && $3 == a { print $5; exit }' "${T}/$1/trace.txt" 2>/dev/null
}
# foreign DIR: the files under DIR that are not this runner's, one per line; a
# line naming DIR when it is no directory, so a lost work directory fails the check.
foreign() { [ -d "$1" ] || { echo "no directory '$1'"; return; }; find "$1" ! -user "$ME" 2>/dev/null | sed "s|^$1|.|"; }

# leg NAME FIX_OWNERSHIP: one run of the four tasks, its checks named NAME.
leg() {
  local n=$1 L="${T}/$1" rc=0 CPSR1 CPSR2 CNV MITO CTL
  mkdir -p "${L}/marks"
  chmod 777 "${L}/marks"
  # The docker profile as nextflow.config sets it, plus the mounts of the
  # stand-ins, and CNVpytor's image for every task.
  cat > "${L}/run.config" <<NFCONF
docker.runOptions = '-u \${UID}:\${GROUPS} -e HOME=/tmp -v ${T}/cnvpytor:/usr/local/bin/cnvpytor:ro -v ${T}/gatk:/usr/local/bin/gatk:ro -v ${L}/marks:/marks'
docker.fixOwnership = $2
process {
    withName: 'CPSR|MITO_VARIANTS|ROOT_CONTROL' {
        container = '${CNVPYTOR_IMAGE}'
    }
}
executor.cpus = 32
executor.memory = '256.GB'
trace.raw = true
trace.overwrite = true
trace.fields = 'task_id,name,attempt,exit,workdir'
timeline.enabled = false
report.enabled = false
dag.enabled = false
NFCONF
  echo "+ ${n}: nextflow run -profile docker (CPSR, CNVPYTOR, MITO_VARIANTS, ROOT_CONTROL) as uid ${ME}, docker.fixOwnership = $2"
  (cd "$L" && nextflow run "${NP}/main.nf" -ansi-log false -profile docker -c "${REPO}/nextflow.config" -c "${L}/run.config" \
    -with-trace "${L}/trace.txt" --outdir "${L}/out" --max_cpus 4 --max_memory 64.GB -work-dir "${L}/work") \
    > "${L}/nf.log" 2>&1 || rc=$?
  check_eq "${n}: the Nextflow run exits 0" "$rc" 0
  [ "$rc" -eq 0 ] || tail -n 60 "${L}/nf.log"
  cat "${L}/trace.txt" 2>/dev/null

  CPSR1=$(workdir "$n" 'CPSR (once)' 1) CPSR2=$(workdir "$n" 'CPSR (once)' 2)
  CNV=$(workdir "$n" 'CNVPYTOR (s1)' 1) MITO=$(workdir "$n" 'MITO_VARIANTS (m1)' 1) CTL=$(workdir "$n" 'ROOT_CONTROL' 1)
  check "${n}: CPSR's killed attempt and its retry are in the trace" test -d "$CPSR1" -a -d "$CPSR2"
  check_eq "${n}: CPSR's killed attempt ran as the caller" "$(cat "${CPSR1}/cpsr.uid" 2>/dev/null)" "$ME"
  check_eq "${n}: CPSR's killed attempt wrote a partial output" \
    "$(find "$CPSR1" -name once.cpsr.partial.tsv -type f 2>/dev/null | wc -l | tr -d ' ')" 1
  check "${n}: CPSR's retry wrote its report" test -f "${CPSR2}/once.cpsr.grch38.html"
  check_eq "${n}: files left to another user by CPSR's killed attempt" "$(foreign "$CPSR1" | paste -sd' ' -)" ""
  check_eq "${n}: files left to another user by CPSR's retry" "$(foreign "$CPSR2" | paste -sd' ' -)" ""
  check "${n}: CNVPYTOR wrote its calls" test -s "${CNV}/s1_cnvs.txt"
  check_eq "${n}: files left to another user by CNVPYTOR" "$(foreign "$CNV" | paste -sd' ' -)" ""
  check "${n}: MITO_VARIANTS wrote its calls" test -s "${MITO}/m1_chrM_filtered.vcf.gz"
  check_eq "${n}: MITO_VARIANTS ran as root" "$(cat "${MITO}/gatk.uid" 2>/dev/null)" 0
  check_eq "${n}: files left to another user by MITO_VARIANTS" "$(foreign "$MITO" | paste -sd' ' -)" ""
  if [ "$2" = true ]; then
    check "${n}: control: BusyBox's chown refused Nextflow's --from" grep -q "unrecognized option '--from'" "${CTL}/.command.err"
  fi
  check_ge "${n}: control: a root task with no give-back leaves root's files" "$(find "$CTL" ! -user "$ME" 2>/dev/null | grep -c .)" 1
  # The control's files are root's: only a container can delete them.
  [ -z "$CTL" ] || docker run --rm --user 0:0 -v "${CTL}:/c" "$CNVPYTOR_IMAGE" sh -c 'rm -rf /c/d /c/o /c/.command.trace' >/dev/null 2>&1
}

leg fixownership true
leg no-fixownership false
check_eq "the root-owned files the staged links point to stay root's" \
  "$(stat -c %u "${T}/once.vcf.gz.tbi" "${T}/s1.bam.bai" 2>/dev/null | paste -sd' ' -)" "0 0"

rm -rf "$T"
finish
