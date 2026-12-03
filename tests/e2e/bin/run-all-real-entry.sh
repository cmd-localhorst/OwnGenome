#!/usr/bin/env bash
# A real launcher, schema and stub task, with report rendering isolated.
set -euo pipefail
REPO=$(cd "$(dirname "$0")/../../.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
checkout="$work/checkout"
mkdir -p "$checkout/scripts" "$checkout/bin"
for path in assets conf lib modules workflows; do
    if [ -e "$REPO/$path" ]; then ln -s "$REPO/$path" "$checkout/$path"; fi
done
cp "$REPO"/main.nf "$REPO"/nextflow.config "$REPO"/nextflow_schema.json "$REPO"/versions.env "$checkout/"
cp "$REPO"/scripts/run-all.sh "$REPO"/scripts/cyrius-constraints.txt "$checkout/scripts/"
cp -R "$REPO/scripts/lib" "$checkout/scripts/"
printf 'echo "report called"\n' > "$checkout/scripts/24-html-report.sh"
# run-all.sh may publish the report run through scripts/publish-run.sh; like
# the report steps, publication is stubbed here.
printf 'exit 0\n' > "$checkout/scripts/publish-run.sh"
# main.nf may check that the copy-number table is in bin/.
cp "$REPO/bin/cn_loci.tsv" "$checkout/bin/"
touch "$checkout/bin/write_manifest.sh" "$checkout/scripts/generate-report.sh" "$checkout/scripts/ownhealth-facts.sh"
export GENOME_DIR="$work/genome" INPUT=vcf SKIP_VALIDATION=true TOOLS=roh
export EH_CATALOG="$work/no-catalog" NXF_ANSI_LOG=false
sample=stub_sample
mode=${1:-healthy}
mkdir -p "$GENOME_DIR/$sample/vcf" "$GENOME_DIR/reference"
cp "$REPO/assets/stub/sample.vcf.gz" "$GENOME_DIR/$sample/vcf/$sample.vcf.gz"
cp "$REPO/assets/stub/sample.vcf.gz.tbi" "$GENOME_DIR/$sample/vcf/$sample.vcf.gz.tbi"
export REF_FASTA="$GENOME_DIR/reference/reference.fasta"
cp "$REPO"/assets/stub/reference.{fasta,fasta.fai,dict} "$GENOME_DIR/reference/"
printf "includeConfig '%s/conf/test.config'\ndocker.enabled = false\nprocess.resourceLimits = [cpus: 1, memory: '512 MB', time: '1 h']\n" "$checkout" > "$work/local.config"
args=()
case "$mode" in
    healthy) ;;
    max-time-unset)
        printf 'params.max_time = null\n' >> "$work/local.config" ;;
    max-time-empty)
        args+=(--max_time '') ;;
    max-time-invalid)
        args+=(--max_time bogus) ;;
    ignored-recovery)
        printf "process { withName: 'ROH' { errorStrategy = 'ignore'; beforeScript = 'exit 5' } }\n" >> "$work/local.config"
        mkdir -p "$GENOME_DIR/$sample/roh"
        printf 'interrupted copy\n' > "$GENOME_DIR/$sample/roh/${sample}_roh_summary.txt" ;;
    missing-gvcf|missing-gvcf-index)
        export INPUT=auto
        sample_dir="$GENOME_DIR/$sample"
        mkdir -p "$sample_dir"/{aligned,nextflow}
        bam="$sample_dir/aligned/${sample}_sorted.bam"
        cp "$REPO/assets/stub/sample.bam" "$bam"
        cp "$REPO/assets/stub/sample.bam.bai" "$bam.bai"
        vcf="$sample_dir/vcf/$sample.vcf.gz"
        gvcf="$sample_dir/vcf/$sample.g.vcf.gz"
        if [ "$mode" = missing-gvcf ]; then
            cp "$vcf.tbi" "$gvcf.tbi"
            missing="$gvcf"
        else
            cp "$vcf" "$gvcf"
            missing="$gvcf.tbi"
        fi
        printf 'sample,fastq_1,fastq_2,bam,bam_index,vcf,vcf_index,sex,gvcf,gvcf_index\n%s,,,%s,%s,%s,%s,female,%s,%s\n' \
            "$sample" "$bam" "$bam.bai" "$vcf" "$vcf.tbi" "$gvcf" "$gvcf.tbi" > "$sample_dir/nextflow/samplesheet.csv" ;;
    *) echo "Unknown real entry control: $mode" >&2; exit 2 ;;
esac
case "$mode" in
    ignored-recovery|missing-gvcf|missing-gvcf-index)
        # A child shell keeps the library's top-level settings out of this test.
        bash -euo pipefail -c '. "$1/scripts/lib/common.sh"; mark_incomplete_pipeline_outputs "$2" "$3" interrupted' \
            _ "$checkout" "$GENOME_DIR" "$sample" ;;
esac
rc=0
"$checkout/scripts/run-all.sh" "$sample" female -stub -c "$work/local.config" \
    --publish_dir_mode copy "${args[@]}" > "$work/launch.log" 2>&1 || rc=$?
printf '%s launcher exit %s\n' "$mode" "$rc"
launch="$GENOME_DIR/$sample/nextflow"
marker="$GENOME_DIR/$sample/.owngenome-incomplete"
case "$mode" in
    max-time-invalid)
        test "$rc" -ne 0
        if ! grep -F -- '--max_time' "$work/launch.log" | grep -Fq '48.h' ||
            grep -Fq 'IllegalArgumentException' "$launch/.nextflow.log"; then
            tail -n 15 "$work/launch.log"
            exit 1
        fi
        echo 'Invalid --max_time reports the switch and a duration example.'
        exit 0 ;;
    ignored-recovery)
        grep -F 'Pipeline completed, but report-only tools failed' "$launch/.nextflow.log"
        grep -E '(^|:)ROH[[:space:]]+ignored$' "$launch/failed_tasks.tsv"
        test "$(cat "$GENOME_DIR/$sample/roh/${sample}_roh_summary.txt")" = 'interrupted copy'
        if [ "$rc" -eq 0 ] || [ ! -s "$marker" ] || [ -f "$GENOME_DIR/$sample/logs/24-html-report.log" ]; then
            echo 'The ignored recovery task cleared the fence or allowed a report.' >&2
            exit 1
        fi
        if "$REPO/scripts/24-html-report.sh" "$sample" > "$work/report.log" 2>&1 ||
            ! grep -Fq 'without -resume' "$work/report.log"; then
            echo 'A standalone report did not refuse the incomplete sample.' >&2
            exit 1
        fi
        echo 'An ignored task left the old partial output fenced from both report paths.'
        exit 0 ;;
    missing-gvcf|missing-gvcf-index)
        if [ "$rc" -ne 2 ] || [ ! -s "$marker" ] || [ -f "$launch/.nextflow.log" ] ||
            ! grep -Fq "$missing" "$work/launch.log"; then
            tail -n 20 "$work/launch.log"
            echo 'Automatic recovery accepted an unavailable original input or omitted its path.' >&2
            exit 1
        fi
        echo "$mode recovery refused before launch and named the unavailable file."
        exit 0 ;;
esac
tail -60 "$work/launch.log"
if [ "$rc" -ne 0 ]; then
    if [ -f "$GENOME_DIR/$sample/nextflow/.nextflow.log" ]; then
        grep -E "ERROR|Caused by:|Exception:" "$GENOME_DIR/$sample/nextflow/.nextflow.log" | tail -6 || true
    fi
    echo "Real launcher regression: expected a successful stub workflow (exit $rc)." >&2
    exit 1
fi
if [[ "$mode" == max-time-* ]]; then
    grep -Fq "OwnGenome max_time milliseconds: 172800000" "$launch/.nextflow.log"
fi
status="$GENOME_DIR/$sample/nextflow/process_status.tsv"
awk -F'\t' '$1 ~ /(^|:)ROH$/ && $2 == 1 { ran = 1 } END {exit !ran}' "$status"
grep -Fxq 'report called' "$GENOME_DIR/$sample/logs/24-html-report.log"
echo 'Real launcher, schema, and ROH stub control passed.'
