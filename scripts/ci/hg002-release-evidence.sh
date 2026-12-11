#!/usr/bin/env bash
# Benchmark the shipped Nextflow caller on an aligned public HG002 chr20 BAM.
set -euo pipefail
root=$(cd "$(dirname "$0")/../.." && pwd)
cd "$root"

die() { echo "ERROR: $*" >&2; exit 1; }
region=chr20
floors=scripts/ci/hg002-accuracy-chr20.tsv

score_summary() {
    # hap.py summary.csv groups assessed and unknown query calls in QUERY.TOTAL.
    local floor_file=$2
    awk -F ',' -v region="$region" -v check_floors="$3" '
        FILENAME == ARGV[1] {
            if (FNR == 1) next
            split($0, row, "\t")
            for (i = 2; check_floors && i <= 4; i++) {
                if (row[i] !~ /^0\.[0-9]+$/) exit 1
                floor[row[1], i] = row[i] + 0
            }
            next
        }
        FNR == 1 {
            for (i = 1; i <= NF; i++) col[$i] = i
            printf "region\tclass\ttruth_tp\tquery_tp\tfn\tfp\tprecision\trecall\tf1\n"
            next
        }
        $1 == "SNP" || $1 == "INDEL" {
            if ($(col["Filter"]) != "PASS") next
            if (++seen[$1] != 1) exit 1
            split("TRUTH.TP TRUTH.FN QUERY.TOTAL QUERY.FP QUERY.UNK", field, " ")
            for (i = 1; i <= 5; i++) {
                if (!(field[i] in col) || $(col[field[i]]) !~ /^[0-9]+$/) exit 1
                count[i] = $(col[field[i]]) + 0
            }
            truth_tp = count[1]
            fn = count[2]
            fp = count[4]
            query_tp = count[3] - fp - count[5]
            if (truth_tp < 1 || query_tp < 1) exit 1
            p = query_tp / (query_tp + fp)
            r = truth_tp / (truth_tp + fn)
            score[2] = p
            score[3] = r
            score[4] = 2*p*r/(p+r)
            split("class precision recall f1", metric, " ")
            for (i = 2; check_floors && i <= 4; i++) {
                if (!(($1, i) in floor)) exit 1
                if (score[i] < floor[$1, i]) {
                    printf "%s %s %.9f is below the chr20 floor %.6f\n",
                        $1, metric[i], score[i], floor[$1, i] > "/dev/stderr"
                    failed = 1
                }
            }
            printf "%s\t%s\t%d\t%d\t%d\t%d\t%.9f\t%.9f\t%.9f\n", region, $1,
                truth_tp, query_tp, fn, fp, p, r, score[4]
        }
        END { if (failed || seen["SNP"] != 1 || seen["INDEL"] != 1) exit 1 }
    ' "$floor_file" "$1" || die "hap.py SNP or INDEL scores failed the chr20 accuracy check in $region"
}

if [[ ${1:-} == scores && $# == 2 ]]; then
    [[ -s "$floors" ]] || die "the full-chr20 comparison floors have not been calibrated"
    score_summary "$2" "$floors" 1
    exit
fi

[[ ${1:-} == measure && $# == 3 && "$2" == /* && "$3" == /* ]] \
    || die "usage: $0 measure WORK_DIR EVIDENCE_DIR (absolute paths) | scores SUMMARY.csv"
work=$2 evidence=$3
[[ ! -e "$evidence" ]] || die "use a fresh evidence directory"
revision=$(git rev-parse HEAD)
# shellcheck source=../../versions.env
source versions.env
# shellcheck source=./hg002-download.sh
source "$root/scripts/ci/hg002-download.sh"
for image in "$DEEPVARIANT_IMAGE" "$SAMTOOLS_IMAGE" "$BCFTOOLS_IMAGE" "$HG002_HAPPY_IMAGE"; do
    [[ "$image" =~ @sha256:[0-9a-f]{64}$ ]] || die "benchmark image must include a digest: $image"
done
scripts/ci/gen-containers-config.sh --check

input="$work/input"
data="$work/data"
mkdir -p "$input" "$data" "$evidence/tmp"
bam=HG002.novaseq.pcr-free.35x.dedup.grch38_no_alt.chr20.bam
bam_url=https://storage.googleapis.com/deepvariant/case-study-testdata
truth=HG002_GRCh38_1_22_v4.2.1_benchmark
manifest="$evidence/input-checksums.sha256"
download() {
    local url=$1 want=$2 name=$3
    if [[ ! -s "$input/$name" ]]; then
        hg002_fetch "$url/$name" "$input/$name.partial"
        if ! printf '%s  %s\n' "$want" "$input/$name.partial" | sha256sum --check - >&2; then
            rm -f -- "$input/$name.partial"
            return 1
        fi
        mv "$input/$name.partial" "$input/$name"
    fi
    printf '%s  %s\n' "$want" "$input/$name"
}

{
    download "$bam_url" "$HG002_CHR20_BAM_SHA256" "$bam"
    download "$bam_url" "$HG002_CHR20_BAI_SHA256" "$bam.bai"
    download "$HG002_V421_URL" "$HG002_V421_VCF_SHA256" "$truth.vcf.gz"
    download "$HG002_V421_URL" "$HG002_V421_TBI_SHA256" "$truth.vcf.gz.tbi"
    download "$HG002_V421_URL" "$HG002_V421_BED_SHA256" "${truth}_noinconsistent.bed"
} > "$manifest"
sha256sum --check "$manifest"
scripts/ci/hg002-accuracy.sh reference "$data"
ref="$data/reference/GRCh38_no_alt_analysis_set.fasta"
printf '%s  %s\n' "$HG002_REFERENCE_SHA256" "$ref" >> "$manifest"

sample="$work/hg002.samples.csv"
printf 'sample,bam,bam_index,sex\nHG002,%s,%s,male\n' \
    "$input/$bam" "$input/$bam.bai" > "$sample"
(
    cd "$work"
    nextflow -C "$root/nextflow.config" -log "$evidence/nextflow.log" \
        run "$root/scripts/ci/hg002-chr20.nf" -profile docker \
        -w "$work/tasks" -with-trace "$evidence/nextflow-trace.tsv" \
        --input "$sample" --reference "$ref" --intervals chr20 \
        --max_cpus 4 --max_memory 12.GB --max_time 5.h --outdir "$evidence/calls"
)

query="$evidence/calls/HG002/vcf/HG002.vcf.gz"
[[ -s "$query" && -s "$query.tbi" ]] || die "Nextflow did not publish the benchmark VCF and index"
docker run --rm --network none --user "$(id -u):$(id -g)" \
    -v "$data/reference:/reference:ro" -v "$evidence/tmp:/out" "$SAMTOOLS_IMAGE" \
    bash -euc 'samtools faidx "$1" chr20 > /out/chr20.fa; samtools faidx /out/chr20.fa' \
    bash "/reference/${ref##*/}"
docker run --rm --network none --user "$(id -u):$(id -g)" \
    -v "$input:/input:ro" -v "$evidence/tmp:/out" "$BCFTOOLS_IMAGE" \
    bash -euc 'bcftools view -r chr20 -Oz -o /out/truth.vcf.gz "$1"; bcftools index -t /out/truth.vcf.gz' \
    bash "/input/$truth.vcf.gz"
awk '$1 == "chr20"' "$input/${truth}_noinconsistent.bed" > "$evidence/tmp/confident.bed"

docker run --rm --network none --user "$(id -u):$(id -g)" -e HOME=/tmp -e RTG_MEM=4g \
    -v "$evidence:/out" --entrypoint hap.py "$HG002_HAPPY_IMAGE" \
    --engine vcfeval --gender male --pass-only --threads 4 --no-roc \
    --scratch-prefix /out/tmp -r /out/tmp/chr20.fa -f /out/tmp/confident.bed \
    -o /out/chr20 /out/tmp/truth.vcf.gz /out/calls/HG002/vcf/HG002.vcf.gz

score_summary "$evidence/chr20.summary.csv" /dev/null 0 > "$evidence/scores.tsv"
{
    printf 'configured_image\tresolved_repo_digests\n'
    for image in "$DEEPVARIANT_IMAGE" "$SAMTOOLS_IMAGE" "$BCFTOOLS_IMAGE" "$HG002_HAPPY_IMAGE"; do
        printf '%s\t%s\n' "$image" "$(docker image inspect --format '{{json .RepoDigests}}' "$image")"
    done
} > "$evidence/images.tsv"
(
    cd "$evidence"
    sha256sum calls/HG002/vcf/HG002.vcf.gz{,.tbi} > call-checksums.sha256
    sha256sum call-checksums.sha256 chr20.summary.csv scores.tsv input-checksums.sha256 \
        images.tsv nextflow-trace.tsv > SHA256SUMS
)
if [[ "$(git rev-parse HEAD)" != "$revision" ]]; then
    die "pipeline revision changed during the benchmark"
fi
printf '%s\n' "$revision" > "$evidence/source-revision.txt"
