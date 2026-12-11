#!/usr/bin/env bash
# Score OwnGenome HG002 calls against the pinned GIAB benchmark inputs.
set -euo pipefail

root=$(cd "$(dirname "$0")/../.." && pwd)
cd "$root"
# shellcheck source=../../versions.env
source "$root/versions.env"
# shellcheck source=./hg002-download.sh
source "$root/scripts/ci/hg002-download.sh"

mode=${1:?Usage: hg002-accuracy.sh reads|reference|score DATA_DIR [EVIDENCE_DIR [CONTROL.vcf.gz]]}
data=${2:?Provide an absolute data directory}
evidence=${3:-}
control=${4:-}

sha() { sha256sum "$1" | cut -d ' ' -f 1; }

download() {
    local url=$1 expected=$2 file=$3
    if [[ ! -s "$file" ]]; then
        hg002_fetch "$url" "$file.partial"
        if ! printf '%s  %s\n' "$expected" "$file.partial" | sha256sum --check -; then
            rm -f -- "$file.partial"
            return 1
        fi
        mv "$file.partial" "$file"
    else
        printf '%s  %s\n' "$expected" "$file" | sha256sum --check -
    fi
}

if [[ "$mode" == reads && $# == 2 ]]; then
    mkdir -p "$data/HG002/fastq"
    download "$HG002_READS_URL/HG002_HiSeq30x_subsampled_R1.fastq.gz" \
        "$HG002_READS_R1_SHA256" "$data/HG002/fastq/HG002_R1.fastq.gz"
    download "$HG002_READS_URL/HG002_HiSeq30x_subsampled_R2.fastq.gz" \
        "$HG002_READS_R2_SHA256" "$data/HG002/fastq/HG002_R2.fastq.gz"
    exit
fi

if [[ "$mode" == reference && $# == 2 ]]; then
    name=GCA_000001405.15_GRCh38_no_alt_analysis_set.fna
    url=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids
    dir="$data/reference"
    fasta="$dir/GRCh38_no_alt_analysis_set.fasta"
    mkdir -p "$dir"
    if [[ ! -s "$fasta" ]]; then
        hg002_fetch "$url/$name.gz" "$fasta.gz"
        if ! gzip -dc "$fasta.gz" > "$fasta.partial" ||
           ! printf '%s  %s\n' "$HG002_REFERENCE_SHA256" "$fasta.partial" | sha256sum --check -; then
            rm -f -- "$fasta.gz" "$fasta.partial"
            exit 1
        fi
        mv "$fasta.partial" "$fasta"
        rm "$fasta.gz"
    else
        printf '%s  %s\n' "$HG002_REFERENCE_SHA256" "$fasta" | sha256sum --check -
    fi
    docker run --rm --user "$(id -u):$(id -g)" -v "$dir:/reference" "$SAMTOOLS_IMAGE" \
        samtools faidx /reference/GRCh38_no_alt_analysis_set.fasta
    exit
fi

if [[ "$mode" != score || $# -lt 3 || $# -gt 4 ]]; then
    echo "Usage: $0 reads DATA_DIR | reference DATA_DIR | score DATA_DIR EVIDENCE_DIR [CONTROL.vcf.gz]" >&2
    exit 2
fi

mkdir -p "$evidence/input" "$evidence/tmp"
q100_small=HG002_GRCh38_v5.0q_smvar
q100_sv=HG002_GRCh38_v5.0q_stvar
v421=HG002_GRCh38_1_22_v4.2.1_benchmark
difficult=GRCh38_alldifficultregions.bed.gz
outside=GRCh38_notinalldifficultregions.bed.gz
tandem=GRCh38_AllTandemRepeats.bed.gz
reference=GRCh38_no_alt_analysis_set.fasta
small_query=vcf/HG002.vcf.gz
sv_query=manta/results/variants/diploidSV.vcf.gz

truth_set() {
    local url=$1 stem=$2 bed=$3 pin=$4
    local vcf_pin=${pin}_VCF_SHA256 tbi_pin=${pin}_TBI_SHA256 bed_pin=${pin}_BED_SHA256
    download "$url/$stem.vcf.gz" "${!vcf_pin}" "$evidence/input/$stem.vcf.gz"
    download "$url/$stem.vcf.gz.tbi" "${!tbi_pin}" "$evidence/input/$stem.vcf.gz.tbi"
    download "$url/$bed" "${!bed_pin}" "$evidence/input/$bed"
}

truth_set "$HG002_V421_URL" "$v421" "${v421}_noinconsistent.bed" HG002_V421
download "$HG002_STRATIFICATIONS_URL/Union/$difficult" "$HG002_DIFFICULT_SHA256" "$evidence/input/$difficult"
download "$HG002_STRATIFICATIONS_URL/Union/$outside" "$HG002_OUTSIDE_DIFFICULT_SHA256" "$evidence/input/$outside"
download "$TANDEM_REPEATS_URL" "$TANDEM_REPEATS_SHA256" "$evidence/input/$tandem"
reference_sha=$(sha "$data/reference/$reference")
if [[ "$reference_sha" != "$HG002_REFERENCE_SHA256" ]]; then
    echo "ERROR: $reference does not match HG002_REFERENCE_SHA256" >&2
    exit 1
fi
printf '%s\t%s\n' Difficult "/evidence/input/$difficult" \
    OutsideDifficult "/evidence/input/$outside" \
    TandemRepeats "/evidence/input/$tandem" > "$evidence/stratifications.tsv"

mounts=(
    --rm --network none --user "$(id -u):$(id -g)" -e HOME=/tmp
    -v "$data/reference:/reference:ro"
    -v "$data/HG002:/sample:ro"
    -v "$evidence:/evidence" -w /evidence
)

# Only a completed scorer invocation can write its provenance record.
provenance() {
    local benchmark=$1 summary=$2 truth=$3 bed=$4 query=$5
    local strata='{}'
    if [[ "$benchmark" != 'Q100 v5.0q SV' ]]; then
        strata=$(jq -n --arg difficult "$(sha "$evidence/input/$difficult")" \
            --arg outside "$(sha "$evidence/input/$outside")" \
            --arg tandem "$(sha "$evidence/input/$tandem")" \
            '{difficult_sha256: $difficult, outside_difficult_sha256: $outside, tandem_repeats_sha256: $tandem}')
    fi
    jq -n --arg benchmark "$benchmark" --arg summary "$(sha "$evidence/$summary")" \
        --arg truth "$(sha "$evidence/input/$truth")" --arg bed "$(sha "$evidence/input/$bed")" \
        --arg reference "$reference_sha" --arg query "$(sha "$query")" --argjson strata "$strata" \
        '{benchmark: $benchmark, summary_sha256: $summary, truth_vcf_sha256: $truth,
          confident_bed_sha256: $bed, reference_sha256: $reference, query_sha256: $query} + $strata' \
        > "$evidence/$summary.provenance.json"
}

happy() {
    local benchmark=$1 truth=$2 bed=$3 stem=$4 calls=$5 query=$6
    local summary="$stem.extended.csv"
    if [[ -e "$evidence/$summary" || -e "$evidence/$summary.provenance.json" ]]; then
        echo "ERROR: $summary already exists. Use a fresh output directory." >&2
        return 1
    fi
    docker run "${mounts[@]}" -e RTG_MEM=8g \
        --entrypoint hap.py "$HG002_HAPPY_IMAGE" \
        --engine vcfeval --gender male --pass-only --threads 8 --no-roc -V \
        --scratch-prefix /evidence/tmp -r "/reference/$reference" \
        -f "/evidence/input/$bed" --stratification /evidence/stratifications.tsv \
        -o "/evidence/$stem" "/evidence/input/$truth" "$calls"
    provenance "$benchmark" "$summary" "$truth" "$bed" "$query"
}

if [[ -n "$control" ]]; then
    if [[ "$control" != "${control##*/}" || "$control" != *.vcf.gz ]]; then
        echo "ERROR: provide the name of an indexed control VCF in EVIDENCE_DIR" >&2
        exit 2
    fi
    happy 'GIAB v4.2.1 small' "$v421.vcf.gz" "${v421}_noinconsistent.bed" \
        "${control%.vcf.gz}" "/evidence/$control" "$evidence/$control"
    exit
fi

truth_set "$HG002_Q100_URL" "$q100_small" "$q100_small.benchmark.bed" HG002_Q100_SMALL
truth_set "$HG002_Q100_URL" "$q100_sv" "$q100_sv.benchmark.bed" HG002_Q100_SV
happy 'Q100 v5.0q small' "$q100_small.vcf.gz" "$q100_small.benchmark.bed" \
    q100 "/sample/$small_query" "$data/HG002/$small_query"
happy 'GIAB v4.2.1 small' "$v421.vcf.gz" "${v421}_noinconsistent.bed" \
    v421 "/sample/$small_query" "$data/HG002/$small_query"
docker run "${mounts[@]}" "$HG002_TRUVARI_IMAGE" \
    truvari bench -b "/evidence/input/$q100_sv.vcf.gz" \
    -c "/sample/$sv_query" -o /evidence/q100-sv \
    -f "/reference/$reference" --includebed "/evidence/input/$q100_sv.benchmark.bed" \
    --pick ac --passonly -r 2000 -C 5000 --sizemin 50 --sizefilt 50 \
    --sizemax -1 --bnddist -1
docker run "${mounts[@]}" --cpus 4 --memory 24g "$HG002_TRUVARI_IMAGE" \
    truvari refine --align mafft --threads 4 /evidence/q100-sv
provenance 'Q100 v5.0q SV' q100-sv/refine.variant_summary.json \
    "$q100_sv.vcf.gz" "$q100_sv.benchmark.bed" "$data/HG002/$sv_query"
