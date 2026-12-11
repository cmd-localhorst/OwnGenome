#!/usr/bin/env bash
# Synthetic inputs through the pinned bcftools and samtools images.
set -euo pipefail
lane=${1:-}
if [ -z "$lane" ]; then
  . "$(dirname "$0")/lib.sh"
  bundle="${CASE_TMP}/bundle"
  mkdir -p "$bundle"
  cp "${REPO}/scripts/lib/input-validation.sh" "$bundle"
  cp "$0" "$bundle/run.sh"
  cp "${REPO}/assets/stub/sample.g.vcf.gz" "$bundle"
  cp "${REPO}/tests/fixtures/vcf/stub-sample-countless.tbi" "$bundle"
  for lane in variants alignment; do
    case "$lane" in
      variants) image=$BCFTOOLS_IMAGE ;;
      alignment) image=$SAMTOOLS_IMAGE ;;
    esac
    log="${CASE_TMP}/${lane}.log"
    if tar -C "$bundle" -cf - . |
      docker run --rm -i --network none --entrypoint bash "$image" \
        -euo pipefail -c 'mkdir /w; cd /w; tar -xf -; bash run.sh "$1"' _ "$lane" > "$log" 2>&1; then
      pass "Synthetic ${lane} input checks"
    else
      cat "$log"
      fail "Synthetic ${lane} input checks"
    fi
  done
  finish
fi
bundle=$(cd "$(dirname "$0")" && pwd)
checker="$bundle/input-validation.sh"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cd "$work"

reject() {
  local expected=$1
  shift
  if "$@" > rejected.log 2>&1; then
    printf 'Expected rejection: %s\n' "$expected" >&2
    exit 1
  fi
  grep -F "$expected" rejected.log
}

printf 'chr1\t248956422\t6\t60\t61\nchr7\t159345973\t6\t60\t61\nchrM\t16569\t6\t60\t61\n' > ref.fa.fai
if [ "$lane" = variants ]; then
make_vcf() {
  local file=$1 source=$2 names=$3
  shift 3
  {
    printf '##fileformat=VCFv4.3\n##source=%s\n' "$source"
    printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    printf '##INFO=<ID=END,Number=1,Type=Integer,Description="Block end">\n'
    printf '%s\n' "$@"
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%b\n' "$names"
    cat
  } | bcftools view -Oz -o "$file"
  bcftools index -t "$file"
}

chr1='##contig=<ID=chr1,length=248956422>'
chr7='##contig=<ID=chr7,length=159345973>'
chrM='##contig=<ID=chrM,length=16569>'
printf 'chr1\t20\t.\tA\tG\t60\tPASS\t.\tGT\t0/1\n7\t20\t.\tC\tA\t60\tPASS\t.\tGT\t0/1\nMT\t20\t.\tA\tT\t60\tPASS\t.\tGT\t0/1\n' |
  make_vcf mixed.vcf.gz DeepVariant TEST "$chr1" '##contig=<ID=7,length=159345973>' '##contig=<ID=MT,length=16569>'
printf 'chr7\t20\t.\tC\tA\t60\tPASS\t.\tGT\t0/1\nchrM\t20\t.\tA\tT\t60\tPASS\t.\tGT\t0/1\n' |
  make_vcf clinvar.vcf.gz fixture MARKER "$chr7" "$chrM"
bash "$checker" normalize mixed.vcf.gz ref.fa.fai VCF normalized.vcf.gz tbi
matches=$(bcftools isec -n=2 -w1 -Ou normalized.vcf.gz clinvar.vcf.gz | bcftools query -f '%CHROM:%POS\n')
[ "$matches" = $'chr7:20\nchrM:20' ]

# A breakend's partner must be normalized with the record's own chromosome.
printf '%s\n' \
  $'7\t20\t.\tA\tA]7:25]\t60\tPASS\t.\tGT\t0/1' \
  $'7\t21\t.\tA\tA[7:25[\t60\tPASS\t.\tGT\t0/1' \
  $'7\t22\t.\tA\t]7:25]A\t60\tPASS\t.\tGT\t0/1' \
  $'7\t23\t.\tA\t[7:25[A\t60\tPASS\t.\tGT\t0/1' \
  $'7\t24\t.\tA\tG,<DEL>,A]7:25],A]chr7:26]\t60\tPASS\t.\tGT\t1/3' \
  $'7\t25\t.\tA\tA]7:20]\t60\tPASS\t.\tGT\t0/1' |
  make_vcf breakends.vcf.gz DeepVariant TEST '##contig=<ID=7,length=159345973>'
bash "$checker" normalize breakends.vcf.gz ref.fa.fai VCF breakends-normalized.vcf.gz tbi
bcftools query -f '%CHROM\t%POS\t%ALT[\t%GT]\n' breakends-normalized.vcf.gz > breakends.tsv
diff -u - breakends.tsv <<'EXPECTED'
chr7	20	A]chr7:25]	0/1
chr7	21	A[chr7:25[	0/1
chr7	22	]chr7:25]A	0/1
chr7	23	[chr7:25[A	0/1
chr7	24	G,<DEL>,A]chr7:25],A]chr7:26]	1/3
chr7	25	A]chr7:20]	0/1
EXPECTED

# This synthetic index has working seek offsets and no optional count bin.
cp "$bundle/sample.g.vcf.gz" legacy.g.vcf.gz
cp "$bundle/stub-sample-countless.tbi" legacy.g.vcf.gz.tbi
printf 'chr1\t10\t6\t10\t11\n' > legacy.fa.fai
[ -n "$(bcftools query -r chr1:1-10 -f '%POS\n' legacy.g.vcf.gz)" ]
bash "$checker" normalize legacy.g.vcf.gz legacy.fa.fai gVCF legacy-normalized.g.vcf.gz tbi
cmp "$bundle/stub-sample-countless.tbi" legacy.g.vcf.gz.tbi
[ ! -e legacy-normalized.g.vcf.gz ]
printf 'corrupt index\n' > legacy.g.vcf.gz.tbi
reject 'Could not load index' bash "$checker" normalize legacy.g.vcf.gz legacy.fa.fai gVCF rejected.vcf.gz tbi
make_vcf empty.g.vcf.gz DeepVariant TEST "$chr1" < /dev/null
reject 'gVCF index has no contigs with records' \
  bash "$checker" normalize empty.g.vcf.gz ref.fa.fai gVCF rejected.vcf.gz tbi

printf 'chr1\t20\t.\tA\tG\t60\tPASS\t.\tGT\t0/1\n1\t25\t.\tA\tG\t60\tPASS\t.\tGT\t0/1\n' |
  make_vcf chr1-collision.vcf.gz DeepVariant TEST "$chr1" '##contig=<ID=1,length=248956422>'
reject 'contig alias collision: chr1 and 1' bash "$checker" normalize chr1-collision.vcf.gz ref.fa.fai VCF rejected.vcf.gz tbi
printf 'chrM\t20\t.\tA\tT\t60\tPASS\t.\tGT\t0/1\nMT\t25\t.\tA\tT\t60\tPASS\t.\tGT\t0/1\n' |
  make_vcf mito-collision.vcf.gz DeepVariant TEST "$chrM" '##contig=<ID=MT,length=16569>'
reject 'contig alias collision: chrM and MT' bash "$checker" normalize mito-collision.vcf.gz ref.fa.fai VCF rejected.vcf.gz tbi

printf 'chr1\t20\t.\tA\tG\t60\tPASS\t.\tGT\t0/1\n' | make_vcf sample.vcf.gz DeepVariant TEST "$chr1"
printf 'chr1\t1\t.\tA\t<*>\t.\t.\tEND=19\tGT\t0/0\nchr1\t20\t.\tA\tG\t60\tPASS\t.\tGT\t0/1\n' |
  make_vcf sample.g.vcf.gz DeepVariant TEST "$chr1"
bash "$checker" bind-pair ref.fa.fai DeepVariant fixture-1 'Both outputs generated by the synthetic fixture' \
  sample.vcf.gz sample.vcf.gz.tbi sample.g.vcf.gz sample.g.vcf.gz.tbi > sample.g.vcf.gz.pair.tsv
bash "$checker" check-pair ref.fa.fai sample.g.vcf.gz.pair.tsv \
  sample.vcf.gz sample.vcf.gz.tbi sample.g.vcf.gz sample.g.vcf.gz.tbi
reject 'missing companion provenance' bash "$checker" check-pair ref.fa.fai missing.tsv \
  sample.vcf.gz sample.vcf.gz.tbi sample.g.vcf.gz sample.g.vcf.gz.tbi

cp sample.vcf.gz saved.vcf.gz
cp sample.vcf.gz.tbi saved.vcf.gz.tbi
printf 'chr1\t20\t.\tA\tG\t60\tPASS\t.\tGT\t1/1\n' | make_vcf rerun.vcf.gz DeepVariant TEST "$chr1"
mv -f rerun.vcf.gz sample.vcf.gz
mv -f rerun.vcf.gz.tbi sample.vcf.gz.tbi
reject 'does not bind these exact' bash "$checker" check-pair ref.fa.fai sample.g.vcf.gz.pair.tsv \
  sample.vcf.gz sample.vcf.gz.tbi sample.g.vcf.gz sample.g.vcf.gz.tbi

printf 'chr1\t20\t.\tA\tG\t60\tPASS\t.\tGT\t1/1\n' | make_vcf clair.vcf.gz Clair3 TEST "$chr1"
reject 'identify different callers' bash "$checker" bind-pair ref.fa.fai DeepVariant fixture-2 'Synthetic fixture' \
  clair.vcf.gz clair.vcf.gz.tbi sample.g.vcf.gz sample.g.vcf.gz.tbi
printf 'chr1\t1\t.\tA\t<NON_REF>\t.\t.\tEND=19\tGT\t0/0\n' |
  make_vcf other.g.vcf.gz DeepVariant OTHER "$chr1"
reject 'sample names differ' bash "$checker" check-pair ref.fa.fai sample.g.vcf.gz.pair.tsv \
  saved.vcf.gz saved.vcf.gz.tbi other.g.vcf.gz other.g.vcf.gz.tbi
printf 'chr1\t1\t.\tA\t<NON_REF>\t.\t.\tEND=19\tGT\t0/0\t0/1\n' |
  make_vcf joint.g.vcf.gz DeepVariant 'TEST\tOTHER' "$chr1"
reject 'must hold exactly one sample' bash "$checker" check-pair ref.fa.fai sample.g.vcf.gz.pair.tsv \
  saved.vcf.gz saved.vcf.gz.tbi joint.g.vcf.gz joint.g.vcf.gz.tbi
printf 'chr1\t1\t.\tA\t<*>\t.\t.\tEND=19\tGT\t0/0\n' |
  make_vcf grch37.g.vcf.gz DeepVariant TEST '##contig=<ID=chr1,length=249250621>'
reject 'chr1 length 249250621 differs from reference' bash "$checker" check-pair ref.fa.fai sample.g.vcf.gz.pair.tsv \
  saved.vcf.gz saved.vcf.gz.tbi grch37.g.vcf.gz grch37.g.vcf.gz.tbi

printf 'chr1\t1\t.\tA\t<*>\t.\t.\tEND=19\tGT\t0/0\n' |
  make_vcf extrachrom.g.vcf.gz DeepVariant TEST "$chr1" "$chr7"
reject 'declare different contig names or lengths' bash "$checker" check-pair ref.fa.fai sample.g.vcf.gz.pair.tsv \
  saved.vcf.gz saved.vcf.gz.tbi extrachrom.g.vcf.gz extrachrom.g.vcf.gz.tbi
exit
fi

printf '@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:249250621\n' | samtools view -b -o grch37.bam
reject 'chr1 length 249250621 is incompatible' bash "$checker" alignment grch37.bam ref.fa ref.fa.fai ""
printf '@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr7\tLN:159345973\n' | samtools view -b -o subset.bam
bash "$checker" alignment subset.bam ref.fa ref.fa.fai ""

printf '>chr1\nACGT\n' > tiny.fa
samtools faidx tiny.fa
samtools dict tiny.fa > tiny.dict
md5=$(awk -F '\t' '$1 == "@SQ" { for (i = 2; i <= NF; i++) if ($i ~ /^M5:/) print $i }' tiny.dict)
printf '@HD\tVN:1.6\tSO:coordinate\n@SQ\t%s\tSN:chr1\tLN:4\n' "$md5" |
  samtools view -b -o md5-first.bam
samtools view -H --no-PG md5-first.bam | grep -F $'@SQ\tM5:'
bash "$checker" alignment md5-first.bam tiny.fa tiny.fa.fai ""
printf '@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:4\tM5:00000000000000000000000000000000\n' |
  samtools view -b -o wrong-md5.bam
reject 'has M5 00000000000000000000000000000000' \
  bash "$checker" alignment wrong-md5.bam tiny.fa tiny.fa.fai tiny.dict
printf '@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:4\n' |
  samtools view -C -T tiny.fa -o tiny.cram
bash "$checker" alignment tiny.cram tiny.fa tiny.fa.fai tiny.dict
printf 'Synthetic input validation checks passed.\n'
