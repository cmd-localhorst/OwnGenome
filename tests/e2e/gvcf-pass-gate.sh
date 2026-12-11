#!/usr/bin/env bash
# Synthetic controls for the actual bcftools view commands in both callers.
# No HG002 outputs or downloaded panels are needed. Stream the fixture into
# Docker so this case also works where Docker cannot mount the checkout.
set -euo pipefail
. "$(dirname "$0")/lib.sh"

mkdir -p "${CASE_TMP}/input"
INPUT="${CASE_TMP}/input"
COMMANDS="${INPUT}/commands.tsv"
: > "$COMMANDS"
for step in 26b-ancestry-fine 44-ancient 25-prs; do
  case "$step" in
    26b-*) module=ancestry_fine ;;
    44-*) module=ancient ;;
    25-*) module='prs' ;;
  esac
  for source in "scripts/${step}.sh" "modules/local/${module}/main.nf"; do
    # Keep each view's options verbatim. Only replace its panel path, remove
    # its filename (read stdin instead), and decode Groovy's escaped quotes.
    awk -v source="$source" '
      /bcftools view .*-[T] / {
        line = $0
        sub(/^.*bcftools view /, "bcftools view ", line)
        if (line !~ /-O[uv]/) next
        mode = line ~ /-Ou/ ? "-Ou" : "-Ov"
        sub(/-T [^ ]+/, "-T sites.tsv", line)
        sub(/-O[uv].*$/, mode, line)
        if (source ~ /^modules\//) gsub(/\\"/, "\"", line)
        kind = line ~ /--trim-alt-alleles/ ? "gvcf" : "vcf"
        print source "\t" kind "\t" line
      }
    ' "${REPO}/${source}" >> "$COMMANDS"
  done
done
check_eq "all eight inline extraction branches are exercised" "$(wc -l < "$COMMANDS" | tr -d ' ')" 8

cat > "${INPUT}/ref.fa" <<'EOF'
>chr1
AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA
EOF
printf 'chr1\t100\t6\t100\t101\n' > "${INPUT}/ref.fa.fai"
for pos in 10 20 30 40 50 60 70 80 90; do
  printf 'chr1\t%s\n' "$pos"
done > "${INPUT}/sites.tsv"
cat > "${INPUT}/sample.g.vcf" <<'EOF'
##fileformat=VCFv4.2
##contig=<ID=chr1,length=100>
##FILTER=<ID=LowQual,Description="Failed variant">
##FILTER=<ID=RefCall,Description="Filtered reference call">
##INFO=<ID=END,Number=1,Type=Integer,Description="Block end">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	SYNTHETIC
chr1	10	.	A	G,<*>	40	PASS	.	GT:GQ:DP	0/1:40:30
chr1	20	.	A	G,<*>	1	LowQual	.	GT:GQ:DP	1/1:1:2
chr1	30	.	A	<*>	0	RefCall	.	GT:GQ:DP	0/0:40:30
chr1	35	.	A	<*>	.	.	END=45	GT:GQ:DP	0/0:40:30
chr1	50	.	A	G,<*>	.	.	.	GT:GQ:DP	0/1:20:10
chr1	55	.	A	<*>	.	.	END=65	GT:GQ:DP	./.:0:0
chr1	70	.	A	G,<*>	40	PASS	.	GT:GQ:DP	0/1:19:1
chr1	75	.	A	<*>	.	.	END=85	GT:GQ:DP	0/0:0:0
chr1	90	.	A	G,<*>	40	PASS	.	GT:DP	0/1:30
EOF
cat > "${INPUT}/run.sh" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
bcftools view -Oz -o sample.g.vcf.gz sample.g.vcf
bcftools index -t sample.g.vcf.gz
bcftools convert --gvcf2vcf -f ref.fa -R sites.tsv -Ob -o expanded.bcf sample.g.vcf.gz
bcftools view -e 'INFO/END>0' -Ob -o variants.bcf sample.g.vcf.gz
while IFS=$'\t' read -r source kind command; do
  input=expanded.bcf
  [ "$kind" = gvcf ] || input=variants.bcf
  printf 'RESULT\t%s\t%s\t' "$source" "$kind"
  bash -euo pipefail -c "$command" < "$input" \
    | bcftools query -f '%POS,' | tr -d '\n'
  printf '\n'
done < commands.tsv
EOF

LOG="${CASE_TMP}/extract.log"
if ! tar -C "$INPUT" -cf - . \
  | docker run --rm -i --network none --entrypoint bash "$BCFTOOLS_IMAGE" \
      -euo pipefail -c 'mkdir /w; cd /w; tar -xf -; bash run.sh' > "$LOG" 2>&1; then
  cat "$LOG"
  fail "the real bcftools extraction completed"
else
  cat "$LOG"
  while IFS=$'\t' read -r source kind _command; do
    case "$source:$kind" in
      *ancient*) expected=10,40,50, ;;
      *:gvcf) expected=10,40,50,70,80,90, ;;
      *:vcf) expected=10,50,70,90, ;;
    esac
    got=$(awk -F'\t' -v src="$source" -v k="$kind" '$1 == "RESULT" && $2 == src && $3 == k {print $4}' "$LOG")
    check_eq "$source ($kind) keeps exactly the eligible panel sites" "$got" "$expected"
  done < "$COMMANDS"
fi

# PRS and imputation now share the extraction helper. Use a separate miniature
# reference so depth, GQ, genotype and the first/last block bases are explicit.
cp "${REPO}/scripts/lib/gvcf-panel-sites.sh" "${INPUT}/"
cp "${REPO}/scripts/lib/prs-reference-alleles.awk" "${INPUT}/"
cat > "${INPUT}/calls.g.vcf" <<'EOF'
##fileformat=VCFv4.2
##contig=<ID=chr1,length=100>
##FILTER=<ID=LowQual,Description="Failed call">
##INFO=<ID=END,Number=1,Type=Integer,Description="Block end">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Minimum block depth">
##FORMAT=<ID=MED_DP,Number=1,Type=Integer,Description="Median block depth">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	SYNTHETIC
chr1	1	.	C	<*>	.	.	END=3	GT:GQ:MIN_DP	0/0:60:0
chr1	4	.	C	<*>	.	.	END=6	GT:GQ:DP:MED_DP	0/0:60:30:30
chr1	7	.	C	<*>	.	.	END=9	GT:GQ:MIN_DP	0/0:20:9
chr1	10	.	C	<*>	.	.	END=12	GT:GQ:MIN_DP	0/0:20:10
chr1	13	.	C	<*>	.	.	END=15	GT:GQ:MIN_DP	0/0:19:30
chr1	16	.	C	<*>	.	.	END=18	GT:MIN_DP	0/0:30
chr1	19	.	C	<*>	.	.	END=21	GT:GQ:MIN_DP	./.:60:30
chr1	22	.	C	T,<*>	.	PASS	.	GT:GQ:DP	0/1:19:1
chr1	23	.	C	<*>	.	.	END=24	GT:GQ:MIN_DP	0:20:10
chr1	26	.	C	<*>	.	.	.	GT:GQ:MIN_DP	0|0:20:10
chr1	27	.	C	<*>	.	LowQual	END=29	GT:GQ:MIN_DP	0/0:60:30
chr1	30	.	C	<*>	.	.	END=33	GT:GQ:MIN_DP	0/0:50:20
chr1	34	.	C	<*>	.	.	.	GT:GQ:MIN_DP:DP	0/0:50:.:30
chr1	35	.	C	<*>	.	.	.	GT:GQ:MIN_DP	1:60:30
chr1	36	.	C	<*>	.	.	.	GT:GQ:MIN_DP	0/.:60:30
EOF
awk '/^>/ {print; next} {gsub(/A/, "C"); print}' "${INPUT}/ref.fa" > "${INPUT}/ref-c.fa"
cp "${INPUT}/ref.fa.fai" "${INPUT}/ref-c.fa.fai"
awk 'BEGIN {for (i = 1; i <= 36; i++) print "chr1\t" i}' > "${INPUT}/boundaries.tsv"
cat > "${INPUT}/primary-pairs.tsv" <<'EOF'
chr1	2	C	T	1
chr1	8	T	C	1
chr1	10	C	T	1
chr1	11	CC	C	1
chr1	11	C	CC	1
chr1	12	G	A	1
chr1	22	C	A	1
chr1	23	C	T	1
chr1	26	C	T	1
chr1	30	C		1
chr1	31	G		1
chr1	31	C	CA	1
chr1	32	A	T	1
chr1	32	CG	C	1
chr1	33	G	A	0
chr1	33	C	CT	0
chr1	33	G	GT	1
EOF
cat > "${INPUT}/extra-pairs.tsv" <<'EOF'
chr1	10	C	T	0
chr1	10	C	A	1
chr1	10	C	G	1
chr1	12	C	A	1
EOF

# The reference is all C. The pairs at 11 match a reference deletion
# in either orientation, while the longer alleles at 31 and 32 do not.
awk '!/^>/ {sequence=sequence $0}
     END {for (p in probes) print "chr1:" p "-" (p+1) "\t" substr(sequence,p,2)}
     BEGIN {probes[11]; probes[31]; probes[32]; probes[33]}' \
  "${INPUT}/ref-c.fa" > "${INPUT}/reference-windows.tsv"
GATE_LOG="${CASE_TMP}/reference-blocks.log"
# shellcheck disable=SC2016  # variables in the command belong to the container
if ! tar -C "$INPUT" -cf - . \
  | docker run --rm -i --network none --entrypoint bash "$BCFTOOLS_IMAGE" -euo pipefail -c '
      mkdir /w; cd /w; tar -xf -
      bcftools view -Oz -o calls.g.vcf.gz calls.g.vcf
      bcftools index -t calls.g.vcf.gz
      bash gvcf-panel-sites.sh ref-c.fa boundaries.tsv calls.g.vcf.gz > eligible.vcf
      positions=$(bcftools query -f "%POS\n" eligible.vcf | paste -sd , -)
      printf "POS\t%s\n" "$positions"
      LC_ALL=C sort -u -k1,1 -k2,2n -k5,5 -k3,3 -k4,4 primary-pairs.tsv extra-pairs.tsv > all-pairs.tsv
      awk -v pairs=primary-pairs.tsv -v reference_windows=reference-windows.tsv -f prs-reference-alleles.awk eligible.vcf | sed "s/^/RAW\t/"
      awk -v pairs=all-pairs.tsv -v reference_windows=reference-windows.tsv -v with_panel=1 -f prs-reference-alleles.awk eligible.vcf | sed "s/^/PANEL\t/"
    ' > "$GATE_LOG" 2>&1; then
  cat "$GATE_LOG"
  fail "shared PRS and imputation site extraction completed"
else
  check_eq "reference blocks meet both floors, including their endpoints" \
    "$(awk -F'\t' '$1 == "POS" {print $2}' "$GATE_LOG")" '10,11,12,22,23,24,26,30,31,32,33'
  for target in RAW PANEL; do
    awk -F'\t' -v target="$target" '$1 == target {sub(/^[^\t]*\t/, ""); print}' "$GATE_LOG" > "${INPUT}/${target}.vcf"
  done
  formats() { awk -F'\t' '!/^#/ {print $2 ":" $4 ":" $5 ":" $10}' "$1" | paste -sd, -; }
  check_eq "forward and flipped pairs, a real variant, phased and haploid calls, a REF-only match, and forward and reverse insertion pairs" \
    "$(formats "${INPUT}/RAW.vcf")" '10:C:T:0/0,12:C:T:0/0,22:C:T:0/1:19:1,23:C:T:0,26:C:T:0|0,30:C:.:0/0:50:20,31:C:CA:0/0,32:C:CG:0/0,33:C:CT:0/0'
  check_eq "panel pair survives competition and a mismatched panel REF cannot seed a variant" \
    "$(formats "${INPUT}/PANEL.vcf")" '10:C:T:0/0,10:C:A:0/0,10:C:G:0/0,12:C:A:0/0,12:C:T:0/0,22:C:T:0/1:19:1,23:C:T:0,26:C:T:0|0,31:C:CA:0/0,32:C:CG:0/0,33:C:CT:0/0'

  PLINK_LOG="${CASE_TMP}/competition.log"
  # shellcheck disable=SC2016  # variables in the command belong to the container
  if ! tar -C "$INPUT" -cf - RAW.vcf PANEL.vcf \
    | docker run --rm -i --network none --entrypoint bash "$PLINK2_IMAGE" -euo pipefail -c '
        mkdir /w; cd /w; tar -xf -
        printf "1:10:C:T\tC\t0.4\n" > score.tsv
        for target in RAW PANEL; do
          # Same limits and ID template as pgsc_calc v2.3.0 PLINK2_VCF.
          plink2 --vcf "$target.vcf" --set-all-var-ids "@:#:\$r:\$a" \
            --max-alleles 2 --new-id-max-allele-len 100 missing --make-pgen --out t >&2
          plink2 --pfile t --score score.tsv 1 2 3 no-mean-imputation cols=+scoresums \
            --out score >&2
          awk -v target="$target" "NR == 2 {print target, \$NF}" score.sscore
        done' > "$PLINK_LOG" 2>&1; then
    cat "$PLINK_LOG"
    fail "pinned PLINK2 scores the exact allele pair"
  else
    for target in RAW PANEL; do
      check_eq "$target retains two copies of the effect allele at weight 0.4" \
        "$(awk -v target="$target" '$1 == target {print $2 + 0}' "$PLINK_LOG")" 0.8
    done
  fi
fi
finish
