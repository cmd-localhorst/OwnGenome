# Step 49 contamination resources

The contamination case reads these public GATK resource slices and verifies them
against `SHA256SUMS` before it generates any reads. Step 49 receives BGZF and Tabix
copies of the slices.

- `small_exac_common_3.hg38.vcf` contains 64 biallelic SNPs from each of
  chr20:1-30 Mb and chr22:16-40 Mb. In each window, take sites at least 401 bp
  apart with `0.05 <= AF < 0.20`. The source VCF matches its SHA-256 pin.
- `af-only-gnomad.hg38.vcf` contains the first biallelic SNP in the ASXL1 coding
  windows with `0.15 <= AF <= 0.45`. The source object is Google Cloud Storage
  generation `1503507110526458`. Its index matches the SHA-256 pin. The coding
  windows come from the Ensembl 116 MANE Select annotation with 10 bp padding.

The VCFs retain the public alleles and frequencies. The case generates all read
sequences from the public reference and plants the contaminant itself.
[Data sources](../../../../assets/data-sources.tsv) and
[source URLs and SHA-256 pins](../../../../versions.env).
