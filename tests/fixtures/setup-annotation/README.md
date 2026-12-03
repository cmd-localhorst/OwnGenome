# Annotation setup slices

Two public slices for `rust/crates/og-setup/tests/annotation.rs`, which runs
og's readers and setup.sh's awk programs over them and compares the rows.

- `gnomad.v4.1.sv.sites.40-records.vcf`: 40 records of gnomAD-SV v4.1's
  sites file (CC0 1.0), in file order. Each INFO keeps END, SVTYPE, SVLEN, AN,
  AC, AF, N_HOMALT, AN_afr, AF_afr, N_HOMALT_afr, AF_XX and the first flag;
  every other key is cut. The records hold an AF of exactly 0.001 and just
  under it, an N_HOMALT of 5 and of 4, AFs in exponent form, non-PASS
  records, and BND, CNV, CPX and CTX records. No PASS record of the release
  has an AN near 1000; the test holds made-up records for that threshold.
- `MANE.GRCh38.v1.5.summary.30-lines.txt`: the header and 29 rows of NCBI's
  MANE v1.5 summary (public domain): 27 MANE Select rows, two of them NR_
  transcripts, and two MANE Plus Clinical rows.
