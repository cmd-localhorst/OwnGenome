# Ancestry engine benchmark

Step 26b uses OwnGenome's two-level painter in place of the academic-only RFMix. In base-pair accuracy on the committed seeds, og scored higher than RFMix on unadmixed genomes (S0, 0.9981 vs 0.9927) and on S3 (0.7227 vs 0.6267) and S4 (0.7817 vs 0.6622). og was slightly behind on recent two-way admixture (S1, 0.9614 vs 0.9657) and behind on recent three-way admixture (S2, 0.8764 vs 0.8983). For the recent mixes (S1 and S2), painting the three benchmark chromosomes took about 20 seconds per genome and peaked at about 200 MB for og, compared with about 47 minutes and 1.3 GB for RFMix. On a whole genome, og took 28 to 84 seconds and peaked at about 650 MiB. Improving recent three-way admixture is a follow-up for 1.1. On five new genomes per scenario, RFMix painted the unadmixed genomes better than og ([New seeds and the evidence weight](#new-seeds-and-the-evidence-weight)).

## Results with the same references

Both painters used the same phased inputs and the same 816 public references after hold-out, from a panel capped at 200 people per continental group. Each row pools five simulated genomes across chromosomes 9, 15, and 21.

| Scenario | og accuracy | RFMix accuracy | og dosage R² | RFMix dosage R² | og seconds | RFMix seconds | og peak MiB | RFMix peak MiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| S0 | 0.9981 | 0.9927 | 0.9988 | 0.9954 | 14 | 2663 | 140 | 1280 |
| S1 | 0.9614 | 0.9657 | 0.9704 | 0.9738 | 17 | 2850 | 207 | 1287 |
| S2 | 0.8764 | 0.8983 | 0.8829 | 0.9004 | 22 | 2779 | 216 | 1309 |
| S3 | 0.7227 | 0.6267 | 0.7469 | 0.6618 | 15 | 2123 | 182 | 1272 |
| S4 | 0.7817 | 0.6622 | 0.8049 | 0.6899 | 9 | 2880 | 206 | 1280 |

Accuracy is the fraction of bases where both ancestry copies are correct in either order. Dosage R² is the squared correlation of predicted and true copy counts, pooled over bases and groups. Time is the mean wall time per simulated genome for painting. Memory is the highest container peak among the five genomes. On a 4-CPU Linux host, og took 9 to 22 seconds and 140 to 216 MiB. RFMix took 35 to 48 minutes and 1,272 to 1,309 MiB. These measurements cover the three benchmark chromosomes.

| Scenario | Ancestry used to simulate each genome | T |
|---|---|---:|
| S0 | 100% one group, one genome for each of AFR, WEA, CSA, EAS, and AMR | 0 |
| S1 | 80% AFR, 20% WEA | 6 |
| S2 | 50% WEA, 40% AMR, 10% AFR | 12 |
| S3 | 50% WEA, 50% CSA | 20 |
| S4 | 50% EAS, 50% WEA | 50 |

T is the ancestry switch rate used by the simulator, in events per Morgan. It roughly tracks generations since admixture. The groups are African (AFR), West Eurasian (WEA), Central and South Asian (CSA), East Asian (EAS), and Native American (AMR).

| Scenario | Haplotype accuracy (og / RFMix) | Stretches per genome (truth / og / RFMix) | Missed breakpoints (og / RFMix / true) | False breakpoints (og / RFMix) | Fitted T (og) | Fraction mean absolute error (og / ADMIXTURE) |
|---|---:|---:|---:|---:|---:|---:|
| S0 | 0.9990 / 0.9964 | 6 / 6 / 7 | 0 / 0 / 0 | 4 / 5 | 10.3 | 0.001 / 0.001 |
| S1 | 0.9185 / 0.9230 | 23 / 43 / 29 | 19 / 25 / 87 | 102 / 21 | 14.9 | 0.010 / 0.010 |
| S2 | 0.7578 / 0.7843 | 60 / 79 / 58 | 54 / 88 / 273 | 136 / 56 | 18.8 | 0.030 / 0.030 |
| S3 | 0.7258 / 0.7184 | 73 / 56 / 22 | 215 / 294 / 338 | 130 / 37 | 16.1 | 0.008 / 0.008 |
| S4 | 0.7380 / 0.7185 | 189 / 125 / 49 | 309 / 630 / 918 | 112 / 29 | 34.2 | 0.016 / 0.016 |

Haplotype accuracy uses the better of the two phase alignments on each chromosome. Breakpoints count changes in the pair of groups. A true breakpoint is missed when no call is within 1 cM. A called breakpoint is false when no true one is within 1 cM. In S2, og missed fewer true switches but called more false switches. The continental fractions from og and ADMIXTURE `-P` had the same mean absolute error to three decimal places in all five scenarios.

## Simulation and hold-outs

The benchmark starts from a gnomAD HGDP + 1000 Genomes panel installed with `scripts/setup.sh --ancestry-fine-panel`. The earlier hold-out rule chose people whose population labels alone did not justify calling the S0 truth unadmixed. The revised benchmark uses a fixed list of 19 painting references. Each has a projected own-group fraction of at least 0.99 against the full-panel frequencies, with four people per group except for three Karitiana and Surui references for AMR. Restricting AMR to those populations avoids using people whose own-group score is inflated when the panel's AMR frequencies are dominated by Maya references.

The benchmark removes the held-out people from the phasing panel, the painting map, and the allele frequency model. Simulated genomes copy haplotypes only from the held-out people, with fixed seeds. The benchmark phases the same genome once with Beagle and sends those phased genotypes to both painters. It compares og projection with ADMIXTURE `-P` at 10,567 model SNVs, with bootstrap disabled.

## Regression check

Run the benchmark with the default chromosomes and five genomes per scenario.

```bash
THREADS=4 OG=<og-linux-binary> tests/bench/ancestry-engines.sh <panel_dir> <work_dir>
```

The gate applies to the benchmark panel and model at the default chromosome list, genome count, scenario list, and thread count. It allows a decrease of at most 0.01 from the committed og accuracy and dosage R² in each scenario. S0 also requires accuracy of at least 0.98. Other configurations print `floors not applicable, ungated run` and report scores for both engines. Use a fresh work directory when you change the panel, binary, or chromosomes. Reusing a work directory keeps finished runs and scores their outputs again.

The measured run passed all five rows. With `BENCH_SHIFT=1`, scoring advances each og label by one group and every row fails. A second control rotated only og's two labels on chromosome 9 of one S3 genome. S3 failed the gate while the other four rows passed.

The gate checks og's code against the committed seeds. It does not bound og's accuracy on other genomes. On new seeds, og scored below three of its rows ([New seeds and the evidence weight](#new-seeds-and-the-evidence-weight)).

## Exploratory run with 400 references per group

Repainting the same phased inputs with og at a cap of 400 raised S2 accuracy from 0.8764 to 0.9060 and dosage R² from 0.8829 to 0.9081. S4 accuracy rose from 0.7817 to 0.8070 while dosage R² fell from 0.8049 to 0.7822. The exploratory run changed og's reference count alone. The equal-reference table and gate use the shipping cap of 200 for both engines.

## New seeds and the evidence weight

The painter weights its local evidence by 0.2 (`LAMBDA` in `rust/crates/og-admix/src/paint/split.rs`), a value chosen on the 25 genomes above. To test that weight on genomes it was not chosen on, we simulated five new genomes per scenario. The benchmark's seed is the scenario number times 100 plus the genome number. The new genomes are numbers 6 to 10, so their seeds are 6 to 10, 106 to 110, 206 to 210, 306 to 310 and 406 to 410. Everything else was the same: the panel, the 19 hold-outs, the model, the painting map of 816 references, Beagle and the scoring. We also painted both seed sets with weights of 0.1, 0.15, 0.25 and 0.3. Painted again with weight 0.2, the committed seeds gave the committed numbers exactly.

og base-pair accuracy, five genomes per scenario pooled:

| Weight | Seeds | S0 | S1 | S2 | S3 | S4 |
|---|---|---:|---:|---:|---:|---:|
| 0.1 | committed | 0.9978 | 0.9690 | 0.8620 | 0.6700 | 0.7394 |
| 0.1 | new | 0.9991 | 0.9612 | 0.8467 | 0.6648 | 0.7486 |
| 0.15 | committed | 0.9979 | 0.9689 | 0.8741 | 0.7098 | 0.7802 |
| 0.15 | new | 0.9746 | 0.9623 | 0.8583 | 0.7008 | 0.7917 |
| 0.2 | committed | 0.9981 | 0.9614 | 0.8764 | 0.7227 | 0.7817 |
| 0.2 | new | 0.9718 | 0.9453 | 0.8660 | 0.7137 | 0.8126 |
| 0.25 | committed | 0.9790 | 0.9610 | 0.8940 | 0.7372 | 0.7970 |
| 0.25 | new | 0.9713 | 0.9431 | 0.8739 | 0.7154 | 0.8284 |
| 0.3 | committed | 0.9563 | 0.9613 | 0.8956 | 0.7393 | 0.8027 |
| 0.3 | new | 0.9714 | 0.9476 | 0.8767 | 0.7254 | 0.8382 |

At weight 0.2 on the new seeds, og's dosage R² was 0.9824, 0.9579, 0.8758, 0.7503 and 0.8232 in S0 to S4.

- A lower weight calls fewer false breakpoints, so it paints unadmixed genomes and recent two-way mixes (S0 and S1) better. A higher weight finds more true breakpoints, so it paints the mixes with more switches (S2 to S4) better. On both seed sets, 0.2 lies between the two.
- None of the five weights tested (0.1, 0.15, 0.2, 0.25 and 0.3) passes every row of the gate on the new seeds. Only 0.1 keeps S0 at 0.98 or more, and it is 0.02 to 0.06 below weight 0.2 in S2 to S4. The painter keeps 0.2.
- At 0.2, the new seeds scored below the gate in three rows: S0 (accuracy 0.9718, floor 0.98), S1 (accuracy 0.9453 against 0.9514, dosage R² 0.9579 against 0.9604) and S2 (accuracy 0.8660 against 0.8664). Two sets of five genomes differed by up to 0.03 in one scenario.
- The S0 drop comes from one genome, the Native American one (seed 10). At weight 0.2, og painted one of its two copies East Asian on 13% of its bases on the three chromosomes, and the genome scored 0.8723. RFMix painted all five new S0 genomes without an error (1.0000), where og at 0.2 scored 0.9718. On the committed seeds, og scored higher than RFMix in S0 (0.9981 against 0.9927). Over both seed sets, RFMix scored 0.996 and og 0.985 on unadmixed genomes.

The same five new S0 genomes, simulated on all 22 autosomes and phased by Beagle, scored 0.9939 at weight 0.2 and 0.9988 at 0.1. Over the whole genome, the Native American genome scored 0.9756 at 0.2 and 0.9941 at 0.1. One whole genome each of S1 to S4 showed the same pattern. At weights 0.1, 0.2 and 0.3, they scored 0.9805, 0.9813 and 0.9781 in S1, 0.8946, 0.9287 and 0.9343 in S2, 0.6826, 0.7361 and 0.7514 in S3, and 0.7701, 0.8325 and 0.8528 in S4. The nine whole-genome paintings at weight 0.2, one per genome, took 28 to 84 seconds on 4 threads, on a shared host, and peaked at 628 to 640 MiB of resident memory.
