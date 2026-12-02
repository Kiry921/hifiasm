# Synthetic autotetraploid baseline

This benchmark compares the same hifiasm build and HiFi reads with and without synthetic Hi-C. It measures the behavior of hifiasm 0.25.0-r726 (`ec9a8b2`) before changes to the phasing algorithm.

## Reproduce

Run from this directory with Python 3.10+ and set `HIFIASM` to the compiled upstream binary. `auto4_inputs` must be a new directory. Separate output prefixes keep the runs from sharing cached intermediates.

```bash
HIFIASM=/absolute/path/to/hifiasm
python3 make_auto4_fixture.py auto4_inputs --seed 1907
mkdir -p baseline

"$HIFIASM" -t 2 -f 0 --n-hap 4 -o baseline/nohic \
  auto4_inputs/hifi.fa 2> baseline/nohic.log

"$HIFIASM" -t 2 -f 0 --n-hap 4 -o baseline/hic \
  --h1 auto4_inputs/hic_R1.fq --h2 auto4_inputs/hic_R2.fq \
  auto4_inputs/hifi.fa 2> baseline/hic.log

python3 score_auto4_gfa.py auto4_inputs/truth_markers.tsv \
  baseline/{nohic,hic}*.p_ctg.gfa > baseline/markers.tsv
```

The truth has two chromosome groups, four homologs per group and 84,000 bp per homolog, for 672,000 bp in total. Within each group, 15,000 bp are identical across all four homologs and 9,000 bp are identical in homologs 1 and 2. The inputs have 2,016 error-free HiFi reads at about 24× per copy and 12,800 synthetic Hi-C pairs of 150 nt per end. Hi-C pairs are from the same homolog and include contacts across the four-way shared interval. The simulation omits mapping errors introduced by sequencing errors, trans contacts, and restriction-site and coverage biases seen in real libraries.

## Observed upstream result

| Inputs | GFA haplotype outputs | Bases per output in order | Wall time | Peak RSS |
| --- | ---: | --- | ---: | ---: |
| HiFi | 2 | 256,927, 155,468 | 38.729 s | 0.123 GB |
| HiFi + Hi-C | 4 | 84,000, 168,000, 323,334, 544,645 | 39.614 s | 0.123 GB |

The four Hi-C outputs contain 1,119,979 bp in total, counting every occurrence of each sequence in each output. The 672,000-bp truth counts each homolog once. The total output length is therefore a measure of output size and includes both expected copies of shared sequence and any redundant output. The haplotype-specific `chr1_h1` markers occur in both `hap1` and `hap2`, while `chr1_h3` markers occur only in `hap4`. These assignments and the output sizes show why the number of files alone is insufficient to evaluate the partition.

The scorer uses 4,697 canonical 31-mers, each observed once across the eight truth homologs. `unique_truth_markers` counts distinct truth markers observed in each GFA. Each `chr*_h*_markers` column counts marker occurrences in that file. `homolog_changes` counts adjacent matched markers from the same truth chromosome group but different homologs within one GFA `S` sequence. Its denominator is `adjacent_pairs_same_chr`, the count of adjacent matched markers from the same group within a single sequence. `chromosome_changes` counts adjacent matched markers from different truth chromosome groups in a sequence. Adjacent pairs exclude all transitions between separate `S` records. The sequences in the four Hi-C `p_ctg` outputs had zero within-sequence homolog changes. Duplicate assignments across output files and phase continuity between separate contigs require separate measurements.
