# ONT-only auto4 pilot

The reference has eight 84,000-base homologs and 4,697 single-copy canonical
31-mer markers. The ONT-like run uses 1,200 simulated long reads. Their source
fragments range from 7 to 17 kb with 21.19–22.06× template depth per homolog.
Substitutions, single-base insertions and single-base deletions have a combined
event probability of 4.1%. The simulation lacks real ONT error contexts and
does not represent a production accuracy estimate.

## Reproduce

Use the hifiasm 0.25.0-r726 executable from `fixes/0.25.0` as `BASE` and the
executable from `fixes/ont` as `ONT`. Set both to absolute paths. On the eimb2
host both binaries were built with `make -j 4 CPPFLAGS="-include linux/types.h"`.
Run the following from the source directory with fresh output prefixes.

```bash
python3 benchmarks/auto4/make_auto4_fixture.py ont_inputs --seed 1907
python3 benchmarks/auto4/make_ont_reads.py ont_inputs/truth.fa \
  ont_inputs/reads.fq.gz --seed 4821 > ont_input.tsv
"$BASE" --ont --n-hap 4 -f 0 -t 2 -o ont-base ont_inputs/reads.fq.gz 2> ont-base.log
"$ONT" --ont --n-hap 4 -f 0 -t 2 -o ont-guard ont_inputs/reads.fq.gz 2> ont-guard.log
"$ONT" --ont -k31 --n-hap 4 -f 0 -t 2 \
  -o ont-k31-preset ont_inputs/reads.fq.gz 2> ont-k31-preset.log
for cutoff in 08 09 10; do
  "$ONT" --max-od-ec "0.$cutoff" --ont -k31 --n-hap 4 -f 0 -t 2 \
    -o "ont-k31-od$cutoff" ont_inputs/reads.fq.gz 2> "ont-k31-od$cutoff.log"
done
python3 benchmarks/auto4/score_auto4_gfa.py ont_inputs/truth_markers.tsv \
  ont-{base,guard,k31-preset,k31-od08,k31-od09,k31-od10}.bp.p_utg.gfa > ont_scores.tsv
python3 experimental/auto4.py --gfa ont-k31-od10.bp.p_utg.gfa \
  --reads ont_inputs/reads.fq.gz --output-dir ont-phases
python3 benchmarks/auto4/auto4_ont_fixture.py \
  run experimental/auto4.py --work-dir auto4-test
```

The ONT `-k31` runs were measured on the option-order fix with a detected
coverage peak. The missing-peak guard preserves the cutoff for that case.

## Assembly pilot results

| Setting | Final read overlaps | Reads flagged as chimeric, out of 1,200 | Processed graph, segments / bp | Recovered truth markers, out of 4,697 |
| --- | ---: | ---: | ---: | ---: |
| 0.25.0-r726, `-k51`, ONT preset | 0 | 1,200 | 0 / 0 | 0 |
| Missing-peak guard, `-k51`, ONT preset | 10,159 | 1,116 | 1 / 15,532 | 3 |
| `-k31`, ONT preset | 18,463 | 1,065 | 0 / 0 | 0 |
| `-k31`, explicit `--max-od-ec 0.08` | 70,643 | 561 | 2 / 50,999 | 126 |
| `-k31`, explicit `--max-od-ec 0.09` | 85,394 | 414 | 10 / 190,572 | 396 |
| `-k31`, explicit `--max-od-ec 0.10` | 93,604 | 363 | 10 / 181,440 | 310 |

The original default masked all 9,674,175 distinct minimizers after computing
a negative cutoff. The guard keeps the coverage estimate unknown and masks
only saturated counts in the initial filter. The less restrictive test with
`-k31` retained more sequence, but 212 of 499 adjacent within-segment marker
pairs from the same chromosome group changed truth homolog. There were no
four-path bubbles in its raw or processed graph. The 0.09 run preserved more
markers than 0.10, with 189 homolog changes across 568 eligible within-segment
marker pairs and no eligible four-path bubbles. At 0.08 there were 18 changes
across 124 pairs and no eligible bubbles. The marker-transition counts show
allelic mixing in this fixture. They do not establish a general ONT setting.

## Targeted phase cases

All ten known-graph cases passed on eimb2 with seeds 1907 and 90210. They
exercise bridges, an
unbridged gap, equally supported permutations, uneven coverage, duplicate
read IDs, three chained bubbles with some multi-segment alleles, a three-path
collapsed block, conflicting vote matrices and equivalent GFA strand encoding.
The three-bubble case recovered
four expected paths in one phase set using 64 distinct simulated molecules.
Each of its two links had 32 votes on the best permutation, 16 on the next
and at least eight on every selected pair. No individual read spanned all
three bubbles. A pairing with 12 votes versus 11 per allele is rejected even
when its total score is higher. Reverse-complementing stored graph segments
and flipping their incident edge signs preserves assignments and support.
