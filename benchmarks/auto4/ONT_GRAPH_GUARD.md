# ONT tip pruning and recovery of supported alternatives

## Identify the loss

On the 1,200-read ONT synthetic pilot, the cached `--max-od-ec 0.09 -k31`
run emitted 3,520 distinct truth markers in the early graph and 396 in
ordinary `r_utg`. Of the 3,124 markers absent from `r_utg`, 3,018 occurred
on at least three original reads from their true homolog. For 2,710 markers,
at least three such reads also contained a lost marker from that homolog on
both sides, 300–2,000 bp away. Truth labels were used for this benchmark
assessment only.

A checkpoint build reproduced the six original GFA outputs byte for byte.
The marker count stayed at 3,520 after transitive reduction and the initial
weak-arc cut. Successive calls to `asg_arc_cut_tips` reduced it to 386 before
sequence polishing. Other cuts can make paths into tips. The snapshots locate
their immediate removal at tip clipping. Polishing changed the count from
386 to 396 with eight markers lost and eighteen gained.

## Recover alternatives on the same inputs

Keep the standard graph and run a second graph-cleaning pass with a matching
input, correcting binary, assembly options and copied correction and overlap
caches. Use distinct output prefixes. For example, with the three cache files
from an existing run, use the following commands. The flags below are for the
synthetic 0.09 run and should match the existing caches.

```bash
BASE_PREFIX=/path/to/existing/run
HIFIASM=/path/to/hifiasm
READS=/path/to/original.fastq.gz
for suffix in ec.bin ovlp.source.bin ovlp.reverse.bin; do
  cp "$BASE_PREFIX.$suffix" "tips-2.$suffix"
done
"$HIFIASM" --ont --max-od-ec 0.09 -k31 --n-hap 4 -f0 -t2 -n2 \
  -o tips-2 "$READS" 2> tips-2.log
grep -F 'loaded corrected reads and overlaps from disk' tips-2.log
python3 experimental/ont_graph_guard.py \
  --baseline-gfa "$BASE_PREFIX.bp.r_utg.gfa" \
  --candidate-gfa tips-2.bp.r_utg.gfa \
  --reads "$READS" --output-dir graph-guard
```

The guard keeps only parts of alternative unitigs corroborated by original
reads. It reports the accepted added sequence separately and appends the same
segments to a copy of the usual cleaned graph. All original graph bytes form
the prefix of the guarded file. Every added segment has zero links. See the
[algorithm and settings](../../experimental/README.md#retain-ont-alternatives-after-tip-pruning).

## Measured effects

All runs below use the same synthetic input and truth panel of 4,697 31-mers.
The variants 0.08, 0.09 and 0.10 are different correction thresholds on those
same reads. The other rows are candidate graph variants for 0.09. Counts are
distinct markers in each graph. Added sequence is the sum of compact supported
fragments, which are kept as alternatives.

| Correction threshold and candidate | Standard `r_utg` markers | Candidate markers | Guarded markers | Added segments | Added bp |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0.08, `-n2` | 126 | 732 | 273 | 9 | 21,216 |
| 0.09, `-n2` | 396 | 710 | 558 | 8 | 25,763 |
| 0.10, `-n2` | 310 | 1,245 | 670 | 15 | 48,532 |
| 0.09, `-n1` | 396 | 1,900 | 954 | 20 | 73,787 |
| 0.09, `-n0` | 396 | 3,619 | 789 | 29 | 74,883 |
| 0.09, early `--prt-raw` graph | 396 | 3,520 | 613 | 19 | 29,090 |

For 0.09 with `-n2`, all 162 added markers were present in the early graph
and missing from the ordinary `r_utg`. With `-n1`, 543 of the 3,124 lost
markers were recovered and 15 additional markers came from the candidate
sequence. The retained markers of `chr2_h2` increased from 3 to 211 and those
of `chr2_h4` from 4 to 144. The alternative-segment set had 17 neighbor-pair
homolog changes among 553 informative same-chromosome marker pairs. The
strict flank-based audit detected no supported-size internal phase-switch
candidate in the rescued segments. This is a thresholded local check of the
added sequence. Phase switches in the original graph and ambiguous exact
marker hits remain part of the assembly evidence.

In a separate minimap2 `map-ont` check, at least three reported supporting
raw reads aligned over at least 95% of the fragment at 90% or higher identity
in all 8 fragments from the 0.09 `-n2` graph and 19 of 20 fragments from the
0.09 `-n1` graph. For `-n1`, 18 of 20 fragments had at least three reported
supporting reads from the homolog with the most exact truth markers in that
fragment. The remaining fragments need more evidence for haplotype assignment.

The unit test checks preservation of the baseline bytes, independent forward
and reverse support, deduplication of read IDs, and a mosaic input with no
molecule spanning the proposed connection. The six measured guarded graphs
added no edges. The results characterize this synthetic pilot and do not
measure recovery on a real SUP library.
