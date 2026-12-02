# Local recovery of four ONT alleles

The old topology scan found zero simple four-branch bubbles in both the early
and cleaned graphs of two end-to-end ONT simulations. The raw graphs contain
oriented nodes with four successors amid more complex topology. In the first
cleaned graph, the only branching degrees were two and five.

`experimental/auto4_recover.py` uses each selected unitig as a local coordinate
system. It aligns the original reads with minimap2 `map-ont` and uses the short
`cs` tag to extract aligned bases. By default a read must span the 3,000-base
window and 128 bases outside it on both ends. Alignments with competing
placements, less than 85% identity, or a gap longer than 100 bases in that
interval are excluded. Read profiles are compared at recurrent SNPs. A
supported group must have at least four distinct original read IDs. Four
groups must account for at least 80% of the accepted alignments and differ
pairwise at six or more SNPs, including at least two in each half. Consensus
calls can include supported small indels. Adjacent windows use the existing
permutation test with at least four spanning original reads per pair.

## End-to-end results on eimb2

Both fixtures have two 84 kb chromosome groups with four known homologs each.
The ONT simulator generated 1,200 reads per fixture at a 4.1% mixed-error event
rate and about 21–22× template depth per homolog. Recovery used hifiasm
0.25.0-r726 from `fixes/ont` and minimap2 2.31-r1302. Only synthetic truth
scoring uses the known homolog sequences and read origins.

| Genome seed / read seed and graph | Windows with four true homologs | Distinct truth span with four homologs | Correct allele joins | Longest phase set |
| --- | ---: | ---: | ---: | ---: |
| 1907 / 4821, ordinary `r_utg` | 29 / 29 | 33,867 bp | 60 / 60 | 15 kb |
| 1907 / 4821, `r_utg` plus graph-guard segments from a `-n1` candidate | 42 / 42 | 59,227 bp | 76 / 76 | 15 kb |
| 90210 / 72601, ordinary `r_utg` | 136 / 136 | 48,383 bp | 200 / 200 | 12 kb |

The truth span is the union of intervals confirmed on all four homologs,
counted once per chromosome group. Multiple unitigs can cover the same region.
The nominal phase length is the number of 3 kb windows joined along one
unitig. The truth scorer compares each consensus against the eight homologs,
and checks the origin, orientation and coordinate continuity of each emitted
edge. It found zero foreign exact 31-mer hits in the called alleles and zero
wrong-homolog reads among 683, 838 and 1,999 accepted bridge votes,
respectively. The minimum truth alignment identities were 100.00%, 99.87%
and 99.97% in these simulations.

In the first fixture, 3,124 markers seen in the early graph disappeared in
ordinary `r_utg`. The new phase sequences restore 696 of them when using
ordinary `r_utg` as the anchor and 1,417 when also using the graph-guard
segments as anchors. The latter run adds 1,718 distinct exact markers absent
from ordinary `r_utg`, including markers absent from the early graph. These
are counts from the recovered phase sequences.

An artificial anchor joining `chr1_h1[10000:16128]` to
`chr2_h1[10000:16128]` retained the outside windows and rejected both
windows flanking the seam. It emitted zero edges across the seam. The intact
`chr1_h1[10000:22256]` anchor retained all four windows and phased the three
boundaries. Five regression tests also cover three distinct copies with
shared dosage, five read-supported groups, order and strand handling, and
insufficient bridge support.

The evidence covers high-divergence local regions of this simulator. Long
identical stretches, real ONT SUP error patterns and repeat-rich libraries
need separate validation. The prototype emits a local phase graph over
supported windows. It uses no links between distinct input unitigs. The
source graph can supply several anchors from the same locus.

## Reproduce the ordinary-graph runs

Set `ONT` to the absolute path of the experimental hifiasm executable, and
put minimap2 on the command path. Use fresh output names.

```bash
for genome_seed in 1907 90210; do
  run="recovery-$genome_seed"
  read_seed=4821
  threads=2
  if [ "$genome_seed" = 90210 ]; then
    read_seed=72601
    threads=4
  fi
  python3 benchmarks/auto4/make_auto4_fixture.py "$run" --seed "$genome_seed"
  python3 benchmarks/auto4/make_ont_reads.py "$run/truth.fa" \
    "$run/reads.fq.gz" --seed "$read_seed" > "$run/input.tsv"
  "$ONT" --ont --max-od-ec 0.09 -k31 --n-hap 4 -f0 -t "$threads" --prt-raw \
    -o "$run/ont" "$run/reads.fq.gz" 2> "$run/ont.log"
  gfa="$run/ont.bp.r_utg.gfa"
  mapfile -t segments < <(awk -F '\t' '$1=="S" && length($3)>=3256 {print "--segment\n" $2}' "$gfa")
  python3 experimental/auto4_recover.py --gfa "$gfa" --reads "$run/reads.fq.gz" \
    "${segments[@]}" --output-dir "$run/local"
  python3 benchmarks/auto4/score_auto4_recovery.py \
    --recovery "$run/local" --baseline "$gfa" --early "$run/ont.bp.raw.r_utg.gfa" \
    --truth "$run/truth.fa" --markers "$run/truth_markers.tsv" > "$run/truth.json"
done
python3 benchmarks/auto4/test_auto4_recover.py
```

To run the graph-guard variant, follow the [tip-pruning recipe](ONT_GRAPH_GUARD.md)
with `-n1` using the 1907 correction and overlap cache. Repeat recovery with
`guarded.r_utg.gfa` as the input graph and the segment list extracted from it.
Keep the ordinary `r_utg` as the score baseline.
