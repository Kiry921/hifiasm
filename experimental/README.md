# Auto4 phasing from long reads

`auto4.py` estimates local phase for an autotetraploid from a sequence-bearing
GFA1 graph and long reads in FASTA or FASTQ, including gzip files. It uses no
proximity-ligation input. Use a small graph or a region of interest for this
Python prototype.

## Run

```bash
python3 experimental/auto4.py \
  --gfa sample.bp.p_utg.gfa --reads reads.ont.fastq.gz \
  --output-dir auto4-run

python3 benchmarks/auto4/auto4_ont_fixture.py \
  run experimental/auto4.py --work-dir auto4-test
```

Start with `p_utg.gfa` and compare the number of recognizable bubbles and the
truth-marker yield with `r_utg.gfa` when both files are available. Both output
directories above must be new.

## Evidence and outputs

- Scan both graph orientations for four disjoint linear branches with a common
  entrance and exit. Group neighboring bubbles through unbranched graph paths.
- Sample graph k-mers by canonical code and remove markers that occur more
  than once in the graph. Use ordered, strand-consistent, nonoverlapping markers to assign each read to
  an allele within a bubble. Count each informative read ID once. Input split
  from a single molecule should be deduplicated by original molecule upstream.
- Count adjacent-bubble votes from the same long read in the expected order
  and orientation. Evaluate all 24 permutations of the four labels. Require
  a score lead and a minimum number of reads for each selected pair. Each pair
  must have at least 60% of the votes when compared with its strongest row or
  column competitor.
  An uncertain link starts a new phase set.
- `paths.tsv` reports the oriented allele paths and supporting read counts.
  `allele_index` indexes the rows and columns in `links.tsv`, whose vote matrix
  is written in row-major order. `path_status=topology_only` identifies paths
  with fewer than `--min-reads` supporting reads. `summary.json` reports graph size, candidate
  bubbles, phase sets and whether an informative marker index allowed a read
  scan. Phase labels are local to each phase set.

The prototype requires four visible paths per bubble. A three-path bubble can
represent two identical copies and is excluded pending copy-number inference.
The output is a phase report over existing graph paths. It provides no evidence
of continuity beyond the spans covered by informative long reads. A graph may
have zero eligible bubbles even when it contains useful sequence.

## Design and ONT priorities

The graph topology and shared-segment treatment are motivated by
[GPhase](https://www.nature.com/articles/s41477-026-02422-5). Separating competing
allelic evidence before assigning a path follows the allele-aware principle of
[HapHiC](https://pubmed.ncbi.nlm.nih.gov/39103456/). Long reads supply the links
here. The next comparison for polyploid phasing is
[WhatsHap polyphase](https://doi.org/10.1186/s13059-020-02158-1) or
[nTChap](https://doi.org/10.1186/s12864-025-12440-w) on the same phased truth and
the same ONT molecules. Use ordered graph alignments, as in
[Verkko](https://pmc.ncbi.nlm.nih.gov/articles/PMC10427740/), to extend beyond exact
short anchors. Use [DeChat](https://www.nature.com/articles/s42003-024-07376-y) as
an alternate ONT correction control by tracing allele-marker retention in the
raw reads, corrected reads, raw unitigs and processed unitigs.

The next ONT regression cases should cover a low-complexity false join carried
by one molecule, a real repeat spanned by independent molecules, and valid UL
input with and without `--dual-scaf`. Depth comparisons under a fixed SUP model
need matched original read IDs and separate output prefixes to avoid reusing old
correction and overlap caches. The current arithmetic Phred mean in `--sc-cut`
and the error-probability mean used by Dorado should be reported separately.
See [#742](https://github.com/chhylp123/hifiasm/issues/742),
[#777](https://github.com/chhylp123/hifiasm/issues/777),
[#940](https://github.com/chhylp123/hifiasm/issues/940),
[#948](https://github.com/chhylp123/hifiasm/issues/948), and the
[Dorado Q-score documentation](https://software-docs.nanoporetech.com/dorado/latest/basecaller/qscore/).
Duplicated output needs controls with true paralogs as well as allelic copies.
For `-l0` comparisons, score both unitig graphs because the ordinary no-Hi-C
haplotig outputs use the purge-dependent path. See
[#938](https://github.com/chhylp123/hifiasm/issues/938) and
[#951](https://github.com/chhylp123/hifiasm/issues/951).

See the [ONT pilot](../benchmarks/auto4/ONT.md) for controlled results on an
assembler-produced graph and ten targeted phase cases.

## Retain ONT alternatives after tip pruning

`ont_graph_guard.py` compares the usual cleaned unitig graph with a second
graph from the same corrected reads and overlaps. Use `-n2` for the second
graph when the baseline uses the default `-n3`. Supply the original ONT
FASTQ, with one ID per original molecule.

```bash
python3 experimental/ont_graph_guard.py \
  --baseline-gfa standard.bp.r_utg.gfa \
  --candidate-gfa tips-2.bp.r_utg.gfa \
  --reads reads.ont.fastq.gz \
  --output-dir graph-guard
```

The guard indexes sampled 21-mers unique in the candidate graph and absent
from the standard graph. Each accepted window needs three independent reads
with at least three nonoverlapping anchors in compatible order, strand and
spacing. For each read the anchors span at least 60% of the window. Adjacent
windows merge only if at least three of the same original reads continue
across the boundary. The emitted fragment is trimmed to the common span.

`guarded.r_utg.gfa` includes the standard graph and the accepted fragments.
`rescued.gfa` contains those fragments alone. They are emitted as separate
segments, with no new links or haplotype labels. `rescued.tsv` records candidate
coordinates and supporting read IDs. Anchor agreement supports the interval
and its local continuity. The candidate sequence can still have consensus
errors between markers.

The test in `benchmarks/auto4/test_ont_graph_guard.py` covers forward and
reverse reads, duplicate IDs, an unsupported join, and exact preservation of
the baseline graph. See the [tip-pruning benchmark](../benchmarks/auto4/ONT_GRAPH_GUARD.md).

## Recover local ONT alleles from collapsed unitigs

`auto4_recover.py` is a separate experimental entry point for selected
sequence-bearing unitigs. It needs minimap2 and the original ONT reads, with
one ID per molecule. Use the same library used to build the graph.

```bash
python3 experimental/auto4_recover.py --gfa sample.bp.r_utg.gfa \
  --reads reads.ont.fastq.gz --segment utg000001l --segment utg000002l \
  --output-dir auto4-local
```

The unitig supplies the alignment coordinates. Recovery uses the SNP profiles
of independently mapped original reads. A retained window has four
distinguishable groups with read support, SNP differences in each half, and
enough evidence to call a separate consensus per group. Windows with three
visible copies are skipped. The same individual alignment must cover two
adjacent windows and their flanks to vote for their connection. The four
pairs need a consistent assignment under the same permutation scoring as
`auto4.py`. A skipped window or failed assignment ends the current phase set.

`phased.gfa` contains the resulting local sequences and paths. `windows.tsv`
gives the input unitig coordinates and the decision for each window.
`alleles.tsv`, `reads.tsv`, `links.tsv` and `bridges.tsv` record consensus
provenance and the original read IDs voting for each accepted join.

Each selected unitig is analyzed independently. Results can overlap, their
phase labels are local, and the script remaps the library for each unitig.
The [synthetic benchmark](../benchmarks/auto4/ONT_RECOVERY.md) measures these
effects and checks the accepted links against known truth.
