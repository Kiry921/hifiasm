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
input with and without `--dual-scaf`. Basecaller and depth comparisons need
matched original read IDs and separate output prefixes to avoid reusing old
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
