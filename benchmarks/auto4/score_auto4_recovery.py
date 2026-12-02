#!/usr/bin/env python3
"""Score recovered ONT four-copy windows against the synthetic auto4 truth."""

import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
from statistics import median
import subprocess

from make_auto4_fixture import canonical


def tsv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def read_gfa(path):
    with path.open(encoding="ascii") as stream:
        for line in stream:
            if line.startswith("S\t"):
                _, name, bases, *_ = line.rstrip("\n").split("\t")
                yield name, bases


def graph_markers(path, markers):
    observed = set()
    for _, bases in read_gfa(path):
        for i in range(len(bases) - 30):
            marker = canonical(bases[i:i + 31])
            if marker in markers:
                observed.add(marker)
    return observed


def placements(minimap2, truth, fasta):
    result = subprocess.run(
        [minimap2, "-cx", "asm5", "-N", "10", "-p", "0.5", str(truth), str(fasta)],
        check=True, stdout=subprocess.PIPE, text=True, encoding="ascii",
    )
    targets = defaultdict(list)
    for row in result.stdout.splitlines():
        name, size, qstart, qend, strand, homolog, _, start, end, matches, length, *_ = row.split("\t")
        if int(qend) - int(qstart) >= 0.95 * int(size):
            targets[name].append((int(matches) / int(length), homolog, strand, int(start), int(end)))
    best = {}
    for name, options in targets.items():
        leading, *others = sorted(options, reverse=True)
        if others and leading[0] - others[0][0] < 0.005:
            continue
        best[name] = leading
    return best


def locus(homolog):
    return homolog.rsplit("_h", 1)[0]


def union_span(intervals):
    covered = end = 0
    for left, right in sorted(intervals):
        covered += max(0, right - max(left, end))
        end = max(end, right)
    return covered


def score(args):
    sequences = dict(read_gfa(args.recovery / "phased.gfa"))
    fasta = args.recovery / "for_truth_audit.fa"
    fasta.write_text("".join(f">{name}\n{bases}\n" for name, bases in sequences.items()), encoding="ascii")
    hits = placements(args.minimap2, args.truth, fasta) if sequences else {}
    markers = {row["canonical_31mer"]: f'{row["chromosome"]}_h{row["homolog"]}' for row in tsv(args.markers)}
    baseline = graph_markers(args.baseline, markers)
    observed = set()
    totals = Counter(alleles=len(sequences), unassigned_alleles=len(sequences) - len(hits))
    for name, bases in sequences.items():
        candidate = {canonical(bases[i:i + 31]) for i in range(len(bases) - 30)} & markers.keys()
        observed.update(candidate)
        if name in hits:
            counts = Counter(markers[marker] for marker in candidate)
            homolog = hits[name][1]
            totals["matching_marker_hits"] += counts[homolog]
            totals["foreign_marker_hits"] += sum(counts.values()) - counts[homolog]
            totals["alleles_with_foreign_markers"] += any(key != homolog for key in counts)
    totals["distinct_markers_in_recovered_alleles"] = len(observed)
    totals["distinct_markers_in_baseline"] = len(baseline)
    totals["distinct_markers_added_to_baseline"] = len(observed - baseline)
    if args.early is not None:
        lost = graph_markers(args.early, markers) - baseline
        totals["distinct_markers_lost_early_to_baseline"] = len(lost)
        totals["distinct_lost_markers_recovered"] = len(lost & observed)

    windows = defaultdict(list)
    phase_sets = Counter()
    for row in tsv(args.recovery / "alleles.tsv"):
        windows[row["unitig"], row["start0"]].append(row["node"])
        phase_sets[row["unitig"], row["phase_set"]] += 1
    totals["recovered_windows"] = len(windows)
    totals["max_windows_per_phase_set"] = max(phase_sets.values(), default=0) // 4
    coverage = defaultdict(list)
    for nodes in windows.values():
        if any(node not in hits for node in nodes):
            totals["unresolved_truth_windows"] += 1
            continue
        alignments = [hits[node] for node in nodes]
        homologs = {hit[1] for hit in alignments}
        chromosomes = {locus(homolog) for homolog in homologs}
        left, right = max(hit[3] for hit in alignments), min(hit[4] for hit in alignments)
        if len(homologs) != 4 or len(chromosomes) != 1 or right - left < 0.9 * len(sequences[nodes[0]]):
            totals["incorrect_truth_windows"] += 1
        else:
            totals["four_true_homolog_windows"] += 1
            coverage[chromosomes.pop()].append((left, right))

    links = defaultdict(list)
    for row in tsv(args.recovery / "bridges.tsv"):
        links[row["left_node"], row["right_node"]].append(row["read_id"])
    totals["links"] = len(links)
    for (left, right), reads in links.items():
        if left not in hits or right not in hits:
            totals["unresolved_truth_links"] += 1
            continue
        _, left_copy, left_strand, left_start, left_end = hits[left]
        _, right_copy, right_strand, right_start, right_end = hits[right]
        gap = right_start - left_end if left_strand == "+" else left_start - right_end
        if left_copy != right_copy or left_strand != right_strand or abs(gap) > 100:
            totals["incorrect_truth_links"] += 1
        totals["bridge_read_votes"] += len(reads)
        totals["foreign_bridge_read_votes"] += sum(read.split("_ont", 1)[0] != left_copy for read in reads)
    for name in ("incorrect_truth_links", "unresolved_truth_links", "incorrect_truth_windows", "unresolved_truth_windows"):
        totals.setdefault(name, 0)
    stats = dict(totals)
    stats["truth_bp_with_all_four_homologs"] = {chromosome: union_span(intervals) for chromosome, intervals in coverage.items()}
    if hits:
        stats["median_consensus_identity"] = median(hit[0] for hit in hits.values())
        stats["min_consensus_identity"] = min(hit[0] for hit in hits.values())
    return stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("recovery", "baseline", "truth", "markers"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--early", type=Path, help="optionally count markers rescued after early graph losses")
    parser.add_argument("--minimap2", default="minimap2")
    args = parser.parse_args()
    print(json.dumps(score(args), sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
