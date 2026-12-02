#!/usr/bin/env python3
"""Phase unambiguous four-path bubbles with spanning long reads."""

import argparse
from bisect import bisect_left
from collections import Counter, defaultdict
from dataclasses import dataclass
import csv
import gzip
from itertools import permutations
import json
from pathlib import Path
from statistics import median_low


PLOIDY = 4
PERMUTATIONS = tuple(permutations(range(PLOIDY)))
BASES = dict(zip("ACGT", range(4)))


@dataclass(frozen=True)
class Bubble:
    entry: str
    exit: str
    paths: tuple

    @property
    def key(self):
        return self.entry, self.exit


def flipped(node):
    return node[:-1] + ("-" if node[-1] == "+" else "+")


def read_graph(path):
    sequences = {}
    incoming, outgoing = defaultdict(set), defaultdict(set)
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\r\n").split("\t")
            if fields[0] == "S":
                if len(fields) < 3 or fields[2] == "*":
                    raise ValueError("GFA segments must contain sequence")
                name, sequence = fields[1:3]
                if not name or name in sequences:
                    raise ValueError(f"missing or duplicate GFA segment name {name!r}")
                sequences[name] = sequence.upper()
            elif fields[0] == "L":
                if len(fields) < 6 or fields[2] not in {"+", "-"} or fields[4] not in {"+", "-"}:
                    raise ValueError("invalid GFA link")
                source, target = fields[1] + fields[2], fields[3] + fields[4]
                for left, right in ((source, target), (flipped(target), flipped(source))):
                    outgoing[left].add(right)
                    incoming[right].add(left)
    if not sequences or any(node[:-1] not in sequences for node in outgoing.keys() | incoming.keys()):
        raise ValueError("GFA has no sequences or links to an unknown segment")
    return sequences, incoming, outgoing


def find_chains(incoming, outgoing, max_segments):
    bubbles = {}
    for entry, successors in sorted(outgoing.items()):
        if len(successors) != PLOIDY:
            continue
        paths, exits = [], set()
        used = {entry[:-1]}
        for node in sorted(successors):
            path = []
            while node[:-1] not in used and len(path) < max_segments:
                if len(incoming[node]) != 1 or len(outgoing.get(node, ())) != 1:
                    break
                used.add(node[:-1])
                path.append(node)
                node = next(iter(outgoing[node]))
            if not path or node[:-1] in used or len(incoming[node]) < 2:
                break
            paths.append(tuple(path))
            exits.add(node)
        if len(paths) == PLOIDY and len(exits) == 1:
            exit_node = next(iter(exits))
            if incoming[exit_node] == {path[-1] for path in paths}:
                bubbles[entry] = Bubble(entry, exit_node, tuple(paths))

    by_key = {bubble.key: bubble for bubble in bubbles.values()}
    reverse = {key: (flipped(key[1]), flipped(key[0])) for key in by_key}
    # Keep bubbles supported by the same topology in both orientations.
    by_key = {key: bubble for key, bubble in by_key.items() if reverse[key] in by_key}
    by_entry = {bubble.entry: key for key, bubble in by_key.items()}
    next_key = {}
    for key, bubble in by_key.items():
        node = bubble.exit
        for _ in range(max_segments + 1):
            if node in by_entry:
                target = by_entry[node]
                if target not in {key, reverse[key]}:
                    next_key[key] = target
                break
            if len(outgoing.get(node, ())) != 1:
                break
            node = next(iter(outgoing[node]))
            if len(incoming[node]) != 1:
                break
    next_key = {
        source: target for source, target in next_key.items()
        if next_key.get(reverse[target]) == reverse[source]
    }
    prev = set(next_key.values())
    visited = set()
    chains = []
    for key in sorted(by_key.keys() - prev):
        chain = []
        while key is not None and key not in visited:
            visited.update((key, reverse[key]))
            chain.append(by_key[key])
            key = next_key.get(key)
        if chain:
            chains.append(chain)
    # A cycle has no unambiguous starting point. Keep its bubbles as local blocks.
    for key in sorted(by_key):
        if key not in visited:
            visited.update((key, reverse[key]))
            chains.append([by_key[key]])
    return chains


def kmers(sequence, k):
    forward = reverse = valid = 0
    mask, shift = (1 << (2 * k)) - 1, 2 * (k - 1)
    for position, base in enumerate(sequence):
        code = BASES.get(base)
        if code is None:
            forward = reverse = valid = 0
            continue
        forward = ((forward << 2) | code) & mask
        reverse = (reverse >> 2) | ((3 - code) << shift)
        valid += 1
        if valid >= k:
            yield position - k + 1, min(forward, reverse), forward < reverse


def build_markers(sequences, bubbles, k, step):
    markers = {}
    for bubble_index, bubble in enumerate(bubbles):
        for allele, path in enumerate(bubble.paths):
            offset = 0
            for node in path:
                sequence = sequences[node[:-1]]
                for position, code, forward in kmers(sequence, k):
                    if code % step:
                        continue
                    if code in markers:
                        markers[code] = None
                    elif node[-1] == "+":
                        markers[code] = (bubble_index, allele, offset + position, forward)
                    else:
                        markers[code] = (bubble_index, allele, offset + len(sequence) - k - position, not forward)
                offset += len(sequence)
    markers = {code: value for code, value in markers.items() if value is not None}
    if not markers:
        return markers
    seen = set()
    for sequence in sequences.values():
        for _, code, _ in kmers(sequence, k):
            if code in markers:
                if code in seen:
                    del markers[code]
                else:
                    seen.add(code)
    return markers


def read_sequences(path):
    with path.open("rb") as handle:
        compressed = handle.read(2) == b"\x1f\x8b"
    opener = gzip.open if compressed else open
    with opener(path, "rt", encoding="ascii") as handle:
        header = next(handle, "").rstrip("\r\n")
        if header.startswith(">"):
            sequence = []
            for line in handle:
                if line.startswith(">"):
                    yield read_name(header), "".join(sequence).upper()
                    header, sequence = line.rstrip("\r\n"), []
                else:
                    sequence.append(line.strip())
            yield read_name(header), "".join(sequence).upper()
        else:
            while header:
                if not header.startswith("@"):
                    raise ValueError("expected a FASTA or FASTQ header")
                name = read_name(header)
                sequence = []
                for line in handle:
                    if line.startswith("+"):
                        break
                    sequence.append(line.strip())
                else:
                    raise ValueError(f"missing FASTQ separator for {name}")
                bases = "".join(sequence).upper()
                quality_length = 0
                for quality in handle:
                    quality_length += len(quality.rstrip("\r\n"))
                    if quality_length >= len(bases):
                        break
                if not bases or quality_length != len(bases):
                    raise ValueError(f"FASTQ sequence/quality length mismatch for {name}")
                yield name, bases
                next_header = next(handle, None)
                if next_header is None:
                    break
                header = next_header.rstrip("\r\n")
                if not header:
                    raise ValueError(f"blank FASTQ header after {name}")


def read_name(header):
    name = header[1:].split(maxsplit=1)
    if not name:
        raise ValueError("empty read identifier")
    return name[0]


def ordered_anchors(hits, repeated, same_strand, k):
    # Keep one longest collinear chain. Count anchors whose k-mers do not overlap
    # on either the input read or the oriented graph branch.
    anchors = [(position, target if same_strand else -target)
               for position, target, code in hits if code not in repeated]
    tails, ends, parents = [], [], []
    for index, (_, target) in enumerate(anchors):
        rank = bisect_left(tails, target)
        parents.append(ends[rank - 1] if rank else -1)
        if rank == len(tails):
            tails.append(target)
            ends.append(index)
        else:
            tails[rank] = target
            ends[rank] = index
    if 2 * len(tails) <= len(anchors):
        return []
    chain = []
    index = ends[-1]
    while index >= 0:
        chain.append(anchors[index])
        index = parents[index]
    positions = []
    previous_read = previous_target = float("-inf")
    for position, target in reversed(chain):
        if position - previous_read >= k and target - previous_target >= k:
            positions.append(position)
            previous_read, previous_target = position, target
    return positions


def read_calls(sequence, markers, k, min_markers, marker_margin):
    matches = defaultdict(list)
    repeated = set()
    seen = set()
    for position, code, forward in kmers(sequence, k):
        marker = markers.get(code)
        if marker is not None:
            if code in seen:
                repeated.add(code)
            seen.add(code)
            bubble, allele, reference_pos, reference_forward = marker
            same_strand = forward == reference_forward
            matches[bubble, allele, same_strand].append((position, reference_pos, code))
    candidates = defaultdict(list)
    for (bubble, allele, same_strand), hits in matches.items():
        positions = ordered_anchors(hits, repeated, same_strand, k)
        if positions:
            candidates[bubble].append((len(positions), allele, same_strand, median_low(positions)))
    calls = {}
    for bubble, options in candidates.items():
        options.sort(reverse=True)
        score, allele, same_strand, position = options[0]
        runner_up = options[1][0] if len(options) > 1 else 0
        if score >= min_markers and score - runner_up >= marker_margin:
            calls[bubble] = (allele, same_strand, position)
    return calls


def count_support(args, markers, pairs):
    support = Counter()
    matrices = {pair: [[0] * PLOIDY for _ in range(PLOIDY)] for pair in pairs}
    successors = dict(pairs)
    seen = set()
    stats = Counter(read_records=0, duplicate_informative_ids=0, informative_reads=0)
    if not markers:
        return support, matrices, stats
    for name, sequence in read_sequences(args.reads):
        stats["read_records"] += 1
        if name in seen:
            stats["duplicate_informative_ids"] += 1
            continue
        calls = read_calls(sequence, markers, args.kmer, args.min_markers, args.marker_margin)
        if not calls:
            continue
        seen.add(name)
        stats["informative_reads"] += 1
        for left, (allele, sign, position) in calls.items():
            support[left, allele] += 1
            right = successors.get(left)
            if right in calls:
                mate, mate_sign, mate_position = calls[right]
                if sign == mate_sign and (position < mate_position if sign else mate_position < position):
                    matrices[left, right][allele][mate] += 1
    return support, matrices, stats


def choose_phase(matrix, min_reads, min_margin, min_pair_fraction):
    candidates = []
    for assignment in PERMUTATIONS:
        votes = [matrix[allele][target] for allele, target in enumerate(assignment)]
        candidates.append((sum(votes), min(votes), assignment))
    candidates.sort(reverse=True)
    best, minimum, assignment = candidates[0]
    runner_up = candidates[1][0]
    if best == 0:
        status = "insufficient_support"
    elif best - runner_up < min_margin:
        status = "ambiguous"
    elif minimum < min_reads:
        status = "insufficient_support"
    else:
        status = "phased"
        for row, col in enumerate(assignment):
            selected = matrix[row][col]
            competitor = max(
                max(matrix[row][other] for other in range(PLOIDY) if other != col),
                max(matrix[other][col] for other in range(PLOIDY) if other != row),
            )
            if selected / (selected + competitor) < min_pair_fraction:
                status = "conflicting"
                break
    return status, best, runner_up, minimum, assignment


def write_results(args, chains, marker_count, support, matrices, stats, graph_stats):
    args.output_dir.mkdir()
    phase_sets = offset = 0
    topology_only_paths = 0
    link_counts = Counter()
    with (
        (args.output_dir / "paths.tsv").open("w", encoding="utf-8", newline="") as path_file,
        (args.output_dir / "links.tsv").open("w", encoding="utf-8", newline="") as link_file,
    ):
        paths = csv.writer(path_file, delimiter="\t", lineterminator="\n")
        links = csv.writer(link_file, delimiter="\t", lineterminator="\n")
        paths.writerow(("phase_set", "haplotype", "bubble", "entry", "exit", "allele_path", "read_support",
                        "allele_index", "path_status"))
        links.writerow(("left_bubble", "right_bubble", "status", "best_support", "runner_up_support", "min_pair_support", "vote_matrix"))
        for chain in chains:
            phase_sets += 1
            order = tuple(range(PLOIDY))
            for index, bubble in enumerate(chain, start=offset):
                for haplotype, allele in enumerate(order, start=1):
                    count = support[index, allele]
                    path_status = "read_supported" if count >= args.min_reads else "topology_only"
                    topology_only_paths += path_status == "topology_only"
                    paths.writerow((phase_sets, haplotype, index + 1, bubble.entry, bubble.exit,
                                    ",".join(bubble.paths[allele]), count, allele + 1, path_status))
                pair = (index, index + 1)
                if pair in matrices:
                    matrix = matrices[pair]
                    status, best, runner_up, minimum, assignment = choose_phase(
                        matrix, args.min_reads, args.min_margin, args.min_pair_fraction
                    )
                    links.writerow((index + 1, index + 2, status, best, runner_up, minimum,
                                    ";".join(",".join(str(n) for n in row) for row in matrix)))
                    link_counts[status] += 1
                    if status == "phased":
                        order = tuple(assignment[allele] for allele in order)
                    else:
                        phase_sets += 1
                        order = tuple(range(PLOIDY))
            offset += len(chain)
    summary = dict(stats, **graph_stats, bubbles=offset, phase_sets=phase_sets, indexed_markers=marker_count,
                   read_scan_performed=bool(marker_count),
                   topology_only_paths=topology_only_paths,
                   link_status_counts=dict(sorted(link_counts.items())))
    (args.output_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gfa", required=True, type=Path, help="sequence-bearing GFA1 graph")
    parser.add_argument("--reads", required=True, type=Path, help="long reads in FASTA/FASTQ, optionally gzip")
    parser.add_argument("--output-dir", required=True, type=Path, help="new directory for phase reports")
    parser.add_argument("--kmer", type=int, default=17, help="odd marker k-mer length, 11–31 (default: 17)")
    parser.add_argument("--marker-step", type=int, default=7, help="sample 1/N of canonical marker codes (default: 7)")
    parser.add_argument("--min-markers", type=int, default=3, help="minimum nonoverlapping markers per allele call (default: 3)")
    parser.add_argument("--marker-margin", type=int, default=2, help="marker-count lead for an allele call (default: 2)")
    parser.add_argument("--min-reads", type=int, default=3, help="minimum independent reads for each linked allele pair (default: 3)")
    parser.add_argument("--min-margin", type=int, default=2, help="total vote lead over the next permutation (default: 2)")
    parser.add_argument("--min-pair-fraction", type=float, default=0.6, help="minimum vote fraction against the strongest alternative (default: 0.6)")
    parser.add_argument("--max-segments", type=int, default=64, help="limit on each branch and connector walk (default: 64)")
    args = parser.parse_args()
    if args.kmer not in range(11, 32, 2):
        parser.error("--kmer must be odd and between 11 and 31")
    if min(args.marker_step, args.min_markers, args.marker_margin, args.min_reads, args.min_margin, args.max_segments) < 1:
        parser.error("marker, link and walk thresholds must be positive")
    if not 0.5 < args.min_pair_fraction <= 1:
        parser.error("--min-pair-fraction must be greater than 0.5 and at most 1")
    try:
        if not args.reads.is_file() or args.output_dir.exists():
            raise ValueError("--reads must be a file and --output-dir must be new")
        sequences, incoming, outgoing = read_graph(args.gfa)
        chains = find_chains(incoming, outgoing, args.max_segments)
        bubbles, pairs = [], []
        for chain in chains:
            start = len(bubbles)
            bubbles.extend(chain)
            pairs.extend((index, index + 1) for index in range(start, len(bubbles) - 1))
        markers = build_markers(sequences, bubbles, args.kmer, args.marker_step)
        support, matrices, stats = count_support(args, markers, pairs)
        graph_stats = {
            "graph_segments": len(sequences),
            "graph_bases": sum(map(len, sequences.values())),
            "oriented_branch_degrees": dict(sorted(Counter(
                len(targets) for targets in outgoing.values() if len(targets) > 1
            ).items())),
        }
        write_results(args, chains, len(markers), support, matrices, stats, graph_stats)
    except (OSError, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
