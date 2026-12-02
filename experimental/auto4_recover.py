#!/usr/bin/env python3
"""Recover local four-allele blocks from raw ONT reads mapped to unitigs."""

import argparse
from collections import Counter, defaultdict
from contextlib import ExitStack
import csv
from dataclasses import dataclass
from itertools import combinations
import json
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from auto4 import PLOIDY, choose_phase, read_graph


BASES = b"ACGT"
CS_OPERATIONS = re.compile(r":[0-9]+|\*[a-z][a-z]|[-+][a-z]+")
LONG_DELETION = re.compile(rb"-{101,}")


@dataclass
class Alignment:
    start: int
    bases: bytes
    insertions: dict
    strand: str
    score: int
    identity: float


def decode_alignment(fields, reference, cs):
    start, end = int(fields[7]), int(fields[8])
    position = start
    bases = bytearray()
    insertions = {}
    offset = 0
    for match in CS_OPERATIONS.finditer(cs):
        if match.start() != offset:
            raise ValueError("unsupported operation in minimap2 short cs tag")
        offset = match.end()
        operation = match[0]
        length = len(operation) - 1
        if operation[0] == ":":
            length = int(operation[1:])
            bases.extend(reference[position:position + length])
        elif operation[0] == "*":
            length = 1
            bases.extend(operation[2].upper().encode("ascii"))
        elif operation[0] == "-":
            bases.extend(b"-" * length)
        else:
            insertions[position] = operation[1:].upper().encode("ascii")
            length = 0
        position += length
    if offset != len(cs) or position != end or len(bases) != end - start:
        raise ValueError("minimap2 cs tag does not match target span")
    score = next((int(tag[5:]) for tag in fields[12:] if tag.startswith("AS:i:")), int(fields[9]))
    return Alignment(start, bytes(bases), insertions, fields[4], score, int(fields[9]) / int(fields[10]))


def map_reads(args, segment, sequence):
    # Map each pilot unitig separately so that a better match against another
    # homologous graph segment cannot remove molecules from this local pileup.
    with TemporaryDirectory() as work:
        target = Path(work) / "unitig.fa"
        target.write_text(f">{segment}\n{sequence.decode('ascii')}\n", encoding="ascii")
        command = [
            args.minimap2, "-x", "map-ont", "--cs=short", "-t", str(args.threads),
            "-N", "5", str(target), str(args.reads),
        ]
        with subprocess.Popen(command, stdout=subprocess.PIPE, text=True, encoding="ascii") as process:
            for line in process.stdout:
                fields = line.rstrip("\n").split("\t")
                if int(fields[10]) == 0:
                    continue
                if int(fields[9]) / int(fields[10]) < args.min_identity:
                    continue
                if int(fields[8]) - int(fields[7]) < args.window + 2 * args.flank:
                    continue
                cs = next((tag[5:] for tag in fields[12:] if tag.startswith("cs:Z:")), None)
                if cs is None:
                    raise ValueError("expected minimap2 PAF with a short cs tag")
                yield fields[0], decode_alignment(fields, sequence, cs)
            if process.wait():
                raise ValueError(f"minimap2 failed for {segment}")


def collect_windows(args, segment, sequence):
    starts = list(range(args.flank, len(sequence) - args.flank - args.window + 1, args.window))
    windows = [defaultdict(list) for _ in starts]
    if not starts:
        return starts, windows
    for name, alignment in map_reads(args, segment, sequence):
        first = (alignment.start + args.window - 1) // args.window
        last = (alignment.start + len(alignment.bases) - 2 * args.flank) // args.window
        long_insertions = [pos for pos, bases in alignment.insertions.items() if len(bases) > 100]
        for index in range(first, min(last, len(starts))):
            left = starts[index] - args.flank
            right = starts[index] + args.window + args.flank
            if (LONG_DELETION.search(alignment.bases, left - alignment.start, right - alignment.start)
                    or any(left <= pos < right for pos in long_insertions)):
                continue
            windows[index][name].append(alignment)
    return starts, windows


def single_placement(candidates):
    first, *others = sorted(candidates, key=lambda alignment: (alignment.score, alignment.identity), reverse=True)
    for other in others:
        if other.score < first.score * 0.95:
            break
        if other != first:
            return None
    return first


def snp_sites(pileup, min_reads):
    sites = []
    for position, column in enumerate(zip(*pileup.values())):
        counts = Counter(base for base in column if base in BASES)
        if sum(counts.values()) * 5 < len(column) * 4:
            continue
        alleles = counts.most_common(2)
        if len(alleles) == 2 and alleles[1][1] >= max(min_reads, len(column) * 0.10):
            sites.append(position)
    return sites


def compatible(left, right):
    observed = mismatches = 0
    for a, b in zip(left, right):
        if a in BASES and b in BASES:
            observed += 1
            mismatches += a != b
    return observed * 5 >= len(left) * 4 and mismatches <= max(1, observed // 8)


def cluster_profiles(profiles):
    # Join only when compatible with every member. A chimeric intermediate
    # read cannot merge two otherwise incompatible groups by transitivity.
    groups = []
    ordered = sorted(profiles, key=lambda name: (-sum(base in BASES for base in profiles[name]), profiles[name], name))
    for name in ordered:
        matches = [group for group in groups if all(compatible(profiles[name], profiles[other]) for other in group)]
        if len(matches) == 1:
            matches[0].append(name)
        elif not matches:
            groups.append([name])
    return groups


def majority(values, missing):
    counts = Counter(value for value in values if value != missing)
    if not counts:
        return missing
    allele, support = counts.most_common(1)[0]
    return allele if support >= 3 and support * 5 >= sum(counts.values()) * 3 else missing


def allele_consensus(start, pileup, alignments, group):
    inserted = defaultdict(Counter)
    end = start + len(pileup[group[0]])
    for name in group:
        for position, bases in alignments[name].insertions.items():
            if start <= position < end and all(base in BASES for base in bases):
                inserted[position][bases] += 1
    result = bytearray()
    for position, column in enumerate(zip(*(pileup[name] for name in group)), start):
        if position in inserted:
            bases, count = inserted[position].most_common(1)[0]
            if count >= 3 and count * 5 >= len(group) * 3:
                result.extend(bases)
        base = majority(column, ord("N"))
        if base != ord("-"):
            result.append(base)
    return bytes(result)


def recover_window(start, size, candidates, min_reads):
    alignments = {}
    for name, placements in candidates.items():
        alignment = single_placement(placements)
        if alignment is not None:
            alignments[name] = alignment
    depth = len(alignments)
    if depth < PLOIDY * min_reads:
        return "low_depth", depth, 0, []
    pileup = {name: aln.bases[start - aln.start:start - aln.start + size] for name, aln in alignments.items()}
    sites = snp_sites(pileup, min_reads)
    if len(sites) < 6:
        return "uninformative", depth, len(sites), []
    profiles = {name: bytes(bases[pos] for pos in sites) for name, bases in pileup.items()}
    groups = [group for group in cluster_profiles(profiles) if len(group) >= min_reads]
    if len(groups) != PLOIDY:
        return f"observed_{len(groups)}_groups", depth, len(sites), []
    if sum(map(len, groups)) * 5 < depth * 4:
        return "unassigned_reads", depth, len(sites), []
    signatures = [bytes(majority(column, ord("N")) for column in zip(*(profiles[name] for name in group)))
                  for group in groups]
    for left, right in combinations(signatures, 2):
        differences = [pos for pos, a, b in zip(sites, left, right) if a in BASES and b in BASES and a != b]
        if len(differences) < 6 or min(sum(pos < size // 2 for pos in differences),
                                      sum(pos >= size // 2 for pos in differences)) < 2:
            return "indistinct_groups", depth, len(sites), []
    alleles = []
    for group in groups:
        consensus = allele_consensus(start, pileup, alignments, group)
        if not consensus or consensus.count(b"N") * 50 > size:
            return "low_consensus", depth, len(sites), []
        alleles.append((consensus, {name: alignments[name] for name in group}))
    if len({sequence for sequence, _ in alleles}) != PLOIDY:
        return "indistinct_groups", depth, len(sites), []
    return "recovered", depth, len(sites), sorted(alleles, key=lambda allele: allele[0])


def bridge_support(left, right):
    # The same uninterrupted placement must span both windows and their flanks.
    return [[sorted(name for name in source.keys() & target.keys() if source[name] is target[name])
             for _, target in right] for _, source in left]


def write_paths(graph, segment, phase_set, paths):
    for haplotype, path in enumerate(paths, 1):
        graph.write(f"P\t{segment}.ps{phase_set}.h{haplotype}\t{','.join(node + '+' for node in path)}\t*\n")


def write_segment(args, segment, sequence, graph, tables, totals):
    starts, windows = collect_windows(args, segment, sequence)
    phase_set = 0
    previous = paths = None
    for index, (start, candidates) in enumerate(zip(starts, windows)):
        end = start + args.window
        status, depth, snps, alleles = recover_window(start, args.window, candidates, args.min_reads)
        tables["windows"].writerow((segment, start, end, status, depth, snps))
        totals[status] += 1
        prior_nodes = None
        if previous is not None and alleles:
            support = bridge_support(previous, alleles)
            matrix = [[len(cell) for cell in row] for row in support]
            status, best, runner_up, minimum, assignment = choose_phase(matrix, args.min_reads, 2, 0.6)
            tables["links"].writerow((segment, start, status, best, runner_up, minimum,
                                      ";".join(",".join(map(str, row)) for row in matrix)))
            totals[f"link_{status}"] += 1
            if status == "phased":
                prior_nodes = [path[-1] for path in paths]
                order = tuple(assignment[allele] for allele in order)
        if prior_nodes is None and paths is not None:
            write_paths(graph, segment, phase_set, paths)
            paths = None
        if alleles:
            if paths is None:
                phase_set += 1
                order = tuple(range(PLOIDY))
                paths = [[] for _ in order]
            for haplotype, allele in enumerate(order):
                consensus, reads = alleles[allele]
                node = f"{segment}.w{index + 1}.a{allele + 1}"
                graph.write(f"S\t{node}\t{consensus.decode('ascii')}\n")
                paths[haplotype].append(node)
                tables["alleles"].writerow((segment, start, end, phase_set, haplotype + 1, node, len(reads)))
                for name in sorted(reads):
                    tables["reads"].writerow((node, name))
                if prior_nodes is not None:
                    prior = prior_nodes[haplotype]
                    graph.write(f"L\t{prior}\t+\t{node}\t+\t0M\n")
                    for name in support[old_order[haplotype]][allele]:
                        tables["bridges"].writerow((prior, node, name))
        previous = alleles or None
        if alleles:
            old_order = order
    if paths is not None:
        write_paths(graph, segment, phase_set, paths)
    totals["phase_sets"] += phase_set


def recover(args, sequences, output_dir):
    headers = {
        "windows": ("unitig", "start0", "end0", "status", "depth", "informative_snps"),
        "alleles": ("unitig", "start0", "end0", "phase_set", "haplotype", "node", "support"),
        "reads": ("node", "read_id"),
        "links": ("unitig", "boundary0", "status", "best_support", "runner_up_support", "min_pair_support", "vote_matrix"),
        "bridges": ("left_node", "right_node", "read_id"),
    }
    with ExitStack() as stack:
        graph = stack.enter_context((output_dir / "phased.gfa").open("w", encoding="ascii", newline="\n"))
        graph.write("H\tVN:Z:1.0\n")
        tables = {}
        for name, header in headers.items():
            stream = stack.enter_context((output_dir / f"{name}.tsv").open("w", encoding="utf-8", newline=""))
            tables[name] = csv.writer(stream, delimiter="\t", lineterminator="\n")
            tables[name].writerow(header)
        totals = Counter(recovered=0, phase_sets=0, link_phased=0, segments=len(sequences))
        for segment, seq in sequences.items():
            write_segment(args, segment, seq.encode("ascii"), graph, tables, totals)
    (output_dir / "summary.json").write_text(json.dumps(totals, sort_keys=True, indent=2) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gfa", type=Path, required=True, help="sequence-bearing hifiasm unitig graph")
    parser.add_argument("--reads", type=Path, required=True, help="original ONT FASTQ/FASTA, optionally gzip")
    parser.add_argument("--segment", action="append", required=True, help="unitig to pilot, repeatable")
    parser.add_argument("--output-dir", type=Path, required=True, help="new directory for the local graph and reports")
    parser.add_argument("--minimap2", default="minimap2", help="minimap2 executable")
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--window", type=int, default=3000, help="non-overlapping window length (default: 3000)")
    parser.add_argument("--flank", type=int, default=128, help="minimum alignment extension at each window end")
    parser.add_argument("--min-reads", type=int, default=4, help="minimum original reads per group and accepted link")
    parser.add_argument("--min-identity", type=float, default=0.85, help="minimum PAF matching fraction")
    args = parser.parse_args()
    if min(args.window, args.flank, args.threads) < 1 or args.min_reads < 3 or not 0 < args.min_identity <= 1:
        parser.error("positive window, flank and thread counts, at least three reads and identity in (0, 1] required")
    try:
        sequences, _, _ = read_graph(args.gfa)
        sequences = {segment: sequences[segment] for segment in args.segment}
        if not args.reads.is_file() or args.output_dir.exists():
            raise ValueError("--reads must be a file and --output-dir must be new")
        with TemporaryDirectory(dir=args.output_dir.parent) as work:
            output = Path(work) / "result"
            output.mkdir()
            recover(args, sequences, output)
            if args.output_dir.exists():
                raise ValueError("--output-dir already exists")
            output.rename(args.output_dir)
    except KeyError as error:
        parser.exit(1, f"unknown unitig {error}\n")
    except (OSError, ValueError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
