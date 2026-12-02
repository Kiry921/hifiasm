#!/usr/bin/env python3
"""Regression cases for ONT four-copy recovery and read-backed joins."""

import random
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "experimental"))
from auto4 import choose_phase
from auto4_recover import Alignment, bridge_support, decode_alignment, recover_window


SIZE = 600


def alleles():
    rng = random.Random(1907)
    ancestor = bytes(rng.choices(b"ACGT", k=SIZE))
    for allele in range(5):
        bases = bytearray(ancestor)
        for offset in range(12):
            position = 14 + 5 * allele + 48 * offset
            bases[position] = next(base for base in b"ACGT" if base != bases[position])
        yield bytes(bases)


def pileup(sequences):
    rng = random.Random(90210)
    reads = {}
    for copy, sequence in enumerate(sequences):
        for index in range(9):
            bases = bytearray(sequence)
            for position in rng.sample(range(SIZE), 12):
                bases[position] = rng.choice(b"ACGT")
            reads[f"read_{copy}_{index}"] = [Alignment(0, bytes(bases), {}, "+-"[index % 2], 500, 0.95)]
    return reads


class RecoveryTest(unittest.TestCase):
    def test_four_copies_from_noisy_reads(self):
        sequences = list(alleles())[:4]
        status, depth, snps, recovered = recover_window(0, SIZE, pileup(sequences), 4)
        self.assertEqual(status, "recovered")
        self.assertEqual(depth, 36)
        self.assertGreaterEqual(snps, 40)
        self.assertEqual({sequence for sequence, _ in recovered}, set(sequences))
        self.assertEqual([len(reads) for _, reads in recovered], [9] * 4)

    def test_three_distinct_copies_do_not_create_a_fourth(self):
        a, b, c, *_ = alleles()
        status, _, _, recovered = recover_window(0, SIZE, pileup([a, a, b, c]), 4)
        self.assertEqual(status, "observed_3_groups")
        self.assertEqual(recovered, [])

    def test_five_supported_groups_do_not_collapse_to_four(self):
        status, _, _, recovered = recover_window(0, SIZE, pileup(list(alleles())), 4)
        self.assertEqual(status, "observed_5_groups")
        self.assertEqual(recovered, [])

    def test_only_the_same_alignment_can_bridge(self):
        sequences = list(alleles())[:4]
        left, right = [], []
        for copy, sequence in enumerate(sequences):
            segment = Alignment(0, sequence, {}, "+", 500, 0.95)
            split = Alignment(SIZE, sequence, {}, "+", 500, 0.95)
            spanning = {f"spanning{copy}.{read}": segment for read in range(4)}
            split_read = f"split{copy}"
            left.append((sequence, dict(spanning, **{split_read: segment})))
            right.append((sequence, dict(spanning, **{split_read: split})))
        support = bridge_support(left, right[::-1])
        matrix = [[len(cell) for cell in row] for row in support]
        status, _, _, minimum, assignment = choose_phase(matrix, 4, 2, 0.6)
        self.assertEqual((status, minimum, assignment), ("phased", 4, (3, 2, 1, 0)))

        # A fourth path with only three spanning molecules breaks the phase set.
        del right[3][1]["spanning3.0"]
        support = bridge_support(left, right[::-1])
        matrix = [[len(cell) for cell in row] for row in support]
        self.assertEqual(choose_phase(matrix, 4, 2, 0.6)[0], "insufficient_support")

    def test_short_cs_preserves_target_orientation_and_indels(self):
        fields = ["read", "6", "0", "6", "-", "unitig", "7", "1", "7", "3", "7", "60", "AS:i:18"]
        aln = decode_alignment(fields, b"AACCTGC", ":2*cg+gg-tg:1")
        self.assertEqual((aln.start, aln.bases, aln.insertions, aln.strand, aln.score),
                         (1, b"ACG--C", {4: b"GG"}, "-", 18))


if __name__ == "__main__":
    unittest.main()
