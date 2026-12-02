#!/usr/bin/env python3
"""Check alternate ONT retention with side-only, spanning and duplicate reads."""

import csv
import gzip
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest

from make_auto4_fixture import reverse_complement


class GraphGuardTest(unittest.TestCase):
    def test_independent_spans_and_graph_preservation(self):
        rng = random.Random(901)

        def dna(length):
            return "".join(rng.choices("ACGT", k=length))

        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            baseline = root / "baseline.gfa"
            baseline.write_text(f"H\tVN:Z:1.0\nS\toriginal\t{dna(1800)}\n"
                                f"S\tother\t{dna(1800)}\nL\toriginal\t+\tother\t+\t0M\n", encoding="ascii")
            spanning = dna(3000)
            left, right = dna(1500), dna(1500)
            duplicate = dna(1500)
            candidate = root / "candidate.gfa"
            candidate.write_text(f"S\tspanning\t{spanning}\nS\tmosaic\t{left + right}\n"
                                 f"S\tduplicate\t{duplicate}\nS\tunsupported\t{dna(1500)}\n", encoding="ascii")
            reads = root / "raw.fq.gz"
            with gzip.open(reads, "wt", encoding="ascii") as output:
                for label, sequence in (("span", spanning), ("left", left), ("right", right), ("dup", duplicate)):
                    for i in range(3):
                        name = label if label == "dup" else f"{label}_{i}"
                        oriented = reverse_complement(sequence) if i == 1 else sequence
                        output.write(f"@{name}\n{oriented}\n+\n{'I' * len(oriented)}\n")
            output = root / "guarded"
            script = Path(__file__).resolve().parents[2] / "experimental" / "ont_graph_guard.py"
            command = [sys.executable, str(script), "--baseline-gfa", str(baseline), "--candidate-gfa", str(candidate),
                       "--reads", str(reads), "--output-dir", str(output)]
            subprocess.run(command, check=True, capture_output=True, text=True)
            with (output / "rescued.tsv").open(encoding="utf-8") as handle:
                records = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual([row["candidate_segment"] for row in records], ["spanning", "mosaic", "mosaic"])
            self.assertTrue(all(int(row["independent_reads"]) == 3 for row in records))
            self.assertLess(int(records[0]["start0"]), 100)
            self.assertGreater(int(records[0]["end0"]), 2900)
            self.assertLessEqual(int(records[1]["end0"]), 1500)
            self.assertGreaterEqual(int(records[2]["start0"]), 1500)
            self.assertTrue((output / "guarded.r_utg.gfa").read_bytes().startswith(baseline.read_bytes()))
            self.assertNotIn(b"\nL\t", (output / "rescued.gfa").read_bytes())

            no_change = root / "no_change"
            command[command.index("--candidate-gfa") + 1] = str(baseline)
            command[-1] = str(no_change)
            subprocess.run(command, check=True, capture_output=True, text=True)
            self.assertEqual((no_change / "guarded.r_utg.gfa").read_bytes(), baseline.read_bytes())


if __name__ == "__main__":
    unittest.main()
