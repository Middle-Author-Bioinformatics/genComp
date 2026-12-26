"""Checks with known sequence/coordinate answers; no downloaded genome data."""

import contextlib
import csv
import gzip
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import genome_compare as gc


def genome(uid, name, lengths):
    return gc.Genome(uid, name, Path(name + ".fna"),
                     [gc.Contig(f"{uid}_{i}", f"contig{i}", "A" * length)
                      for i, length in enumerate(lengths, 1)])


class CoordinateTests(unittest.TestCase):
    def test_reference_uses_fragmentation_then_n50(self):
        complete = genome("r", "complete", [1000])
        draft = genome("q", "draft", [9000, 1000])
        self.assertIs(gc.choose_reference(draft, complete)[0], complete)
        a, b = genome("a", "a", [800, 200]), genome("b", "b", [500, 500])
        self.assertIs(gc.choose_reference(a, b)[0], a)
        self.assertEqual(a.n50, 800)

    def test_directed_boundaries_have_no_reverse_off_by_one(self):
        self.assertEqual(gc.transform(1, 10, (100, 10, False)), (100, 110))
        self.assertEqual(gc.transform(10, 1, (100, 10, False)), (110, 100))
        self.assertEqual(gc.transform(10, 1, (100, 10, True)), (100, 110))
        self.assertEqual(gc.transform(8, 3, (0, 10, True)), (2, 8))

    def test_reorder_reverse_and_unmapped(self):
        ref = genome("r", "ref", [1000])
        qry = genome("q", "qry", [200, 300, 50, 400])
        alignments = [gc.Alignment(301, 500, 200, 1, 99, "r_1", "q_1"),
                      gc.Alignment(1, 300, 1, 300, 99, "r_1", "q_2"),
                      gc.Alignment(501, 900, 1, 400, 99, "r_1", "q_4")]
        _, layout, placements = gc.place_contigs(ref, qry, alignments)
        self.assertEqual(list(layout), ["q_2", "q_1", "q_4", "q_3"])
        self.assertEqual(layout["q_1"], (300, 200, True))
        self.assertEqual(placements["q_3"][-1], "unmapped")
        self.assertEqual(sum(item[1] for item in layout.values()), qry.size)

    def test_duplicate_hits_do_not_outvote_unique_aligned_bases(self):
        ref = genome("r", "ref", [1000, 1000])
        qry = genome("q", "qry", [1000])
        repeats = [gc.Alignment(1, 200, 1, 200, 99, "r_1", "q_1")] * 10
        longer = gc.Alignment(1, 600, 1, 600, 99, "r_2", "q_1")
        _, _, placements = gc.place_contigs(ref, qry, repeats + [longer])
        self.assertEqual(placements["q_1"][0], "r_2")
        self.assertEqual(placements["q_1"][3], 600)
        self.assertEqual(gc.union_length([(0, 10), (5, 15), (20, 22)]), 17)

    def test_long_reverse_block_outvotes_several_short_forward_blocks(self):
        ref = genome("r", "ref", [1000])
        qry = genome("q", "qry", [1000])
        hits = [gc.Alignment(1, 700, 700, 1, 99, "r_1", "q_1")]
        hits += [gc.Alignment(i, i + 9, i, i + 9, 99, "r_1", "q_1")
                 for i in range(701, 801, 10)]
        _, layout, _ = gc.place_contigs(ref, qry, hits)
        self.assertTrue(layout["q_1"][2])

    def test_ambiguous_reference_support(self):
        ref = genome("r", "ref", [1000, 1000])
        qry = genome("q", "qry", [1000])
        hits = [gc.Alignment(1, 500, 1, 500, 99, "r_1", "q_1"),
                gc.Alignment(1, 500, 501, 1000, 99, "r_2", "q_1")]
        _, _, placements = gc.place_contigs(ref, qry, hits)
        self.assertEqual(placements["q_1"][-1], "ambiguous")

    def test_iupac_reverse_complement(self):
        sequence = "ACGTRYSWKMBDHVN"
        self.assertEqual(sequence.translate(gc.COMPLEMENT)[::-1], "NBDHVKMWSRYACGT")
        self.assertEqual(sequence.translate(gc.COMPLEMENT)[::-1].translate(gc.COMPLEMENT)[::-1], sequence)


class JointOrientationTests(unittest.TestCase):
    def test_reference_first_contig_can_flip_into_continuous_diagonal(self):
        ref = genome("r", "reference", [500, 500])
        qry = genome("q", "query", [1000, 100, 100])
        self.assertIs(gc.choose_reference(ref, qry)[0], ref)
        hits = [gc.Alignment(1, 500, 500, 1, 99, "r_1", "q_1"),
                gc.Alignment(1, 500, 501, 1000, 99, "r_2", "q_1")]
        rl, ql, _ = gc.place_contigs(ref, qry, hits)
        self.assertTrue(rl["r_1"][2])
        self.assertFalse(rl["r_2"][2])
        self.assertFalse(ql["q_1"][2])
        self.assertEqual(list(rl), ["r_1", "r_2"])
        for a in hits:
            self.assertEqual(gc.transform(a.rs, a.re, rl[a.rid]),
                             gc.transform(a.qs, a.qe, ql[a.qid]))

    def test_reference_and_query_can_both_flip_in_one_pair(self):
        ref = genome("r", "reference", [800, 400])
        qry = genome("q", "query", [1000, 200, 100])
        hits = [gc.Alignment(1, 800, 800, 1, 99, "r_1", "q_1"),
                gc.Alignment(1, 100, 801, 900, 99, "r_2", "q_1"),
                gc.Alignment(101, 300, 200, 1, 99, "r_2", "q_2")]
        rl, ql, _ = gc.place_contigs(ref, qry, hits)
        self.assertTrue(rl["r_1"][2])
        self.assertTrue(ql["q_2"][2])
        for a in hits:
            x = gc.transform(a.rs, a.re, rl[a.rid])
            y = gc.transform(a.qs, a.qe, ql[a.qid])
            self.assertGreater((x[1] - x[0]) * (y[1] - y[0]), 0)

    def test_query_anchors_follow_flipped_reference_coordinates(self):
        ref = genome("r", "reference", [1000])
        qry = genome("q", "query", [1200, 100, 100])
        hits = [gc.Alignment(1, 1000, 1000, 1, 99, "r_1", "q_1"),
                gc.Alignment(1, 100, 1, 100, 99, "r_1", "q_2"),
                gc.Alignment(901, 1000, 1, 100, 99, "r_1", "q_3")]
        rl, ql, placements = gc.place_contigs(ref, qry, hits)
        self.assertTrue(rl["r_1"][2])
        self.assertLess(list(ql).index("q_3"), list(ql).index("q_2"))
        self.assertEqual(placements["q_3"][1], 50.5)
        self.assertEqual(placements["q_2"][1], 950.5)

    def test_internal_inversion_is_preserved(self):
        ref, qry = genome("r", "reference", [1000]), genome("q", "query", [1000])
        hits = [gc.Alignment(1, 700, 1, 700, 99, "r_1", "q_1"),
                gc.Alignment(701, 1000, 1000, 701, 99, "r_1", "q_1")]
        rl, ql, _ = gc.place_contigs(ref, qry, hits)
        signs = []
        for a in hits:
            x, y = gc.transform(a.rs, a.re, rl[a.rid]), gc.transform(a.qs, a.qe, ql[a.qid])
            signs.append((x[1] - x[0]) * (y[1] - y[0]) > 0)
        self.assertEqual(signs, [True, False])

    def test_conflicting_cycle_keeps_stronger_support_and_is_deterministic(self):
        ref, qry = genome("r", "reference", [1000, 1000]), genome("q", "query", [1000, 1000])
        hits = [gc.Alignment(1, 400, 1, 400, 99, "r_1", "q_1"),
                gc.Alignment(401, 750, 1, 350, 99, "r_1", "q_2"),
                gc.Alignment(1, 300, 401, 700, 99, "r_2", "q_1"),
                gc.Alignment(301, 400, 450, 351, 99, "r_2", "q_2")]
        rflips, qflips = gc.joint_orientations(ref, qry, hits)
        self.assertFalse(any(rflips.values()))
        self.assertFalse(any(qflips.values()))
        self.assertEqual((rflips, qflips), gc.joint_orientations(ref, qry, list(reversed(hits))))

    def test_original_view_and_mirrored_cells_use_correct_coordinates(self):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import numpy as np
        ref = genome("r", "reference", [500, 500])
        qry = genome("q", "query", [1000, 100, 100])
        hits = [gc.Alignment(1, 500, 500, 1, 99, "r_1", "q_1"),
                gc.Alignment(1, 500, 501, 1000, 99, "r_2", "q_1")]
        rl, ql, _ = gc.place_contigs(ref, qry, hits)
        pair = {"reference": ref, "query": qry, "alignments": hits,
                "reference_layout": rl, "layout": ql}
        fig, axes = plt.subplots(1, 3)
        gc.draw_pair(axes[0], pair, reordered=False)
        gc.draw_pair(axes[1], pair, reordered=True)
        gc.draw_pair(axes[2], pair, reordered=True, transpose=True)
        original_reverse = axes[0].collections[1].get_segments()
        np.testing.assert_array_equal(original_reverse[0], [[0, 500], [500, 0]])
        self.assertEqual(len(axes[1].collections[1].get_segments()), 0)
        for ordinary, mirrored in zip(axes[1].collections[0].get_segments(),
                                      axes[2].collections[0].get_segments()):
            np.testing.assert_array_equal(mirrored, ordinary[:, ::-1])
        plt.close(fig)

    def test_cached_pair_exports_reference_flips_without_changing_alignments(self):
        ref = genome("r", "reference", [500, 500])
        ref.contigs[0].sequence = "ACGTT" * 100
        ref.contigs[1].sequence = "CGTAA" * 100
        qry = genome("q", "query", [1000, 100, 100])
        with tempfile.TemporaryDirectory() as temporary:
            out = Path(temporary)
            folder = out / "nucmer" / "r__q"
            folder.mkdir(parents=True)
            (folder / "alignment.delta").write_text("original raw delta\n")
            (folder / "filtered.delta").write_text("original filtered delta\n")
            (folder / "coords.tsv").write_text(
                "1\t500\t500\t1\t500\t500\t99\tr_1\tq_1\n"
                "1\t500\t501\t1000\t500\t500\t99\tr_2\tq_1\n")
            files = ["alignment.delta", "filtered.delta", "coords.tsv"]
            original = {name: (folder / name).read_bytes() for name in files}
            gc.mark_done(folder, "signature", files)
            with patch.object(gc, "command") as external:
                pair = gc.run_pair(ref, qry, out, {}, None, "signature", False)
                external.assert_not_called()
            reoriented = gc.read_fasta(folder / "reference_reoriented.fna", "x")
            self.assertEqual(reoriented[0].sequence, "AACGT" * 100)
            self.assertEqual(reoriented[1].sequence, "CGTAA" * 100)
            self.assertEqual(ref.contigs[0].sequence, "ACGTT" * 100)
            with (folder / "reference_contig_order.tsv").open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual([row["strand"] for row in rows], ["-", "+"])
            self.assertEqual(pair["summary"][-2:], [1, 0])
            for name in files:
                self.assertEqual((folder / name).read_bytes(), original[name])


class InputAndAniTests(unittest.TestCase):
    def test_gzip_lowercase_whitespace_and_duplicate_ids(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "genome.fna.gz"
            with gzip.open(path, "wt") as handle:
                handle.write(">a description\nacgt nn\n>b\nRYKM\n")
            result = gc.read_fasta(path, "g0001")
            self.assertEqual([r.sequence for r in result], ["ACGTNN", "RYKM"])
            path = Path(temporary) / "bad.fa"
            path.write_text(">a\nACTG\n>a duplicate\nACTG\n")
            with self.assertRaisesRegex(ValueError, "Duplicate"):
                gc.read_fasta(path, "g0001")

    def test_show_coords_and_empty_file(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "coords.tsv"
            ref, qry = genome("r", "r", [1000]), genome("q", "q", [1000])
            path.write_text("1\t1000\t1000\t1\t1000\t1000\t98.20\tr_1\tq_1\n")
            result = gc.parse_coords(path, ref, qry)
            self.assertEqual(len(result), 1)
            self.assertFalse(result[0].forward)
            path.write_text("")
            self.assertEqual(gc.parse_coords(path, ref, qry), [])
            path.write_text("1 1001 1 1000 1001 1000 98.2 r_1 q_1\n")
            with self.assertRaisesRegex(ValueError, "Invalid coordinates"):
                gc.parse_coords(path, ref, qry)

    def test_ani_both_one_and_neither_direction(self):
        import numpy as np
        with tempfile.TemporaryDirectory() as temporary:
            out = Path(temporary)
            (out / "ani").mkdir()
            raw = out / "ani" / "fastani.raw.tsv"
            raw.write_text("inputs/a.fna\tinputs/b.fna\t98\t80\t100\n"
                           "inputs/b.fna\tinputs/a.fna\t96\t75\t100\n"
                           "inputs/a.fna\tinputs/c.fna\t90\t25\t100\n")
            gc.mark_done(out / "ani", "signature", [raw.name])
            genomes = [genome(c, c, [10000]) for c in "abc"]
            matrix, directions = gc.run_ani(genomes, out, {}, None, "signature")
            np.testing.assert_equal(matrix, [[100, 97, 90], [97, 100, np.nan], [90, np.nan, 100]])
            self.assertEqual(directions[0, 1], 2)
            self.assertEqual(directions[0, 2], 1)
            self.assertEqual(directions[1, 2], 0)
            self.assertIn("NA", (out / "ani_matrix.tsv").read_text())

    def test_cache_detects_modified_alignment(self):
        with tempfile.TemporaryDirectory() as temporary:
            folder = Path(temporary)
            (folder / "coords.tsv").write_text("original")
            gc.mark_done(folder, "signature", ["coords.tsv"])
            self.assertTrue(gc.cache_valid(folder, "signature", ["coords.tsv"]))
            (folder / "coords.tsv").write_text("changed")
            self.assertFalse(gc.cache_valid(folder, "signature", ["coords.tsv"]))

    def test_all_short_genomes_do_not_abort_nucmer_workflow(self):
        import numpy as np
        with tempfile.TemporaryDirectory() as temporary:
            out = Path(temporary)
            genomes = [genome("a", "short_a", [1000]), genome("b", "short_b", [500, 500])]
            args = SimpleNamespace(frag_len=3000, threads=1, min_fraction=0.2)
            with patch.object(gc, "command") as external, contextlib.redirect_stderr(io.StringIO()):
                matrix, directions = gc.run_ani(genomes, out, {}, args, "signature")
                external.assert_not_called()
            self.assertTrue(np.isnan(matrix[0, 1]))
            self.assertEqual(directions[0, 1], 0)
            self.assertIn("short_a", (out / "ani" / "skipped_genomes.tsv").read_text())


# These stand-ins check process orchestration, not the scientific accuracy of FastANI/MUMmer.
FAKE_TOOL = r'''#!PYTHON
import os
from pathlib import Path
import sys
name = Path(sys.argv[0]).name
args = sys.argv[1:]
if "--version" in args:
    print(name + " fixture 1.0"); sys.exit(0)
if "--help" in args:
    print("--threads"); sys.exit(0)
with Path(os.environ["FIXTURE_LOG"]).open("a") as log:
    log.write(name + "\n")
if name == "fastANI":
    genomes = Path(args[args.index("--ql") + 1]).read_text().splitlines()
    with Path(args[args.index("-o") + 1]).open("w") as output:
        for i, a in enumerate(genomes):
            for j, b in enumerate(genomes):
                if i == j or {i, j} == {0, 1}:
                    output.write(f"{a}\t{b}\t{100 if i == j else 98}\t10\t10\n")
elif name == "nucmer":
    ref, qry = args[-2:]
    assert not any(c.isspace() for c in ref + qry)
    Path("alignment.delta").write_text(ref + " " + qry + "\nNUCMER\n")
elif name == "delta-filter":
    print(Path(args[-1]).read_text(), end="")
elif name == "show-coords":
    ref, qry = Path(args[-1]).read_text().splitlines()[0].split()
    rid = Path(ref).read_text().splitlines()[0][1:]
    qids = [line[1:] for line in Path(qry).read_text().splitlines() if line.startswith(">")]
    if "g0003" not in ref + qry:
        print(f"501\t1000\t500\t1\t500\t500\t98\t{rid}\t{qids[0]}")
        print(f"1\t500\t1\t500\t500\t500\t98\t{rid}\t{qids[1]}")
'''


class WorkflowTests(unittest.TestCase):
    def test_cli_help(self):
        result = subprocess.run([sys.executable, str(Path(gc.__file__)), "--help"],
                                capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("--min-identity", result.stdout)

    def test_complete_workflow_resume_and_input_change(self):
        with tempfile.TemporaryDirectory(prefix="genome compare ") as temporary:
            root = Path(temporary)
            bins, inputs, out = root / "bin", root / "input genomes", root / "results with spaces"
            bins.mkdir()
            inputs.mkdir()
            for name in ("fastANI", "nucmer", "delta-filter", "show-coords"):
                path = bins / name
                path.write_text(FAKE_TOOL.replace("#!PYTHON", "#!" + sys.executable))
                path.chmod(0o755)
            (inputs / "A complete.fna").write_text(">ref\n" + "ACGT" * 2500 + "\n")
            (inputs / "B draft.fna").write_text(">reverse\n" + "ACGTT" * 1000 + "\n>forward\n" + "CGTAA" * 1000 + "\n")
            (inputs / "C ROWS & unrelated.fna").write_text(">c\n" + "GGCC" * 2500 + "\n")
            log = root / "calls.txt"
            env = {"PATH": str(bins) + os.pathsep + os.environ["PATH"], "FIXTURE_LOG": str(log)}
            argv = ["-i", str(inputs), "-o", str(out), "-t", "2", "--jobs", "2", "--dpi", "60"]
            with patch.dict(os.environ, env), contextlib.redirect_stderr(io.StringIO()):
                gc.main(argv)
                self.assertEqual(log.read_text().count("nucmer\n"), 3)
                before = log.read_text()
                original_matrix = (out / "nucmer_matrix_original.png").read_bytes()
                # Recreate the version-1.0.0 manifest/cache format and upgrade it.
                saved = json.loads((out / "run.json").read_text())
                legacy = {key: saved[key] for key in ("tools", "versions", "analysis", "inputs")}
                legacy["script_version"] = "1.0.0"
                legacy_signature = gc.hashlib.sha256(json.dumps(legacy, sort_keys=True).encode()).hexdigest()
                gc.write_json(out / "run.json", {**saved, **legacy, "signature": legacy_signature})
                for marker in out.rglob("alignment.done.json"):
                    data = json.loads(marker.read_text())
                    data["signature"] = legacy_signature
                    gc.write_json(marker, data)
                gc.main(argv + ["--resume"])
                self.assertEqual(log.read_text(), before)
                self.assertEqual((out / "nucmer_matrix_original.png").read_bytes(), original_matrix)
                updated = json.loads((out / "run.json").read_text())
                self.assertEqual(updated["script_version"], gc.VERSION)
                self.assertEqual(updated["signature"], legacy_signature)
                (inputs / "C ROWS & unrelated.fna").write_text(">c\n" + "GGCA" * 2500 + "\n")
                with self.assertRaisesRegex(ValueError, "changed"):
                    gc.main(argv + ["--resume"])
            for name in ("index.html", "ani_heatmap.png", "ani_heatmap.pdf", "nucmer_matrix.png",
                         "nucmer_matrix.pdf", "nucmer_matrix_original.png", "pairwise_summary.tsv"):
                self.assertGreater((out / name).stat().st_size, 50)
            pair_dir = out / "nucmer" / "g0001__g0002"
            reordered = gc.read_fasta(pair_dir / "query_reordered.fna", "x")
            self.assertEqual([c.name for c in reordered], ["forward", "reverse"])
            self.assertEqual(reordered[1].sequence, "AACGT" * 1000)
            matrix = (out / "ani_matrix.tsv").read_text()
            self.assertIn("98.000000", matrix)
            self.assertIn("NA", matrix)
            self.assertIn('class="cell"', (out / "index.html").read_text())
            self.assertIn('C ROWS &amp; unrelated', (out / "index.html").read_text())


@unittest.skipUnless(all(gc.shutil.which(p) for p in ("fastANI", "nucmer", "delta-filter", "show-coords")),
                     "FastANI and MUMmer executables are not installed")
class NativeToolTests(unittest.TestCase):
    def test_identical_sequence_fragmented_and_reversed(self):
        import random
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            inputs, out = root / "genomes", root / "results"
            inputs.mkdir()
            rng = random.Random(37)
            sequence = "".join(rng.choices("ACGT", k=120000))
            (inputs / "complete.fna").write_text(">chromosome\n" + sequence + "\n")
            pieces = [sequence[i:i + 30000] for i in range(0, len(sequence), 30000)]
            pieces = [pieces[2].translate(gc.COMPLEMENT)[::-1], pieces[0], pieces[3], pieces[1]]
            (inputs / "draft.fna").write_text("".join(f">c{i}\n{s}\n" for i, s in enumerate(pieces)))
            with contextlib.redirect_stderr(io.StringIO()):
                gc.main(["-i", str(inputs), "-o", str(out), "-t", "2", "--dpi", "60"])
            import numpy as np
            value = float((out / "ani_matrix.tsv").read_text().splitlines()[1].split("\t")[2])
            self.assertGreater(value, 99.9)
            pair_dir = out / "nucmer" / "g0001__g0002"
            reconstructed = "".join(c.sequence for c in gc.read_fasta(pair_dir / "query_reordered.fna", "x"))
            self.assertEqual(reconstructed, sequence)
            self.assertTrue(np.isfinite(value))


if __name__ == "__main__":
    unittest.main()
