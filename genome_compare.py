#!/usr/bin/env python3
"""Pairwise FastANI heatmap and reference-guided nucmer dotplot matrices."""

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
from dataclasses import dataclass
from datetime import datetime, timezone
from functools import cached_property
import gzip
import hashlib
import html
import itertools
import json
import math
from pathlib import Path
import shlex
import shutil
from string import Template
import subprocess
import sys
import textwrap

VERSION = "1.1.0"
COMPATIBLE_ALIGNMENT_VERSIONS = {"1.0.0", VERSION}
DNA = set("ACGTRYSWKMBDHVN")
COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")
FORWARD, REVERSE = "#0072B2", "#D55E00"


@dataclass
class Contig:
    uid: str
    header: str
    sequence: str

    @property
    def name(self):
        return self.header.split()[0]


@dataclass
class Genome:
    uid: str
    name: str
    source: Path
    contigs: list

    @cached_property
    def size(self):
        return sum(len(c.sequence) for c in self.contigs)

    @cached_property
    def n50(self):
        subtotal, size = 0, self.size
        for length in sorted((len(c.sequence) for c in self.contigs), reverse=True):
            subtotal += length
            if subtotal * 2 >= size:
                return length


@dataclass(frozen=True)
class Alignment:
    rs: int
    re: int
    qs: int
    qe: int
    identity: float
    rid: str
    qid: str

    @property
    def forward(self):
        return (self.re - self.rs) * (self.qe - self.qs) >= 0

    @property
    def qinterval(self):
        return min(self.qs, self.qe) - 1, max(self.qs, self.qe)


def say(message):
    print(message, file=sys.stderr, flush=True)


def write_json(path, value):
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n")
    tmp.replace(path)


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_tsv(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(fields)
        writer.writerows(rows)


def read_fasta(path, uid):
    opener = gzip.open if path.name.lower().endswith(".gz") else open
    records, header, chunks, seen = [], None, [], set()

    def finish():
        if header is None:
            return
        name = header.split()[0]
        sequence = "".join(chunks).upper()
        if not sequence:
            raise ValueError(f"Empty contig {name!r} in {path}")
        if name in seen:
            raise ValueError(f"Duplicate contig ID {name!r} in {path}")
        invalid = set(sequence) - DNA
        if invalid:
            raise ValueError(f"Non-DNA symbols {sorted(invalid)!r} in {path}: {name}")
        seen.add(name)
        records.append(Contig(f"{uid}_c{len(records) + 1:06d}", header, sequence))

    with opener(path, "rt", encoding="utf-8") as handle:
        for number, line in enumerate(handle, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                finish()
                header, chunks = line[1:].strip(), []
                if not header:
                    raise ValueError(f"Empty FASTA header in {path}, line {number}")
            elif header is None:
                raise ValueError(f"Sequence before FASTA header in {path}, line {number}")
            else:
                chunks.append("".join(line.split()))
    finish()
    if not records:
        raise ValueError(f"No FASTA sequences in {path}")
    return records


def load_genomes(folder, recursive):
    candidates = folder.rglob("*") if recursive else folder.iterdir()
    paths = []
    suffixes = (".fasta", ".fna", ".fa", ".fas", ".fsa")
    for path in candidates:
        name = path.name.lower().removesuffix(".gz")
        if path.is_file() and name.endswith(suffixes):
            paths.append(path)
    paths.sort(key=lambda p: p.relative_to(folder).as_posix().casefold())
    if len(paths) < 2:
        raise ValueError("The input folder must contain at least two genome FASTA files.")
    genomes = []
    for index, path in enumerate(paths, 1):
        uid = f"g{index:04d}"
        name = path.relative_to(folder).as_posix()
        if name.lower().endswith(".gz"):
            name = name[:-3]
        name = name.rsplit(".", 1)[0]
        genomes.append(Genome(uid, name, path, read_fasta(path, uid)))
    names = [g.name for g in genomes]
    if len(set(names)) != len(names):
        raise ValueError("Duplicate genome labels after removing FASTA extensions; rename those files.")
    return genomes


def choose_reference(a, b):
    ordered = sorted((a, b), key=lambda g: (len(g.contigs), -g.n50, -g.size, g.name))
    return ordered[0], ordered[1]


def union_length(intervals):
    total, end = 0, -1
    for start, stop in sorted(intervals):
        total += max(0, stop - max(start, end))
        end = max(end, stop)
    return total


def weighted_median(values):
    values = sorted(values)
    half, subtotal = sum(weight for _, weight in values) / 2, 0
    for value, weight in values:
        subtotal += weight
        if subtotal >= half:
            return value


def make_layout(genome, order=None, flips=None):
    flips = flips or {}
    order = order if order is not None else [c.uid for c in genome.contigs]
    lengths = {c.uid: len(c.sequence) for c in genome.contigs}
    result, offset = {}, 0
    for cid in order:
        result[cid] = (offset, lengths[cid], flips.get(cid, False))
        offset += lengths[cid]
    return result


def joint_orientations(reference, query, alignments):
    """Orient whole contigs on both axes using weighted alignment constraints.

    Strongest constraints seed a spanning forest. Single-contig flips then
    improve total support until stable. Each connected component keeps its
    longest contig in its original orientation to fix the arbitrary global
    strand. Conflicting blocks, including internal inversions, remain visible.
    """
    lengths = {(side, c.uid): len(c.sequence)
               for side, genome in (("reference", reference), ("query", query))
               for c in genome.contigs}
    groups = defaultdict(list)
    for a in alignments:
        groups[a.rid, a.qid].append(a)
    edges = []
    for (rid, qid), hits in groups.items():
        support = []
        for forward in (True, False):
            selected = [a for a in hits if a.forward == forward]
            # Count overlapping hits once on each sequence, including repeats.
            rbp = union_length((min(a.rs, a.re) - 1, max(a.rs, a.re)) for a in selected)
            qbp = union_length(a.qinterval for a in selected)
            support.append(min(rbp, qbp))
        weight = support[0] - support[1]
        if weight:
            edges.append((("reference", rid), ("query", qid), weight))

    parent = {node: node for node in lengths}

    def find(node):
        while parent[node] != node:
            parent[node] = parent[parent[node]]
            node = parent[node]
        return node

    forest, neighbors = defaultdict(list), defaultdict(list)
    for u, v, weight in sorted(edges, key=lambda edge: (-abs(edge[2]), edge[0], edge[1])):
        neighbors[u].append((v, weight))
        neighbors[v].append((u, weight))
        root_u, root_v = find(u), find(v)
        if root_u != root_v:
            parent[root_v] = root_u
            forest[u].append((v, weight < 0))
            forest[v].append((u, weight < 0))

    # A query contig can be the longest, even when the reference has fewer contigs.
    # Ties prefer the reference, followed by input contig order.
    nodes = sorted(lengths, key=lambda node: (-lengths[node], node[0] != "reference", node[1]))
    flips, anchors = {}, set()
    for root in nodes:
        if root in flips:
            continue
        anchors.add(root)
        flips[root] = False
        stack = [root]
        while stack:
            u = stack.pop()
            for v, opposite in forest[u]:
                if v not in flips:
                    flips[v] = flips[u] != opposite
                    stack.append(v)
    # Every accepted change strictly increases an integer-valued support score.
    # This is a deterministic local optimization, not a global optimum guarantee.
    while True:
        changed = False
        for u in nodes:
            if u in anchors:
                continue
            gain = sum(-weight if flips[u] == flips[v] else weight
                       for v, weight in neighbors[u])
            if gain > 0:
                flips[u] = not flips[u]
                changed = True
        if not changed:
            break
    return ({c.uid: flips["reference", c.uid] for c in reference.contigs},
            {c.uid: flips["query", c.uid] for c in query.contigs})


def place_contigs(reference, query, alignments):
    ref_flips, flips = joint_orientations(reference, query, alignments)
    reference_layout = make_layout(reference, flips=ref_flips)
    groups = defaultdict(lambda: defaultdict(list))
    for alignment in alignments:
        groups[alignment.qid][alignment.rid].append(alignment)
    ranks = {c.uid: i for i, c in enumerate(reference.contigs)}
    rows, sort_keys = {}, {}
    for index, contig in enumerate(query.contigs):
        by_ref = groups[contig.uid]
        if not by_ref:
            rows[contig.uid] = ["", "", "+", 0, 0, 0, "unmapped"]
            sort_keys[contig.uid] = (1, index, 0, 0)
            continue
        support = {rid: union_length(a.qinterval for a in hits)
                   for rid, hits in by_ref.items()}
        rid = min(support, key=lambda key: (-support[key], ranks[key]))
        hits = by_ref[rid]
        plus = union_length(a.qinterval for a in hits if a.forward)
        minus = union_length(a.qinterval for a in hits if not a.forward)
        flip = flips[contig.uid]
        same_strand = ref_flips[rid] == flip
        agreeing = [a for a in hits if a.forward == same_strand] or hits
        ref_length = reference_layout[rid][1]
        anchors = [((ref_length + 1 - (a.rs + a.re) / 2) if ref_flips[rid]
                    else (a.rs + a.re) / 2, abs(a.qe - a.qs) + 1) for a in agreeing]
        anchor = weighted_median(anchors)
        ref_share = support[rid] / sum(support.values())
        orientation_share = (plus if same_strand else minus) / (plus + minus)
        covered = union_length(a.qinterval for hits in by_ref.values() for a in hits)
        status = "ambiguous" if min(ref_share, orientation_share) < 0.6 else "placed"
        rows[contig.uid] = [rid, anchor, "-" if flip else "+", covered,
                            ref_share, orientation_share, status]
        sort_keys[contig.uid] = (0, ranks[rid], anchor, index)
    order = sorted(rows, key=lambda cid: sort_keys[cid])
    return reference_layout, make_layout(query, order, flips), rows


def parse_coords(path, reference, query):
    ref_lengths = {c.uid: len(c.sequence) for c in reference.contigs}
    qry_lengths = {c.uid: len(c.sequence) for c in query.contigs}
    result = []
    for number, line in enumerate(path.read_text().splitlines(), 1):
        if not line.strip():
            continue
        fields = line.split()
        if len(fields) != 9:
            raise ValueError(f"Expected nine show-coords -THr fields: {path}, line {number}")
        rs, re, qs, qe = map(int, fields[:4])
        rid, qid = fields[7:9]
        identity = float(fields[6])
        if rid not in ref_lengths or qid not in qry_lengths:
            raise ValueError(f"Unknown contig in {path}, line {number}")
        if not (1 <= rs <= ref_lengths[rid] and 1 <= re <= ref_lengths[rid]
                and 1 <= qs <= qry_lengths[qid] and 1 <= qe <= qry_lengths[qid]
                and 0 <= identity <= 100):
            raise ValueError(f"Invalid coordinates or identity in {path}, line {number}")
        result.append(Alignment(rs, re, qs, qe, identity, rid, qid))
    return result


def command(args, cwd, log, stdout=None):
    with log.open("a", encoding="utf-8") as handle:
        handle.write("\n$ " + shlex.join(map(str, args)) + "\n")
        handle.flush()
        if stdout is None:
            status = subprocess.run(args, cwd=cwd, stdout=handle, stderr=handle).returncode
        else:
            with stdout.open("w", encoding="utf-8") as output:
                status = subprocess.run(args, cwd=cwd, stdout=output, stderr=handle).returncode
    if status:
        raise RuntimeError(f"{Path(args[0]).name} exited with code {status}; see {log}")


def cache_valid(folder, signature, filenames):
    marker = folder / "alignment.done.json"
    if not marker.exists():
        return False
    try:
        saved = json.loads(marker.read_text())
        return saved["signature"] == signature and all(
            (folder / name).is_file() and sha256(folder / name) == saved["files"][name]
            for name in filenames)
    except (KeyError, ValueError, OSError):
        return False


def mark_done(folder, signature, filenames):
    write_json(folder / "alignment.done.json", {
        "signature": signature, "files": {n: sha256(folder / n) for n in filenames}})


def prepare_inputs(genomes, out):
    folder = out / "inputs"
    folder.mkdir(exist_ok=True)
    stats, contigs = [], []
    for genome in genomes:
        with (folder / f"{genome.uid}.fna").open("w") as handle:
            for c in genome.contigs:
                handle.write(f">{c.uid}\n")
                handle.write("\n".join(textwrap.wrap(c.sequence, 80)) + "\n")
                contigs.append([genome.uid, genome.name, c.uid, c.name,
                                len(c.sequence), c.header])
        stats.append([genome.uid, genome.name, str(genome.source), len(genome.contigs),
                      genome.size, genome.n50, max(len(c.sequence) for c in genome.contigs)])
    write_tsv(out / "genomes.tsv", ["genome_id", "genome", "source", "contigs",
                                   "total_bp", "n50_bp", "longest_contig_bp"], stats)
    write_tsv(out / "contigs.tsv", ["genome_id", "genome", "normalized_contig_id",
                                   "original_contig_id", "length_bp", "original_header"], contigs)
    (folder / "genomes.txt").write_text("".join(f"inputs/{g.uid}.fna\n" for g in genomes))


def run_ani(genomes, out, tools, args, signature):
    import numpy as np
    folder = out / "ani"
    folder.mkdir(exist_ok=True)
    raw = folder / "fastani.raw.tsv"
    if not cache_valid(folder, signature, [raw.name]):
        raw.unlink(missing_ok=True)
        eligible = [g for g in genomes if max(len(c.sequence) for c in g.contigs) >= args.frag_len]
        (folder / "genomes_eligible.txt").write_text("".join(f"inputs/{g.uid}.fna\n" for g in eligible))
        write_tsv(folder / "skipped_genomes.tsv", ["genome", "reason"],
                  ([g.name, "No contig reaches the FastANI fragment length"]
                   for g in genomes if g not in eligible))
        if len(eligible) >= 2:
            command([tools["fastANI"], "--ql", "ani/genomes_eligible.txt", "--rl", "ani/genomes_eligible.txt",
                     "-t", str(args.threads), "--fragLen", str(args.frag_len), "--minFraction",
                     str(args.min_fraction), "-o", "ani/fastani.raw.tsv"], out, folder / "fastani.log")
        else:
            say("FastANI: fewer than two genomes have a contig long enough; off-diagonal ANI values are NA.")
        # FastANI may create no file at all when no pairs pass its reporting thresholds.
        raw.touch(exist_ok=True)
        mark_done(folder, signature, [raw.name])
    ids = {f"inputs/{g.uid}.fna": i for i, g in enumerate(genomes)}
    directional = {}
    for number, line in enumerate(raw.read_text().splitlines(), 1):
        if not line.strip():
            continue
        fields = line.split()
        if len(fields) != 5 or fields[0] not in ids or fields[1] not in ids:
            raise ValueError(f"Unexpected FastANI output at line {number}: {raw}")
        identity, mapped, total = float(fields[2]), int(fields[3]), int(fields[4])
        if not (math.isfinite(identity) and 0 <= identity <= 100 and 0 <= mapped <= total and total > 0):
            raise ValueError(f"Invalid FastANI result at line {number}: {raw}")
        directional[ids[fields[0]], ids[fields[1]]] = (identity, mapped, total)
    n = len(genomes)
    matrix, directions = np.full((n, n), np.nan), np.zeros((n, n), dtype=int)
    np.fill_diagonal(matrix, 100.0)
    np.fill_diagonal(directions, 2)
    rows = []
    for i, j in itertools.combinations(range(n), 2):
        ab, ba = directional.get((i, j)), directional.get((j, i))
        values = [hit[0] for hit in (ab, ba) if hit is not None]
        value = sum(values) / len(values) if values else float("nan")
        matrix[i, j] = matrix[j, i] = value
        directions[i, j] = directions[j, i] = len(values)
        rows.append([genomes[i].name, genomes[j].name, fmt(value), len(values),
                     fmt(ab[0]) if ab else "NA", fmt(ba[0]) if ba else "NA",
                     fmt(ab[1] / ab[2]) if ab else "NA", fmt(ba[1] / ba[2]) if ba else "NA"])
    write_tsv(folder / "ani_pairs.tsv", ["genome_a", "genome_b", "mean_ani_percent",
              "directions_reported", "ani_a_to_b", "ani_b_to_a", "fragment_fraction_a_to_b",
              "fragment_fraction_b_to_a"], rows)
    labels = [g.name for g in genomes]
    write_tsv(out / "ani_matrix.tsv", ["genome"] + labels,
              ([g.name] + [fmt(x) for x in matrix[i]] for i, g in enumerate(genomes)))
    write_tsv(folder / "ani_directions.tsv", ["genome"] + labels,
              ([g.name] + list(directions[i]) for i, g in enumerate(genomes)))
    return matrix, directions


def fmt(value):
    return f"{value:.6f}" if math.isfinite(value) else "NA"


def aligned_fraction(alignments, side, genome):
    intervals = defaultdict(list)
    for a in alignments:
        cid, start, end = (a.rid, a.rs, a.re) if side == "reference" else (a.qid, a.qs, a.qe)
        intervals[cid].append((min(start, end) - 1, max(start, end)))
    return sum(union_length(hits) for hits in intervals.values()) / genome.size


def run_pair(a, b, out, tools, args, signature, nucmer_threads):
    reference, query = choose_reference(a, b)
    folder = out / "nucmer" / f"{a.uid}__{b.uid}"
    folder.mkdir(parents=True, exist_ok=True)
    files = ["alignment.delta", "filtered.delta", "coords.tsv"]
    if not cache_valid(folder, signature, files):
        cmd = [tools["nucmer"], "-p", "alignment", "-l", str(args.min_match),
               "-c", str(args.min_cluster)]
        if nucmer_threads:
            cmd += ["--threads", str(max(1, args.threads // args.jobs))]
        if args.maxmatch:
            cmd += ["--maxmatch"]
        # Relative, whitespace-free paths prevent ambiguous filenames in the delta header.
        cmd += [f"../../inputs/{reference.uid}.fna", f"../../inputs/{query.uid}.fna"]
        command(cmd, folder, folder / "commands.log")
        command([tools["delta-filter"], "-m", "-i", str(args.min_identity), "-l",
                 str(args.min_length), "alignment.delta"], folder, folder / "commands.log",
                folder / "filtered.delta")
        command([tools["show-coords"], "-T", "-H", "-r", "filtered.delta"], folder,
                folder / "commands.log", folder / "coords.tsv")
        mark_done(folder, signature, files)
    alignments = parse_coords(folder / "coords.tsv", reference, query)
    reference_layout, layout, placements = place_contigs(reference, query, alignments)
    ref_by_id = {c.uid: c.name for c in reference.contigs}
    qry_by_id = {c.uid: c for c in query.contigs}
    rows = []
    with (folder / "query_reordered.fna").open("w") as handle:
        for rank, cid in enumerate(layout, 1):
            contig = qry_by_id[cid]
            rid, anchor, strand, covered, ref_share, orient_share, status = placements[cid]
            start, length, flip = layout[cid]
            sequence = contig.sequence.translate(COMPLEMENT)[::-1] if flip else contig.sequence
            handle.write(f">{contig.header} [genome_compare_strand={strand}]\n")
            handle.write("\n".join(textwrap.wrap(sequence, 80)) + "\n")
            rows.append([rank, cid, contig.name, length, strand, rid, ref_by_id.get(rid, ""),
                         anchor, covered, f"{ref_share:.6f}", f"{orient_share:.6f}", status,
                         start, start + length])
    write_tsv(folder / "query_contig_order.tsv", ["rank", "normalized_contig_id",
              "original_contig_id", "length_bp", "strand", "primary_reference_contig_id",
              "primary_reference_original_id", "reference_anchor_1based", "aligned_query_bp",
              "primary_reference_support_share", "orientation_support_share", "placement_status",
              "display_start_0based", "display_end_exclusive"], rows)
    write_tsv(folder / "reference_contig_order.tsv", ["rank", "normalized_contig_id",
              "original_contig_id", "display_start_0based", "display_end_exclusive", "strand"],
              ([i, c.uid, c.name, off, off + length, "-" if flip else "+"]
               for i, (c, (off, length, flip)) in enumerate(
                   zip(reference.contigs, reference_layout.values()), 1)))
    with (folder / "reference_reoriented.fna").open("w") as handle:
        for c in reference.contigs:
            flip = reference_layout[c.uid][2]
            sequence = c.sequence.translate(COMPLEMENT)[::-1] if flip else c.sequence
            handle.write(f">{c.header} [genome_compare_strand={'-' if flip else '+'}]\n")
            handle.write("\n".join(textwrap.wrap(sequence, 80)) + "\n")
    summary = [a.name, b.name, reference.name, query.name, len(alignments),
               fmt(aligned_fraction(alignments, "reference", reference)),
               fmt(aligned_fraction(alignments, "query", query)),
               sum(p[-1] == "placed" for p in placements.values()),
               sum(p[-1] == "ambiguous" for p in placements.values()),
               sum(p[-1] == "unmapped" for p in placements.values()), folder.relative_to(out).as_posix(),
               sum(entry[2] for entry in reference_layout.values()),
               sum(entry[2] for entry in layout.values())]
    return {"a": a, "b": b, "reference": reference, "query": query, "alignments": alignments,
            "reference_layout": reference_layout, "layout": layout, "folder": folder, "summary": summary}


def boundary_coords(start, end):
    """Convert 1-based inclusive directed endpoints to 0-based directed boundaries."""
    return (start - 1, end) if start <= end else (start, end - 1)


def transform(start, end, entry):
    offset, length, reverse = entry
    start, end = boundary_coords(start, end)
    if reverse:
        start, end = length - start, length - end
    return start + offset, end + offset


def draw_pair(ax, pair, reordered, transpose=False, small=False):
    from matplotlib.collections import LineCollection
    reference, query = pair["reference"], pair["query"]
    rl = pair["reference_layout"] if reordered else make_layout(reference)
    ql = pair["layout"] if reordered else make_layout(query)
    forward, reverse = [], []
    for a in pair["alignments"]:
        x = transform(a.rs, a.re, rl[a.rid])
        y = transform(a.qs, a.qe, ql[a.qid])
        positive = (x[1] - x[0]) * (y[1] - y[0]) >= 0
        if transpose:
            x, y = y, x
        (forward if positive else reverse).append([(x[0], y[0]), (x[1], y[1])])
    for segments, color in ((forward, FORWARD), (reverse, REVERSE)):
        ax.add_collection(LineCollection(segments, colors=color, linewidths=0.7 if small else 1.0))
    xgen, ygen = (query, reference) if transpose else (reference, query)
    xl, yl = (ql, rl) if transpose else (rl, ql)
    ax.set_xlim(0, xgen.size)
    ax.set_ylim(0, ygen.size)
    # Keep every contig boundary; batching into collections is efficient for fragmented assemblies.
    xs = [offset for offset, _, _ in list(xl.values())[1:]]
    ys = [offset for offset, _, _ in list(yl.values())[1:]]
    boundaries = [[(x, 0), (x, ygen.size)] for x in xs]
    boundaries += [[(0, y), (xgen.size, y)] for y in ys]
    ax.add_collection(LineCollection(boundaries, colors="#999999", linewidths=0.25,
                                     alpha=0.35, zorder=0))
    if not pair["alignments"]:
        ax.text(0.5, 0.5, "No retained\nalignments", ha="center", va="center",
                transform=ax.transAxes, fontsize=7 if small else 11, color="#666666")
    for spine in ax.spines.values():
        spine.set_color("#cccccc")
    if small:
        ax.set_xticks([])
        ax.set_yticks([])
    else:
        from matplotlib.ticker import FuncFormatter, MaxNLocator
        for axis in (ax.xaxis, ax.yaxis):
            axis.set_major_formatter(FuncFormatter(lambda x, _: f"{x / 1e6:g}"))
            axis.set_major_locator(MaxNLocator(5))
        ax.set_xlabel(f"{xgen.name} (Mb)")
        ax.set_ylabel(f"{ygen.name} (Mb)")


def save_figure(fig, prefix, dpi):
    fig.savefig(prefix.with_suffix(".png"), dpi=dpi)
    fig.savefig(prefix.with_suffix(".pdf"))


def plot_ani(genomes, matrix, directions, out, args):
    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.colors import Normalize
    n = len(genomes)
    side = max(6.5, n * 0.55 + 3)
    fig, ax = plt.subplots(figsize=(side, side))
    finite = matrix[np.isfinite(matrix)]
    lower = min(99.0, math.floor(float(finite.min())))
    cmap = plt.get_cmap("viridis").copy()
    cmap.set_bad("#dedede")
    picture = ax.imshow(np.ma.masked_invalid(matrix), cmap=cmap, norm=Normalize(lower, 100))
    labels = [textwrap.fill(g.name, 32, break_long_words=True) for g in genomes]
    ax.set_xticks(range(n), labels, rotation=90, fontsize=max(6, 10 - n // 10))
    ax.set_yticks(range(n), labels, fontsize=max(6, 10 - n // 10))
    if n <= 40:
        for i in range(n):
            for j in range(n):
                value = matrix[i, j]
                label = "NA" if not math.isfinite(value) else f"{value:.2f}"
                if i != j and directions[i, j] == 1:
                    label += "*"
                color = "black" if not math.isfinite(value) or picture.norm(value) > 0.55 else "white"
                ax.text(j, i, label, ha="center", va="center", color=color,
                        fontsize=max(4, 10 - n // 6))
    fig.colorbar(picture, ax=ax, shrink=0.7, label="ANI (%)")
    ax.set_title("Pairwise ANI", pad=16)
    fig.text(0.5, 0.015, "Mean of reported directions; * = one direction only; NA = no estimate.\n"
             "Diagonal = 100% by definition. Genome order follows filenames.", ha="center", fontsize=8)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    save_figure(fig, out / "ani_heatmap", args.dpi)
    plt.close(fig)


def plot_matrices(genomes, pairs, out, args):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    n = len(genomes)
    lookup = {frozenset((p["a"].uid, p["b"].uid)): p for p in pairs}
    regions = []
    legend = [Line2D([0], [0], color=FORWARD, label="Forward in displayed orientation"),
              Line2D([0], [0], color=REVERSE, label="Reverse in displayed orientation")]
    for reordered in (True, False):
        side = max(7, n * args.cell_size + 2.5)
        fig, axes = plt.subplots(n, n, figsize=(side, side), squeeze=False)
        for i, row in enumerate(genomes):
            for j, col in enumerate(genomes):
                ax = axes[i, j]
                if i == j:
                    ax.set_facecolor("#f0f3f5")
                    ax.set_xticks([])
                    ax.set_yticks([])
                    ax.text(0.5, 0.5, f"Self\n{len(row.contigs)} contig(s)\nN50 {row.n50:,} bp",
                            ha="center", va="center", transform=ax.transAxes, fontsize=7)
                else:
                    pair = lookup[frozenset((row.uid, col.uid))]
                    draw_pair(ax, pair, reordered, transpose=col.uid != pair["reference"].uid, small=True)
                    ax.text(0.03, 0.97, "ref: column" if col.uid == pair["reference"].uid else "ref: row",
                            transform=ax.transAxes, ha="left", va="top", fontsize=5,
                            bbox={"facecolor": "white", "alpha": 0.7, "edgecolor": "none", "pad": 1})
                if i == 0:
                    ax.set_title(textwrap.fill(col.name, 25), fontsize=8, pad=8)
                if j == 0:
                    ax.set_ylabel(textwrap.fill(row.name, 25), fontsize=8)
        title = "Nucmer: contigs oriented on both axes" if reordered else "Nucmer: original contig order"
        fig.suptitle(title, y=0.985, fontsize=14)
        fig.legend(handles=legend, loc="upper center", bbox_to_anchor=(0.5, 0.96),
                   ncol=2, frameon=False, fontsize=8)
        fig.text(0.5, 0.015, "x = column genome; y = row genome. Grey lines = contig boundaries.\n"
                 "Reference chosen separately for each pair; contig coordinates can change between cells.",
                 ha="center", fontsize=8)
        fig.subplots_adjust(left=0.15, bottom=0.065, right=0.985, top=0.88, hspace=0.08, wspace=0.08)
        prefix = out / ("nucmer_matrix" if reordered else "nucmer_matrix_original")
        save_figure(fig, prefix, args.dpi)
        if reordered:
            for i, row in enumerate(genomes):
                for j, col in enumerate(genomes):
                    if i == j:
                        continue
                    box = axes[i, j].get_position()
                    pair = lookup[frozenset((row.uid, col.uid))]
                    regions.append({"left": box.x0 * 100, "top": (1 - box.y1) * 100,
                                    "width": box.width * 100, "height": box.height * 100,
                                    "href": pair["folder"].relative_to(out).as_posix() + "/dotplot.png",
                                    "title": f"{row.name} vs {col.name}"})
        plt.close(fig)
    for pair in pairs:
        fig, axes = plt.subplots(1, 2, figsize=(12, 5))
        for ax, reordered in zip(axes, (False, True)):
            draw_pair(ax, pair, reordered)
            ax.set_title("Original order and orientation" if not reordered else "Both axes oriented; query reordered")
        fig.suptitle(f"Reference: {pair['reference'].name} | Query: {pair['query'].name}", fontsize=11)
        fig.legend(handles=legend, loc="lower center", ncol=2, frameon=False, fontsize=8)
        fig.tight_layout(rect=(0, 0.07, 1, 0.94))
        save_figure(fig, pair["folder"] / "dotplot", args.dpi)
        plt.close(fig)
    return regions


def write_report(out, regions, pairs):
    overlays = []
    for region in regions:
        style = ";".join(f"{k}:{region[k]:.6f}%" for k in ("left", "top", "width", "height"))
        overlays.append(f'<a class="cell" style="{style}" href="{region["href"]}" '
                        f'title="{html.escape(region["title"], quote=True)}"></a>')
    rows = "".join(f'<tr><td>{html.escape(p["a"].name)}</td><td>{html.escape(p["b"].name)}</td>'
                   f'<td>{html.escape(p["reference"].name)}</td>'
                   f'<td><a href="{p["folder"].relative_to(out).as_posix()}/dotplot.png">Dotplots</a></td></tr>'
                   for p in pairs)
    page = """<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>Genome comparisons</title>
<style>body{font:16px system-ui,sans-serif;max-width:1250px;margin:32px auto;padding:0 20px;color:#182735}
img{width:100%;height:auto}figure{margin:25px 0}.matrix{position:relative}.cell{position:absolute}
.cell:hover{outline:2px solid #0072B2;background:#0072B210}a{color:#00689a}
table{border-collapse:collapse}td,th{padding:8px 16px;border-bottom:1px solid #ddd;text-align:left}
summary{cursor:pointer}p{line-height:1.5}</style><h1>Genome comparisons</h1>
<p>Open the PNG or PDF files for full resolution. Click a pair in the reordered matrix to inspect
its original and reordered dotplots. Everything in this report works offline.</p>
<h2>ANI</h2><p>Mean of available FastANI directions; * means one direction only.
NA means no estimate. Self comparisons are set to 100%. See the fragment fractions in
<a href="ani/ani_pairs.tsv">ani_pairs.tsv</a> when interpreting high ANI.</p>
<a href="ani_heatmap.pdf">PDF</a> · <a href="ani_matrix.tsv">Matrix TSV</a>
<figure><img src="ani_heatmap.png" alt="ANI heatmap"></figure>
<h2>Nucmer: reordered contigs</h2><p>x = column genome; y = row genome.
The less fragmented genome is the reference for each pair. Its contig order stays fixed.
Whole contigs on either axis can be reverse complemented, and query contigs are ordered
against the oriented reference. Joint orientation follows aligned-base support; conflicting
blocks and inversions within contigs can remain reverse oriented.
Grey lines mark contig boundaries. Blue and orange show forward and reverse alignments
in the displayed orientation. Each line represents an alignment block.</p>
<p>Ordering is inferred separately for each pair and can obscure rearrangements between contigs.
It does not establish chromosome structure, contig joins, or gap sizes.
Inspect the original-order matrix and placement tables as well.</p>
<a href="nucmer_matrix.pdf">PDF</a> · <a href="pairwise_summary.tsv">Pair summary TSV</a>
<figure class="matrix"><img src="nucmer_matrix.png" alt="Reordered nucmer dotplot matrix">$OVERLAYS</figure>
<details><summary>Show original contig order and orientation</summary>
<a href="nucmer_matrix_original.pdf">PDF</a>
<figure><img src="nucmer_matrix_original.png" alt="Original nucmer dotplot matrix"></figure></details>
<h2>Individual pairs</h2><table><tr><th>Genome A</th><th>Genome B</th><th>Reference</th><th>Plots</th></tr>
\x24ROWS</table></html>"""
    (out / "index.html").write_text(Template(page).substitute(OVERLAYS="".join(overlays), ROWS=rows),
                                    encoding="utf-8")


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("-i", "--input", type=Path, required=True, help="Folder of genome FASTAs; one file per genome")
    parser.add_argument("-o", "--output", type=Path, required=True, help="New or empty results folder")
    parser.add_argument("-t", "--threads", type=int, default=8, help="Total CPU threads")
    parser.add_argument("-j", "--jobs", type=int, default=1, help="Concurrent nucmer pairs; threads divided among jobs")
    parser.add_argument("--recursive", action="store_true", help="Find FASTAs in input subfolders too")
    parser.add_argument("--resume", action="store_true", help="Reuse completed alignments after verifying inputs and settings")
    parser.add_argument("--min-identity", type=float, default=80, help="Minimum nucmer block identity (%%)")
    parser.add_argument("--min-length", type=int, default=500, help="Minimum nucmer alignment length (bp)")
    parser.add_argument("--min-match", type=int, default=20, help="Nucmer minimum exact seed length (bp)")
    parser.add_argument("--min-cluster", type=int, default=65, help="Nucmer minimum seed-cluster length (bp)")
    parser.add_argument("--maxmatch", action="store_true", help="Also seed nucmer with repetitive matches; can be expensive")
    parser.add_argument("--frag-len", type=int, default=3000, help="FastANI fragment length (bp)")
    parser.add_argument("--min-fraction", type=float, default=0.2, help="FastANI minimum shared fraction")
    parser.add_argument("--cell-size", type=float, default=1.5, help="Matrix cell size in inches")
    parser.add_argument("--dpi", type=int, default=180, help="PNG resolution; PDF remains vector")
    parser.add_argument("--version", action="version", version=VERSION)
    args = parser.parse_args(argv)
    if min(args.threads, args.jobs, args.min_length, args.min_match, args.min_cluster, args.frag_len) < 1:
        parser.error("Thread, job, fragment and alignment lengths must be positive.")
    if not 0 <= args.min_identity <= 100 or not 0 < args.min_fraction <= 1:
        parser.error("Identity must be 0–100; minimum fraction must be >0 and <=1.")
    if not 0.5 <= args.cell_size <= 5 or not 50 <= args.dpi <= 600:
        parser.error("Cell size must be 0.5–5 inches; DPI must be 50–600.")
    args.jobs = min(args.jobs, args.threads)
    return args


def main(argv=None):
    args = parse_args(argv)
    try:
        import matplotlib
        import numpy  # noqa: F401
    except ImportError as error:
        raise RuntimeError("Install the supplied environment.yml first.") from error
    matplotlib.use("Agg")
    source, out = args.input.expanduser().resolve(), args.output.expanduser().resolve()
    if not source.is_dir():
        raise ValueError(f"Input folder does not exist: {source}")
    if out == source or out in source.parents or source in out.parents:
        raise ValueError("Keep the input and results folders separate; neither can contain the other.")
    if out.exists() and not out.is_dir():
        raise ValueError(f"Output path is not a directory: {out}")
    if out.exists() and any(out.iterdir()) and not args.resume:
        raise ValueError(f"Output folder is not empty: {out}. Use --resume or choose a new folder.")
    tools = {name: shutil.which(name) for name in ("fastANI", "nucmer", "delta-filter", "show-coords")}
    missing = [name for name, path in tools.items() if path is None]
    if missing:
        raise RuntimeError("Missing executables: " + ", ".join(missing) + ". Activate the supplied conda environment.")
    tools = {name: str(Path(path).resolve()) for name, path in tools.items()}
    versions = {}
    for name in ("fastANI", "nucmer"):
        result = subprocess.run([tools[name], "--version"], capture_output=True, text=True)
        versions[name] = (result.stdout + result.stderr).strip()
    nucmer_help = subprocess.run([tools["nucmer"], "--help"], capture_output=True, text=True)
    has_threads = "--threads" in nucmer_help.stdout + nucmer_help.stderr
    say("Reading genomes...")
    genomes = load_genomes(source, args.recursive)
    for g in genomes:
        if g.n50 < 10000:
            say(f"Note: {g.name}: N50 {g.n50:,} bp; FastANI estimates may be less reliable for highly fragmented inputs.")
        if max(len(c.sequence) for c in g.contigs) < args.frag_len:
            say(f"Note: {g.name}: no contig reaches the FastANI fragment length ({args.frag_len:,} bp).")
    analysis_keys = ("min_identity", "min_length", "min_match", "min_cluster", "maxmatch", "frag_len", "min_fraction")
    manifest = {"tools": tools, "versions": versions,
                "analysis": {key: getattr(args, key) for key in analysis_keys},
                "inputs": [{"name": g.name, "sha256": sha256(g.source)} for g in genomes]}
    signature = hashlib.sha256(json.dumps(manifest, sort_keys=True).encode()).hexdigest()
    if args.resume:
        if not (out / "run.json").exists():
            raise ValueError("--resume requires an existing run.json in the output folder.")
        previous = json.loads((out / "run.json").read_text())
        if (previous.get("script_version") not in COMPATIBLE_ALIGNMENT_VERSIONS
                or any(previous.get(key) != value for key, value in manifest.items())
                or not isinstance(previous.get("signature"), str)):
            raise ValueError("Inputs, analysis settings, or tools changed. Use a new output folder.")
        # Version 1.0.0 included the rendering version in its cache signature.
        # Keep that verified alignment signature when upgrading only the layout.
        signature = previous["signature"]
    out.mkdir(parents=True, exist_ok=True)
    write_json(out / "run.json", {"signature": signature, "script_version": VERSION, **manifest,
               "updated_utc": datetime.now(timezone.utc).isoformat(),
               "command": sys.argv, "threads": args.threads, "jobs": args.jobs})
    prepare_inputs(genomes, out)
    say(f"FastANI: {len(genomes)} genomes, both comparison directions...")
    matrix, directions = run_ani(genomes, out, tools, args, signature)
    reported_pairs = sum(directions[i, j] > 0 for i, j in itertools.combinations(range(len(genomes)), 2))
    say(f"FastANI: estimates reported for {reported_pairs}/{len(genomes) * (len(genomes) - 1) // 2} pairs.")
    plot_ani(genomes, matrix, directions, out, args)
    combinations = list(itertools.combinations(genomes, 2))
    args.jobs = min(args.jobs, len(combinations))
    say(f"Nucmer: {len(combinations)} unique pairs, {args.jobs} concurrent job(s)...")
    pairs = []
    with ThreadPoolExecutor(max_workers=args.jobs) as executor:
        futures = [executor.submit(run_pair, a, b, out, tools, args, signature, has_threads)
                   for a, b in combinations]
        for future in as_completed(futures):
            pair = future.result()
            pairs.append(pair)
            say(f"  {len(pairs)}/{len(combinations)}: {pair['a'].name} vs {pair['b'].name} "
                f"(reference: {pair['reference'].name}; {len(pair['alignments'])} blocks)")
    pairs.sort(key=lambda p: (p["a"].uid, p["b"].uid))
    write_tsv(out / "pairwise_summary.tsv", ["genome_a", "genome_b", "reference", "query",
              "retained_alignment_blocks", "reference_aligned_fraction", "query_aligned_fraction",
              "query_contigs_placed", "query_contigs_ambiguous", "query_contigs_unmapped", "pair_folder",
              "reference_contigs_flipped", "query_contigs_flipped"],
              (p["summary"] for p in pairs))
    say("Drawing matrices and individual dotplots...")
    regions = plot_matrices(genomes, pairs, out, args)
    write_report(out, regions, pairs)
    say(f"Done. Open {out / 'index.html'}")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, RuntimeError, OSError) as error:
        say(f"ERROR: {error}")
        sys.exit(1)
