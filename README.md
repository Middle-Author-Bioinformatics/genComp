# Pairwise ANI and nucmer matrices

One genome FASTA per file, with any number of contigs. Accepted extensions:
`.fa`, `.fna`, `.fasta`, `.fas`, `.fsa`, optionally `.gz`. Input files are read only.
Use bacterial or archaeal genome assemblies for the FastANI analysis.

## Install and run

```bash
conda activate mummer
conda install -n mummer -c conda-forge -c bioconda \
  "python>=3.10,<3.14" "fastani>=1.34,<2" \
  "numpy>=1.24,<3" "matplotlib-base>=3.7,<4"

python genome_compare.py \
  -i /path/to/genomes \
  -o /path/to/genome_comparisons \
  -t 16 --jobs 4
```

An existing `mummer` environment can run everything. No additional packages are
needed for the version 1.1 update if the previous script already ran successfully.
For a fresh environment with MUMmer4 included, use `conda env create -f environment.yml`
and activate `genome-compare` instead.

Keep the input and output folders separate. Each FASTA is one genome, so do not
put all genomes into a single multi-FASTA. Files are ordered by filename in both
matrices. Genome labels are the filenames without their FASTA extensions.
Use `--recursive` to include input subdirectories; their paths become part of the labels.

Open `genome_comparisons/index.html` in a browser. No web server or internet is
needed to view the results. Click a pair in the nucmer matrix to inspect larger
dotplots. Keep the output folder together when moving or sharing the report.

## Main outputs

| File | Contents |
| --- | --- |
| `ani_heatmap.png` and `.pdf` | ANI heatmap |
| `ani_matrix.tsv` | Symmetric ANI values; percentages, with `NA` for missing estimates |
| `nucmer_matrix.png` and `.pdf` | A nucmer dotplot in each off-diagonal cell, with whole contigs on both axes oriented and query contigs reordered |
| `nucmer_matrix_original.png` and `.pdf` | The same alignments, using original contig order and orientation |
| `pairwise_summary.tsv` | Reference choice, alignment coverage, placed/ambiguous/unmapped counts, and reference/query flip counts |
| `genomes.tsv` and `contigs.tsv` | Assembly statistics and original-to-normalized sequence ID mapping |
| `ani/ani_pairs.tsv` | Both directional ANI estimates and FastANI fragment fractions |
| `ani/fastani.raw.tsv` | Unmodified FastANI output, using normalized input paths |
| `nucmer/g0001__g0002/dotplot.png` and `.pdf` | Larger original/reordered plots for that pair |
| `nucmer/g0001__g0002/query_reordered.fna` | Query contigs in inferred order and orientation, as a multi-FASTA |
| `nucmer/g0001__g0002/reference_reoriented.fna` | Reference contigs in their original order, reverse complemented where inferred |
| `nucmer/g0001__g0002/query_contig_order.tsv` | Original IDs, inferred strand, anchor, alignment support, placement status, and display coordinates |
| `nucmer/g0001__g0002/reference_contig_order.tsv` | Reference contig order, strand, and display coordinates |
| `nucmer/g0001__g0002/coords.tsv` | Headerless `show-coords -T -H -r` output |
| `nucmer/g0001__g0002/alignment.delta` and `filtered.delta` | Original and filtered nucmer alignments |
| `run.json` and per-stage logs | Input hashes, settings, executable versions, and commands |

## How the comparisons work

FastANI compares all genomes in both directions in a single all-versus-all run.
The heatmap uses their arithmetic mean when both directions report an estimate.
If only one direction reports, its value is used and marked with `*`. If neither
reports, the pair is `NA`, never zero. The diagonal is set to 100% by definition.
The directional fragment fractions are mappings divided by total query fragments;
they are useful alongside ANI, especially for incomplete genomes. These fractions
describe FastANI fragments rather than exact base-level alignment coverage.

Nucmer runs once for each unordered pair: N genomes require N(N-1)/2 alignments.
The reference is the genome with fewer contigs. Ties use higher N50, then larger
total assembly length, then the genome label. Reference contigs retain their
original input order. Their orientations may change in the synteny view.

Whole contigs on **either axis** can be reverse complemented. The script builds
a graph linking reference and query contigs, with forward versus reverse support
measured in non-overlapping aligned bases on both sequences. Stronger constraints
seed a spanning forest; individual contig flips then improve the supported
orientation until no single-contig change helps. This is a heuristic, not a
guarantee of a global optimum. In each connected component the longest contig
keeps its original strand to fix the arbitrary overall orientation; ties prefer
the reference. This anchor can be on either genome. Unmapped contigs stay unchanged.

For each query contig, the script selects the reference contig with the most
aligned query bases, counting overlapping intervals once. After jointly orienting
both genomes, it orders query contigs by reference contig and the
alignment-length-weighted median reference midpoint in the **oriented** reference.
Unmapped query contigs remain at the end in their original order.
Contigs whose primary-reference or orientation support share is below 0.6 are
marked `ambiguous`; they are still displayed. Placement shares are heuristics,
not probabilities. `orientation_support_share` measures the fraction of
primary-reference query alignment support that is forward in the displayed
orientation. Review repetitive or weakly supported placements in the TSV.

The plot concatenates contigs for display with no inserted gaps. Grey lines show
contig boundaries. Blue segments are forward and orange segments reverse in the
**displayed** orientation. Segments connect alignment-block endpoints; they do not
trace every individual indel. The exported FASTAs retain separate records and
original contig IDs; reverse-complemented records have a strand note in the header.

Each matrix cell has its column genome on x and row genome on y. Opposite cells
show the same alignment with axes transposed, so comparisons are run only once.
The reference is marked as `ref: row` or `ref: column`. Each pair has its own
inferred order and strand, so a genome's coordinates can change between cells. Diagonal cells
summarize the assembly; redundant nucmer self-comparisons are not run.

**Interpretation:** reference-guided contig ordering can hide rearrangements
between contigs and can make a fragmented genome look more collinear. It does
not establish the true order of contigs, validate contig joins, or estimate gaps.
Use the original-order matrix alongside the reordered view. Whole-contig flips
do not remove inversions within contigs; conflicting blocks can still slope
downward. The script never splits contigs or reconstructs missing sequence.
If both genomes are fragmented, their chromosome-level order is unresolved.
Circular chromosomes are not rotated to a common origin.

## Options

```bash
# Resume a run, or regenerate existing version-1.0.0 results with both axes oriented.
# Completed alignment files are verified and reused, including after this upgrade.
python genome_compare.py -i genomes -o comparisons -t 16 --jobs 4 --resume

# More permissive nucmer block filters for more divergent genomes.
python genome_compare.py -i genomes -o comparisons_relaxed -t 16 --jobs 4 \
  --min-identity 70 --min-length 200

# Larger matrix cells and higher-resolution PNGs; PDFs are also provided.
python genome_compare.py -i genomes -o comparisons -t 16 --resume \
  --cell-size 2 --dpi 300

python genome_compare.py --help
```

Defaults: nucmer seeds are unique in the reference, minimum exact match 20 bp,
minimum seed cluster 65 bp; `delta-filter -m -i 80 -l 500` keeps local many-to-many
alignments, including rearrangements. No global collinearity filter is applied.
Use `--maxmatch` to include repetitive seeds, with potentially much larger
runtime and alignment files. These DNA alignments are intended for related genomes.
An empty nucmer cell means no alignment blocks passed the chosen settings.

FastANI defaults: `--frag-len 3000`, `--min-fraction 0.2`. It may omit comparisons
with low identity or insufficient shared sequence; `NA` is not an ANI estimate.
Its documentation recommends assembly N50 of at least 10 kb. The script prints
a note for more fragmented assemblies. Reducing fragment length changes the
analysis and should be done deliberately; short contigs can still be compared
by nucmer even if FastANI cannot estimate ANI for them.
Genomes with no contig reaching `--frag-len` are omitted from the FastANI command
and listed in `ani/skipped_genomes.tsv`. Their off-diagonal ANI cells are `NA`,
and they remain included in every nucmer comparison. If fewer than two genomes
are eligible, FastANI is skipped and the nucmer stage still runs.

`-t` is the total thread budget. FastANI runs first using that budget. Nucmer then
divides it among `--jobs` concurrent pairs. MUMmer4 is installed by the environment
file; an existing MUMmer3 installation is also supported, with one thread per pair.
Many simultaneous pairs increase memory use. Results grow quadratically with
the number of genomes. For dozens of genomes, use the PDF and individual plots
to inspect details; ANI cell numbers are omitted above 40 genomes for readability.

Resume requires identical input bytes, analysis settings, and FastANI/nucmer
executable paths and versions. Threads, job count, DPI, and cell size may change.
The version 1.1 update accepts version 1.0.0 run folders and rebuilds layouts,
FASTA exports, tables, plots, and the HTML report without rerunning valid alignments.
Use a new output folder to change input genomes or alignment settings. Failed
commands stop the run and identify the relevant log. Completed pairs are kept.

## Sources

- [FastANI documentation](https://github.com/ParBLiSS/FastANI)
- [MUMmer documentation](https://github.com/mummer4/mummer)
- Jain et al. (2018), [FastANI paper](https://doi.org/10.1038/s41467-018-07641-9)
- Marçais et al. (2018), [MUMmer4 paper](https://doi.org/10.1371/journal.pcbi.1005944)

Python checks, using the supplied conda environment:

```bash
python -m unittest discover -s tests -v
```
