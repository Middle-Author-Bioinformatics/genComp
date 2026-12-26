# Validation

Validated with Python 3.12.16, NumPy 2.3.5, and Matplotlib 3.10.8 in the build environment.

- 21 checks passed: input parsing, reference selection, interval coverage,
  contig ordering and reversal, ambiguous placements, IUPAC reverse complements,
  coordinate transforms, directional/missing ANI, short-genome handling,
  cached-file integrity, command-line help, and a complete fixture workflow.
- New orientation checks cover a reversed reference contig becoming a continuous
  diagonal, simultaneous flips on both genomes, query anchors after reference
  reversal, conflicting alignment evidence, preserved within-contig inversions,
  mirrored cell coordinates, unchanged raw alignments, and reference FASTA exports.
- The fixture workflow uses explicit stand-ins for external tools to check
  commands, output generation, paths containing spaces, resume behavior, and
  rejection of changed inputs. It also verifies migration of version-1.0.0
  manifests and cached files without rerunning tools. It does not validate the native aligners.
- FastANI and MUMmer were unavailable in the build environment, so one native
  integration test was skipped. This is the remaining validation limit.
- PNG and PDF rendering was checked with synthetic alignment blocks. The
  original-order PNG matches the version-1.0.0 renderer byte for byte on the
  regression example; the updated synteny view flips its reversed reference contig.

After installing and activating the supplied conda environment, run:

```bash
python -m unittest discover -s tests -v
```

When all four executables are on PATH, the suite also compares a deterministic
120 kb synthetic genome against an identical copy split into shuffled contigs,
one reverse complemented. It requires ANI above 99.9% and exact recovery of the
original sequence through contig ordering and orientation. No external data
downloads are needed for this test.
