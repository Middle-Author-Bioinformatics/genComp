# Validation

Validated with Python 3.12.16, NumPy 2.3.5, and Matplotlib 3.10.8 in the build environment.

- 14 checks passed: input parsing, reference selection, interval coverage,
  contig ordering and reversal, ambiguous placements, IUPAC reverse complements,
  coordinate transforms, directional/missing ANI, short-genome handling,
  cached-file integrity, command-line help, and a complete fixture workflow.
- The fixture workflow uses explicit stand-ins for external tools to check
  commands, output generation, paths containing spaces, resume behavior, and
  rejection of changed inputs. It does not validate the native aligners.
- FastANI and MUMmer were unavailable in the build environment, so one native
  integration test was skipped. This is the remaining validation limit.
- PNG and PDF rendering was checked with synthetic alignment blocks.

After installing and activating the supplied conda environment, run:

```bash
python -m unittest discover -s tests -v
```

When all four executables are on PATH, the suite also compares a deterministic
120 kb synthetic genome against an identical copy split into shuffled contigs,
one reverse complemented. It requires ANI above 99.9% and exact recovery of the
original sequence through contig ordering and orientation. No external data
downloads are needed for this test.
