# Roadmap

EcoTally evolves through small, tested releases. The next milestones are:

- richer temporal and repeated-measures summaries beyond restricted label shuffling;
- spatial-median PERMDISP and an explicitly named negative-axis correction;
- planned contrasts and additional distance metrics beyond Bray-Curtis;
- coverage-based rarefaction/extrapolation for Hill diversity;
- environmental vector fitting, constrained ordination, and spatial distance-decay analysis beyond simple Mantel association;
- confidence intervals for group effects;
- additional functional and taxonomic beta-diversity methods;
- performance profiling for very large community matrices;
- stable 1.0 schemas after public feedback on report and bundle formats.

Backward compatibility is best-effort before 1.0. Changes to formulas, report
keys, or bundle schemas must be documented in `CHANGELOG.md` and covered by
tests.
