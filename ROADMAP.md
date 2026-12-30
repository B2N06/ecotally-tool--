# Roadmap

EcoTally evolves through small, tested releases. Following the 0.40.0
publication-grade statistical milestone (coverage-based Hill R/E, Lingoes &
Cailliez corrections, db-RDA, IndVal, spatial-median PERMDISP, `envfit`, and
multi-metric support), the next milestones are:

- multi-factor / interaction PERMANOVA and partial db-RDA variation partitioning (`varpart`);
- phylogenetic alpha and beta diversity (Faith's PD, UniFrac) from Newick trees;
- richer temporal and repeated-measures summaries beyond restricted label shuffling;
- additional functional beta-diversity and hypervolume metrics;
- stable 1.0 schemas after public feedback on report and bundle formats.

Backward compatibility is best-effort before 1.0. Changes to formulas, report
keys, or bundle schemas must be documented in `CHANGELOG.md` and covered by
tests.
