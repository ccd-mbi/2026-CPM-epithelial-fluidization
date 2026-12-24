# Reviewer 1 code correction — 7 November 2026

Confirmed in the September upload: AdhesionEnergy2D assigned the scan coordinate to global nb_y. After the scan it held rnd_y+1 (with boundary handling), rather than the selected copy neighbour coordinate. GetPolarityAngle uses nb_y, and UpdateOfMass uses it for periodic-boundary bookkeeping. This is a functional bug.

Changed only nb_y to the already-declared local tmp_y within AdhesionEnergy2D. Added the requested minimal-model limitations to code/README.md.

A focused C++ regression harness fails on the original and passes 72 interior/edge/corner and neighbour-direction cases on the corrected version. It checks preservation of the selected coordinate and the expected zero adhesion difference on a uniform medium lattice. This is a targeted correctness test, not validation of the scientific conclusions.

The full reported parameter scans and analysis have not been rerun. Scientific impact remains unresolved. Recompute the manuscript simulation conditions with replicates and compare the reported observables before preparing the scientific response or replacing published results.
