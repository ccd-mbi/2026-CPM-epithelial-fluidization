# Release checklist for Nature Communications / Zenodo

- [ ] Confirm this repository contains the **final** code version for the manuscript, not an outdated or intermediate archive.
- [ ] Investigate and resolve the November 2026 neighbourhood-scan correction as explained in `SCIENTIFIC_VALIDATION_NOTICE.md`; revise scientific conclusions if needed.
- [ ] Confirm whether scripts for experimental image analyses, statistics and other figures are deposited elsewhere; ensure the Code Availability statement accurately identifies all code sources.
- [ ] Confirm rights holders and applicable code license; if approved, add a root `LICENSE` file. Do not silently assume MIT or other terms.
- [ ] Review authors in `CITATION.cff`: they currently match the manuscript author list, not independently verified software contributors. Correct if appropriate.
- [ ] Verify README dependency information and source scripts.
- [ ] Create a new public GitHub repository named `CPM-epithelial-fluidization` or another chosen name and upload **the contents**, not the ZIP itself.
- [ ] Log into Zenodo, connect GitHub, and **enable the public repository before making the release**.
- [ ] Create GitHub release `v1.0.0` (ensure `CITATION.cff` and docs are committed).
- [ ] Confirm Zenodo archived the release and obtain the **version-specific DOI**.
- [ ] Update Code Availability with live GitHub URL, Zenodo DOI, license/access conditions, tools and dependencies.
- [ ] Add a numbered reference entry: Authors. Title of this paper. Zenodo, https://doi.org/[verified DOI] (2026).
- [ ] Cite the reference in the manuscript Code Availability statement or main text.

The DOI is **not present** at preparation time and should not be guessed.
