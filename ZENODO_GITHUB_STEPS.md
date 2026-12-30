# Steps for the GitHub–Zenodo link (to be done by the account owner)
1. Create an empty GitHub repository (name e.g. `power-function-census`; keep it **private** until acceptance if the journal is double-blind).
2. Upload the contents of this folder (plus `data/` files and `pwp.c` + logs) and commit.
3. On zenodo.org log in with GitHub, open Account > GitHub, switch the repository **on** (public repositories only).
4. On GitHub create a release (tag `v0.1.0`). Zenodo then archives it automatically and issues a DOI; the metadata is taken from `.zenodo.json` / `CITATION.cff`.
5. Copy the DOI into the manuscript's Data-availability statement (non-anonymised version only).
