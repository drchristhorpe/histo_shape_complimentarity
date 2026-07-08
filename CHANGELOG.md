# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

### Added

- Initial implementation: `histo_shape_complimentarity` computes
  Lawrence-Colman shape complementarity (Sc) between two chain/residue
  selections of a structure file, wrapping the third-party
  `shape_complementarity` (`sc-rs`) package.
- `--query`/`--target` selector grammar (chain, `chain:residue`,
  `chain:range`), symmetric on both sides, matching the shared family
  grammar from `histo_com`/`histo_neighbours`.
- `cdr:<chain_label>:<cdr1|cdr2|cdr3>` selector token, resolved against a
  `histo_tcr_annotator` annotations JSON file passed via `--annotations`
  (`--tcr-index` selects which TCR entry for multi-TCR files) — avoids
  manual IMGT-numbering lookups for TCR CDR loop patches.
- Atom extraction/filtering (ATOM-only, no hydrogens, altloc `A`-preferred)
  reimplemented locally rather than importing `shape_complementarity.io`'s
  private helpers, so patch-level Sc stays comparable to whole-chain Sc
  without depending on unstable underscore-prefixed API.
- CLI (`histo-shape-complimentarity`) writes a JSON result
  (`sc`, `median_distance`, `trimmed_area`, `atoms_a`, `atoms_b`, `query`,
  `target`) and prints a Rich console summary.

### Decisions

- The initial brief asked for buried surface area (BSA), pointing at
  `compute_patch_shape_complementarity.py`. That script actually computes
  Sc; a separate script in the same source repo
  (`compute_buried_surface_area.py`) computes BSA independently of the
  `shape_complementarity` package. Confirmed with Chris this tool targets
  Sc only — see `docs/PLAN.md` section 2 and `CLAUDE.md` for the full note.
- Kept the pre-reserved "complimentarity" (typo'd) directory/package name
  rather than renaming to correct the spelling, since the parent
  `histo_tools/CLAUDE.md` already reserves this exact name — a rename
  would need to touch that shared doc too.
