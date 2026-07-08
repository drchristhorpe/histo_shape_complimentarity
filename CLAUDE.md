# CLAUDE.md

Guidance for Claude Code when working in this repository. Follows the
shared conventions in [../CONVENTIONS.md](../CONVENTIONS.md).

## What this is

`histo_shape_complimentarity` computes **Lawrence-Colman shape
complementarity (Sc)** between two chain/residue selections of a 3D
biological structure (PDB/mmCIF), wrapping the third-party
[`shape_complementarity`](https://github.com/aarteixeira/shape-complementarity)
package (PyO3 bindings to the `sc-rs` Rust implementation). It's a Python
library, a Click-based CLI (`histo-shape-complimentarity`) with Rich
console output, and a Claude skill wrapping that CLI
(`skills/histo-shape-complimentarity/`). See [README.md](README.md) for
user-facing usage and [docs/PLAN.md](docs/PLAN.md) for the full design
rationale.

**Naming note**: "complimentarity" is a pre-existing typo for
"complementarity" already reserved as this tool's name in the parent
`histo_tools/CLAUDE.md`. Kept as-is; a rename would need to touch that
shared doc too — flag to Chris if it's ever worth doing.

**Not the tool the brief originally asked for**: the initial ask was for
buried surface area (BSA), pointing at
`compute_patch_shape_complementarity.py` in the `bsi_career_enhancing_grant`
repo — but that script actually computes Sc (a separate script,
`compute_buried_surface_area.py`, computes BSA via Biopython SASA and has
nothing to do with this package). Confirmed with Chris mid-build: Sc is
what's wanted, BSA was a mistake in the brief. This tool is Sc-only; BSA
would be a separate future tool.

## Environment

- Python 3.14, managed with `uv`. Use `uv sync`, `uv run <cmd>`,
  `uv run pytest`.
- Don't invoke a bare `python`/`pip` — always go through `uv run` /
  `uv add` so the lockfile stays authoritative.
- `shape-complementarity` (import name `shape_complementarity`) is a
  compiled PyO3/Rust extension distributed as `abi3` wheels
  (`cp310-abi3`) — installs on Python 3.14 without a Rust toolchain, no
  special setup needed beyond `uv sync`.

## Layout

```
src/histo_shape_complimentarity/
  core.py        # load_structure(), atom extraction/filtering, HistoShapeComplimentarity, compute()
  selectors.py    # query/target + cdr: token parsing, annotations JSON lookup
  cli.py          # Click CLI + Rich summary output (entry point: histo-shape-complimentarity)
tests/
  fixtures/       # real structure file + matching annotations JSON, keep committed
  test_selectors.py
  test_core.py
  test_cli.py
skills/histo-shape-complimentarity/SKILL.md
```

## Key invariants — don't break these

- **`--query`/`--target` are symmetric** — both accept the identical
  selector grammar (chain / chain:residue / chain:range / `cdr:` token).
  Unlike `histo_neighbours`' query ("from", chains+residues) vs. target
  ("to", chains-only) asymmetry, Sc has no directionality: it's "group A
  vs group B."
- **Atom filtering is fixed, not configurable**: ATOM records only (no
  HETATM), no hydrogens (mirrors `sc-rs`'s name/element heuristic in
  `core._is_hydrogen`), and altloc conformer `A` preferred over blank,
  atom skipped if neither exists (`core._select_real_atom`, mirroring
  `shape_complementarity`'s `altloc_policy="sc_rs"`). This is
  **reimplemented locally**, not imported from
  `shape_complementarity.io`'s private `_is_hydrogen`/`_select_real_atom`
  — those are underscore-prefixed with no cross-version compatibility
  guarantee. Don't add an `--altloc-policy`/`--include-hydrogens` CLI
  toggle without checking first — this was a deliberate constraint.
- **`shape_complementarity.compute_sc()` is called directly** (the
  lowest-level entry point taking raw coordinate/name arrays), never
  `from_pdb()`/`from_structure()` — those public loaders only support
  whole-chain selection, with no residue-range sub-selection, so they
  can't express a CDR-loop-vs-groove-helix patch comparison. See
  `docs/PLAN.md` section 4 for the full rationale.
- **`ValueError`/`RuntimeError` from `compute_sc()` are caught and
  re-raised as this package's own `StructureError`**, with the query/target
  selectors included in the message — a patch too small or too far from
  its partner to have any contacting surface is a real, expected failure
  mode (not a bug), and a bare upstream traceback wouldn't say which
  selector was responsible.
- **`cdr:` token resolution requires plain-digit IMGT `start`/`end`**;
  an insertion-code suffix (e.g. `"111A"`) raises `SelectorError` rather
  than silently truncating or misreading the range. Extending the range
  grammar itself to support insertion codes is out of scope — no sibling
  tool needs it yet.
- **`HistoShapeComplimentarity(path)` parses the structure once** in
  `__init__`; reuse `self.structure`/`self.model` across `compute()` calls,
  never re-parse per call.
- Only the first model (`structure[0]`) is used everywhere.

## Testing

- `uv run pytest` — the fixture is already committed in
  `tests/fixtures/`; tests don't hit the network.
- `8gvi_1_aligned_renumbered.pdb` + `8gvi_1_aligned_annotations.json` are
  a matched pair: a pMHC-TCR complex (chains `A`/`B` = TCR alpha/beta,
  `H`/`L` = MHC-I heavy chain/β2m, `P` = peptide antigen), IMGT-renumbered,
  with its `histo_tcr_annotator` output alongside it — exercises whole-chain
  Sc, manual-range patch Sc, and `cdr:`/`--annotations`-driven patch Sc
  from one fixture pair.
- Real-fixture-only, no mocked/synthetic structures, per `CONVENTIONS.md` §6.

## Scope

The CLI intentionally exposes exactly five options: `filename`, `--query`,
`--target`, `--output`, `--annotations`, `--tcr-index`. No multi-pair/grid
mode (the original reference script's 18-cell CDR-loop x MHC-region
table), no CSV/table export, no `--altloc-policy`/`--include-hydrogens`
toggle, no PDB-ID fetch. Don't add these without checking with the user
first — deliberate constraints from the initial design conversation, not
oversights.
