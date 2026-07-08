# histo_shape_complimentarity — Design & Implementation Plan

## 1. Purpose

`histo_shape_complimentarity` computes **Lawrence-Colman shape
complementarity (Sc)** (Lawrence & Colman, 1993, *J. Mol. Biol.* 234:946-950)
between two arbitrary chain/residue selections of a 3D biological structure
(PDB/mmCIF) — e.g. a TCR CDR loop against an MHC groove helix, or one whole
chain against another. It wraps the third-party
[`shape_complementarity`](https://github.com/aarteixeira/shape-complementarity)
package (PyO3 bindings to the `sc-rs` Rust implementation), generalising the
chain-only patch this repo's earlier work
([`compute_patch_shape_complementarity.py`](https://github.com/drchristhorpe/bsi_career_enhancing_grant/blob/master/code/compute_patch_shape_complementarity.py))
hardcoded for one specific TCR-pMHC dataset into a reusable, selector-driven
tool. It ships as:

1. A Python library (`import histo_shape_complimentarity`)
2. A CLI tool (`histo-shape-complimentarity`), built with Click, with Rich
   console output
3. A Claude Code / Claude Desktop / Claude Science skill wrapping that CLI

**Naming note**: the package/directory name keeps the pre-existing "complimentarity"
spelling (a typo for "complementarity") already reserved in the parent
`histo_tools/CLAUDE.md`. Not changed as part of this build — flag to Chris
separately if a rename is wanted later.

## 2. What changed from the brief

The task initially asked for **buried surface area (BSA)**, pointing at
`compute_patch_shape_complementarity.py`. That script actually computes Sc,
not BSA (a *different* script, `compute_buried_surface_area.py`, computes
BSA via Biopython's Shrake-Rupley SASA and doesn't depend on the
`shape_complementarity` package at all). Chris confirmed mid-conversation
that Sc is what's wanted here and BSA was a mistake in the brief — this plan
and everything built from it targets **Sc only**. BSA is a candidate for a
separate future tool if wanted.

## 3. Tooling

- Python **3.14**, managed with **uv** (`uv venv`, `uv sync`, `uv run`, `uv build`)
- **Biopython** for structure parsing (`Bio.PDB.MMCIFParser`/`PDBParser`),
  same pattern as every other tool in this family
- **`shape-complementarity>=0.2.0`** (import name `shape_complementarity`) —
  the actual Sc algorithm; a compiled PyO3/Rust extension distributed as
  `abi3` wheels (`cp310-abi3`), so it installs on Python 3.14 without a Rust
  toolchain
- **Click** for the CLI, **Rich** for console summary output
- `pyproject.toml` with a `src/` layout, `uv_build` build backend, and a
  `[project.scripts]` entry point (`histo-shape-complimentarity =
  "histo_shape_complimentarity.cli:main"`)
- `pytest` for tests

## 4. Why not just call `shape_complementarity.from_pdb()` directly

The package's public loaders (`from_pdb`/`from_structure`) only accept
**whole chains** (`chains_a=["H"]`) — there is no residue-range sub-selection
in its public API. Patch-level comparisons (a CDR loop vs. a groove helix)
need arbitrary residue ranges within a chain, which is exactly the gap the
original reference script filled by hand-extracting atoms and calling the
lower-level `shape_complementarity.compute_sc(coords, atom_names,
residue_names, ...)` directly — bypassing the file/chain loaders entirely.

This tool does the same, but generalises the atom extraction using this
family's existing chain/residue selector grammar (`histo_com`,
`histo_neighbours`) instead of hardcoded chain letters and an external
per-project annotation directory. The reference script also imported two
*private* helpers from `shape_complementarity.io`
(`_is_hydrogen`, `_select_real_atom`) to replicate the package's atom
filtering exactly — since importing underscore-prefixed members of a
third-party package is fragile (no compatibility guarantee across versions),
this tool reimplements the same filtering logic locally instead (see §6).

## 5. Selector grammar (`selectors.py`)

Both sides of a comparison (`--query`/`--target`) accept the **same**
grammar — Sc is symmetric in the sense that either side is just "a group of
atoms," unlike `histo_neighbours`' asymmetric query/target split. A
selector is a comma-separated list of tokens, each one of:

| Token | Meaning |
|---|---|
| `A` | every atom in chain `A` |
| `A:12` | residue 12 on chain `A` |
| `A:1-180` | residues 1-180 on chain `A` (inclusive) |
| `12` / `1-180` | residue/range on the *default chain* — only valid for single-chain structures |
| `cdr:VA:cdr1` | **only resolved when `--annotations` is supplied** — the CDR1 loop of the TCR chain labelled `VA` (or `VB`, or whatever labels are present), looked up by chain id + IMGT start/end from a `histo_tcr_annotator` annotations JSON file |

Multiple comma-joined tokens union into one atom set, reusing the parsing
approach already established in `histo_com.selectors`/
`histo_neighbours.selectors` (chain-prefix splitting, range detection),
reimplemented locally per the family's "independent packages" convention.

### `cdr:` tokens and `--annotations`

`histo_tcr_annotator` (a sibling tool) produces a JSON **list** of per-TCR
annotation objects, each with a `chains` dict keyed by chain label (`VA`,
`VB`, ...) containing `chain_id` and `cdr1`/`cdr2`/`cdr3` objects with
string `start`/`end` IMGT positions (see its committed fixture output for
the exact shape). A `cdr:<label>:<cdr1|cdr2|cdr3>` token, combined with
`--annotations PATH` (and `--tcr-index N`, default `0`, for files
annotating more than one TCR), resolves to `<chain_id>:<start>-<end>` —
removing the need to manually cross-reference IMGT numbering by hand.

**Known limitation, by design**: IMGT CDR3 boundaries can carry an
insertion code (e.g. `"111A"`, per `histo_tcr_annotator`'s documented
invariant) for unusually long loops. This tool's plain `A:1-180` range
grammar has no insertion-code support (matching every sibling selector
grammar), so `cdr:` resolution requires plain-digit `start`/`end` strings
and raises a clear `SelectorError` — not a silently wrong range — if either
boundary carries a letter suffix. Extending the shared range grammar itself
to support insertion codes is out of scope here (no sibling tool needs it
yet); flag to Chris if this actually blocks a real structure.

## 6. Atom selection / filtering

To keep patch-level Sc numerically comparable to a whole-chain-vs-whole-chain
Sc computed via `shape_complementarity.from_pdb()`, atom extraction mirrors
that package's own filtering, reimplemented locally (not imported, see §4):

- **ATOM records only** (`residue.id[0] == " "`) — no HETATM.
- **No hydrogens** — same name/element heuristic as `sc-rs`'s CLI
  (`_is_hydrogen`): element `H`, or atom name starting/ending with `H`, or a
  digit-prefixed hydrogen name (`1HB`, `2HG1`, ...).
- **Altloc handling mirrors the package's `"sc_rs"` policy**: for a
  disordered atom, prefer conformer `A`, falling back to a blank altloc,
  skipping the atom entirely if neither exists; for an ordinary atom, skip
  it if its altloc is set to anything other than blank/`A`. This is *not*
  the package's strict default (`altloc_policy="fail"`) — deliberately
  chosen (matching the original reference script) so a structure with
  altlocs anywhere doesn't hard-fail a patch-level query that doesn't touch
  them.

This filtering is not configurable via the CLI — fixed, matching the
original script's behaviour. Don't add an `--altloc-policy`/
`--include-hydrogens` toggle without checking first.

## 7. Core library API (`core.py`)

```python
from histo_shape_complimentarity import HistoShapeComplimentarity

h = HistoShapeComplimentarity("8gvi_1_aligned_renumbered.pdb")

# Whole chain vs whole chain
result = h.compute(query="A", target="H")

# Patch vs patch, manual selectors
result = h.compute(query="A:105-117", target="P")

# Patch vs patch, annotation-driven CDR lookup
result = h.compute(
    query="cdr:VA:cdr3", target="P",
    annotations="8gvi_1_aligned_annotations.json", tcr_index=0,
)

# result -> {
#   "sc": 0.712, "median_distance": 1.234, "trimmed_area": 342.1,
#   "atoms_a": 96, "atoms_b": 41,
#   "query": "cdr:VA:cdr3", "target": "P",
# }
h.write_json(result, "sc_result.json")
```

`HistoShapeComplimentarity(path)` parses the structure once (`__init__`),
matching `HistoCom`/`ContactMapper`. Errors from the underlying
`shape_complementarity.compute_sc()` call (e.g. `ValueError`/`RuntimeError`
for a patch too small or non-contacting to score) are caught and re-raised
as this package's own `StructureError` with the query/target selectors
included in the message, rather than a bare traceback.

Module-level convenience function `compute(path, query, target,
annotations=None, tcr_index=0)` wraps the class for one-shot scripting use.

## 8. CLI (`cli.py`)

```
histo-shape-complimentarity FILENAME --query SPEC --target SPEC --output PATH \
    [--annotations PATH] [--tcr-index INT]
```

- `FILENAME`: positional, structure file path
- `--query`/`-q`: required, one side's selector (see §5)
- `--target`/`-t`: required, the other side's selector (same grammar)
- `--output`/`-o`: required, path to write the JSON result
- `--annotations`/`-a`: optional path to a `histo_tcr_annotator` JSON file,
  required only if `--query`/`--target` use a `cdr:` token
- `--tcr-index`: optional int, default `0` — which entry of the annotations
  list to use, for multi-TCR annotation files

After computing, the CLI prints a short Rich summary (sc, median_distance,
trimmed_area, atom counts, the two resolved selectors) and confirms the
output file written. No multi-pair/grid mode, no CSV/table export, no
`--altloc-policy`/`--include-hydrogens` toggle — keep the surface to
exactly these five options; don't add more without checking first.

## 9. Claude skill

`skills/histo-shape-complimentarity/SKILL.md` — describes when/how to
invoke the `histo-shape-complimentarity` CLI (scoring how well two parts of
a structure's surfaces mate geometrically), including the `cdr:` +
`--annotations` convenience for TCR CDR loops, so Claude Code/Desktop/
Science can call it via the Bash tool once installed. Cross-references
`histo_tcr_annotator` (source of `--annotations` input) and
`histo_neighbours` (a related but distinct distance-based contact map, not
a geometric complementarity score).

## 10. Package layout

```
histo_shape_complimentarity/
  pyproject.toml
  README.md
  CLAUDE.md
  CHANGELOG.md
  docs/PLAN.md
  .gitignore
  src/histo_shape_complimentarity/
    __init__.py
    core.py          # load_structure(), atom extraction/filtering, HistoShapeComplimentarity, compute()
    selectors.py      # query/target + cdr: token parsing, annotations JSON lookup
    cli.py            # Click CLI + Rich summary output (entry point: histo-shape-complimentarity)
    py.typed
  skills/histo-shape-complimentarity/SKILL.md
  tests/
    fixtures/
      8gvi_1_aligned_renumbered.pdb     # real pMHC-TCR complex (IMGT-renumbered by histo_tcr_annotator)
      8gvi_1_aligned_annotations.json   # matching histo_tcr_annotator output, one TCR entry
    test_selectors.py
    test_core.py
    test_cli.py
  tmp/
    .gitkeep
```

`data/` (the directory the fixtures currently live in) is folded into
`tests/fixtures/` per this family's layout convention — no top-level `data/`
in the shipped package.

## 11. Testing plan

Unit tests with pytest against the committed fixture (chains: `A`/`B` = TCR
alpha/beta, `H`/`L` = MHC-I heavy chain/β2m, `P` = peptide antigen — a
genuine TCR-pMHC interface, so patch-vs-patch pairs are expected to
actually contact and score, not just parse):

- **Selectors**: chain-only, `chain:residue`, `chain:range` tokens; a
  `cdr:VA:cdr1` token parses to a distinct token type without resolving it
  (resolution needs a model + annotations, tested separately); malformed
  tokens (bad range, unknown cdr key, malformed `cdr:` shape) raise
  `SelectorError`.
- **Core, whole-chain**: `query="A"` (TCR alpha) vs `target="H"` (MHC heavy
  chain) — real interdomain interface, expect a finite `sc` in a sane
  range, positive atom counts.
- **Core, manual patch**: `query="A:105-117"` (alpha CDR3 IMGT range, from
  the fixture's own annotations) vs `target="P"` (peptide) — expect a
  successful, non-trivial score (CDR3-peptide contact is central to TCR
  recognition).
- **Core, annotations-driven**: `query="cdr:VA:cdr3"` vs `target="P"` with
  `--annotations`/`annotations=` pointing at the fixture JSON — result must
  be **numerically identical** to the manual-patch case above (same
  resolved residues), confirming the lookup is correct.
- **Error paths**: `cdr:` token with no `annotations` given raises a clear
  `SelectorError`; unknown chain raises `StructureError` listing available
  chains; `tcr_index` out of range raises a clear error.
- **CLI** (`click.testing.CliRunner`): writes valid JSON matching the
  library result for the same arguments; non-zero exit + usage error when
  a required option is missing; `--annotations`/`--tcr-index` end-to-end.

## 12. Workflow

1. Write this plan, commit it.
2. Scaffold project with `uv init`/manual `pyproject.toml` + `src/` layout.
3. Move `data/*` into `tests/fixtures/`.
4. Implement `selectors.py`, `core.py`, `cli.py`.
5. Write and run tests against the committed fixture.
6. Write `README.md`, `CLAUDE.md`, `CHANGELOG.md`, the skill file.
7. Manually exercise the CLI end-to-end (`uv run histo-shape-complimentarity
   ...`) for whole-chain, manual-patch, and annotations-driven cases;
   inspect the JSON output in `tmp/`.
8. Present for approval, then commit.
