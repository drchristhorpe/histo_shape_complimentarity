# histo-shape-complimentarity

Compute **Lawrence-Colman shape complementarity (Sc)** — a geometric
measure of how well two surfaces mate at an interface — between two
chain/residue selections of a 3D biological structure (PDB/mmCIF).

Built on [Biopython](https://biopython.org/) for structure parsing and
[`shape_complementarity`](https://github.com/aarteixeira/shape-complementarity)
(PyO3 bindings to the `sc-rs` Rust implementation) for the Sc algorithm
itself, it ships as:

- a Python library — `import histo_shape_complimentarity`
- a CLI tool — `histo-shape-complimentarity`
- a [Claude Code / Claude Desktop / Claude Science skill](skills/histo-shape-complimentarity/SKILL.md)

Requires Python 3.14+.

## Install

```bash
uv sync                 # dev environment, from a checkout
uv tool install .       # install the `histo-shape-complimentarity` CLI globally
# or
pip install .
```

## CLI usage

```
histo-shape-complimentarity FILENAME --query SPEC --target SPEC --output PATH \
    [--annotations PATH] [--tcr-index INT]
```

- `FILENAME` — a `.cif`/`.mmcif` or `.pdb`/`.ent` structure file.
- `--query`, `-q` — one side's selector (see grammar below).
- `--target`, `-t` — the other side's selector, same grammar.
- `--output`, `-o` — path to write the Sc result as a JSON file.
- `--annotations`, `-a` — optional path to a `histo_tcr_annotator`
  annotations JSON file, required only if `--query`/`--target` use a
  `cdr:` token.
- `--tcr-index` — which entry of the annotations list to use (default `0`),
  for files annotating more than one TCR.

### Example: whole chain vs. whole chain

```bash
$ histo-shape-complimentarity 8gvi_1_aligned_renumbered.pdb --query A --target H --output sc.json
Shape complementarity: 'A' vs 'H'
  sc               : 0.6423
  median_distance  : 1.523 Å
  trimmed_area     : 812.44 Å²
  atoms_a / atoms_b: 890 / 1046
Wrote result to sc.json
```

### Example: a residue range vs. a chain (manual patch)

```bash
$ histo-shape-complimentarity 8gvi_1_aligned_renumbered.pdb --query A:105-117 --target P --output sc.json
```

### Example: annotation-driven CDR loop lookup

```bash
$ histo-shape-complimentarity 8gvi_1_aligned_renumbered.pdb \
    --query cdr:VA:cdr3 --target P \
    --annotations 8gvi_1_aligned_annotations.json \
    --output sc.json
```

## Selector grammar

Both `--query` and `--target` accept the **same** grammar — Sc treats
either side symmetrically, unlike `histo_neighbours`' asymmetric
query/target split:

| Token | Meaning |
|---|---|
| `A` | every atom in chain `A` |
| `A:12` | residue 12 on chain `A` |
| `A:1-180` | residues 1-180 on chain `A` (inclusive) |
| `12` / `1-180` | residue/range on the *default chain* — only valid for single-chain structures |
| `cdr:VA:cdr1` | (needs `--annotations`) the CDR1 loop of the TCR chain labelled `VA`, looked up from a `histo_tcr_annotator` annotations JSON file |

Multiple comma-separated tokens union into one atom set, e.g.
`--query A:1-9,B:12`.

### `cdr:` tokens and `--annotations`

[`histo_tcr_annotator`](../histo_tcr_annotator) produces a JSON list of
per-TCR annotation objects, each with a `chains` dict keyed by chain label
(`VA`, `VB`, ...) giving `chain_id` and `cdr1`/`cdr2`/`cdr3` IMGT
`start`/`end` positions. A `cdr:<label>:<cdr1|cdr2|cdr3>` token resolves
to `<chain_id>:<start>-<end>` from that file, so you don't have to look up
IMGT numbering by hand.

**Limitation**: IMGT CDR3 boundaries can carry an insertion code (e.g.
`"111A"`) for unusually long loops. `cdr:` resolution requires plain-digit
`start`/`end` and raises a clear error rather than guessing if either
boundary has a letter suffix — specify the residue range manually for
those loops instead.

## Atom selection

To keep results comparable across whole-chain and patch-level queries,
atom extraction always applies the same filter: ATOM records only (no
HETATM), no hydrogens, and altloc conformer `A` preferred (falling back to
blank, skipping the atom if neither exists) — matching the
`shape_complementarity` package's `"sc_rs"` altloc convention. This isn't
configurable via the CLI.

## JSON output format

```json
{
  "sc": 0.6423,
  "median_distance": 1.523,
  "trimmed_area": 812.44,
  "atoms_a": 890,
  "atoms_b": 1046,
  "query": "A",
  "target": "H"
}
```

`sc` is the Lawrence-Colman shape complementarity statistic (mathematically
[-1, 1]; native protein-protein interfaces typically score 0.6-0.8).
`median_distance` (Å) and `trimmed_area` (Å²) are diagnostics from the
same calculation. `atoms_a`/`atoms_b` are heavy-atom counts after
filtering.

## Library usage

`HistoShapeComplimentarity` parses a structure file once; the same
instance can be reused for multiple `compute()` calls.

```python
from histo_shape_complimentarity import HistoShapeComplimentarity

h = HistoShapeComplimentarity("8gvi_1_aligned_renumbered.pdb")

result = h.compute(query="A", target="H")                 # whole chain vs whole chain
result = h.compute(query="A:105-117", target="P")          # manual patch
result = h.compute(                                        # annotation-driven CDR lookup
    query="cdr:VA:cdr3", target="P",
    annotations="8gvi_1_aligned_annotations.json", tcr_index=0,
)
# result -> {"sc": ..., "median_distance": ..., "trimmed_area": ...,
#            "atoms_a": ..., "atoms_b": ..., "query": ..., "target": ...}

h.write_json(result, "sc.json")
```

A one-shot convenience function is also available:

```python
from histo_shape_complimentarity import compute

compute("8gvi_1_aligned_renumbered.pdb", query="A", target="H")
```

## Notes and limitations

- Only the **first model** in a file is used.
- The underlying `shape_complementarity`/`sc-rs` algorithm can fail for a
  patch too small or too far away to have any contacting surface; this
  surfaces as a `StructureError` naming the query/target selectors, not a
  bare traceback.
- No multi-pair/grid mode — one `--query`/`--target` comparison per run.
  Run the CLI once per pair if you need several.

## Development

```bash
uv sync
uv run pytest
```

Test fixtures under `tests/fixtures/` are real structure files (the same
pMHC-TCR complex used by several sibling tools).

See [docs/PLAN.md](docs/PLAN.md) for the design rationale and
[CHANGELOG.md](CHANGELOG.md) for release history.
