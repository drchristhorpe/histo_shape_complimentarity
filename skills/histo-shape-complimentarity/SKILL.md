---
name: histo-shape-complimentarity
description: Compute Lawrence-Colman shape complementarity (Sc) between two chain/residue selections of a 3D biological structure (PDB/mmCIF file). Use when asked how well two surfaces/interfaces mate geometrically, to score shape complementarity of a TCR CDR loop against an MHC region or peptide, or to compare geometric fit between any two chains or residue ranges.
---

# histo-shape-complimentarity

`histo-shape-complimentarity` is a CLI tool (installed from the
`histo_shape_complimentarity` package) that computes Lawrence-Colman shape
complementarity (Sc) — a geometric measure of how well two surfaces mate
at an interface — between two chain/residue selections in a PDB or mmCIF
structure file. It wraps the `shape_complementarity` package (`sc-rs`).
Invoke it with the Bash tool.

## When to use this skill

The user provides (or references) a `.cif`/`.mmcif` or `.pdb`/`.ent`
structure file and asks how geometrically complementary two parts of it
are — e.g. "how well does this TCR's CDR3 loop fit the peptide?", "what's
the shape complementarity between chain A and chain H?", "score the
interface geometry between these two regions." This is a **different**
question from contact/distance mapping (`histo_neighbours`, which lists
atom pairs within a cutoff) — Sc is a single geometric-fit score, not a
list of contacts.

## Checking availability

```bash
histo-shape-complimentarity --help
```

If this fails with "command not found", install it first:

```bash
uv tool install histo_shape_complimentarity   # or: pip install histo_shape_complimentarity
```

(If working from a checkout of the source repo instead of an installed
package, use `uv run histo-shape-complimentarity ...` there instead.)

## Usage

```
histo-shape-complimentarity FILENAME --query SPEC --target SPEC --output PATH \
    [--annotations PATH] [--tcr-index INT]
```

- `--query`/`-q` (required) and `--target`/`-t` (required): the two sides
  being compared — **symmetric**, both accept the same grammar (unlike
  `histo_neighbours`' asymmetric query/target):
  - `A` — every atom in chain A
  - `A:12` — a single residue
  - `A:1-180` — an inclusive residue range
  - `cdr:VA:cdr1` (needs `--annotations`) — the CDR1 loop of the TCR chain
    labelled `VA` (or `VB`, etc.), looked up from a `histo_tcr_annotator`
    annotations JSON file
  - Comma-join multiple tokens to union them into one atom group, e.g.
    `A:1-9,B:12`.
- `--output`/`-o` (required): path to write the Sc result as a JSON file.
- `--annotations`/`-a` (optional): path to a `histo_tcr_annotator`
  annotations JSON file — required only if `--query`/`--target` use a
  `cdr:` token. If the user has a structure file but no annotations file
  and wants to score a TCR CDR loop, run `histo-tcr-annotator` on the
  structure first to produce one.
- `--tcr-index` (optional, default `0`): which entry of the annotations
  list to use, for files annotating more than one TCR.

## Output

The JSON file at `--output` is a single object:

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

- `sc`: the Sc statistic. Mathematically in [-1, 1]; in practice, native
  protein-protein interfaces typically score **0.6-0.8**; near **0** means
  uncorrelated/random surface orientation; **1.0** is a perfect geometric
  match. Negative values are possible but not biologically meaningful for
  ordinary interfaces.
- `median_distance` (Å) / `trimmed_area` (Å²): supporting diagnostics from
  the same calculation.
- `atoms_a`/`atoms_b`: heavy-atom counts after filtering (no hydrogens, no
  HETATM), for the query/target sides respectively.

If the selectors don't actually contact (too small or too far apart to
have a scorable interface), the command fails with a clear error rather
than writing a JSON file — report that back to the user rather than
retrying with different atom-filtering options (there are none to change).

## Example

```bash
$ histo-shape-complimentarity 8gvi_1_aligned_renumbered.pdb \
    --query cdr:VA:cdr3 --target P \
    --annotations 8gvi_1_aligned_annotations.json \
    --output sc.json
Shape complementarity: 'cdr:VA:cdr3' vs 'P'
  sc               : 0.4524
  median_distance  : 1.15 Å
  trimmed_area     : 54.568 Å²
  atoms_a / atoms_b: 81 / 74
Wrote result to sc.json
```

Report the result back to the user in whatever form they asked for (the
`sc` value alone, the full JSON, an interpretation of the score) — this
skill only tells you how to obtain it. If the user wants a whole-chain
comparison instead of a patch, just pass chain-only selectors (e.g.
`--query A --target H`) and omit `--annotations`.
