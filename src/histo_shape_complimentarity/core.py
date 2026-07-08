"""Structure loading and Lawrence-Colman shape complementarity (Sc) calculations."""

from __future__ import annotations

import json
from pathlib import Path

import shape_complementarity
from Bio.PDB.Chain import Chain
from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB.PDBParser import PDBParser
from Bio.PDB.Structure import Structure

from histo_shape_complimentarity.selectors import (
    SelectorPart,
    load_annotations,
    parse_selector,
    resolve_tokens,
)

_CIF_SUFFIXES = {".cif", ".mmcif"}
_PDB_SUFFIXES = {".pdb", ".ent"}


class StructureError(ValueError):
    """Raised for problems loading or querying a structure."""


def load_structure(path: str | Path, structure_id: str | None = None) -> Structure:
    """Parse a PDB or mmCIF file into a Bio.PDB Structure.

    Format is chosen from the file extension (case-insensitive):
    ``.cif``/``.mmcif`` -> mmCIF, ``.pdb``/``.ent`` -> legacy PDB.
    """
    path = Path(path)
    if not path.is_file():
        raise StructureError(f"No such file: {path}")

    suffix = path.suffix.lower()
    sid = structure_id or path.stem

    if suffix in _CIF_SUFFIXES:
        parser = MMCIFParser(QUIET=True)
    elif suffix in _PDB_SUFFIXES:
        parser = PDBParser(QUIET=True)
    else:
        raise StructureError(
            f"Unrecognised structure file extension {suffix!r} for {path}; "
            "expected one of .cif, .mmcif, .pdb, .ent"
        )

    structure = parser.get_structure(sid, str(path))
    if len(structure) == 0:
        raise StructureError(f"No models found in {path}")
    return structure


def _get_chain(model, chain_id: str) -> Chain:
    try:
        return model[chain_id]
    except KeyError:
        available = ", ".join(c.id for c in model)
        raise StructureError(
            f"No such chain {chain_id!r}; available chains: {available}"
        ) from None


def _default_chain(model) -> Chain:
    chains = list(model)
    if len(chains) != 1:
        ids = ", ".join(c.id for c in chains)
        raise StructureError(
            "A chain-less selector is only valid for single-chain structures; "
            f"this structure has {len(chains)} chains ({ids}). "
            "Prefix the selector with a chain id, e.g. 'A:1-180'."
        )
    return chains[0]


def _is_hydrogen(name: str, element: str) -> bool:
    """Mirror the hydrogen-detection heuristic used by shape_complementarity/sc-rs."""
    elem = element.strip().upper()
    name = name.strip()
    if elem == "H":
        return True
    if name.startswith("H") or name.endswith("H"):
        return True
    if name[:1].isdigit() and "H" in name:
        return True
    return False


def _select_real_atom(atom):
    """Pick the sc_rs-equivalent altloc conformer: 'A' if present, else blank,
    else None. Mirrors shape_complementarity's altloc_policy='sc_rs' so
    patch-level Sc here stays comparable to whole-chain Sc computed via
    shape_complementarity.from_pdb() (see docs/PLAN.md section 6)."""
    if atom.is_disordered():
        child_dict = atom.child_dict
        for altloc in ("A", " "):
            if altloc in child_dict:
                return child_dict[altloc]
        return None
    altloc = atom.altloc or " "
    return atom if altloc in (" ", "A") else None


def _extract_atoms(
    model, parts: list[SelectorPart]
) -> tuple[list[list[float]], list[str], list[str]]:
    """(coords, atom_names, res_names) for every heavy, non-hydrogen ATOM
    matched by `parts`, filtered per the altloc convention in _select_real_atom."""
    coords: list[list[float]] = []
    names: list[str] = []
    resnames: list[str] = []
    for part in parts:
        chain = _get_chain(model, part.chain) if part.chain else _default_chain(model)
        for residue in chain.get_residues():
            if residue.id[0] != " ":
                continue
            if part.start is not None and not (part.start <= residue.id[1] <= part.end):
                continue
            for atom in residue.get_atoms():
                real = _select_real_atom(atom)
                if real is None:
                    continue
                name = real.name.strip()
                element = (real.element or "").strip()
                if _is_hydrogen(name, element):
                    continue
                c = real.coord
                coords.append([float(c[0]), float(c[1]), float(c[2])])
                names.append(name)
                resnames.append(residue.resname.strip())
    return coords, names, resnames


class HistoShapeComplimentarity:
    """Loads a structure once and computes Sc between selector-defined atom groups.

    >>> h = HistoShapeComplimentarity("structure.pdb")
    >>> h.compute(query="A", target="H")
    >>> h.compute(query="A:105-117", target="P")
    >>> h.compute(query="cdr:VA:cdr3", target="P", annotations="annotations.json")
    """

    def __init__(self, path: str | Path):
        self.path = Path(path)
        self.structure = load_structure(self.path)
        self.model = self.structure[0]

    def compute(
        self,
        query: str,
        target: str,
        *,
        annotations: str | Path | None = None,
        tcr_index: int = 0,
    ) -> dict:
        annotations_data = load_annotations(annotations) if annotations else None

        query_parts = resolve_tokens(parse_selector(query), annotations_data, tcr_index)
        target_parts = resolve_tokens(parse_selector(target), annotations_data, tcr_index)

        coords_a, names_a, res_a = _extract_atoms(self.model, query_parts)
        coords_b, names_b, res_b = _extract_atoms(self.model, target_parts)

        if not coords_a:
            raise StructureError(f"Query selector {query!r} matched no atoms")
        if not coords_b:
            raise StructureError(f"Target selector {target!r} matched no atoms")

        try:
            result = shape_complementarity.compute_sc(
                coords_a, names_a, res_a, coords_b, names_b, res_b
            )
        except (ValueError, RuntimeError) as exc:
            raise StructureError(
                f"Shape complementarity failed for query {query!r} vs target {target!r}: {exc}"
            ) from exc

        return {
            "sc": round(result.sc, 4),
            "median_distance": round(result.median_distance, 3),
            "trimmed_area": round(result.trimmed_area, 3),
            "atoms_a": result.atoms_a,
            "atoms_b": result.atoms_b,
            "query": query,
            "target": target,
        }

    def write_json(self, result: dict, output_path: str | Path) -> Path:
        output_path = Path(output_path)
        output_path.write_text(json.dumps(result, indent=2))
        return output_path


def compute(
    path: str | Path,
    query: str,
    target: str,
    *,
    annotations: str | Path | None = None,
    tcr_index: int = 0,
) -> dict:
    """Convenience wrapper: Sc between `query` and `target` selectors of a structure file."""
    return HistoShapeComplimentarity(path).compute(
        query, target, annotations=annotations, tcr_index=tcr_index
    )
