"""Command line interface for histo_shape_complimentarity."""

from __future__ import annotations

import click
from rich.console import Console

from histo_shape_complimentarity.core import HistoShapeComplimentarity, StructureError
from histo_shape_complimentarity.selectors import SelectorError


@click.command()
@click.argument("filename", type=click.Path(exists=True, dir_okay=False))
@click.option(
    "--query",
    "-q",
    required=True,
    help="One side's selector: comma-separated chains and/or chain:residue / "
    "chain:range tokens, e.g. 'A', 'A:105-117', 'cdr:VA:cdr3' (needs --annotations).",
)
@click.option(
    "--target",
    "-t",
    required=True,
    help="The other side's selector, same grammar as --query.",
)
@click.option(
    "--output",
    "-o",
    required=True,
    type=click.Path(dir_okay=False, writable=True),
    help="Path to write the Sc result as a JSON file.",
)
@click.option(
    "--annotations",
    "-a",
    default=None,
    type=click.Path(exists=True, dir_okay=False),
    help="Path to a histo_tcr_annotator annotations JSON file, required if "
    "--query/--target use a 'cdr:<label>:<cdr1|cdr2|cdr3>' token.",
)
@click.option(
    "--tcr-index",
    default=0,
    show_default=True,
    type=int,
    help="Index into the annotations list to use, for files annotating more than one TCR.",
)
def main(
    filename: str,
    query: str,
    target: str,
    output: str,
    annotations: str | None,
    tcr_index: int,
) -> None:
    """Compute Lawrence-Colman shape complementarity (Sc) between two
    chain/residue selections of a 3D biological structure (PDB/mmCIF).

    FILENAME is the path to a .cif/.mmcif or .pdb/.ent structure file.
    """
    console = Console()

    try:
        h = HistoShapeComplimentarity(filename)
        result = h.compute(query, target, annotations=annotations, tcr_index=tcr_index)
        h.write_json(result, output)
    except (StructureError, SelectorError) as exc:
        raise click.ClickException(str(exc)) from exc

    console.print(f"[bold]Shape complementarity[/bold]: {query!r} vs {target!r}")
    console.print(f"  sc               : {result['sc']}")
    console.print(f"  median_distance  : {result['median_distance']} Å")
    console.print(f"  trimmed_area     : {result['trimmed_area']} Å²")
    console.print(f"  atoms_a / atoms_b: {result['atoms_a']} / {result['atoms_b']}")
    console.print(f"Wrote result to {output}")


if __name__ == "__main__":
    main()
