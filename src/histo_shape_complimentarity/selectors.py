"""Parsing of query/target atom-group selector strings.

See docs/PLAN.md (section 5) for the selector grammar.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

_CDR_KEYS = ("cdr1", "cdr2", "cdr3")


class SelectorError(ValueError):
    """Raised for malformed or ambiguous query/target selectors."""


@dataclass(frozen=True)
class SelectorPart:
    """A chain, or a residue range within a chain — one token of a selector."""

    chain: str | None
    start: int | None = None
    end: int | None = None


@dataclass(frozen=True)
class CdrToken:
    """An unresolved ``cdr:<chain_label>:<cdr1|cdr2|cdr3>`` token."""

    chain_label: str
    cdr_key: str


def _split_chain(token: str) -> tuple[str | None, str]:
    """Split ``"A:1-180"`` into ``("A", "1-180")``; ``"1-180"`` into ``(None, "1-180")``."""
    if ":" in token:
        chain, _, rest = token.partition(":")
        chain = chain.strip()
        if not chain:
            raise SelectorError(f"Empty chain id in selector token {token!r}")
        return chain, rest.strip()
    return None, token.strip()


def _is_range(text: str) -> bool:
    if "-" not in text:
        return False
    left, _, right = text.partition("-")
    return left.strip().lstrip("+").isdigit() and right.strip().isdigit()


def _tokenize(spec: str) -> list[str]:
    tokens = [t.strip() for t in spec.split(",")]
    tokens = [t for t in tokens if t]
    if not tokens:
        raise SelectorError("Empty selector")
    return tokens


def _parse_cdr_token(token: str) -> CdrToken:
    rest = token[len("cdr:") :]
    chain_label, sep, cdr_key = rest.partition(":")
    chain_label = chain_label.strip()
    cdr_key = cdr_key.strip()
    if not sep or not chain_label or not cdr_key:
        raise SelectorError(
            f"Malformed cdr selector {token!r}; expected 'cdr:<chain_label>:<cdr1|cdr2|cdr3>'"
        )
    if cdr_key not in _CDR_KEYS:
        raise SelectorError(
            f"Unknown CDR key {cdr_key!r} in {token!r}; expected one of {_CDR_KEYS}"
        )
    return CdrToken(chain_label=chain_label, cdr_key=cdr_key)


def _parse_token(token: str) -> SelectorPart | CdrToken:
    text = token.strip()
    if not text:
        raise SelectorError("Empty selector token")

    if text.startswith("cdr:"):
        return _parse_cdr_token(text)

    chain, rest = _split_chain(text)

    if not rest:
        if chain is None:
            raise SelectorError(f"Empty selector token {token!r}")
        return SelectorPart(chain=chain)

    if _is_range(rest):
        start_s, _, end_s = rest.partition("-")
        start, end = int(start_s), int(end_s)
        if start > end:
            raise SelectorError(f"Invalid residue range {rest!r}: start > end")
        return SelectorPart(chain=chain, start=start, end=end)

    if rest.lstrip("+").isdigit():
        resnum = int(rest)
        return SelectorPart(chain=chain, start=resnum, end=resnum)

    if chain is None:
        # A bare alphabetic token with no ':' is a chain letter, e.g. "A".
        return SelectorPart(chain=text)

    raise SelectorError(f"Could not parse selector token {token!r}")


def parse_selector(spec: str) -> list[SelectorPart | CdrToken]:
    """Parse a ``--query``/``--target`` selector string into its tokens."""
    if not isinstance(spec, str):
        raise SelectorError(f"Selector must be a string, got {type(spec).__name__}")
    return [_parse_token(t) for t in _tokenize(spec)]


def load_annotations(path: str | Path) -> list[dict]:
    """Load a ``histo_tcr_annotator`` annotations JSON file (a list of per-TCR dicts)."""
    path = Path(path)
    if not path.is_file():
        raise SelectorError(f"No such annotations file: {path}")
    data = json.loads(path.read_text())
    if not isinstance(data, list):
        raise SelectorError(
            f"Annotations file {path} must contain a JSON list of TCR entries; "
            f"got {type(data).__name__}"
        )
    return data


def _resolve_cdr_token(
    token: CdrToken, annotations: list[dict], tcr_index: int
) -> SelectorPart:
    if not annotations:
        raise SelectorError("Annotations file contains no TCR entries")
    if not (0 <= tcr_index < len(annotations)):
        raise SelectorError(
            f"tcr_index {tcr_index} out of range; annotations file has "
            f"{len(annotations)} entr{'y' if len(annotations) == 1 else 'ies'}"
        )
    entry = annotations[tcr_index]
    chains = entry.get("chains", {})
    if token.chain_label not in chains:
        raise SelectorError(
            f"Chain label {token.chain_label!r} not found in annotations entry "
            f"{tcr_index}; available labels: {sorted(chains)}"
        )
    chain_entry = chains[token.chain_label]
    chain_id = chain_entry.get("chain_id")
    cdr = chain_entry.get(token.cdr_key)
    if not chain_id or not cdr:
        raise SelectorError(
            f"No {token.cdr_key} recorded for chain label {token.chain_label!r} "
            f"in annotations entry {tcr_index}"
        )
    start_s, end_s = cdr.get("start"), cdr.get("end")
    if start_s is None or end_s is None:
        raise SelectorError(
            f"{token.chain_label}.{token.cdr_key} in annotations entry {tcr_index} "
            "has no start/end"
        )
    if not str(start_s).isdigit() or not str(end_s).isdigit():
        raise SelectorError(
            f"{token.chain_label}.{token.cdr_key} start/end ({start_s!r}, {end_s!r}) "
            "includes a non-numeric (insertion-code) suffix, which this tool's plain "
            "chain:range grammar can't express; specify the residue range manually "
            "instead of using a 'cdr:' token for this loop"
        )
    start, end = int(start_s), int(end_s)
    if start > end:
        raise SelectorError(
            f"{token.chain_label}.{token.cdr_key} has start > end ({start} > {end})"
        )
    return SelectorPart(chain=chain_id, start=start, end=end)


def resolve_tokens(
    tokens: list[SelectorPart | CdrToken],
    annotations: list[dict] | None,
    tcr_index: int,
) -> list[SelectorPart]:
    """Resolve any ``cdr:`` tokens against a loaded annotations list."""
    resolved: list[SelectorPart] = []
    for token in tokens:
        if isinstance(token, CdrToken):
            if annotations is None:
                raise SelectorError(
                    f"'cdr:{token.chain_label}:{token.cdr_key}' selector requires --annotations"
                )
            resolved.append(_resolve_cdr_token(token, annotations, tcr_index))
        else:
            resolved.append(token)
    return resolved
