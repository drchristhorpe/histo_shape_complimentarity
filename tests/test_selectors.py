import pytest

from histo_shape_complimentarity.selectors import (
    CdrToken,
    SelectorError,
    SelectorPart,
    parse_selector,
    resolve_tokens,
)


def test_chain_only():
    assert parse_selector("A") == [SelectorPart(chain="A")]


def test_chain_residue():
    assert parse_selector("A:12") == [SelectorPart(chain="A", start=12, end=12)]


def test_chain_range():
    assert parse_selector("A:105-117") == [SelectorPart(chain="A", start=105, end=117)]


def test_multiple_tokens():
    assert parse_selector("A:1-9,B:12") == [
        SelectorPart(chain="A", start=1, end=9),
        SelectorPart(chain="B", start=12, end=12),
    ]


def test_cdr_token_parses_without_resolving():
    assert parse_selector("cdr:VA:cdr3") == [CdrToken(chain_label="VA", cdr_key="cdr3")]


def test_bad_range_start_gt_end():
    with pytest.raises(SelectorError):
        parse_selector("A:117-105")


def test_unknown_cdr_key():
    with pytest.raises(SelectorError):
        parse_selector("cdr:VA:cdr4")


def test_malformed_cdr_token():
    with pytest.raises(SelectorError):
        parse_selector("cdr:VA")


def test_empty_selector():
    with pytest.raises(SelectorError):
        parse_selector("")


def test_resolve_tokens_without_annotations_raises():
    tokens = parse_selector("cdr:VA:cdr3")
    with pytest.raises(SelectorError):
        resolve_tokens(tokens, None, 0)


def test_resolve_tokens_passthrough_for_plain_parts():
    tokens = parse_selector("A:1-9")
    assert resolve_tokens(tokens, None, 0) == tokens
