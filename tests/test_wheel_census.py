"""Tests for the wheel census."""
import os
import sys
from itertools import product

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "src"))

from neuralcodes import census_io  # noqa: E402
from neuralcodes.codes import parse_code, parse_codeword, is_max_intersection_complete  # noqa: E402

C24 = "123 1246 145 356 12 14 3 5 6"
C24_U1 = C24 + " 1"  # max-intersection-complete, hence convex

def census(label, words):
    enc = census_io.encode(label, parse_code(words))
    _, _, res = census_io.run_census([enc])
    return res[label]


def tup(*words):
    return tuple(parse_codeword(w) for w in words)


def test_c24_sprocket_family():
    r = census("C24", C24)
    found = {s["tuple"] for s in r["sprockets"]}
    assert found == {tup("3", "6", "5", "1"), tup("5", "6", "3", "1")}
    assert r["counts"]["SPROCKETS"] == 2
    assert r["counts"]["PARTIAL"] == 6


def test_max_intersection_complete_code_has_no_sprocket():
    code = parse_code(C24_U1)
    assert is_max_intersection_complete(code)
    r = census("C24u1", C24_U1)
    assert r["counts"]["SPROCKETS"] == 0 and r["sprockets"] == []


def brute_force(words):
    """Count directly over Delta(C)^4 and Delta(C)^2."""
    code = parse_code(words)
    faces = sorted(code.complex, key=lambda f: (len(f), sorted(f)))
    delta = set(faces)
    tk = code.trunk
    p1 = p12 = partial = sprockets = 0
    for s1, s2, s3 in product(faces, repeat=3):
        u = s1 | s2 | s3
        if u not in delta or not (tk(s1 | s2) == tk(s1 | s3) == tk(s2 | s3) == tk(u)):
            continue
        p1 += 1
        for t in faces:
            if u | t in delta:
                continue
            p12 += 1
            if not all(s | t in delta for s in (s1, s2, s3)):
                continue
            partial += 1
            if any(
                tk(s1 | t) <= tk(r1) and tk(s3 | t) <= tk(r3)
                and tk(t) <= tk(r1) | tk(r3)
                and tk(r1 | r3 | t) <= tk(s2)
                for r1, r3 in product(faces, repeat=2)
            ):
                sprockets += 1
    return {"P1TRIPLES": p1, "P12": p12, "PARTIAL": partial, "SPROCKETS": sprockets}


@pytest.mark.parametrize("words", [C24, "12 13 23 1 2"])
def test_counts_match_brute_force(words):
    got = census("X", words)["counts"]
    want = brute_force(words)
    assert {k: got[k] for k in want} == want

