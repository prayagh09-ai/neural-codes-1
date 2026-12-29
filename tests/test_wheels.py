"""Tests for wheels, sprockets and convexity checks."""
import os
import sys
from itertools import combinations

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "src"))

import neuralcodes  # noqa: E402,F401
from neuralcodes.codes import NeuralCode, is_max_intersection_complete, parse_code  # noqa: E402
from neuralcodes.convexity import (  # noqa: E402
    ConvexityCertifier, decompositions, redundant_neurons, rules_used,
)
from neuralcodes.types import minimal_l28_code, pattern_from_labels  # noqa: E402
from neuralcodes.wheels import (  # noqa: E402
    find_sprocket, find_wheel_frame, is_sprocket, is_wheel_frame, partial_wheel_conditions,
)

C24 = parse_code("123 1246 145 356 12 14 3 5 6")
MIC3 = parse_code("123 12 13 23 1 2 3")
EX417 = parse_code("12 13 23 1 2")
CSTAR = parse_code("2345 123 134 145 13 14 23 34 45 3 4")


def fs(*xs):
    return frozenset(xs)


def test_c24_sprocket_with_stated_witnesses():
    tup = (fs(3), fs(6), fs(5), fs(1))
    assert all(partial_wheel_conditions(C24, *tup).values())
    assert is_sprocket(C24, *tup, fs(1, 2), fs(1, 4))
    assert not is_sprocket(C24, *tup, fs(1, 2), fs(5))


def test_c24_sprocket_is_found():
    found = find_sprocket(C24)
    assert found is not None and is_sprocket(C24, *found)


def test_mic_codes_have_no_sprocket():
    for code in (MIC3, parse_code("123 134 145 13 14 1")):
        assert is_max_intersection_complete(code)
        assert find_sprocket(code) is None


def test_sprocket_lifts_to_the_cone():
    """Check the sprocket lift in Report Lemma 3.5."""
    C, B, _ = minimal_l28_code(pattern_from_labels(["12", "123", "134", "14", "234"]))
    found = find_sprocket(B)
    assert found is not None and is_sprocket(C, *found)


def test_wheel_frames_of_published_examples():
    assert is_wheel_frame(EX417, fs(1), fs(2), fs(3))
    assert find_wheel_frame(EX417) is not None
    assert is_wheel_frame(CSTAR, fs(2, 3), fs(4, 5), fs(1))
    assert find_wheel_frame(MIC3) is None


def brute_force_decompositions(code):
    N = code.neurons
    out = set()
    for k in range(1, len(N)):
        for phi in map(frozenset, combinations(sorted(N, key=repr), k)):
            for psi in code.codewords:
                if psi != N and not psi & phi and all(c - phi == psi for c in code.codewords if c & phi):
                    out.add((phi, psi))
    return out


def test_decompositions_match_definition():
    codes = [C24, CSTAR, parse_code("123 134 145 13 14 1"), parse_code("12 23 34 4 5 45")]
    for code in codes:
        assert set(decompositions(code)) == brute_force_decompositions(code)


def test_redundant_neuron():
    code = NeuralCode(c | {7} if {1, 2} <= c else c for c in C24.codewords)
    assert (7, fs(1, 2)) in redundant_neurons(code)
    assert ConvexityCertifier().convex(code) is None


def test_certifier_controls():
    R = ConvexityCertifier()
    assert R.convex(MIC3).rule == "CGIK Thm 1.2"
    assert R.convex(C24) is None
    assert R.convex(EX417) is None
    assert R.convex(CSTAR) is None
    assert R.convex(parse_code("123 1246 145 356 12 14 3 5 6 1")) is not None


def test_certifier_uses_report_extensions_only_when_needed():
    C, _, _ = minimal_l28_code(pattern_from_labels(["1", "12", "123", "23", "34", "4"]))
    cert = ConvexityCertifier().convex(C)
    assert cert is not None and "Wheels Lemma 6.10(i)" in rules_used(cert)
    assert ConvexityCertifier(extended=False).convex(C) is None
    C, _, _ = minimal_l28_code(pattern_from_labels(["1", "12", "23", "34", "4"]))
    assert ConvexityCertifier(extended=False).convex(C).rule == "Wheels Prop 6.8 (as proved)"
