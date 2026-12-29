"""Fast checks of topology, codes and type reduction (report Sections 2 and 3)."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "src"))

import neuralcodes  # noqa: E402,F401
from neuralcodes.codes import NeuralCode, local_obstructions, minimal_code  # noqa: E402
from neuralcodes.codes import is_minimal, parse_code  # noqa: E402
from neuralcodes.topology import closure, contractibility, find_collapses  # noqa: E402
from neuralcodes.topology import reduced_homology, verify_collapses  # noqa: E402
from neuralcodes.types import PROPER_TYPES, all_patterns, apex_link, canonical_code_form  # noqa: E402
from neuralcodes.types import canonical_pattern, cone_code, is_valid_pattern, link_nerve  # noqa: E402
from neuralcodes.types import minimal_l28_code, neuron_types, pattern_from_labels  # noqa: E402
from neuralcodes.types import permute_pattern, type_reduction, type_reduction_bound  # noqa: E402

RP2 = [(1, 2, 3), (1, 3, 4), (1, 4, 5), (1, 5, 6), (1, 2, 6),
       (2, 3, 5), (3, 4, 6), (4, 5, 2), (5, 6, 3), (6, 2, 4)]
C24 = parse_code("123 1246 145 356 12 14 3 5 6")  # 2025 paper, Example 2.19

def test_projective_plane_is_rejected():
    faces = closure(RP2)
    assert str(reduced_homology(faces)[1]) == "C2"  # acyclic over Q, but H_1 = Z/2
    assert contractibility(faces)[0] == "not"
    assert find_collapses(faces) is None


def test_cone_over_projective_plane_collapses():
    faces = closure([t + (0,) for t in RP2])
    verdict, steps = contractibility(faces)
    assert verdict == "contractible" and verify_collapses(faces, steps)


def test_triangle_collapses_and_circle_does_not():
    triangle = closure([(1, 2, 3)])
    verdict, steps = contractibility(triangle)
    assert verdict == "contractible" and verify_collapses(triangle, steps)
    assert contractibility(closure([(1, 2), (2, 3), (1, 3)]))[0] == "not"


def test_collapse_certificate_is_checked():
    triangle = closure([(1, 2, 3)])
    steps = find_collapses(triangle)
    assert not verify_collapses(triangle, steps[1:])


def test_c24_is_minimal_without_local_obstruction():
    assert is_minimal(C24)
    assert local_obstructions(C24) == []


def test_missing_mandatory_face_is_a_local_obstruction():
    code = parse_code("12 13 23 1 2")  # Wheels Example 4.17
    assert local_obstructions(code) == [frozenset({3})]


def test_type_reduction_bound():
    assert len(PROPER_TYPES) == 14
    assert type_reduction_bound("L28") == 15 and type_reduction_bound("L26") == 14
    pattern = pattern_from_labels(["1", "12", "123", "13", "2", "234", "24", "34"])
    C, _, _ = minimal_l28_code(pattern)
    types, _ = neuron_types(C)
    assert len(set(types.values())) == len(C.neurons) <= type_reduction_bound("L28")


def test_type_reduction_removes_twins():
    pattern = pattern_from_labels(["12", "123", "13", "234", "24", "34"])
    C, _, _ = minimal_l28_code(pattern)
    twin = NeuralCode(c | {"twin"} if "13" in c else c for c in C.codewords)
    reduced = type_reduction(twin)
    assert len(reduced.neurons) == len(C.neurons)
    assert canonical_code_form(reduced) == canonical_code_form(C)


def test_pattern_counts_and_canonical_form():
    patterns = list(all_patterns())
    valid = [p for p in patterns if is_valid_pattern(p)]
    assert (len(patterns), len(valid)) == (16383, 9510)
    assert len({canonical_pattern(p) for p in valid}) == 606
    p = valid[1234]
    assert canonical_pattern(permute_pattern((2, 4, 1, 3), p)) == canonical_pattern(p)


def test_minimal_l28_code_matches_definition():
    """The cone shortcut agrees with the minimal code of the cone complex."""
    for labels, contractible in ((["12", "123", "13", "234", "24", "34"], True),
                                 (["1", "12", "123", "124", "13", "134", "14", "2", "23", "234"], False)):
        pattern = pattern_from_labels(labels)
        C, B, verdict = minimal_l28_code(pattern)
        assert (verdict[0] == "contractible") == contractible
        assert C.codewords == minimal_code(C.complex).codewords
        assert B.codewords == minimal_code(apex_link(pattern)).codewords
        assert (frozenset({"i"}) in C.codewords) == (not contractible)
        if contractible:
            assert C.codewords == cone_code(B).codewords


def test_link_nerve():
    l26 = ["1", "12", "123", "124", "13", "134", "14", "2", "23", "24"]
    assert link_nerve(pattern_from_labels(l26)) == "L26"
    assert link_nerve(pattern_from_labels(["12", "34"])) is None  # G_1 and G_3 are disjoint
