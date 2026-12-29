"""Fast checks for absorption and geometry.

CODE 01 of the 18 is flagged. A max-intersection-complete code, its cone,
and an interval code on a line are not.
"""
import os
import sys
from fractions import Fraction

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "src"))

from neuralcodes.absorption import is_flagged, unreachable_pairs, unreachable_pairs_literal
from neuralcodes.codes import NeuralCode, is_max_intersection_complete, parse_code
from neuralcodes.geometry import Arrangement, realization_code, strictly_feasible_point
from neuralcodes.io import the_18


def interval_code(intervals):
    """Code of open intervals from points in the endpoint arrangement."""
    ends = sorted({e for iv in intervals for e in iv})
    points = ends + [(u + v) / 2 for u, v in zip(ends, ends[1:])] + [ends[0] - 1, ends[-1] + 1]
    return NeuralCode(frozenset(j for j, (a, b) in enumerate(intervals, 1) if a < x < b) for x in points)

CODE01 = the_18()[0][1]
MIC6 = parse_code("1 2 3 4 5 6 12 23 34 45 56 123 345 156 16 234")
CONED = NeuralCode(list(CODE01.codewords) + [frozenset({"i"})])
F = Fraction
LINE = interval_code([(0, 3), (1, 4), (2, 6), (5, 8), (7, 9), (F(1, 2), F(3, 2))])


def test_positive_control_is_flagged():
    pairs = unreachable_pairs(CODE01)
    assert pairs and set(pairs) == set(unreachable_pairs_literal(CODE01))

@pytest.mark.parametrize("code", [MIC6, CONED, LINE], ids=["MIC6", "coned CODE01", "intervals"])
def test_negative_controls_not_flagged(code):
    assert not is_flagged(code)
    assert unreachable_pairs_literal(code) == []

def test_negative_controls_are_convex_by_construction():
    assert is_max_intersection_complete(MIC6)
    decone = NeuralCode(c - {"i"} for c in CONED.codewords)
    assert is_max_intersection_complete(decone)

def test_strict_fourier_motzkin():
    # 0 < t1 < 1 and 0 < t2 < t1 is feasible. Adding t2 > t1 is not.
    cons = [((Fraction(1), Fraction(0)), Fraction(0)), ((Fraction(-1), Fraction(0)), Fraction(1)), ((Fraction(0), Fraction(1)), Fraction(0)), ((Fraction(1), Fraction(-1)), Fraction(0))]
    t = strictly_feasible_point(cons, 2)
    assert all(a[0] * t[0] + a[1] * t[1] + g > 0 for a, g in cons)
    assert strictly_feasible_point(cons + [((Fraction(-1), Fraction(1)), Fraction(0))], 2) is None

def test_coordinate_octants():
    arr = Arrangement({1: [(-1, 0, 0, 0)], 2: [(0, -1, 0, 0)], 3: [(0, 0, -1, 0)]})
    assert arr.face_counts() == [1, 6, 12, 8]
    assert len(arr.code()) == 8
    assert Arrangement.euler_sum(arr.faces()) == -1

def test_four_generic_planes():
    arr = Arrangement({1: [(1, 2, 3, -1)], 2: [(2, -1, 1, -2)], 3: [(-1, 3, -2, 1)], 4: [(3, 1, -1, 5)]})
    assert arr.face_counts() == [4, 18, 28, 15]
    assert Arrangement.euler_sum(arr.faces()) == -1

def test_three_lines_in_the_plane():
    arr = Arrangement({1: [(1, 0, 0)], 2: [(0, 1, 0)], 3: [(1, 1, -1)]})
    assert arr.face_counts() == [3, 9, 7]
    assert Arrangement.euler_sum(arr.faces()) == 1

def test_two_open_half_spaces_leave_the_empty_codeword_on_the_wall():
    arr = Arrangement({1: [(1, 0, 0, 0)], 2: [(-1, 0, 0, 0)]})
    code = arr.code()
    assert set(code) == {frozenset(), frozenset({1}), frozenset({2})}
    assert code[frozenset()].dim == 2

def test_two_overlapping_cubes():
    def cube(o):
        return [(1, 0, 0, -o), (-1, 0, 0, o + 1), (0, 1, 0, -o), (0, -1, 0, o + 1), (0, 0, 1, -o), (0, 0, -1, o + 1)]
    sets = {1: cube(Fraction(0)), 2: cube(Fraction(1) / 2)}
    assert Arrangement(sets).face_counts() == [64, 240, 300, 125]
    assert realization_code(sets) == {frozenset(), frozenset({1}), frozenset({2}), frozenset({1, 2})}
    
