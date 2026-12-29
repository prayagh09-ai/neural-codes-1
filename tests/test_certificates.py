"""Fast checks of the non-convexity certificates."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "src"))

from neuralcodes import certificates as cert
from neuralcodes import splitcover as sc
from neuralcodes.codes import NeuralCode, mandatory_faces, parse_code
from neuralcodes.io import the_18
from neuralcodes.topology import closure

# The seven-neuron code in Section 4.3, with neurons named by type and apex i.
FIGURE4_CODE = NeuralCode(frozenset(w.split(",")) for w in (
    "123,i", "234,i", "12,123,i", "13,123,i", "24,234,i", "34,234,i", "123,234,i",
    "12,13,123,i", "24,34,234,i", "12,24,123,234,i", "13,34,123,234,i"))
FIGURE4_ROLES = cert.LemmaZCertificate("i", "123", "234", "34", "24", "13", "12")

SMALL_MIC = parse_code("123 134 145 13 14 1")


def test_lemma_z_fires_on_figure4_code_with_caption_roles():
    assert FIGURE4_CODE.codewords == the_18()[0][1].codewords
    assert all(cert.lemma_z_conditions(FIGURE4_CODE, *FIGURE4_ROLES).values())
    found = cert.lemma_z_certificates(FIGURE4_CODE)
    assert FIGURE4_ROLES in found
    assert len(found) == 4
    assert cert.count_orbits(found, [cert.swap_primed, cert.swap_sides]) == 1

def test_front_fires_on_core_code():
    found = cert.front_certificates(cert.C0)
    assert len(found) == 6
    named = [c for c in found if (c.x, c.y, c.z, c.a, c.b, c.c) == tuple(frozenset(r) for r in "xyzabc")]
    assert named and named[0].sigma == frozenset("i")
    assert all(all(cert.front_conditions(cert.C0, *c[:7]).values()) for c in found)
    assert all(cert.c0_trunk_identities().values())

def test_three_facet_mandatory_faces_agree_with_topology():
    corners = [frozenset(w) for w in ("iabxy", "iacxz", "ibcyz")]
    shortcut = set(cert.mandatory_faces_of_three(corners))
    mandatory, undecided = mandatory_faces(closure(corners))
    assert not undecided and shortcut == mandatory

def test_no_certificate_on_small_mic_code():
    assert cert.lemma_z_certificates(SMALL_MIC) == []
    assert cert.front_certificates(SMALL_MIC) == []
    assert sc.split_cover_certificates(SMALL_MIC) == []

def test_split_cover_fires_on_dmax():
    found = sc.split_cover_certificates(sc.D_MAX)
    assert len(found) == 16
    assert len({sc.pattern(c) for c in found}) == 4
    assert "(1;3,5,6;{2,3}|{4,5,6};123,15)" in {sc.describe(c) for c in found}
    assert all(all(sc.split_cover_conditions(sc.D_MAX, c).values()) for c in found)
    
