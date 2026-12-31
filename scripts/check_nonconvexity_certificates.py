"""Check non-convexity certificates on census and control codes.

Summary
-------
The script tests Lemma Z and the front obstruction and writes
results/03_certificates.json.

Paper Section 4.1.2, Lemma 4.2 and Section 4.2.2, Theorem 4.3.
Report Sections 4.3, 5.3 and 10.
"""
import ast
import json
import re
import os
import random
import sys
import time
from fractions import Fraction
from itertools import product

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))

from neuralcodes import certificates as cert
from neuralcodes.codes import (NeuralCode, is_max_intersection_complete,
    is_minimal, local_obstructions, parse_code)
from neuralcodes.io import DATA, the_18, the_40
from neuralcodes.topology import nerve_class

CENSUS = os.path.join(DATA, "wheelscode", "WheelsCode-main", "Results")
CENSUS_FILES = ("FourFac", "FiveFac", "SixFac", "SevenFac")

CLASSIFICATION = os.path.join(ROOT, "results", "02_classify.json")

SEED_LEMMA_Z_RANDOM = 20260914
SEED_BOXES = 9142026

def coned(code, top):
    """Add the apex singleton to form a coned code."""
    return NeuralCode(code.codewords | {frozenset([top])})


def census_mic_codes():
    """Load max-intersection-complete census records."""
    codes = []
    for name in CENSUS_FILES:
        text = open(os.path.join(CENSUS, name + "_WIRE_WHEEL_6.sage"), encoding="utf-8").read()
        for rec in ast.literal_eval(text[text.index("["):].strip()):
            if rec["solved"] == 1:
                codes.append((rec["id"], NeuralCode(frozenset(w) for w in rec["C"])))
    return codes


def classified_convex_codes():
    """Read the convex codes certified in the classification."""
    records = json.load(open(CLASSIFICATION, encoding="utf-8"))["codes"]
    return [NeuralCode(frozenset(w.split(",")) for w in re.findall(r"\{([^{}]*)\}", r["code"]))
            for r in records if r["verdict"] == "convex"]


def box_arrangement_code(boxes, d):
    """Compute the code of open axis-parallel boxes."""
    axes = []
    for ax in range(d):
        cut = sorted({b[ax][0] for b in boxes} | {b[ax][1] for b in boxes})
        points = [cut[0] - 1]
        for u, v in zip(cut, cut[1:]):
            points += [u, Fraction(u + v, 2)]
        axes.append(points + [cut[-1], cut[-1] + 1])
    return NeuralCode(frozenset(i for i, b in enumerate(boxes)
                                if all(b[ax][0] < p[ax] < b[ax][1] for ax in range(d)))
                      for p in product(*axes))


def box_codes(rng, per_dimension=160):
    """Generate random box-arrangement codes in two and three dimensions."""
    codes = []
    for d in (2, 3):
        for _ in range(per_dimension):
            boxes = []
            for _ in range(rng.randint(3, 6)):
                box = []
                for _ in range(d):
                    lo = rng.randint(0, 8)
                    box.append((lo, rng.randint(lo + 1, 10)))
                boxes.append(tuple(box))
            codes.append(box_arrangement_code(boxes, d))
    return codes


def named_convex_codes():
    """Return the four named convex controls from Report Section 10."""
    return {
        "C24 ∪ {1}": parse_code("123 1246 145 356 12 14 3 5 6 1"),
        "{123,134,145,13,14,1}": parse_code("123 134 145 13 14 1"),
        "B_0": cert.B0,
        "C_0 ∪ {{i}}": coned(cert.C0, "i"),
    }


def lemma_z_part(c18, c40, out):
    print("Lemma Z (Lemma 4.2), single-neuron slots")
    per_code, total, orbits = {}, 0, 0
    for name, C in c18:
        found = cert.lemma_z_certificates(C)
        assert all(all(cert.lemma_z_conditions(C, *t).values()) for t in found)
        per_code[name] = [list(t) for t in found]
        total += len(found)
        orbits += cert.count_orbits(found, [cert.swap_primed, cert.swap_sides])
    counts = sorted({len(v) for v in per_code.values()})
    print(f"  the 18: {total} ordered tuples (per code: {counts}), {orbits} orbits")
    figure4 = cert.LemmaZCertificate("i", "123", "234", "34", "24", "13", "12")
    fig4_found = figure4 in cert.lemma_z_certificates(c18[0][1])
    print(f"  Figure 4 roles on the seven-neuron code {c18[0][0]}: {'found' if fig4_found else 'MISSING'}")

    fired40 = [name for name, C in c40 if cert.lemma_z_certificates(C)]
    fired_cones = [name for name, C in c18 if cert.lemma_z_certificates(coned(C, "i"))]
    fired_cones += [name for name, C in c40 if cert.lemma_z_certificates(coned(C, 0))]
    rng = random.Random(SEED_LEMMA_Z_RANDOM)
    randoms = [cert.random_mic_code(rng, rng.randint(5, 9), rng.randint(2, 5)) for _ in range(300)]
    assert all(is_max_intersection_complete(D) for D in randoms)
    fired_random = [k for k, D in enumerate(randoms) if cert.lemma_z_certificates(D)]
    print(f"  fires on the 40: {len(fired40)}; on the 58 coned codes: {len(fired_cones)}; "
          f"on 300 random MIC codes: {len(fired_random)}")
    out["lemma_z"] = {
        "the18_total": total, "the18_orbits": orbits, "the18_per_code": per_code,
        "figure4_roles_found": fig4_found, "the40_fired": fired40,
        "coned58_fired": fired_cones, "random_mic300_fired": fired_random}


def front_part(c18, c40, out):
    print("Front obstruction (Theorem 5.1), searched over the trunk lattice")
    c0 = cert.front_certificates(cert.C0)
    named = cert.FrontCertificate(*(frozenset(r) for r in "xyzabci"),
                                  tuple(frozenset(w) for w in ("iabxy", "iacxz", "ibcyz")))
    print(f"  C_0: {len(c0)} certificates; named roles (x,y,z,a,b,c; sigma=i) among them: {named in c0}")
    per40 = {}
    for name, C in c40:
        found = cert.front_certificates(C)
        assert all(all(cert.front_conditions(C, *t[:7]).values()) for t in found)
        per40[name] = [cert.describe(t) for t in found]
    counts = sorted({len(v) for v in per40.values()})
    fired40 = sum(1 for v in per40.values() if v)
    fired18 = [name for name, C in c18 if cert.front_certificates(C, first_only=True)]
    print(f"  the 40: fires on {fired40}/40 (certificates per code: {counts}); the 18: fires on {len(fired18)}")
    rng = random.Random(SEED_BOXES)
    census = census_mic_codes()
    assert all(is_max_intersection_complete(D) for _, D in census)
    controls = {
        "census MIC records": [D for _, D in census],
        "convex codes of Section 3.4": classified_convex_codes(),
        "box arrangements (R^2, R^3)": box_codes(rng),
        "coned codes": [coned(C, "i") for _, C in c18] + [coned(C, 0) for _, C in c40],
        "named codes": list(named_convex_codes().values()),
    }
    assert all(is_max_intersection_complete(D) for D in controls["named codes"])
    fired_controls = {}
    for label, codes in controls.items():
        fired_controls[label] = [k for k, D in enumerate(codes) if cert.front_certificates(D, first_only=True)]
    sizes = {label: len(codes) for label, codes in controls.items()}
    total = sum(sizes.values())
    print("  convex controls: " + " + ".join(f"{n:,}" for n in sizes.values()) + f" = {total:,}; "
          f"fires on {sum(len(v) for v in fired_controls.values())}")
    for label, n in sizes.items():
        print(f"    {label}: {n}, fired {len(fired_controls[label])}")
    out["front"] = {
        "C0_certificates": [cert.describe(t) for t in c0], "C0_named_roles_found": named in c0,
        "the40_per_code": per40, "the18_fired": fired18,
        "controls_sizes": sizes, "controls_total": total, "controls_fired": fired_controls}


def core_part(c40, out):
    print("The core code C_0 (Section 5.1)")
    identities = cert.c0_trunk_identities()
    facts = {
        "nerve": nerve_class(cert.C0.maximal),
        "minimal": is_minimal(cert.C0),
        "local obstructions": len(local_obstructions(cert.C0)),
        "C_0 ∪ {{i}} MIC": is_max_intersection_complete(coned(cert.C0, "i")),
        "B_0 codewords": len(cert.B0),
        "B_0 MIC": is_max_intersection_complete(cert.B0),
    }
    restrict = [name for name, C in c40 if cert.restricts_to_core(C)]
    print(f"  trunk identities hold: {sum(identities.values())}/{len(identities)}; " +
          ", ".join(f"{k}: {v}" for k, v in facts.items()))
    print(f"  codes among the 40 restricting to C_0: {len(restrict)}/40")
    out["core"] = {"trunk_identities": identities, **facts, "the40_restrict_to_C0": len(restrict)}


def main():
    start = time.time()
    c18, c40 = the_18(), the_40()
    out = {}
    for part, args in ((lemma_z_part, (c18, c40)), (front_part, (c18, c40)), (core_part, (c40,))):
        t = time.time()
        part(*args, out)
        print(f"  ({time.time() - t:.1f} s)")
    out["runtime_seconds"] = round(time.time() - start, 1)
    os.makedirs(os.path.join(ROOT, "results"), exist_ok=True)
    with open(os.path.join(ROOT, "results", "03_certificates.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1, ensure_ascii=False, default=sorted)
    print(f"wrote results/03_certificates.json ({out['runtime_seconds']} s)")


if __name__ == "__main__":
    main()
    

