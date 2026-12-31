"""Check open convex realizations of B_0 and four split-cover witnesses.

Summary
-------
The script checks each realization exactly and writes
results/05_realizations.json.

Paper Sections 4.2.1 and 4.4.
Report Sections 5.3, 7 and 10.
"""

import json
import os
import sys
import time
from fractions import Fraction

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "src"))

from neuralcodes.codes import NeuralCode, is_max_intersection_complete, parse_codeword, word
from neuralcodes.geometry import Arrangement, rational_sets

DATA = os.path.join(REPO, "data", "realizations")
OUT = os.path.join(REPO, "results", "05_realizations.json")

# B_0 is the restriction of C_0 to its non-apex neurons.
C0 = ["", "ia", "ib", "ic", "iab", "iac", "ibc", "iax", "iby", "icz", "iabc", "iabxy", "iacxz", "ibcyz"]


def words(code):
    return sorted((word(c) if c else "0" for c in code), key=lambda s: (len(s), s))

def check(sets, target, label):
    """Compute the exact code of sets and compare it with the target."""
    t0 = time.time()
    arr = Arrangement(sets)
    code = arr.code()
    got = set(code)
    record = {
        "planes": len(arr),
        "faces_by_dim": arr.face_counts(),
        "euler_sum": Arrangement.euler_sum(arr.faces()),
        "codewords": len(got),
        "equals_target": got == target,
        "missing": words(target - got),
        "extra": words(got - target),
        "sets_nonempty": all(any(name in c for c in got) for name in sets),
    }
    print("[%s] planes=%d faces(0..%d)=%s Euler=%d codewords=%d == target: %s  missing=%s extra=%s  (%.1fs)" % (
        label, record["planes"], arr.dim, record["faces_by_dim"], record["euler_sum"], record["codewords"],
        record["equals_target"], record["missing"], record["extra"], time.time() - t0))
    return record, code

def b0_realization():
    data = json.load(open(os.path.join(DATA, "core_without_apex_3d_realization.json")))
    sets = rational_sets(data["sets"])
    B0 = {frozenset(w) for w in data["target"]}
    print("== B_0 in R^3 ==")
    record, code = check(sets, B0, "B_0")
    record["witness_points"] = {word(c) if c else "0": [str(v) for v in f.point] for c, f in sorted(code.items(), key=lambda kv: (len(kv[0]), sorted(kv[0])))}

    from_C0 = {parse_codeword(w) - {"i"} for w in C0}
    record["B0_is_C0_without_apex"] = from_C0 == B0
    record["B0_max_intersection_complete"] = is_max_intersection_complete(NeuralCode(B0))
    m = (Fraction(0), Fraction(0), Fraction(2))
    record["codeword_at_m"] = word(Arrangement(sets).codeword_at(m))
    print("B_0 = C_0 minus apex: %s;  B_0 max-intersection-complete: %s;  c(0,0,2) = %s" % (
        record["B0_is_C0_without_apex"], record["B0_max_intersection_complete"], record["codeword_at_m"]))
    
    # Negative controls must produce a changed code.
    lowered = {name: [row[:3] + (row[3] - 2,) if name in "abc" and row[:3] == (0, 0, -1) else row for row in rows] for name, rows in sets.items()}
    thick = dict(sets)
    thick["y"] = [row for row in sets["y"] if row[:2] != (0, 0)] + [(0, 0, 1, Fraction(1) / 10), (0, 0, -1, Fraction(1) / 10)]
    print("negative controls:")
    neg = {
        "lobe ceilings lowered by 2": check(lowered, B0, "lobes end below w=1")[0],
        "stick y thickened to |w|<1/10": check(thick, B0, "stick y thicker")[0],
    }
    return record, neg

def witnesses():
    data = json.load(open(os.path.join(DATA, "split_cover_witness_realizations.json")))
    print("\n== Example 3.22 witnesses ==")
    out = {}
    for extra, entry in data["witnesses"].items():
        target = {parse_codeword(w) for w in entry["target"]}
        for variant, cover in entry["covers"].items():
            sets = {int(name): rows for name, rows in rational_sets(cover).items()}
            rec, _ = check(sets, target, "C24 u {%s}, %s" % (extra, variant))
            out["C24 u {%s}, %s" % (extra, variant)] = rec
    return out

def main():
    b0, neg = b0_realization()
    wit = witnesses()
    ok = (b0["equals_target"] and b0["planes"] == 19 and b0["codewords"] == 14 and b0["sets_nonempty"]
          and b0["B0_is_C0_without_apex"] and b0["B0_max_intersection_complete"] and b0["codeword_at_m"] == "abc"
          and not any(r["equals_target"] for r in neg.values())
          and all(r["equals_target"] and r["sets_nonempty"] for r in wit.values()))
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as fh:
        json.dump({"B0_R3": b0, "B0_negative_controls": neg, "example_3_22_witnesses": wit}, fh, indent=1)
    print("\nwrote", os.path.relpath(OUT, REPO))
    print("ALL CHECKS PASS" if ok else "CHECK FAILURE")
    return 0 if ok else 1

if __name__ == "__main__":
    sys.exit(main())
    
