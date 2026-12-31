"""Count wheels in the census and controls.

Summary
-------
The script writes results/04_no_wheel.json. Use --reference to compare
earlier output.

Report Sections 6 and 7.
"""

import argparse
import json
import os
import sys
import time

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "src"))

from neuralcodes.codes import parse_code, parse_codeword
from neuralcodes.io import the_18, the_40
from neuralcodes import census_io

RESULTS = os.path.join(REPO, "results", "04_no_wheel.json")

# D_max is Delta(C24) minus {1, 36, 56, 124}.
D_MAX = "0 2 3 4 5 6 12 13 14 15 16 23 24 26 35 45 46 123 126 145 146 246 356 1246"

CONTROLS = {
    "CTRL_C24": ("123 1246 145 356 12 14 3 5 6 0", "sprocket (3,6,5,1), [F] Ex 2.19"),
    "CTRL_C2": ("1236 234 135 456 13 23 4 5 6 0", "sprocket (5,6,4,3), [W] Ex 4.6"),
    "CTRL_Cstar": ("2345 123 134 145 13 14 23 34 45 3 4 0", "sprockets, [W] Ex 2.7"),
    "CTRL_Ex417": ("12 13 23 1 2 0", "no partial wheel, [W] Ex 4.17"),
    "CTRL_CTL": ("123 145 245 246 346 24 45 46 1 2 3 0", "wire wheel, no sprocket, [W] Ex 4.7"),
    "CTRL_C24u1": ("123 1246 145 356 12 14 3 5 6 0 1", "max-intersection-complete: no sprocket"),
}


COUNT_FIELDS = [
    "n", "words", "faces", "P1TRIPLES", "P12", "PARTIAL", "P12_APEX",
    "P12_EMPTYRIM", "NSIG_RHO", "NSIG_SPR", "SPROCKETS", "PARTIAL_WITHOUT_RHO",
]

def faces_tuple(*words):
    return tuple(parse_codeword(w) for w in words)

def encodings():
    """Build census encodings for the 18, the 40, D_max and controls."""
    encs = [census_io.encode("C18_%s" % name, C, apex="i") for name, C in the_18()]
    encs += [census_io.encode("C40_%02d" % int(name), C, apex=0) for name, C in the_40()]
    encs.append(census_io.encode("DMAX", parse_code(D_MAX).codewords))
    encs += [census_io.encode(lab, parse_code(words).codewords) for lab, (words, _) in CONTROLS.items()]
    return encs

def compare_with_reference(path, results):
    """Compare count fields with an earlier census output."""
    ref = {lab: d["counts"] for lab, d in census_io.parse_output(open(path).read()).items() if d["counts"]}
    mismatches = []
    for lab, d in results.items():
        if lab not in ref:
            mismatches.append((lab, "missing from reference"))
            continue
        for f in COUNT_FIELDS:
            if f == "n":
                continue
            if d["counts"][f] != ref[lab][f]:
                mismatches.append((lab, f, d["counts"][f], ref[lab][f]))
    return len(ref), mismatches

def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--reference", help="earlier census output to compare per-code counts with")
    args = ap.parse_args()

    encs = encodings()
    t0 = time.time()
    _, _, res = census_io.run_census(encs, verbose=True)
    wall = time.time() - t0
    cnt = {lab: d["counts"] for lab, d in res.items()}
    the18 = [lab for lab in cnt if lab.startswith("C18_")]
    the40 = [lab for lab in cnt if lab.startswith("C40_")]
    total = lambda labs, f: sum(cnt[lab][f] for lab in labs)
    
    checks = {}
    
    def check(name, ok):
        checks[name] = bool(ok)

    check("18 codes and 40 codes present", len(the18) == 18 and len(the40) == 40)
    check("P(i)&P(ii) over the 18 = 2,432,797,440", total(the18, "P12") == 2_432_797_440)
    check("P(i)&P(ii) over the 40 = 35,620,096,512", total(the40, "P12") == 35_620_096_512)
    check("partial wheels over the 18 = 0", total(the18, "PARTIAL") == 0)
    check("partial wheels over the 40 = 138,240", total(the40, "PARTIAL") == 138_240)
    seven = [lab for lab in the40 if cnt[lab]["n"] == 7]
    check("the 7-neuron member of the 40 has 1,152 partial wheels", len(seven) == 1 and cnt[seven[0]]["PARTIAL"] == 1152)
    check("no sprocket in any of the 58", total(the18 + the40, "SPROCKETS") == 0)
    check("no P(i)&P(ii) tuple of the 58 has rim {apex} or the empty rim", total(the18 + the40, "P12_APEX") == 0 and total(the18 + the40, "P12_EMPTYRIM") == 0)
    check("every partial wheel of the 58 has a rho certificate (proof of Theorem 6.1)", total(the18 + the40, "PARTIAL_WITHOUT_RHO") == 0)

    dm = cnt["DMAX"]
    check("D_max has 24 codewords and 28 faces", dm["words"] == 24 and dm["faces"] == 28)
    check("D_max: 18,168 tuples of faces satisfy P(i) and P(ii)", dm["P12"] == 18_168)
    check("D_max: no partial wheel (all 18,168 fail P(iii))", dm["PARTIAL"] == 0)
    dm_rims = res["DMAX"]["rims"]
    check("D_max: every singleton is the rim of some P(i)&P(ii) tuple", all(dm_rims.get(frozenset({j}), 0) > 0 for j in range(1, 7)))

    def sprocket_tuples(lab):
        return {s["tuple"] for s in res[lab]["sprockets"]}

    c24 = res["CTRL_C24"]
    check("C24: sprocket (3,6,5,1) found", faces_tuple("3", "6", "5", "1") in sprocket_tuples("CTRL_C24"))
    check("C24: its sprockets are exactly (3,6,5,1), (5,6,3,1)", sprocket_tuples("CTRL_C24") == {faces_tuple("3", "6", "5", "1"), faces_tuple("5", "6", "3", "1")})
    check("C24: witnesses (2,4) for (3,6,5,1)", any(s["tuple"] == faces_tuple("3", "6", "5", "1") and s["witnesses"] == faces_tuple("2", "4") for s in c24["sprockets"]))
    check("C2: sprocket (5,6,4,3) found", faces_tuple("5", "6", "4", "3") in sprocket_tuples("CTRL_C2"))
    check("C*: 8 sprocket tuples", cnt["CTRL_Cstar"]["SPROCKETS"] == 8)
    check("C_TL and Example 4.17: no sprocket", cnt["CTRL_CTL"]["SPROCKETS"] == 0 and cnt["CTRL_Ex417"]["SPROCKETS"] == 0)
    check("C24 u {1} (max-intersection-complete): no sprocket", cnt["CTRL_C24u1"]["SPROCKETS"] == 0)

    reference = None
    if args.reference:
        nref, mism = compare_with_reference(args.reference, res)
        check("all per-code counts equal the reference output", not mism and nref == len(res))
        reference = {"path": args.reference, "codes_in_reference": nref, "mismatches": mism}

    def per_code(lab):
        d = dict(cnt[lab])
        d["time_s"] = d.pop("time")
        d["sprocket_tuples"] = [{"tuple": [sorted(map(str, f)) for f in s["tuple"]], "witnesses": [sorted(map(str, f)) for f in s["witnesses"]]} for s in res[lab]["sprockets"]]
        return d

    out = {
        "description": "Exhaustive Delta(C)^4 wheel census (Section 6); counts per code from neuralcodes/wheel_census.py",
        "fields": {
            "P1TRIPLES": "ordered (s1,s2,s3) satisfying P(i)",
            "P12": "ordered (s1,s2,s3,t) satisfying P(i) and P(ii)",
            "PARTIAL": "partial wheels: P(i), P(ii), P(iii)*",
            "P12_APEX": "P(i)&P(ii) tuples with rim {apex}",
            "P12_EMPTYRIM": "P(i)&P(ii) tuples with empty rim",
            "NSIG_RHO": "distinct rho signatures among partial wheels",
            "NSIG_SPR": "distinct sprocket signatures among partial wheels",
            "SPROCKETS": "partial wheels with witnesses rho1, rho3 satisfying S(1)-S(3)",
            "PARTIAL_WITHOUT_RHO": "partial wheels with no face rho as in the proof of Theorem 6.1",
        },
        "totals": {
            "the_18": {f: total(the18, f) for f in ("P1TRIPLES", "P12", "PARTIAL", "SPROCKETS")},
            "the_40": {f: total(the40, f) for f in ("P1TRIPLES", "P12", "PARTIAL", "SPROCKETS")},
        },
        "codes": {lab: per_code(lab) for lab in cnt},
        "controls": {lab: why for lab, (_, why) in CONTROLS.items()},
        "checks": checks,
        "reference_comparison": reference,
        "wall_time_s": round(wall, 1),
    }
    os.makedirs(os.path.dirname(RESULTS), exist_ok=True)
    with open(RESULTS, "w") as fh:
        json.dump(out, fh, indent=1)

    print("Wheel census (Section 6): %d codes in %.1f s" % (len(cnt), wall))
    for grp, labs in (("18", the18), ("40", the40)):
        print("  the %s: P(i)&P(ii) = %s, partial wheels = %s, sprockets = %s" % (grp, format(total(labs, "P12"), ","), format(total(labs, "PARTIAL"), ","), total(labs, "SPROCKETS")))
    print("  D_max: P(i)&P(ii) = %s, partial wheels = %d" % (format(dm["P12"], ","), dm["PARTIAL"]))
    for lab in CONTROLS:
        print("  %-11s P(i)&P(ii) = %6d  partial = %2d  sprockets = %d" % (lab, cnt[lab]["P12"], cnt[lab]["PARTIAL"], cnt[lab]["SPROCKETS"]))
    if reference:
        print("  reference %s: %d codes, %d mismatches" % (args.reference, reference["codes_in_reference"], len(reference["mismatches"])))
    for name, ok in checks.items():
        print("  [%s] %s" % ("ok" if ok else "FAIL", name))
    print("wrote", os.path.relpath(RESULTS, REPO))
    return 0 if all(checks.values()) else 1

if __name__ == "__main__":
    sys.exit(main())
    
