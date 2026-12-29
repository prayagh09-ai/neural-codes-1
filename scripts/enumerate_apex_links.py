"""Enumerate the 606 apex links of type-reduced minimal L28 codes.

Report Section 3.3. Writes results/01_enumerate.json.
Run from the repository root with python scripts/enumerate_apex_links.py.
"""
import json
import os
import sys
import time
from collections import Counter

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))

from neuralcodes.codes import word  # noqa: E402
from neuralcodes.topology import contractibility, verify_collapses  # noqa: E402
from neuralcodes.types import (all_patterns, apex_link, canonical_pattern, is_valid_pattern, link_nerve, pattern_from_labels, type_label, type_reduction_bound)  # noqa: E402

TRIES = 100  # restarts of the seeded collapse search


def main():
    start = time.time()
    patterns = list(all_patterns())
    valid = [p for p in patterns if is_valid_pattern(p)]
    orbits = sorted({canonical_pattern(p) for p in valid})

    records, verdicts, nerves = [], Counter(), Counter()
    for rep in orbits:
        pattern = pattern_from_labels("".join(map(str, t)) for t in rep)
        Lam = apex_link(pattern)
        verdict, certificate = contractibility(Lam, TRIES)
        if verdict == "contractible":
            assert verify_collapses(Lam, certificate)
        nerve = link_nerve(pattern)
        verdicts[verdict] += 1
        if verdict == "contractible":
            nerves[nerve or "missing edge"] += 1
        record = {"types": [type_label(t) for t in pattern], "verdict": verdict, "nerve": nerve or "missing edge"}
        if verdict == "contractible":
            record["collapses"] = [(word(g), word(f)) for g, f in certificate]
        else:
            record["homology"] = {str(d): str(g) for d, g in certificate.items() if str(g) != "0"}
        records.append(record)
    max_types = max(len(r["types"]) for r in records if r["verdict"] == "contractible")
    summary = {
        "type_patterns": len(patterns),
        "valid_patterns": len(valid),
        "S4_orbits": len(orbits),
        "not_contractible": verdicts["not"],
        "contractible": verdicts["contractible"],
        "undecided": verdicts["undecided"],
        "contractible_by_nerve": dict(nerves),
        "max_occupied_types_contractible": max_types,
        "type_reduction_bound_L28": type_reduction_bound("L28"),
        "seconds": round(time.time() - start, 1),
    }
    print("type patterns (nonempty sets of the 14 proper types): %d" % summary["type_patterns"])
    print("valid (G_j nonempty, distinct, non-nested): %d" % summary["valid_patterns"])
    print("S4-orbits = complexes Lambda: %d" % summary["S4_orbits"])
    print("Lambda not contractible / contractible / undecided: %d / %d / %d" % (verdicts["not"], verdicts["contractible"], verdicts["undecided"]))
    print("nerve among the contractible: L26 %d, missing edge %d" % (nerves["L26"], nerves["missing edge"]))
    print("largest type-reduced code among the contractible: %d neurons with the apex (Theorem 3.3 bound for L28: %d)" % (max_types + 1, type_reduction_bound("L28")))
    print("time %.1fs" % summary["seconds"])
    os.makedirs(os.path.join(ROOT, "results"), exist_ok=True)
    with open(os.path.join(ROOT, "results", "01_enumerate.json"), "w") as out:
        json.dump({"summary": summary, "orbits": records}, out, indent=1)

if __name__ == "__main__":
    main()
    
