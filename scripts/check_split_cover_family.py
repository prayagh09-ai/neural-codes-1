"""Check the split-cover certificate and the Example 3.22 family.

Summary
-------
The script writes results/06_splitcover.json.

Paper Section 4.4, Theorem 4.7.
Report Section 7.
"""

import json
import os
import random
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))

from neuralcodes import splitcover as sc
from neuralcodes.certificates import random_mic_code
from neuralcodes.codes import NeuralCode, is_max_intersection_complete, local_obstructions, word

SEED_RANDOM_MIC = 7351


def main():
    start = time.time()
    out = {}

    print("D_max (Section 7)")
    certs = sc.split_cover_certificates(sc.D_MAX)
    assert all(all(sc.split_cover_conditions(sc.D_MAX, c).values()) for c in certs)
    patterns = sorted({sc.pattern(c) for c in certs}, key=str)
    printed = sc.SplitCoverCertificate(1, 3, 5, 6, frozenset({2, 3}), frozenset({4, 5, 6}), frozenset({1, 2, 3}), frozenset({1, 5}))
    obstructions = local_obstructions(sc.D_MAX)
    shape = sorted({(c.r, c.e, frozenset({c.a, c.b})) for c in certs}, key=str)

    print(f"  {len(sc.D_MAX)} codewords (matches printed list: "
          f"{sc.D_MAX.codewords == sc.D_MAX_PRINTED.codewords}); local obstructions: {len(obstructions)}")
    print(f"  split-cover certificates: {len(certs)} in {len(patterns)} patterns; "
          f"(r, e, {{a,b}}) values: {[(r, e, sorted(ab)) for r, e, ab in shape]}; "
          f"printed certificate found: {printed in certs}")
    out["Dmax"] = {
        "codewords": len(sc.D_MAX),
        "matches_printed": sc.D_MAX.codewords == sc.D_MAX_PRINTED.codewords,
        "local_obstructions": [word(f) for f in obstructions],
        "certificates": [sc.describe(c) for c in certs],
        "patterns": len(patterns),
        "printed_certificate_found": printed in certs,
    }

    print("The Example 3.22 family (Theorem 7.4)")
    t = time.time()
    family = sc.classify_family()
    print(f"  {family['codes']:,} codes = {family['contain_witness']:,} with a witness face (convex) "
          f"+ {family['without_witness']:,} without (all inside D_max: "
          f"{family['without_witness_inside_Dmax'] == family['without_witness']})")
    print(f"  split-cover fires on {family['split_cover_fires']:,} of the {family['without_witness']:,}; "
          f"silent on {family['split_cover_silent']} ({time.time() - t:.1f} s)")
    out["family"] = family

    print("Controls")
    witnesses = {word(w): NeuralCode(sc.C24.codewords | {w}) for w in sc.WITNESS_FACES}
    fired_witness = [name for name, D in witnesses.items() if sc.split_cover_certificates(D)]
    hand = [len(sc.split_cover_certificates(D)) for D in sc.HAND_PROVED]
    rng = random.Random(SEED_RANDOM_MIC)
    t = time.time()
    fired_random = []
    for k in range(3000):
        D = random_mic_code(rng, rng.randint(5, 8), rng.randint(2, 5))
        assert is_max_intersection_complete(D)
        if sc.split_cover_certificates(D, first_only=True):
            fired_random.append(k)
    print(f"  fires on the 4 witness codes: {len(fired_witness)}; on 3,000 random MIC codes: "
                f"{len(fired_random)}  ({time.time() - t:.1f} s)")
    print(f"  certificates on the five hand-proved codes: {hand}")
    out["controls"] = {"witnesses_fired": fired_witness, "random_mic3000_fired": fired_random,
                                          "hand_proved_certificates": hand}

    out["runtime_seconds"] = round(time.time() - start, 1)
    os.makedirs(os.path.join(ROOT, "results"), exist_ok=True)
    with open(os.path.join(ROOT, "results", "06_splitcover.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1, ensure_ascii=False)
    print(f"wrote results/06_splitcover.json ({out['runtime_seconds']} s)")


if __name__ == "__main__":
    main()
    
