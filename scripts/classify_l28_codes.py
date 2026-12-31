"""Classify the 253 minimal L28 codes with contractible apex links.

Summary
-------
Run enumerate_apex_links.py first. The script writes
results/02_classify.json. The expected counts are 80 sprocket, 115 convex
and 58 remaining.

Report Section 3.4.
"""
import json
import os
import sys
import time
from collections import Counter

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))

from neuralcodes.codes import is_max_intersection_complete, max_intersection_faces  # noqa: E402
from neuralcodes.convexity import ConvexityCertifier, code_text, render, rules_used  # noqa: E402
from neuralcodes.io import the_18, the_40  # noqa: E402
from neuralcodes.types import canonical_code_form, minimal_l28_code, neuron_types, pattern_from_labels  # noqa: E402
from neuralcodes.wheels import describe, find_sprocket, is_sprocket  # noqa: E402

EXTENSION_RULES = {"Wheels Lemma 6.10(i)", "redundant neuron, top-dim (report Sec 3.4)"}


def classify(pattern, certifier):
    """Build the minimal code and decide sprocket, convex or remaining."""
    C, B, link_verdict = minimal_l28_code(pattern)
    assert link_verdict[0] == "contractible" and frozenset({"i"}) not in C.codewords
    rims = [t for t in max_intersection_faces(B) if t not in B.codewords]
    sprocket = find_sprocket(B, rims)
    if sprocket is not None:
        assert is_sprocket(C, *sprocket), "Lemma 3.5: the sprocket must lift to C"
    certificate = certifier.convex(C)
    if certificate and sprocket:
        raise AssertionError("gate failed: a code with a sprocket was certified convex")
    verdict = "convex" if certificate else ("sprocket" if sprocket else "remaining")
    return C, B, sprocket, certificate, verdict


def main():
    start = time.time()
    with open(os.path.join(ROOT, "results", "01_enumerate.json")) as f:
        orbits = json.load(f)["orbits"]
    contractible = [r for r in orbits if r["verdict"] == "contractible"]
    certifier = ConvexityCertifier()
    published_only = ConvexityCertifier(extended=False)
    records, counts, remaining = [], Counter(), {}
    needs_extension = 0
    for r in contractible:
        pattern = pattern_from_labels(r["types"])
        C, B, sprocket, certificate, verdict = classify(pattern, certifier)
        counts[verdict] += 1
        record = {"types": r["types"], "nerve": r["nerve"], "neurons": len(C.neurons), "codewords": len(C), "code": code_text(C), "verdict": verdict}
        if sprocket:
            record["sprocket_in_B"] = describe(sprocket)
        if certificate:
            record["certificate"] = render(certificate)
            if rules_used(certificate) & EXTENSION_RULES and not published_only.convex(C):
                needs_extension += 1
        if verdict == "remaining":
            record["B_max_intersection_complete"] = is_max_intersection_complete(B)
            remaining[canonical_code_form(C)] = record
        records.append(record)
    # Compare the report's supplementary lists
    shipped = {}
    for shape, codes in (("Lemma Z (18)", the_18()), ("front obstruction (40)", the_40())):
        for name, code in codes:
            types, facets = neuron_types(code)
            assert len(facets) == 4 and len(frozenset.intersection(*facets)) == 1, name
            form = canonical_code_form(code)
            assert form not in shipped, "duplicate code %s" % name
            shipped[form] = (shape, name, code)
    matched = set(remaining) & set(shipped)
    table = Counter((shipped[k][0], len(shipped[k][2].neurons), len(shipped[k][2])) for k in matched)
    for k in matched:
        remaining[k]["data_file_code"] = "%s CODE %s" % shipped[k][:2]
    summary = {
        "contractible_links": len(contractible),
        "sprocket": counts["sprocket"],
        "convex": counts["convex"],
        "convex_needing_report_extensions": needs_extension,
        "remaining": counts["remaining"],
        "remaining_with_B_MIC": sum(rec["B_max_intersection_complete"] for rec in remaining.values()),
        "data_codes": len(shipped),
        "remaining_matched_to_data": len(matched),
        "remaining_not_in_data": len(set(remaining) - set(shipped)),
        "data_not_in_remaining": len(set(shipped) - set(remaining)),
        "table_1": {"%s, %d neurons, %d codewords" % k: v for k, v in sorted(table.items())},
        "seconds": round(time.time() - start, 1),
    }
    print("contractible apex links: %d" % summary["contractible_links"])
    print("sprocket in B (lifts to C, Lemma 3.5): %d" % summary["sprocket"])
    print("certified convex (Wheels Section 6): %d (of which %d need Lemma 6.10(i) / the redundant-neuron fact)" % (summary["convex"], needs_extension))
    print("remaining: %d (B max-intersection-complete in %d)" % (summary["remaining"], summary["remaining_with_B_MIC"]))
    print("remaining vs data (18 + 40 = %d codes): %d matched, %d remaining not in data, %d data codes not remaining" % (len(shipped), len(matched), summary["remaining_not_in_data"], summary["data_not_in_remaining"]))
    print("Table 1 (shape, neurons, codewords: count):")
    for key, v in sorted(table.items()):
        print("  %-24s %2d neurons %2d codewords: %d" % (key + (v,)))
    print("time %.1fs" % summary["seconds"])
    with open(os.path.join(ROOT, "results", "02_classify.json"), "w") as out:
        json.dump({"summary": summary, "codes": records}, out, indent=1)
    assert summary["remaining_not_in_data"] == 0 and summary["data_not_in_remaining"] == 0


if __name__ == "__main__":
    main()
    
