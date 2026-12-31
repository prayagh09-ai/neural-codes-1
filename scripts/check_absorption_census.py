"""Check the absorption rule on the published Wheels census.

Summary
-------
The script reads the four census files and writes results/07_census.json.
The --fast option skips the literal cross-check.

Paper Section 4.5, Lemma 4.9.
Report Section 8.
"""

import ast
import json
import os
import re
import sys
import time

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "src"))

from neuralcodes.absorption import unreachable_pairs, unreachable_pairs_literal
from neuralcodes.codes import NeuralCode, word

CENSUS = os.path.join(REPO, "data", "wheelscode", "WheelsCode-main", "Results")
FILES = {4: "FourFac", 5: "FiveFac", 6: "SixFac", 7: "SevenFac"}
OUT = os.path.join(REPO, "results", "07_census.json")

# The 63 flagged identifiers from Appendix A, by census file.
APPENDIX_A = {
    "FourFac": [],
    "FiveFac": [499, 505, 511],
    "SixFac": [584, 585, 715, 734, 888, 1091, 1118, 1203, 1216, 1224, 1240, 1241, 1255, 1256, 1260, 1261, 1263, 1422],
    "SevenFac": [576, 679, 888, 943, 982, 1008, 1237, 1239, 1243, 1245, 1246, 1251, 1253,
                 1377, 1694, 1695, 1785, 1921, 1994, 2039, 2040, 2044, 2060, 2093, 2099,
                 2108, 2112, 2116, 2123, 2136, 2142, 2145, 2148, 2149, 2150, 2151, 2155,
                 2177, 2194, 2207, 2397, 2403],
}

FILTERS = {
    "reduced and indecomposable (Table 2)": lambda r: r["reduced"] == 1 and r["indecomposable"] == 1,
    "reduced only": lambda r: r["reduced"] == 1,
    "indecomposable only": lambda r: r["indecomposable"] == 1,
    "no filter": lambda r: True,
}
TABLE2 = "reduced and indecomposable (Table 2)"


def load_census(name):
    """Read and check records from a census file."""
    text = open(os.path.join(CENSUS, name + "_WIRE_WHEEL_6.sage"), encoding="utf-8").read()
    head = re.match(r"\s*codeList\s*=\s*", text)
    records = ast.literal_eval(text[head.end():].strip())
    ids = [r["id"] for r in records]
    assert len(ids) == len(set(ids)) and all(i.startswith(name) for i in ids)
    for r in records:
        words = [frozenset(c) for c in r["C"]]
        assert len(words) == len(set(words)) and frozenset() in words, r["id"]
        assert all(1 <= v <= 6 for c in words for v in c), r["id"]
    return records


def census_class(r):
    """Return mic, wheel or unknown as recorded by the census."""
    if r["solved"] == 1:
        assert r["wheel"] == 0
        return "mic"
    return "wheel" if r["wheel"] == 1 else "unknown"


def number(record_id):
    return int(re.search(r"\d+$", record_id).group())


def main(cross_check=True):
    records = {k: load_census(name) for k, name in FILES.items()}

    tables = {}
    for label, keep in FILTERS.items():
        rows = {}
        for k, recs in records.items():
            row = {"mic": 0, "wheel": 0, "unknown": 0}
            for r in recs:
                if keep(r):
                    row[census_class(r)] += 1
            rows[k] = row
        rows["all"] = {c: sum(rows[k][c] for k in FILES) for c in ("mic", "wheel", "unknown")}
        tables[label] = rows
        print("Filter: %s\n  facets  MIC  wheel  unknown" % label)
        for k, row in rows.items():
            print("  %6s %5d %6d %8d" % (k, row["mic"], row["wheel"], row["unknown"]))

    populations = {c: [(k, r) for k, recs in records.items() for r in recs if FILTERS[TABLE2](r) and census_class(r) == c] for c in ("unknown", "mic", "wheel")}
    runs, runtime = {}, {}
    for pop, members in populations.items():
        t0 = time.time()
        decided = []
        for k, r in members:
            bad = unreachable_pairs(NeuralCode(r["C"]))
            decided.append((k, r, bad))
        runtime[pop] = {"state_search_s": time.time() - t0}
        if cross_check:
            t0 = time.time()
            for k, r, bad in decided:
                literal = unreachable_pairs_literal(NeuralCode(r["C"]))
                assert set(literal) == set(bad), "implementations disagree on " + r["id"]
            runtime[pop]["literal_search_s"] = time.time() - t0
        runs[pop] = decided
        flagged = sum(1 for _, _, bad in decided if bad)
        print("\n%s: %d codes, %d flagged  (state search %.1fs%s)" % (
            pop, len(decided), flagged, runtime[pop]["state_search_s"],
            ", literal search %.1fs, agree pair for pair" % runtime[pop]["literal_search_s"]
            if cross_check else ""))

    # Compare the unknown-code flags with Appendix A.
    flags = {name: [number(r["id"]) for k, r, bad in runs["unknown"] if bad and FILES[k] == name] for name in FILES.values()}
    by_facets = {k: len(flags[name]) for k, name in FILES.items()}
    print("\nflagged unknown codes by file:", {n: len(v) for n, v in flags.items()}, "total", sum(by_facets.values()))
    shares = {}
    for k, name in FILES.items():
        n_unknown = tables[TABLE2][k]["unknown"]
        shares[k] = "%.1f%%" % (100 * by_facets[k] / n_unknown) if n_unknown else "--"
        print("  %s (%d facets): %d of %d unknown  %s  ids %s" % (name, k, by_facets[k], n_unknown, shares[k], flags[name]))
    total_unknown = tables[TABLE2]["all"]["unknown"]
    shares["all"] = "%.1f%%" % (100 * sum(by_facets.values()) / total_unknown)
    appendix_ok = all(sorted(flags[n]) == sorted(APPENDIX_A[n]) for n in FILES.values())
    print("flag identifiers equal Appendix A:", appendix_ok)
    # Controls
    mic_flagged = [r["id"] for _, r, bad in runs["mic"] if bad]
    wheel_missed = [r for _, r, bad in runs["wheel"] if not bad]
    wheel_flagged = len(runs["wheel"]) - len(wheel_missed)
    wheel_5to7 = [(k, bad) for k, _, bad in runs["wheel"] if k >= 5]
    print("\nnegative control: %d of %d MIC codes flagged %s" % (len(mic_flagged), len(runs["mic"]), mic_flagged))
    print("positive control: %d of %d wheel codes flagged; with 5-7 facets %d of %d; missed %s" % (
        wheel_flagged, len(runs["wheel"]), sum(1 for _, b in wheel_5to7 if b), len(wheel_5to7),
        [(r["id"], "%d codewords" % len(r["C"])) for r in wheel_missed]))
    result = {
        "table2_filters": {label: {str(k): row for k, row in rows.items()} for label, rows in tables.items()},
        "unknown": {
            "n": len(runs["unknown"]),
            "flagged": sum(by_facets.values()),
            "flagged_by_file": {n: len(v) for n, v in flags.items()},
            "share_of_unknown_by_facets": {str(k): v for k, v in shares.items()},
            "flagged_ids": flags,
            "equals_appendix_A": appendix_ok,
            "flagged_detail": {
                r["id"]: {"codewords": len(r["C"]), "unreachable_ordered_pairs": len(bad),
                          "example_pair": [word(bad[0][0]), word(bad[0][1])]}
                for _, r, bad in runs["unknown"] if bad},
        },
        "mic_control": {"n": len(runs["mic"]), "flagged": len(mic_flagged), "flagged_ids": mic_flagged},
        "wheel_control": {
            "n": len(runs["wheel"]), "flagged": wheel_flagged,
            "n_five_to_seven_facets": len(wheel_5to7),
            "flagged_five_to_seven_facets": sum(1 for _, b in wheel_5to7 if b),
            "missed": {r["id"]: {"codewords": len(r["C"]), "C": sorted(map(sorted, r["C"]))}
                       for r in wheel_missed},
        },
        "literal_cross_check": cross_check,
    }
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as fh:
        json.dump(result, fh, indent=1)
    print("\nwrote", os.path.relpath(OUT, REPO))
    
    expected = (sum(by_facets.values()) == 63 and by_facets == {4: 0, 5: 3, 6: 18, 7: 42}
                and appendix_ok and not mic_flagged and len(runs["mic"]) == 1391
                and wheel_flagged == 315 and [r["id"] for r in wheel_missed] == ["FiveFac649"])
    print("ALL CHECKS PASS" if expected else "CHECK FAILURE")
    return 0 if expected else 1

if __name__ == "__main__":
    sys.exit(main(cross_check="--fast" not in sys.argv[1:]))
    
