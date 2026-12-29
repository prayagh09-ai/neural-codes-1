"""Split-cover certificates and the Example 3.22 family.

Plain words summary
-------------------
A split-cover certificate forces a crossing that contradicts the pinch
lemma, proving that a code is not convex. Four witness codewords identify
the convex members of the Example 3.22 family.

Paper Section 4.4, Definition 4.6 and Theorem 4.7.
Report Section 7.
"""
from collections import namedtuple
from itertools import permutations

from .codes import NeuralCode, parse_code, parse_codeword, word

SplitCoverCertificate = namedtuple("SplitCoverCertificate", "r a b e J K sigma tau")
SplitCoverCertificate.__doc__ = """A split-cover certificate (r, a, b, e, J, K, sigma, tau)."""


def neighbours(code, r):
    """Return the sorted neighbours of r."""
    return sorted({j for c in code.codewords if r in c for j in c if j != r}, key=repr)


def split_cover_conditions(code, cert):
    """Evaluate the split-cover conditions for a certificate."""
    r, a, b, e, J, K, sigma, tau = cert
    C = code.codewords
    tae, tbe = code.trunk({a, e}), code.trunk({b, e})
    return {
        "distinct": len({r, a, b, e}) == 4,
        "SC0": frozenset({r}) not in C,
        "SC1": bool(tae) and all(b in c for c in tae) and bool(tbe) and all(a in c for c in tbe),
        "SC2": bool(code.trunk({a, b, e})),
        "SC3": not (J & K) and J | K == set(neighbours(code, r)) and a in J and b in K,
        "SC4": sigma in C and {r, a} <= sigma and not (sigma & K),
        "SC5": tau in C and {r, b} <= tau and not (tau & J),
        "SC6": all(e in c and a not in c and b not in c
                   for c in C for j in J for k in K if {r, j, k} <= c),
    }


def split_cover_certificates(code, first_only=False):
    """Find split-cover certificates proving that a code is not convex."""
    C = sorted(code.codewords, key=lambda c: (len(c), sorted(map(repr, c))))
    N = sorted(code.neurons, key=repr)
    found = []
    for r in N:
        if frozenset({r}) in code.codewords:
            continue
        M = neighbours(code, r)
        for a, b, e in permutations([v for v in N if v != r], 3):
            if a not in M or b not in M:
                continue
            tae = [c for c in C if {a, e} <= c]
            tbe = [c for c in C if {b, e} <= c]
            if not tae or not tbe or any(b not in c for c in tae) or any(a not in c for c in tbe):
                continue
            if not any({a, b, e} <= c for c in C):
                continue
            rest = [v for v in M if v not in (a, b)]
            for mask in range(1 << len(rest)):
                J = frozenset([a] + [v for i, v in enumerate(rest) if mask >> i & 1])
                K = frozenset([b] + [v for i, v in enumerate(rest) if not mask >> i & 1])
                sigmas = [c for c in C if {r, a} <= c and not (c & K)]
                taus = [c for c in C if {r, b} <= c and not (c & J)]
                if not sigmas or not taus:
                    continue
                if any(not (e in c and a not in c and b not in c) for c in C if r in c and c & J and c & K):
                    continue
                for s in sigmas:
                    for t in taus:
                        found.append(SplitCoverCertificate(r, a, b, e, J, K, s, t))
                        if first_only:
                            return found
    return found


def pattern(cert):
    """Return the certificate without its two witness codewords."""
    return cert[:6]


def describe(cert):
    """Format a certificate as in the report."""
    r, a, b, e, J, K, s, t = cert
    group = lambda S: "{" + ",".join(str(v) for v in sorted(S, key=repr)) + "}"
    return f"({r};{a},{b},{e};{group(J)}|{group(K)};{word(s)},{word(t)})"


C24 = parse_code("123 1246 145 356 12 14 3 5 6")
"""The L24 code of Example 3.22."""

WITNESS_FACES = tuple(parse_codeword(w) for w in ("1", "124", "56", "36"))
"""Faces whose addition to C24 gives a convex code."""


def free_faces():
    """Return the faces of the complex that are not codewords of C24."""
    return sorted(set(C24.complex) - C24.codewords, key=lambda f: (len(f), sorted(f)))


D_MAX = NeuralCode(set(C24.complex) - set(WITNESS_FACES))
"""The largest code in the family without a witness face."""

D_MAX_PRINTED = parse_code(
    "2 3 4 5 6 12 13 14 15 16 23 24 26 35 45 46 "
    "123 126 145 146 246 356 1246"
)
"""D_MAX as printed in the report for comparison."""

HAND_PROVED = tuple(
    NeuralCode(C24.codewords | {parse_codeword(w) for w in ws})
    for ws in (("13", "35"), ("15", "35"), ("16", "35"),
               ("13", "15", "35"), ("15", "16", "35"))
)
"""Five family members proved non-convex by separate arguments."""


def family_member(free, mask):
    """Build a family member from the selected free faces."""
    return NeuralCode(C24.codewords | {f for t, f in enumerate(free) if mask >> t & 1})


def classify_family():
    """Classify the Example 3.22 family and return counts."""
    free = free_faces()
    witness_bits = sum(1 << free.index(w) for w in WITNESS_FACES)
    counts = {
        "codes": 0,
        "contain_witness": 0,
        "without_witness": 0,
        "without_witness_inside_Dmax": 0,
        "split_cover_fires": 0,
        "split_cover_silent": 0,
    }
    for mask in range(1 << len(free)):
        counts["codes"] += 1
        if mask & witness_bits:
            counts["contain_witness"] += 1
            continue
        counts["without_witness"] += 1
        D = family_member(free, mask)
        if C24.codewords <= D.codewords <= D_MAX.codewords:
            counts["without_witness_inside_Dmax"] += 1
        if split_cover_certificates(D, first_only=True):
            counts["split_cover_fires"] += 1
        else:
            counts["split_cover_silent"] += 1
    return counts
    
