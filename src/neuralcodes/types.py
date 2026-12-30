"""Neuron types and the reduction of minimal L28 codes to 606 complexes.

Plain words summary
-------------------
A neuron's type records which maximal codewords contain it. Neurons of the
same type behave identically in the minimal code, so one can be deleted
without changing convexity. For L28, the occupied proper types determine
the complex of the non-apex neurons.

Paper: Section 3.1.1, Lemmas 3.1–3.2 and Theorem 3.3.
Report: Section 3.
"""

from itertools import combinations, permutations

from .codes import NeuralCode, minimal_code, word
from .topology import closure, contractibility, nerve_class

FACET_INDICES = (1, 2, 3, 4)
APEX = "i"
ALL_TYPES = tuple(frozenset(s) for k in range(1, 5) for s in combinations(FACET_INDICES, k))
PROPER_TYPES = tuple(t for t in ALL_TYPES if len(t) < 4)
S4 = tuple(permutations(FACET_INDICES))


def type_label(t):
    """Format a type such as {1, 2, 4} as "124"."""
    return "".join(str(j) for j in sorted(t))


def neuron_types(code, facets=None):
    """Return neuron types and the ordered facets used to compute them."""
    facets = list(facets) if facets is not None else sorted(code.maximal, key=word)
    types = {v: frozenset(j + 1 for j, F in enumerate(facets) if v in F) for v in code.neurons}
    return types, facets


def type_reduction(code, facets=None):
    """Keep one neuron of each occupied type."""
    types, _ = neuron_types(code, facets)
    keep = {}
    for v in sorted(types, key=repr):
        keep.setdefault(types[v], v)
    return code.restrict(keep.values())


def type_reduction_bound(nerve):
    """Maximum neurons after type reduction for the given nerve."""
    return len(ALL_TYPES) if nerve == "L28" else len(PROPER_TYPES)


def all_patterns():
    """Generate all nonempty sets of proper types."""
    for mask in range(1, 1 << len(PROPER_TYPES)):
        yield tuple(t for k, t in enumerate(PROPER_TYPES) if mask >> k & 1)


def decoded_facets(pattern):
    """Return the facets of the apex link for an occupied-type pattern."""
    return [frozenset(type_label(t) for t in pattern if j in t) for j in FACET_INDICES]


def is_valid_pattern(pattern):
    """Check that the decoded facets are nonempty and pairwise non-nested."""
    G = decoded_facets(pattern)
    if not all(G):
        return False
    return all(not (G[a] <= G[b] or G[b] <= G[a]) for a, b in combinations(range(4), 2))


def permute_pattern(p, pattern):
    """Relabel a pattern's facets by the permutation p."""
    return tuple(frozenset(p[j - 1] for j in t) for t in pattern)


def canonical_pattern(pattern):
    """Return the least relabelled pattern as sorted tuples."""
    return min(tuple(sorted(tuple(sorted(t)) for t in permute_pattern(p, pattern))) for p in S4)


def pattern_from_labels(labels):
    """Convert type labels such as "12" and "134" to sets."""
    return tuple(frozenset(int(ch) for ch in s) for s in labels)


def apex_link(pattern):
    """Return all faces of the apex link."""
    return closure(decoded_facets(pattern))


def link_nerve(pattern):
    """Return the nerve class of the apex link's four facets."""
    return nerve_class(decoded_facets(pattern))


def minimal_l28_code(pattern, tries=100):
    """Build the type-reduced minimal L28 code.

    Return the code, the minimal code of the apex link and its contractibility
    verdict. Report Section 3.2.
    """
    Lam = apex_link(pattern)
    verdict = contractibility(Lam, tries)
    if verdict[0] == "undecided":
        raise ValueError("contractibility of Lambda undecided for %s" % [type_label(t) for t in pattern])
    B = minimal_code(Lam, tries)
    words = [rho | {APEX} for rho in B.codewords if rho]
    if verdict[0] == "not":
        words.append(frozenset({APEX}))
    return NeuralCode(words), B, verdict


def cone_code(B):
    """Add the apex to each nonempty codeword."""
    return NeuralCode(rho | {APEX} for rho in B.codewords if rho)


def canonical_code_form(code):
    """Compare type-reduced four-maximal codes up to relabelling."""
    F = list(code.maximal)
    if len(F) != 4:
        raise ValueError("expected four maximal codewords, got %d" % len(F))
    types, _ = neuron_types(code, F)
    if len(set(types.values())) != len(types):
        raise ValueError("code is not type-reduced")
    best = None
    for p in S4:
        def relabelled(v):
            return tuple(sorted(p[j - 1] for j in types[v]))
        image = tuple(sorted(tuple(sorted(relabelled(v) for v in c)) for c in code.codewords))
        if best is None or image < best:
            best = image
    return best
    
