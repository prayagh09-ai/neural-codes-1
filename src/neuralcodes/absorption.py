r"""The absorption criterion for non-convexity.

Summary
-------
A segment through a convex realization passes through a sequence of
codewords that must obey three rules. If no such sequence joins some
pair of codewords, the code is not convex. A breadth-first search
checks every pair exactly.

Paper Section 4.5, Lemma 4.9.
Report Lemma 8.1.
"""
from collections import deque
from itertools import combinations

from .codes import NeuralCode


def _as_code(code):
    return code if isinstance(code, NeuralCode) else NeuralCode(code)


def _ordered_codewords(code):
    return sorted(code.codewords, key=lambda c: (len(c), sorted(map(repr, c))))


class AbsorptionSearch:
    """State-based exact BFS for the absorption criterion of Lemma 8.1.

    Codewords and neurons are encoded as bitmasks; ``forbid[w][a]`` is the bitmask of
    ``forbid(w, alpha)`` from the module docstring.
    """

    def __init__(self, code):
        code = _as_code(code)
        self.codewords = _ordered_codewords(code)
        self.neurons = sorted(code.neurons, key=repr)
        bit = {v: 1 << i for i, v in enumerate(self.neurons)}
        self.masks = [sum(bit[v] for v in c) for c in self.codewords]
        n = len(self.neurons)
        trunk = [0] * (1 << n)
        for phi in range(1 << n):
            trunk[phi] = sum(1 << j for j, w in enumerate(self.masks) if w & phi == phi)
        self.forbid = {}
        for w in self.masks:
            subsets = [mu for mu in range(w + 1) if mu & w == mu]
            row = [0] * n
            for a in range(n):
                if w >> a & 1:
                    continue
                for b in range(n):
                    if any(trunk[mu | 1 << a] and trunk[mu | 1 << a] == trunk[mu | 1 << b]
                           for mu in subsets):
                        row[a] |= 1 << b
            self.forbid[w] = row

    def _unmask(self, w):
        return frozenset(v for i, v in enumerate(self.neurons) if w >> i & 1)

    def reachable_from(self, sigma):
        """Bitmasks of the codewords ``tau`` joined to ``sigma`` by an admissible sequence."""
        start = (sigma, sigma, 0)
        seen, queue, reached = {start}, deque([start]), {sigma}
        while queue:
            current, visited, forbidden = queue.popleft()
            for word in self.masks:
                if word == current or word & forbidden or (word & current != word and word & current != current):
                    continue
                new_forbidden, dropped, a = forbidden, visited & ~word, 0
                while dropped:
                    if dropped & 1:
                        new_forbidden |= self.forbid[word][a]
                    dropped >>= 1
                    a += 1
                state = (word, visited | word, new_forbidden)
                if state not in seen:
                    seen.add(state)
                    queue.append(state)
                    reached.add(word)
        return reached

    def unreachable_pairs(self):
        """All ordered pairs ``(sigma, tau)`` of codewords joined by no admissible sequence."""
        reach = {s: self.reachable_from(s) for s in self.masks}
        for s in self.masks:
            for t in self.masks:
                if (t in reach[s]) != (s in reach[t]):
                    raise AssertionError("admissibility is symmetric under reversal")
        return [(self._unmask(s), self._unmask(t))
                for s in self.masks for t in self.masks if t not in reach[s]]


def unreachable_pairs(code):
    """Ordered pairs of codewords of ``code`` joined by no admissible sequence (Lemma 8.1)."""
    return AbsorptionSearch(code).unreachable_pairs()


def is_flagged(code):
    """True iff the absorption criterion (Lemma 8.1) certifies that ``code`` is not convex."""
    return bool(unreachable_pairs(code))


# --------------------------------------------------------------------- literal check
class _LiteralSearch:
    """Explicit-sequence search: conditions (a)-(c) checked position by position."""

    def __init__(self, code):
        code = _as_code(code)
        self.codewords = _ordered_codewords(code)
        neurons = sorted(code.neurons, key=repr)
        trunk = {}

        def tk(phi):
            if phi not in trunk:
                trunk[phi] = frozenset(c for c in self.codewords if phi <= c)
            return trunk[phi]

        # violating[v] = ordered pairs (alpha, beta) for which the antecedent of (c) holds
        # with some mu ⊆ v while the conclusion "alpha, beta in v" fails
        self.violating = {}
        for v in self.codewords:
            pairs = set()
            for r in range(len(v) + 1):
                for mu in map(frozenset, combinations(sorted(v, key=repr), r)):
                    for a in neurons:
                        ta = tk(mu | {a})
                        if not ta:
                            continue
                        for b in neurons:
                            if tk(mu | {b}) == ta and not (a in v and b in v):
                                pairs.add((a, b))
            self.violating[v] = pairs

    def _rule_fails(self, vp, vm, vq):
        bad = self.violating[vm]
        return any((a, b) in bad or (b, a) in bad for a in vp for b in vq)

    def _extends(self, seq, w):
        """``seq`` admissible; is ``seq + [w]`` admissible?  Checks the triples involving ``w``."""
        k = len(seq)
        if not (seq[-1] <= w or w <= seq[-1]):
            return False
        if any(not (seq[i] & w) <= seq[m] for i in range(k) for m in range(i + 1, k)):
            return False
        full = seq + [w]
        return not any(self._rule_fails(full[p], full[m], w)
                       for p in range(k + 1) for m in range(p, k + 1))

    def reachable_from(self, sigma):
        reached, frontier = {sigma}, [[sigma]]
        while frontier and len(reached) < len(self.codewords):
            nxt = []
            for seq in frontier:
                for w in self.codewords:
                    if w not in seq and self._extends(seq, w):
                        reached.add(w)
                        nxt.append(seq + [w])
            frontier = nxt
        return reached

    def unreachable_pairs(self):
        reach = {s: self.reachable_from(s) for s in self.codewords}
        return [(s, t) for s in self.codewords for t in self.codewords if t not in reach[s]]


def unreachable_pairs_literal(code):
    """Same as :func:`unreachable_pairs`, by enumerating explicit simple sequences.

    Breadth-first by length over simple admissible sequences from each ``sigma``; it
    stops when every codeword is reached or no sequence extends (there are finitely
    many simple sequences), so it is exact.
    """
    return _LiteralSearch(code).unreachable_pairs()
