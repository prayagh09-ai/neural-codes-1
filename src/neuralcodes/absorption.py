r"""
The absorption criterion (report, Lemma 8.1), decided by breadth-first search.
Paper: Section 4.5, Lemma 4.9 (absorption rule).

Plain words: walk along a straight segment through a convex realization and
write down the codewords you pass.  Lemma 8.1 says the resulting sequence must obey
three rules.  If, for some pair of codewords, *no* sequence obeying the rules
connects them, the code cannot be convex.  This module searches all such sequences
exactly, with no bound on their length or on the sets ``mu`` in the rule.

Example: for C = {∅, {1}, {2}, {1, 2}}, the sequence
{1}, {1, 2}, {2} is admissible. Consecutive words are comparable,
the endpoints have empty intersection, and the absorption rule holds.
Finding a sequence does not by itself prove the code is convex.

Symbols:
C: the neural code, a set of codewords.
v_i: the codeword at position i; i, m, j: positions in the sequence.
alpha, beta: neurons; mu: a subset of the middle word v_m.
Tk(sigma): the set of codewords in C containing sigma.
sigma: a set of neurons; ∅: the empty set.
⊆ means subset; ∩ means intersection; ∪ means union; ∈ means membership.
U_j: the convex open set for neuron j in a realization.

Technical statement.  For a code ``C`` call a sequence ``v_0, ..., v_k`` of codewords
*admissible* if

(a) consecutive codewords are comparable (``v_t ⊆ v_{t+1}`` or ``v_{t+1} ⊆ v_t``);
(b) ``v_i ∩ v_j ⊆ v_m`` whenever ``i < m < j``;
(c) (absorption rule) if ``alpha ∈ v_i``, ``beta ∈ v_j``, ``mu ⊆ v_m`` with
    ``i <= m <= j`` and ``Tk(mu ∪ {alpha}) = Tk(mu ∪ {beta}) ≠ ∅``, then
    ``alpha, beta ∈ v_m``.

The codewords met along a segment of a convex realization, after loop erasure, form
an admissible sequence (Lemma 8.1; comparability is [JLY, Lemma 2.1], (b) is
convexity of each ``U_j``, and (c) is the absorption lemma, Lemma 4.1, combined
with [Wheels, Lemma 4.1] = Lemma 2.1 of the report).  Property (b) holds for every
pair ``i < j`` along a segment, and it is imposed here in that form, as in the
author's verified implementations.  The code is *flagged* when some ordered pair
``(sigma, tau)`` of codewords (the empty codeword included) is joined by no
admissible sequence; a flagged code is not convex.

Search state.  All three conditions are inherited by subsequences, and loop
erasure of a walk keeps consecutive codewords comparable, so it suffices to search
walks (repeats allowed).  What a prefix ``v_0, ..., v_j`` imposes on the codewords
that may follow is determined by

* ``cur = v_j``, for (a);
* ``W = v_0 ∪ ... ∪ v_j``, the neurons seen so far;
* ``F``, the neurons forbidden from all later codewords.

Derivation of ``F``.  For (b), a later codeword must avoid every neuron of
``v_i \ v_m`` with ``i < m``, i.e. the neurons *dropped* when ``v_m`` was appended:
``W_{m-1} \ v_m``.  For (c), note first that if ``alpha ∈ v_m`` the conclusion holds
automatically: ``mu ∪ {alpha} ⊆ v_m`` puts ``v_m`` in ``Tk(mu ∪ {alpha}) =
Tk(mu ∪ {beta})``, hence ``beta ∈ v_m``; symmetrically for ``beta``.  So a violation
needs ``alpha, beta ∉ v_m``, which forces ``i < m < j``, and the antecedent is
symmetric in ``alpha, beta``.  Hence when ``v_m`` is appended, every neuron in
``forbid(v_m, alpha) = {beta : ∃ mu ⊆ v_m, Tk(mu ∪ {alpha}) = Tk(mu ∪ {beta}) ≠ ∅}``
for a dropped ``alpha ∈ W_{m-1} \ v_m`` becomes forbidden for good.  (Taking
``mu = ∅`` shows ``alpha ∈ forbid(v_m, alpha)``, so this already contains the (b)
update.)  Appending ``w`` to state ``(cur, W, F)`` is allowed iff ``w`` is
comparable with ``cur`` and ``w ∩ F = ∅``, and leads to
``(w, W ∪ w, F ∪ ⋃_{alpha ∈ W \ w} forbid(w, alpha))``.  There are finitely many
states, so the breadth-first search terminates and is exact.

:func:`unreachable_pairs_literal` is an independent second implementation: it
enumerates explicit simple sequences and checks (a)-(c) literally on every triple
of positions involving the new element.  It is slower and is used for
cross-checking.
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
