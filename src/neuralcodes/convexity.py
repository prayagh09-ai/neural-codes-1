"""Published sufficient conditions for convexity, combined into a certifier.

Plain words summary
-------------------
The certifier applies published results recursively and returns a certificate
tree. None means not certified, not non-convex.

The rules use max-intersection completeness (Cruz-Giusti-Itskov-Kronholm,
Theorem 1.2), at most five neurons (Wheels Theorem 3.8), redundant neurons
(Wheels Definition 6.2(2) and Proposition 6.3), and decompositions (Wheels
Definition 6.4 and Proposition 6.8). For decompositions the top-dimensional
hypothesis is applied to the ambient code as in the proof. See report Section
3.4 for this distinction from the printed statement.

Top-dimensional tests use Wheels Lemmas 6.9 and 6.10(i), Theorem 3.8,
Proposition 6.13 and report Section 3.4. Set extended=False to omit the
two extra rules added by the report.
"""
from collections import namedtuple
from itertools import combinations

from .codes import is_max_intersection_complete, local_obstructions, minimal_code, word
from .wheels import describe, find_wheel_frame


Certificate = namedtuple("Certificate", "rule reason children")


def code_text(code):
    """Format the nonempty codewords of a code."""
    return "{" + " ".join(word(c) for c in sorted(code.codewords, key=lambda c: (len(c), word(c))) if c) + "}"


def render(cert, indent=0):
    """Render the certificate as indented lines."""
    lines = ["  " * indent + "[%s] %s" % (cert.rule, cert.reason)]
    for child in cert.children:
        lines += render(child, indent + 1)
    return lines


def rules_used(cert):
    """Return the rule names used in a certificate."""
    out = {cert.rule}
    for child in cert.children:
        out |= rules_used(child)
    return out


def redundant_neurons(code):
    """Return redundant neurons and largest witnesses. See Wheels Definition 6.2(2)."""
    N = code.neurons
    T = {v: code.trunk({v}) for v in N}
    out = []
    for j in sorted(N, key=repr):
        sigma = frozenset(k for k in N if k != j and T[j] <= T[k])
        if sigma and code.trunk(sigma) == T[j]:
            out.append((j, sigma))
    return out


def decompositions(code):
    """Find decompositions (phi, psi), with smallest phi first.

    For each psi, valid phi is a nonempty union of components of the
    hypergraph on neurons outside psi. See Wheels Definition 6.4.
    """
    N = code.neurons
    out = []
    for psi in code.codewords:
        if psi == N:
            continue
        rest = N - psi
        component = {v: frozenset({v}) for v in rest}
        for c in code.codewords:
            merged = frozenset().union(*(component[v] for v in c & rest))
            for v in merged:
                component[v] = merged
        admissible = sorted({K for K in component.values() if all(psi <= c for c in code.codewords if c & K)}, key=word)
        for k in range(1, len(admissible) + 1):
            for chosen in combinations(admissible, k):
                phi = frozenset().union(*chosen)
                if phi != N:
                    out.append((phi, psi))
    return sorted(out, key=lambda p: (len(p[0]), word(p[0]), word(p[1])))


def small_code_convexity(code):
    """Check codes on at most five neurons. See Wheels Theorem 3.8."""
    n = len(code.neurons)
    assert n <= 5
    obstructions = local_obstructions(code)
    if obstructions:
        return False, "%d neurons, local obstruction at %s" % (n, word(obstructions[0]))
    frame = find_wheel_frame(code)
    if frame is not None:
        return False, "%d neurons, wheel frame %s" % (n, describe(frame))
    return True, "%d neurons, no local obstruction and no wheel frame" % n


class ConvexityCertifier:
    """Recursively search for a convexity certificate.

    With extended=False, omit the two top-dimensional rules added by the
    report. Results are saved and reused for each code.
    """

    def __init__(self, extended=True):
        self.extended = extended
        self._convex = {}
        self._top = {}
        self._small = {}

    def _small_code(self, code):
        if code.codewords not in self._small:
            self._small[code.codewords] = small_code_convexity(code)
        return self._small[code.codewords]

    def convex(self, code):
        """Return a convexity certificate or None if none was found."""
        key = code.codewords
        if key not in self._convex:
            self._convex[key] = self._certify_convex(code)
        return self._convex[key]

    def _certify_convex(self, code):
        N = code.neurons
        if not N:
            return Certificate("trivial", "the code {∅} is convex", ())
        if is_max_intersection_complete(code):
            return Certificate("CGIK Thm 1.2", "%s is max-intersection-complete" % code_text(code), ())
        if len(N) <= 5:
            ok, why = self._small_code(code)
            return Certificate("Wheels Thm 3.8", why, ()) if ok else None
        for j, sigma in redundant_neurons(code):
            sub = self.convex(code.restrict(N - {j}))
            if sub:
                return Certificate("Wheels Prop 6.3", "delete redundant neuron %s, Tk(%s) = Tk(%s)" % (word({j}), word({j}), word(sigma)), (sub,))
        for phi, psi in decompositions(code):
            ambient = self.top_dimensional(code.restrict(N - phi))
            if not ambient:
                continue
            embedded = self.convex(code.restrict(phi))
            if embedded:
                return Certificate("Wheels Prop 6.8 (as proved)", "decomposition phi = %s, psi = %s: ambient code top-dimensionally convex, embedded code convex" % (word(phi), word(psi)), (ambient, embedded))
        return None

    def top_dimensional(self, code):
        """Return a top-dimensional convexity certificate or None."""
        key = code.codewords
        if key not in self._top:
            self._top[key] = self._certify_top_dimensional(code)
        return self._top[key]

    def _certify_top_dimensional(self, code):
        N = code.neurons
        if not N:
            return Certificate("trivial", "the code {∅}", ())
        if is_max_intersection_complete(code):
            return Certificate("Wheels Lemma 6.9", "%s is max-intersection-complete" % code_text(code), ())
        if len(N) <= 5:
            ok, why = self._small_code(code)
            return Certificate("Wheels Thm 3.8 + Prop 6.13", why + ": %s" % code_text(code), ()) if ok else None
        if not self.extended:
            return None
        for j, sigma in redundant_neurons(code):
            sub = self.top_dimensional(code.restrict(N - {j}))
            if sub:
                return Certificate("redundant neuron, top-dim (report Sec 3.4)", "delete %s, Tk(%s) = Tk(%s); U_%s := U_%s keeps every atom" % (word({j}), word({j}), word(sigma), word({j}), word(sigma)), (sub,))
        reduced = minimal_code(code.complex)
        if reduced.codewords < code.codewords:
            sub = self.top_dimensional(reduced)
            if sub:
                return Certificate("Wheels Lemma 6.10(i)", "C_min(Delta) = %s is contained in the code" % code_text(reduced), (sub,))
        return None
