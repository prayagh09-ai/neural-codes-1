"""Neural codes, simplicial complexes, trunks and minimal codes.

See the paper, Section 2.1. A code is a set of frozenset codewords
containing the empty word. Its simplicial complex contains every subset
of its codewords. A trunk contains the codewords containing a given set.

The minimal code contains the facets, mandatory faces and empty set.
A nonempty face is mandatory when its link is not contractible.

Codewords can be written compactly with parse_code("123 1246 145 356 12 14 3 5 6").
"""
from itertools import combinations

from .topology import closure, link, maximal_faces, contractibility


def parse_codeword(word):
    """Parse a compact codeword into a frozenset."""
    if isinstance(word, (set, frozenset, tuple, list)):
        return frozenset(word)
    word = str(word).strip()
    if word in ("", "0", "{}", "∅"):
        return frozenset()
    return frozenset(int(ch) if ch.isdigit() else ch for ch in word if ch not in ",{} ")


def parse_code(text):
    """Parse whitespace-separated codewords into a NeuralCode."""
    words = text.split() if isinstance(text, str) else text
    return NeuralCode(parse_codeword(w) for w in words)


def word(face):
    """Format a face as a short string."""
    labels = [str(v) for v in sorted(face, key=lambda v: (len(str(v)), str(v)))]
    if not labels:
        return "∅"
    return "".join(labels) if all(len(s) == 1 for s in labels) else "{" + ",".join(labels) + "}"


class NeuralCode:
    """A combinatorial neural code containing the empty codeword."""

    def __init__(self, codewords):
        self.codewords = frozenset(frozenset(c) for c in codewords) | {frozenset()}
        self._index = sorted(self.codewords, key=lambda c: (len(c), sorted(map(repr, c))))
        self._complex = None

    @property
    def neurons(self):
        return frozenset().union(*self.codewords)

    @property
    def maximal(self):
        """Maximal codewords are the facets of the complex."""
        return maximal_faces(c for c in self.codewords if c)

    @property
    def complex(self):
        """All faces of the complex, including the empty face."""
        if self._complex is None:
            self._complex = closure(self.maximal)
        return self._complex

    def __contains__(self, c):
        return frozenset(c) in self.codewords

    def __len__(self):
        return len(self.codewords)

    def __eq__(self, other):
        return isinstance(other, NeuralCode) and self.codewords == other.codewords

    def __hash__(self):
        return hash(self.codewords)

    def __repr__(self):
        return "NeuralCode(" + ", ".join(word(c) for c in self._index if c) + ")"

    def trunk(self, sigma):
        """Return the codewords containing every neuron in sigma."""
        sigma = frozenset(sigma)
        return frozenset(c for c in self.codewords if sigma <= c)

    def trunk_mask(self, sigma):
        """Return the trunk as a bitmask over the fixed codeword order."""
        sigma = frozenset(sigma)
        return sum(1 << i for i, c in enumerate(self._index) if sigma <= c)

    def in_complex(self, sigma):
        return any(frozenset(sigma) <= m for m in self.maximal)

    def restrict(self, neurons):
        """Restrict the code to neurons. See the wheels paper, Section 6."""
        chi = frozenset(neurons)
        return NeuralCode(c & chi for c in self.codewords)


def mandatory_faces(faces, tries=50):
    """Find nonempty faces whose links are certified non-contractible.

    Return mandatory and undecided faces. A facet's link is the (-1)-sphere
    and counts as non-contractible, so every facet is mandatory.
    """
    mandatory, undecided = set(), []
    for s in faces:
        if not s:
            continue
        L = link(faces, s)
        if L == {frozenset()}:
            mandatory.add(s)
            continue
        verdict = contractibility(L, tries)[0]
        if verdict == "not":
            mandatory.add(s)
        elif verdict == "undecided":
            undecided.append(s)
    return mandatory, undecided


def minimal_code(faces, tries=50):
    """Return the minimal code of facets, mandatory faces and the empty set.

    Raise ValueError if a link cannot be decided.
    """
    mandatory, undecided = mandatory_faces(faces, tries)
    if undecided:
        raise ValueError("undecided links: %s" % [word(s) for s in undecided])
    return NeuralCode(mandatory | set(maximal_faces(faces)))


def is_minimal(code):
    return code.codewords == minimal_code(code.complex).codewords


def local_obstructions(code):
    """Return mandatory faces missing from the code. See Definition 2.22(2)."""
    mandatory, undecided = mandatory_faces(code.complex)
    if undecided:
        raise ValueError("undecided links")
    return sorted((s for s in mandatory if s not in code.codewords), key=word)


def max_intersection_faces(code):
    """Return nonempty intersections of two or more maximal codewords."""
    F = code.maximal
    return {I for k in range(2, len(F) + 1) for S in combinations(F, k) if (I := frozenset.intersection(*S))}


def is_max_intersection_complete(code):
    """MIC codes are convex. See Cruz-Giusti-Itskov-Kronholm, Theorem 1.2."""
    return max_intersection_faces(code) <= code.codewords
    
