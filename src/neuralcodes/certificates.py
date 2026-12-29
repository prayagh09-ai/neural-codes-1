r"""Non-convexity certificates for Lemma Z and the front obstruction.

Paper: Section 4.1.2, Lemma 4.2 (Lemma Z), and Section 4.2.2,
Theorem 4.3 (front obstruction). The core code is in Section 4.2.1.
Report: Lemma 4.2 and Theorem 5.1.

Plain words summary
-------------------
Both certificates use trunk identities to rule out convex realizations.
The search compares distinct trunks of faces, including the empty face, and
counts tuples of trunks. Each slot is reported by its smallest face.
Trunks are bitmasks, so intersections use bitwise AND.

Lemma Z uses ordered single-neuron slots. The relabelings ``(a,b) <-> (a',b')``
and ``(k3,a,a') <-> (k4,b,b')`` generate a group of order four.
The front obstruction uses three pairwise-intersecting sticks and three lobes
with a common point away from the sticks.

The core code ``C_0`` satisfies the front conditions with ``sigma = {1}``.
Each of the 40 codes restricts to ``C_0`` on the apex and the six neurons of a
singleton front certificate. ``B_0`` is the induced code on the six non-apex neurons.
"""

from collections import namedtuple
from itertools import combinations

from .codes import NeuralCode, parse_code, word
from .topology import closure, contractibility, link


def _face_key(face):
    return (len(face), sorted(map(repr, face)))


class TrunkTable:
    """Trunks of a code as bitmasks. Bit ``t`` is set when codeword ``t`` lies in the trunk."""

    def __init__(self, code):
        self.code = code
        self.words = sorted(code.codewords, key=_face_key)
        self.full = (1 << len(self.words)) - 1
        self.neurons = sorted(code.neurons, key=repr)
        self._single = {v: sum(1 << t for t, c in enumerate(self.words) if v in c)
                        for v in self.neurons}

    def of(self, face):
        """Tk_C(face) as a bitmask. The trunk of the empty face is the whole code."""
        mask = self.full
        for v in face:
            mask &= self._single.get(v, 0)
        return mask

    def single(self, v):
        return self._single[v]

    def words_of(self, mask):
        """The codewords of a trunk bitmask, in the table's order."""
        return [c for t, c in enumerate(self.words) if mask >> t & 1]

    def lattice(self):
        """Map each trunk to its smallest face in Delta(C)."""
        reps = {}
        for f in sorted(self.code.complex, key=_face_key):
            reps.setdefault(self.of(f), f)
        return reps


def _is_single(mask):
    return mask != 0 and mask & (mask - 1) == 0


LemmaZCertificate = namedtuple("LemmaZCertificate", "sigma k3 k4 a a2 b b2")
LemmaZCertificate.__doc__ = """Roles in Lemma 4.2. ``a2`` is a' and ``b2`` is b'."""


def lemma_z_conditions(code, sigma, k3, k4, a, a2, b, b2):
    """Evaluate (Z1)-(Z5) of Lemma 4.2 for the given faces."""
    T = TrunkTable(code)
    tk = {name: T.of(_as_face(f)) for name, f in
          dict(s=sigma, k3=k3, k4=k4, a=a, a2=a2, b=b, b2=b2).items()}

    def sub(x, y):
        return x & ~y == 0

    ab, a2b2 = tk["a"] & tk["b"], tk["a2"] & tk["b2"]
    aa2, bb2 = tk["a"] & tk["a2"], tk["b"] & tk["b2"]
    return {
        "Z1": sub(tk["a"], tk["k4"]) and sub(tk["a2"], tk["k4"])
            and sub(tk["b"], tk["k3"]) and sub(tk["b2"], tk["k3"]),
        "Z2": tk["a"] & tk["k3"] == ab == tk["b"] & tk["k4"]
            and tk["a2"] & tk["k3"] == a2b2 == tk["b2"] & tk["k4"],
        "Z3": tk["a"] & tk["b2"] == 0 and tk["a2"] & tk["b"] == 0,
        "Z4": all(m != 0 for m in (aa2, bb2, ab, a2b2)),
        "Z5": sub(aa2 | bb2, tk["s"]) and sub(tk["s"], tk["k3"] | tk["k4"]),
    }


def lemma_z_certificates(code):
    """Find ordered single-neuron tuples satisfying (Z1)-(Z5) of Lemma 4.2."""
    T = TrunkTable(code)
    N, tk = T.neurons, T.single
    found = []
    for a in N:
        for b in N:
            ab = tk(a) & tk(b)
            if not ab:
                continue
            for a2 in N:
                aa2 = tk(a) & tk(a2)
                if not aa2 or tk(a2) & tk(b):
                    continue
                for b2 in N:
                    a2b2, bb2 = tk(a2) & tk(b2), tk(b) & tk(b2)
                    if not a2b2 or not bb2 or tk(a) & tk(b2):
                        continue
                    for k3 in N:
                        if (tk(b) | tk(b2)) & ~tk(k3):
                            continue
                        if tk(a) & tk(k3) != ab or tk(a2) & tk(k3) != a2b2:
                            continue
                        for k4 in N:
                            if (tk(a) | tk(a2)) & ~tk(k4):
                                continue
                            if tk(b) & tk(k4) != ab or tk(b2) & tk(k4) != a2b2:
                                continue
                            lo, hi = aa2 | bb2, tk(k3) | tk(k4)
                            for s in N:
                                if lo & ~tk(s) == 0 and tk(s) & ~hi == 0:
                                    found.append(LemmaZCertificate(s, k3, k4, a, a2, b, b2))

    return sorted(found, key=lambda t: tuple(map(repr, t)))


def swap_primed(t):
    """Swap (a,b) with (a',b'), preserving (Z1)-(Z5)."""
    return LemmaZCertificate(t.sigma, t.k3, t.k4, t.a2, t.a, t.b2, t.b)


def swap_sides(t):
    """Swap (k3,a,a') with (k4,b,b'), preserving (Z1)-(Z5)."""
    return LemmaZCertificate(t.sigma, t.k4, t.k3, t.b, t.b2, t.a, t.a2)


def count_orbits(items, generators):
    """Count orbits of tuples under the group generated by ``generators``."""
    items, seen, orbits = set(items), set(), 0
    for t in items:
        if t in seen:
            continue
        orbits += 1
        stack = [t]
        while stack:
            u = stack.pop()
            if u not in seen:
                seen.add(u)
                stack.extend(g(u) for g in generators)

    return orbits


FrontCertificate = namedtuple("FrontCertificate", "x y z a b c sigma corners")
FrontCertificate.__doc__ = """Slots of Theorem 5.1, face sigma, and corners."""


def mandatory_faces_of_three(facets):
    """Find mandatory faces of a complex generated by at most three facets."""
    facets = [frozenset(F) for F in facets]
    candidates = {frozenset.intersection(*S) for k in range(1, len(facets) + 1)
                  for S in combinations(facets, k)}
    result = set()
    for s in candidates:
        if not s:
            continue
        rest = [F - s for F in facets if s <= F]
        if any(not r for r in rest):
            result.add(s)
            continue
        edges = [(i, j) for i, j in combinations(range(len(rest)), 2) if rest[i] & rest[j]]
        if len(rest) == 2 and not edges:
            result.add(s)
        elif len(rest) == 3:
            triangle = bool(rest[0] & rest[1] & rest[2])
            if len(edges) <= 1 or (len(edges) == 3 and not triangle):
                result.add(s)

    return sorted(result, key=_face_key)


def front_conditions(code, x, y, z, a, b, c, sigma):
    """Evaluate (F1)-(F5) of Theorem 5.1 with an independent topology check."""
    T = TrunkTable(code)
    X, Y, Z, A, B, Cc = (T.of(_as_face(f)) for f in (x, y, z, a, b, c))
    xy, xz, yz, abc = X & Y, X & Z, Y & Z, A & B & Cc
    out = {
        "F1": X & ~A == 0 and Y & ~B == 0 and Z & ~Cc == 0,
        "F2": A & Y == xy == B & X and A & Z == xz == Cc & X and B & Z == yz == Cc & Y,
        "F3": X & Y & Z == 0 and xy != 0 and xz != 0 and yz != 0,
        "F4": abc != 0 and all(abc & S == 0 for S in (X, Y, Z)),
    }
    corners_ok = all(_is_single(m) for m in (xy, xz, yz))
    if corners_ok:
        corners = [T.words_of(m)[0] for m in (xy, xz, yz)]
        covered = all(any(w <= F for F in corners) for w in T.words_of(T.full & ~abc))
        sigma = frozenset(_as_face(sigma))
        delta_a = closure(corners)
        mandatory = (sigma in delta_a and sigma and sigma not in code.codewords
                     and contractibility(link(delta_a, sigma))[0] == "not")
        out["F5"] = covered and bool(mandatory)
    else:
        out["F5"] = False
    return out


def front_certificates(code, first_only=False):
    """Find front certificates over trunks, stopping at the first if requested."""
    T = TrunkTable(code)
    reps = T.lattice()
    trunks = list(reps)
    single_meets = {(i, j): trunks[i] & trunks[j]
                    for i in range(len(trunks)) for j in range(len(trunks))
                    if _is_single(trunks[i] & trunks[j])}
    sigma_cache = {}
    found = []
    for (i, j), xy in single_meets.items():
        X, Y = trunks[i], trunks[j]
        for k, Z in enumerate(trunks):
            if (i, k) not in single_meets or (j, k) not in single_meets or X & Y & Z:
                continue
            xz, yz = single_meets[(i, k)], single_meets[(j, k)]
            key = (xy, xz, yz)
            if key not in sigma_cache:
                corners = [T.words_of(m)[0] for m in key]
                outside = [s for s in mandatory_faces_of_three(corners)
                           if s not in code.codewords]
                sigma_cache[key] = (corners, outside[0] if outside else None)
            corners, sigma = sigma_cache[key]
            if sigma is None:
                continue
            in_corner = sum(1 << t for t, w in enumerate(T.words)
                            if any(w <= F for F in corners))
            As = [A for A in trunks if X & ~A == 0 and A & Y == xy and A & Z == xz]
            Bs = [B for B in trunks if Y & ~B == 0 and B & X == xy and B & Z == yz]
            Cs = [C for C in trunks if Z & ~C == 0 and C & X == xz and C & Y == yz]
            for A in As:
                for B in Bs:
                    for C in Cs:
                        abc = A & B & C
                        if not abc or abc & (X | Y | Z):
                            continue
                        if T.full & ~abc & ~in_corner:
                            continue
                        found.append(FrontCertificate(
                            *(reps[m] for m in (X, Y, Z, A, B, C)), sigma, tuple(corners)))
                        if first_only:
                            return found

    return found


CORE_ROLES = ("x", "y", "z", "a", "b", "c")

C0 = parse_code("ia ib ic iab iac ibc iax iby icz iabc iabxy iacxz ibcyz")
"""The core code C_0 of paper Section 4.2.1 and report Section 5.1."""

B0 = C0.restrict("abcxyz")
"""The code C_0 induces on its six non-apex neurons."""


def c0_trunk_identities():
    """Evaluate the trunk identities of C_0 from report Section 5.1."""
    def tk(s):
        return C0.trunk(s)

    def one(w):
        return frozenset([frozenset(w)])

    return {
        "Tk(x)⊆Tk(a), Tk(y)⊆Tk(b), Tk(z)⊆Tk(c)":
            tk("x") <= tk("a") and tk("y") <= tk("b") and tk("z") <= tk("c"),
        "Tk(ay)=Tk(xy)=Tk(bx)={iabxy}": tk("ay") == tk("xy") == tk("bx") == one("iabxy"),
        "Tk(az)=Tk(xz)=Tk(cx)={iacxz}": tk("az") == tk("xz") == tk("cx") == one("iacxz"),
        "Tk(bz)=Tk(yz)=Tk(cy)={ibcyz}": tk("bz") == tk("yz") == tk("cy") == one("ibcyz"),
        "Tk(xyz)=∅": not tk("xyz"),
        "Tk(abc)={iabc}": tk("abc") == one("iabc"),
        "Tk(abcs)=∅ (s∈{x,y,z})": all(not tk("abc" + s) for s in "xyz"),
    }


def apex(code):
    """Return the unique neuron common to all maximal codewords, if any."""
    common = frozenset.intersection(*code.maximal)
    return next(iter(common)) if len(common) == 1 else None


def restriction_to_core(code, cert):
    """Restrict to the apex and singleton front slots, relabeled by role."""
    slots = [cert.x, cert.y, cert.z, cert.a, cert.b, cert.c]
    top = apex(code)
    if top is None or any(len(s) != 1 for s in slots):
        return None
    rename = {top: "i"} | {next(iter(s)): r for s, r in zip(slots, CORE_ROLES)}
    restricted = code.restrict(rename)
    return NeuralCode(frozenset(rename[v] for v in w) for w in restricted.codewords)


def restricts_to_core(code):
    """Check whether a singleton front certificate restricts the code to C_0."""
    return any(r is not None and r.codewords == C0.codewords
               for r in (restriction_to_core(code, cert) for cert in front_certificates(code)))


def _as_face(f):
    if isinstance(f, (set, frozenset, tuple, list)):
        return frozenset(f)
    return frozenset([f])


def describe(cert):
    """Describe certificate roles using short strings."""
    def show(v):
        if isinstance(v, frozenset):
            return word(v)
        if isinstance(v, (tuple, list)):
            return [show(u) for u in v]
        return str(v)

    return {role: show(v) for role, v in cert._asdict().items()}


def random_mic_code(rng, n, nfac):
    """Draw a max-intersection-complete control using the reference sequence."""
    while True:
        facets = [frozenset(rng.sample(range(n), rng.randint(2, n))) for _ in range(nfac)]
        facets = list({f for f in facets if not any(f < g for g in facets)})
        if len(facets) >= 2:
            break
    words = {frozenset()} | set(facets)
    for k in range(2, len(facets) + 1):
        for S in combinations(facets, k):
            words.add(frozenset.intersection(*S))

    faces = sorted(closure(words), key=sorted)
    words.update(rng.sample(faces, min(len(faces), rng.randint(0, 6))))
    return NeuralCode(words)
    
