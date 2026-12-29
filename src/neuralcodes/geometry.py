"""Exact checks of convex polyhedral realizations over the rationals.

Plain words summary
-------------------
Strict linear inequalities divide space into faces. Each face has a
fixed set of active regions, so listing the faces gives every codeword
without sampling.

The search uses exact rational arithmetic and Fourier-Motzkin elimination.
It checks completeness using an Euler relation and unique sign vectors.
See report Section 2.
"""

from collections import namedtuple
from fractions import Fraction


Face = namedtuple("Face", "signs dim point")
Flat = namedtuple("Flat", "contains point basis")


def _sign(x):
    return (x > 0) - (x < 0)


def _dot(u, v):
    return sum((a * b for a, b in zip(u, v)), Fraction(0))


def _axpy(alpha, x, y):
    """Return alpha * x + y for vectors given as tuples."""
    return tuple(alpha * a + b for a, b in zip(x, y))


def rational_sets(raw):
    """Convert each entry in the named sets to a Fraction."""
    return {name: [tuple(Fraction(v) for v in row) for row in rows] for name, rows in raw.items()}


def strictly_feasible_point(constraints, k):
    """Find a rational point satisfying each strict inequality, or None."""
    if k == 0:
        return () if all(g > 0 for _, g in constraints) else None
    lower, upper, rest = [], [], set()
    for a, g in constraints:
        c = a[-1]
        if c == 0:
            rest.add((a[:-1], g))
        else:
            bound = (tuple(-x / c for x in a[:-1]), -g / c)
            (lower if c > 0 else upper).append(bound)
    for la, lg in lower:
        for ua, ug in upper:
            rest.add((tuple(u - l for u, l in zip(ua, la)), ug - lg))
    t = strictly_feasible_point(sorted(rest), k - 1)
    if t is None:
        return None
    lo = max((_dot(a, t) + g for a, g in lower), default=None)
    hi = min((_dot(a, t) + g for a, g in upper), default=None)
    if lo is not None and hi is not None:
        value = (lo + hi) / 2
    elif lo is not None:
        value = lo + 1
    elif hi is not None:
        value = hi - 1
    else:
        value = Fraction(0)
    return t + (value,)


def _onto(form, pivot_form):
    """Restrict a form to the pivot hyperplane."""
    (a, g), (b, h) = form, pivot_form
    p = next(i for i, x in enumerate(b) if x != 0)
    r = a[p] / b[p]
    return tuple(a[i] - r * b[i] for i in range(len(a)) if i != p), g - r * h


def _lift(t, pivot_form):
    """Invert the parametrisation used by _onto."""
    b, h = pivot_form
    p = next(i for i, x in enumerate(b) if x != 0)
    tp = -(h + _dot([b[i] for i in range(len(b)) if i != p], t)) / b[p]
    return t[:p] + (tp,) + t[p:]


def _step_off(x, direction, constraints):
    """Return a positive step that preserves all strict inequalities."""
    eps = Fraction(1)
    for a, g in constraints:
        slope = _dot(a, direction)
        if slope < 0:
            eps = min(eps, (_dot(a, x) + g) / (-2 * slope))
    return eps


def chambers(forms, k):
    """Return sign vectors and witnesses for the chambers of the forms."""
    cells = [((), tuple(Fraction(0) for _ in range(k)))]
    for f in forms:
        a, g = f
        new = []
        for signs, w in cells:
            held = [(tuple(s * x for x in forms[j][0]), s * forms[j][1]) for j, s in enumerate(signs)]
            s0 = _sign(_dot(a, w) + g)
            if any(x != 0 for x in a):
                if s0 == 0:
                    x = w
                else:
                    t = strictly_feasible_point([_onto(c, f) for c in held], k - 1)
                    x = None if t is None else _lift(t, f)
                if x is not None:
                    for side in (1, -1):
                        direction = tuple(side * c for c in a)
                        eps = _step_off(x, direction, held)
                        new.append((signs + (side,), _axpy(eps, direction, x)))
                    continue
            assert s0 != 0
            new.append((signs + (s0,), w))
        cells = new
    return cells


class Arrangement:
    """The hyperplane arrangement of a polyhedral realization.

    Each named region is an intersection of open half-spaces. Hyperplanes
    are written in a standard form so duplicates are stored once.
    Requirements record which side of each is needed.
    """

    def __init__(self, sets):
        self.names = list(sets)
        dims = {len(row) - 1 for rows in sets.values() for row in rows}
        if len(dims) != 1:
            raise ValueError("all rows must have the same length")
        self.dim = dims.pop()
        self.hyperplanes, index, self.requirements = [], {}, {}
        for name in self.names:
            reqs = []
            for row in sets[name]:
                row = tuple(Fraction(v) for v in row)
                lead = next((v for v in row[:-1] if v != 0), None)
                if lead is None:
                    raise ValueError("half-space with zero normal in set %r" % (name,))
                canon = tuple(v / lead for v in row)
                if canon not in index:
                    index[canon] = len(self.hyperplanes)
                    self.hyperplanes.append((canon[:-1], canon[-1]))
                reqs.append((index[canon], _sign(lead)))
            self.requirements[name] = tuple(reqs)
        self._faces = None

    def __len__(self):
        return len(self.hyperplanes)

    def signs_at(self, x):
        """Return the sign vector of x."""
        return tuple(_sign(_dot(n, x) + c) for n, c in self.hyperplanes)

    def codeword_of(self, signs):
        """Return the regions containing a face with these signs."""
        return frozenset(name for name, req in self.requirements.items() if all(signs[j] == s for j, s in req))

    def codeword_at(self, x):
        """Return the regions containing x."""
        return self.codeword_of(self.signs_at(x))

    def _restricted(self, flat):
        return [(tuple(_dot(n, e) for e in flat.basis), _dot(n, flat.point) + c) for n, c in self.hyperplanes]

    def flats(self):
        """Return all nonempty hyperplane intersections with parametrisations."""
        origin = tuple(Fraction(0) for _ in range(self.dim))
        unit = tuple(tuple(Fraction(int(i == j)) for j in range(self.dim)) for i in range(self.dim))
        found = {frozenset(): Flat(frozenset(), origin, unit)}
        queue = [found[frozenset()]]
        while queue:
            flat = queue.pop(0)
            forms = self._restricted(flat)
            for j, (a, g) in enumerate(forms):
                if j in flat.contains or all(x == 0 for x in a):
                    continue
                p = next(i for i, x in enumerate(a) if x != 0)
                point = _axpy(-g / a[p], flat.basis[p], flat.point)
                basis = tuple(_axpy(-a[i] / a[p], flat.basis[p], flat.basis[i]) for i in range(len(a)) if i != p)
                contains = frozenset(h for h, (n, c) in enumerate(self.hyperplanes) if _dot(n, point) + c == 0 and all(_dot(n, e) == 0 for e in basis))
                if contains not in found:
                    found[contains] = Flat(contains, point, basis)
                    queue.append(found[contains])
        return list(found.values())

    def faces(self):
        """Return all faces, checking unique signs and the Euler relation."""
        if self._faces is None:
            faces = []
            for flat in self.flats():
                k = len(flat.basis)
                forms = self._restricted(flat)
                outside = [j for j in range(len(self)) if j not in flat.contains]
                for _, t in chambers([forms[j] for j in outside], k):
                    x = tuple(sum((ti * e[r] for ti, e in zip(t, flat.basis)), flat.point[r]) for r in range(self.dim))
                    signs = self.signs_at(x)
                    assert all((signs[j] == 0) == (j in flat.contains) for j in range(len(self)))
                    faces.append(Face(signs, k, x))
            faces.sort(key=lambda f: (-f.dim, f.signs))
            assert len({f.signs for f in faces}) == len(faces), "a face was found twice"
            assert self.euler_sum(faces) == (-1) ** self.dim, "Euler relation fails"
            self._faces = faces
        return self._faces

    @staticmethod
    def euler_sum(faces):
        """Return the alternating sum over face dimensions."""
        return sum((-1) ** f.dim for f in faces)

    def face_counts(self):
        """Return the number of faces in each dimension."""
        counts = [0] * (self.dim + 1)
        for f in self.faces():
            counts[f.dim] += 1
        return counts

    def code(self):
        """Return each codeword with a witness face."""
        code = {}
        for f in self.faces():
            code.setdefault(self.codeword_of(f.signs), f)
        return code


def realization_code(sets):
    """Return the exact code of a polyhedral realization."""
    return set(Arrangement(sets).code())
