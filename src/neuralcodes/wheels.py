"""Partial wheels, sprockets and wheel frames.

Plain words summary
-------------------
A wheel has three spokes meeting at a hub and a rim that meets each
spoke but misses the hub. A sprocket adds witnesses that force a segment
through the second spoke, so a code with a sprocket is not convex.

The search uses trunk bitmasks. Wheel frames are used by convexity.py.
See Wheels Definitions 4.2, 4.4 and 4.14 and Theorem 3.8, and the
2025 paper Definition 2.16 and Lemma 2.18.
Paper Section 4.3, Wheel exclusion.
Wheels are due to Ruys de Perez, Matusevich and Shiu.
"""

from collections import namedtuple
from itertools import combinations

from .codes import word

Sprocket = namedtuple("Sprocket", "sigma1 sigma2 sigma3 tau rho1 rho3")
WheelFrame = namedtuple("WheelFrame", "sigma1 sigma3 tau")


def describe(tup):
    """Short text for a sprocket or wheel frame."""
    names = [word(f) for f in tup]
    if isinstance(tup, Sprocket):
        return "(%s; witnesses %s)" % (", ".join(names[:4]), ", ".join(names[4:]))
    return "(%s)" % ", ".join(names)


def _sorted_faces(faces):
    return sorted(faces, key=lambda f: (len(f), word(f)))


def partial_wheel_conditions(code, s1, s2, s3, tau):
    """Return the three partial wheel conditions as booleans."""
    s1, s2, s3, tau = map(frozenset, (s1, s2, s3, tau))
    D = code.complex
    u = s1 | s2 | s3
    Tu = code.trunk(u)
    return {
        "P(i)": u in D and all(code.trunk(a | b) == Tu for a, b in ((s1, s2), (s1, s3), (s2, s3))),
        "P(ii)": (u | tau) not in D,
        "P(iii)": all((s | tau) in D for s in (s1, s2, s3)),
    }


def is_partial_wheel(code, s1, s2, s3, tau):
    """Check all partial wheel conditions."""
    return all(partial_wheel_conditions(code, s1, s2, s3, tau).values())


def sprocket_conditions(code, s1, s2, s3, tau, rho1, rho3):
    """Return the sprocket witness conditions as booleans."""
    s1, s2, s3, tau, rho1, rho3 = map(frozenset, (s1, s2, s3, tau, rho1, rho3))
    D, Tk = code.complex, code.trunk
    return {
        "witnesses are faces": rho1 in D and rho3 in D,
        "S(1)": Tk(s1 | tau) <= Tk(rho1) and Tk(s3 | tau) <= Tk(rho3),
        "S(2)": Tk(tau) <= Tk(rho1) | Tk(rho3),
        "S(3)": Tk(rho1 | rho3 | tau) <= Tk(s2),
    }


def is_sprocket(code, s1, s2, s3, tau, rho1, rho3):
    """Check the partial wheel and witness conditions."""
    return (is_partial_wheel(code, s1, s2, s3, tau)
            and all(sprocket_conditions(code, s1, s2, s3, tau, rho1, rho3).values()))


def find_sprocket(code, rims=None):
    """Search for a sprocket using bitmask trunks.

    Spokes and witnesses range over all faces. Rims defaults to all faces.
    Each result is checked against the full definition before it is returned.
    """
    faces = _sorted_faces(code.complex)
    D = set(faces)
    mask = {f: code.trunk_mask(f) for f in faces}

    def T(f):
        return mask.get(f, 0)

    def covers(small, big):
        return small & ~big == 0
    supersets_of = {}
    
    def faces_with_trunk_containing(t):
        if t not in supersets_of:
            supersets_of[t] = [r for r in faces if covers(t, mask[r])]
        return supersets_of[t]

    for tau in (faces if rims is None else _sorted_faces(rims)):
        T_tau = T(tau)
        spokes = [s for s in faces if (s | tau) in D]
        for a, s1 in enumerate(spokes):
            t1 = T(s1 | tau)
            for s3 in spokes[a + 1:]:
                u13 = s1 | s3
                if u13 not in D:
                    continue
                T13, t3 = mask[u13], T(s3 | tau)
                for s2 in spokes:
                    if s2 == s1 or s2 == s3:
                        continue
                    u = u13 | s2
                    if u not in D or (u | tau) in D:
                        continue
                    Tu = mask[u]
                    if Tu != T13 or T(s1 | s2) != Tu or T(s2 | s3) != Tu:
                        continue
                    T2 = mask[s2]
                    for r1 in faces_with_trunk_containing(t1):
                        for r3 in faces_with_trunk_containing(t3):
                            if not covers(T_tau, mask[r1] | mask[r3]):
                                continue
                            if not covers(T(r1 | r3 | tau), T2):
                                continue
                            found = Sprocket(s1, s2, s3, tau, r1, r3)
                            assert is_sprocket(code, *found)
                            return found
    return None
    


def is_wheel_frame(code, s1, s3, tau):
    """Check the wheel frame conditions for three faces."""
    s1, s3, tau = map(frozenset, (s1, s3, tau))
    D, Tk = code.complex, code.trunk
    u = s1 | s3
    if s1 & s3 or u not in D or (u | tau) in D:
        return False
    if (s1 | tau) not in D or (s3 | tau) not in D:
        return False
    cover = frozenset().union(*(Tk({v}) for v in u))
    if not Tk(tau) <= cover:
        return False
    Tu = Tk(u)
    for k in range(len(u) + 1):
        for w in map(frozenset, combinations(sorted(u, key=repr), k)):
            if w <= s1 or w <= s3 or (w | tau) not in D:
                continue
            if Tk(s1 | w) != Tu or Tk(s3 | w) != Tu:
                return False
    return True


def find_wheel_frame(code):
    """Search all triples of faces for a wheel frame."""
    faces = _sorted_faces(code.complex)
    for s1 in faces:
        for s3 in faces:
            for tau in faces:
                if is_wheel_frame(code, s1, s3, tau):
                    return WheelFrame(s1, s3, tau)
    return None
    
