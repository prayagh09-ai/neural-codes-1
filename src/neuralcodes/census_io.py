"""Input/output for the wheel census :mod:`neuralcodes.wheel_census` (Section 6 of the report).

Paper: Section 4.5 (Application to the wheels census).

Codes are written as bitmasks::

    code <label> <n_neurons> <n_codewords> <apex_mask>
    <codeword mask 1> ... <codeword mask m>

and the census reports one ``CODE <label> KEY=value ...`` summary line per code, one
``SPROCKET <label> s1 s2 s3 t rho1=.. rho3=..`` line per sprocket tuple and, with
``-v``, ``RIM <label> t count`` lines.  This module encodes
:class:`~neuralcodes.codes.NeuralCode` objects (or any iterable of codewords),
runs the census and decodes the masks back to neuron labels.

The census counts do not depend on how neurons are numbered or codewords ordered.
Only the decoded tuples do, which is why :class:`Encoding` keeps the neuron order.
"""
from .wheel_census import census

MAX_NEURONS = 16  # the census lists all 2^n sets of neurons


def _label_key(v):
    return (len(str(v)), str(v))


class Encoding:
    """A code as bitmasks. Neuron ``order[k]`` is bit ``k``, and the apex (if any) is bit 0."""

    def __init__(self, label, codewords, apex=None):
        words = {frozenset(c) for c in codewords} | {frozenset()}
        neurons = set().union(*words)
        rest = sorted(neurons - {apex}, key=_label_key)
        self.label = label
        self.order = ([apex] if apex is not None else []) + rest
        if len(self.order) > MAX_NEURONS:
            raise ValueError("%s: too many neurons for the wheel census" % label)
        self.bit = {v: k for k, v in enumerate(self.order)}
        self.words = sorted(self.mask(c) for c in words)
        self.apex_mask = 1 if apex is not None else 0

    def mask(self, face):
        return sum(1 << self.bit[v] for v in face)

    def face(self, mask):
        return frozenset(v for k, v in enumerate(self.order) if mask >> k & 1)

    def block(self):
        return "code %s %d %d %d\n%s\n" % (
            self.label, len(self.order), len(self.words),
            self.apex_mask, " ".join(map(str, self.words)),
        )


def encode(label, code, apex=None):
    """``code`` is a NeuralCode or an iterable of codewords (iterables of neurons)."""
    return Encoding(label, getattr(code, "codewords", code), apex)


def _value(v):
    """``"123" -> 123``, ``"0.42s" -> 0.42`` (the time field)."""
    v = v[:-1] if v.endswith("s") else v
    try:
        return int(v)
    except ValueError:
        return float(v)


def parse_output(text, encodings=None):
    """Parse census output into ``{label: {"counts": {...}, "sprockets": [...], "rims": {...}}}``.

    Sprocket tuples and rims are decoded to frozensets of neurons when the matching
    :class:`Encoding` is supplied (``encodings`` maps label -> Encoding).
    """
    encodings = encodings or {}
    out = {}

    def entry(label):
        return out.setdefault(label, {"counts": {}, "sprockets": [], "rims": {}})

    for line in text.splitlines():
        parts = line.split()
        if not parts:
            continue
        kind, label = parts[0], parts[1]
        enc = encodings.get(label)
        dec = enc.face if enc else (lambda m: m)
        if kind == "CODE":
            entry(label)["counts"] = {k: _value(v) for k, v in (p.split("=", 1) for p in parts[2:])}
        elif kind == "SPROCKET":
            s1, s2, s3, t = (int(x) for x in parts[2:6])
            r1, r3 = (int(p.split("=")[1]) for p in parts[6:8])
            entry(label)["sprockets"].append({"tuple": tuple(dec(m) for m in (s1, s2, s3, t)),
                                              "witnesses": (dec(r1), dec(r3))})
        elif kind == "RIM":
            entry(label)["rims"][dec(int(parts[2]))] = int(parts[3])
    return out


def run_census(encodings, verbose=False):
    """Run the census on ``encodings`` and return (input text, raw output, parsed)."""
    text = "".join(e.block() for e in encodings)
    raw = "".join(line + "\n" for e in encodings
                  for line in census(e.label, len(e.order), e.words, e.apex_mask, verbose))
    return text, raw, parse_output(raw, {e.label: e for e in encodings})
    
