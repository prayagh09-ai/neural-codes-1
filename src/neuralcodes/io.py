"""Read the supplementary code lists in ``data/``.

Each code has a header and a line of codewords written as ``{a,b,c}``.
In the 18-code list, neurons are named by type and ``i`` is the apex.
In the 40-code list, labels are integers and ``0`` is the apex.
"""
import os
import re

from .codes import NeuralCode

DATA = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "data"))


def read_code_list(path, int_labels=False):
    """Return ``(name, NeuralCode)`` pairs from a supplementary code file."""
    codes, name = [], None
    for line in open(path, encoding="utf-8"):
        header = re.match(r"\s*CODE\s+(\S+)", line)
        if header:
            name = header.group(1)
            continue
        if name and "{" in line:
            words = re.findall(r"\{([^}]*)\}", line)
            cws = []
            for w in words:
                parts = [p.strip() for p in w.split(",") if p.strip()]
                cws.append(frozenset(int(p) for p in parts) if int_labels else frozenset(parts))
            codes.append((name, NeuralCode(cws)))
            name = None
    return codes


def the_18():
    """The 18 codes certified by Lemma Z (type labels, apex ``i``)."""
    return read_code_list(os.path.join(DATA, "codes_18_lemmaZ.txt"))


def the_40():
    """The 40 codes certified by the front obstruction (integer labels, apex ``0``)."""
    return read_code_list(os.path.join(DATA, "codes_40_front_obstruction.txt"), int_labels=True)
    
