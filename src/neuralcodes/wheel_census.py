"""Count partial wheels and sprockets using trunk classes.

Summary
-------
Faces with the same trunk are interchangeable. The census counts ordered
tuples by trunk class and multiplies by class sizes.

Report Section 6.
"""

import time
from collections import Counter

MAX_SPROCKET_LINES = 1000


def trunk_classes(n, words):
    """Group faces of Delta(C) by trunk in increasing order."""
    classes = {}
    for s in range(1 << n):
        trunk = sum(1 << k for k, w in enumerate(words) if w & s == s)
        if trunk:
            classes.setdefault(trunk, []).append(s)
    return classes

def p1_classes(trunks):
    """Yield ordered trunk triples with the same nonempty intersection."""
    for a in trunks:
        for b in trunks:
            common = a & b
            if common:
                for c in trunks:
                    if a & c == common and b & c == common:
                        yield a, b, c, common

def sprocket_witnesses(first_faces, a, b, rim, d):
    """Return the first faces satisfying S(1)–S(3), or None."""
    for rho1, r1 in first_faces:
        if a & ~r1:
            continue
        for rho3, r3 in first_faces:
            if not (b & ~r3 or rim & ~(r1 | r3) or r1 & r3 & rim & ~d):
                return rho1, rho3
    return None

def has_rho_certificate(classes, outer, middle, apex):
    """Check for a face other than the apex with the required trunk."""
    return any(not outer & ~r and not middle & r and any(f != apex or not apex for f in faces)
               for r, faces in classes.items())

def census(label, n, words, apex=0, verbose=False):
    """Count partial wheels and sprockets and return report lines.

    Words are bit masks including the empty word. Apex is a bit mask or 0.
    Verbose output includes counts by rim trunk.
    """
    start = time.process_time()
    classes = trunk_classes(n, words)
    size = {r: len(faces) for r, faces in classes.items()}
    first_faces = sorted((faces[0], r) for r, faces in classes.items())

    p1_by_common = Counter()
    partial = without_rho = sprockets = spr_signatures = 0
    rho_cache, spr_cache, found = {}, {}, []
    for a, b, c, common in p1_classes(list(classes)):
        triples = size[a] * size[b] * size[c]
        p1_by_common[common] += triples
        for rim in classes:
            if common & rim or not (a & rim and b & rim and c & rim):
                continue
            count = triples * size[rim]
            partial += count
            rho_key = ((a | c) & rim, b & rim)
            if rho_key not in rho_cache:
                rho_cache[rho_key] = has_rho_certificate(classes, *rho_key, apex)
            if not rho_cache[rho_key]:
                without_rho += count
            spr_key = (a & rim, c & rim, rim, b)
            if spr_key not in spr_cache:
                spr_cache[spr_key] = sprocket_witnesses(first_faces, *spr_key)
                spr_signatures += size[rim]
            if spr_cache[spr_key]:
                sprockets += count
                found.append((a, b, c, rim, spr_cache[spr_key]))
    rims = {}
    for rim, faces in classes.items():
        count = sum(k for common, k in p1_by_common.items() if not common & rim)
        if count:
            rims.update((t, count) for t in faces)
    lines = []
    if found:
        tuples = [(s1, s2, s3, t, rho) for a, b, c, rim, rho in found for s1 in classes[a] for s2 in classes[b] for s3 in classes[c] for t in classes[rim]]
        tuples.sort(key=lambda w: (w[0] | w[1] | w[2], -w[0], -w[1], -w[2], w[3]))
        lines += ["SPROCKET %s %d %d %d %d rho1=%d rho3=%d" % (label, s1, s2, s3, t, *rho) for s1, s2, s3, t, rho in tuples[:MAX_SPROCKET_LINES]]
    counts = {
        "n": n, "words": len(words), "faces": sum(size.values()), "apex": apex,
        "P1TRIPLES": sum(p1_by_common.values()), "P12": sum(rims.values()), "PARTIAL": partial,
        "P12_APEX": rims.get(apex, 0) if apex else 0, "P12_EMPTYRIM": rims.get(0, 0),
        "NSIG_RHO": len(rho_cache), "NSIG_SPR": spr_signatures, "SPROCKETS": sprockets,
        "PARTIAL_WITHOUT_RHO": without_rho,
    }
    lines.append("CODE %s %s time=%.2fs" % (label, " ".join("%s=%d" % kv for kv in counts.items()), time.process_time() - start))
    if verbose:
        lines += ["RIM %s %d %d" % (label, t, rims[t]) for t in sorted(rims)]
    return lines
    
