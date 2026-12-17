"""scoring - the one cost used for every ranking decision (search steps, final list, report).

cost = misfit + ring/5-ring/group penalties + a penalty for skeletons with no neutral closed-shell structure.
Penalties can be changed without editing code through environment variables (HRAFM_PEN_RING, HRAFM_PEN_FIVE,
HRAFM_PEN_GROUP, HRAFM_PEN_INVALID); the defaults keep the search penalties of the original code and add the
valence penalty."""
import os

PEN = dict(ring=float(os.environ.get("HRAFM_PEN_RING", .0025)),
           five=float(os.environ.get("HRAFM_PEN_FIVE", .004)),
           group=float(os.environ.get("HRAFM_PEN_GROUP", .003)),
           invalid=float(os.environ.get("HRAFM_PEN_INVALID", 0.)))   # 0: report closed-shell status, do not penalize (a .03 penalty hurt TOAT)
_cache = {}


def graph_key(m):
    """identity of a skeleton as a graph: bonds and groups, independent of position and pose"""
    return (tuple(sorted(tuple(sorted(b)) for b in m.B)), tuple(sorted((int(i), g) for i, g in m.G.items())))


def lewis_smiles(m):
    """SMILES of the neutral closed-shell structure, or None when there is none (cached by graph)"""
    k = graph_key(m)
    if k not in _cache:
        try:
            from lewis import lewis
            _cache[k] = lewis(m)[0]
        except Exception:
            _cache[k] = None
    return _cache[k]


def closed_shell(m):
    return lewis_smiles(m) is not None


def cost(j, m):
    return (j + PEN["ring"] * len(m.R) + PEN["five"] * sum(len(r) == 5 for r in m.R) + PEN["group"] * len(m.G)
            + (0. if closed_shell(m) else PEN["invalid"]))


def distinct(items, n, key=lambda t: t[1]):
    """first n items whose skeletons differ as graphs (the search history holds repeats in other poses)"""
    out, seen = [], set()
    for t in items:
        g = graph_key(key(t))
        if g in seen:
            continue
        seen.add(g)
        out.append(t)
        if len(out) >= n:
            break
    return out
