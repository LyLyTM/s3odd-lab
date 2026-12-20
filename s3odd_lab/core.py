"""Exact simulation of the odd-order convex geometric S_3 extremal problem.

Paper: Qiaoling Lin, "The odd-order convex geometric S_3 extremal problem"
(arXiv:2612.28583v1, submitted 2026-12-17).

Vertices v_0..v_{n-1} of a strictly convex n-gon in cyclic order.  Two
triangles form S_3 if they share exactly one vertex and the sides opposite
that vertex cross properly.  For odd n >= 5 the largest S_3-free family has
(n-1)(n-2)/2 + 1 triangles (Theorem 1.1), and every extremal family is a
dihedral image of one of the three forms A (threshold split), B (single
exchange), C (double exchange) of Definition 1.2 (Theorem 1.3).  For even
n >= 4 the extremal number is n(n-2)/2 (Furedi-Mubayi-O'Neill-Verstraete).

Everything here is exact integer / set arithmetic (standard library only):
enumeration of all triangles, the S_3 conflict graph as bitmasks, a seeded
Tomita-style maximum-clique branch-and-bound on the compatibility graph
(ears removed, since an ear never conflicts -- Lemma 2.2), full enumeration
of labelled extremal families, dihedral canonical forms, the book / cut
height bookkeeping of Sections 2-3, exact saturation numbers by
branch-and-bound, and seeded greedy / local-search heuristics for larger n.
"""

import functools
import itertools
import random
from fractions import Fraction

__all__ = [
    "triangles", "tri_type", "ears", "is_ear", "book_remote_labels",
    "page", "chords_cross", "forms_s3", "conflict_pairs", "is_s3_free",
    "is_maximal", "family_stats", "cut_heights", "descending_runs",
    "ex_formula", "form_family", "all_forms", "even_family",
    "dihedral_images", "canonical", "form_orbits",
    "compatibility", "extremal_families", "count_families_of_size",
    "classification_check", "saturation_number",
    "greedy_maximal", "local_search", "conflict_degrees",
]


# ---------------------------------------------------------------- basics

def triangles(n):
    """All C(n,3) triangles as sorted tuples."""
    return list(itertools.combinations(range(n), 3))


def tri_type(T, n):
    """Number of polygon boundary edges of triangle T: 0, 1 or 2."""
    return sum(1 for a, b in itertools.combinations(T, 2)
               if (a - b) % n in (1, n - 1))


def is_ear(T, n):
    return tri_type(T, n) == 2


def ears(n):
    """The n type-2 triangles {i, i+1, i+2}."""
    return {tuple(sorted((i, (i + 1) % n, (i + 2) % n))) for i in range(n)}


def book_remote_labels(i, n):
    """Remote labels q of the non-ear pages of the book over e_i={i,i+1}.

    T_i(q) = {i, i+1, q} with q not in {i-1, i, i+1, i+2} (mod n); there are
    N = n - 4 of them.
    """
    banned = {(i - 1) % n, i % n, (i + 1) % n, (i + 2) % n}
    return [q for q in range(n) if q not in banned]


def page(i, q, n):
    return tuple(sorted((i % n, (i + 1) % n, q % n)))


def _between(x, a, b, n):
    """x strictly between a and b going clockwise (increasing mod n)."""
    return 0 < (x - a) % n < (b - a) % n


def chords_cross(a, b, c, d, n):
    """Chords ab and cd (four distinct endpoints) cross properly iff the
    endpoints alternate around the polygon (Lemma 2.1)."""
    return (_between(c, a, b, n) != _between(d, a, b, n)
            and _between(a, c, d, n) != _between(b, c, d, n))


def forms_s3(T, U, n):
    """True iff triangles T, U share exactly one vertex and the opposite
    sides cross properly."""
    shared = set(T) & set(U)
    if len(shared) != 1:
        return False
    v = shared.pop()
    a, b = [x for x in T if x != v]
    c, d = [x for x in U if x != v]
    return chords_cross(a, b, c, d, n)


def conflict_pairs(H, n):
    H = sorted(H)
    return [(T, U) for T, U in itertools.combinations(H, 2)
            if forms_s3(T, U, n)]


def is_s3_free(H, n):
    return not conflict_pairs(H, n)


def is_maximal(H, n):
    """S_3-free and no further triangle can be added."""
    H = set(H)
    if not is_s3_free(H, n):
        return False
    return all(T in H or any(forms_s3(T, U, n) for U in H)
               for T in triangles(n))


def family_stats(H, n):
    """Book/type bookkeeping of Sections 1-3 for a family H.

    Returns dict with type counts, u[i] = |U_i| (non-ear pages of book i),
    p = sum u_i, z = #type-0, defect d = m*N - p (odd n = 2m+1), and the
    link slacks N - (u_{i-1} + u_i + z_i) of (2.2).
    """
    H = set(H)
    types = [0, 0, 0]
    for T in H:
        types[tri_type(T, n)] += 1
    u = []
    for i in range(n):
        u.append(sum(1 for q in book_remote_labels(i, n)
                     if page(i, q, n) in H))
    z_deg = [0] * n
    for T in H:
        if tri_type(T, n) == 0:
            for v in T:
                z_deg[v] += 1
    N = n - 4
    p = sum(u)
    stats = {
        "size": len(H),
        "types": types,            # [type0, type1, type2]
        "u": u,
        "p": p,
        "z": types[0],
        "z_deg": z_deg,
        "link_slack": [N - (u[i - 1] + u[i] + z_deg[i]) for i in range(n)],
    }
    if n % 2 == 1:
        m = (n - 1) // 2
        stats["m"] = m
        stats["N"] = N
        stats["defect"] = m * N - p
    return stats


def cut_heights(H, n):
    """Heights h_i of Lemma 2.5: K_i = i + 2 + h_i separates U_i (below)
    from U_{i-1} (above) in the lift at vertex i.

    Uses the paper's choice K_i = L_i = max({i+2} u U_i) with U_i lifted
    into [i+3, i+n-2].  Returns (h, ok) where ok checks the separation and
    u_i <= (h_i - h_{i+1})_+  (2.4) for every i.
    """
    H = set(H)
    U = []
    for i in range(n):
        U.append({q for q in book_remote_labels(i, n)
                  if page(i, q, n) in H})
    h = []
    for i in range(n):
        lifted = [i + 3 + ((q - (i + 3)) % n) for q in U[i]]
        K = max([i + 2] + lifted)
        h.append(K - (i + 2))
    ok = True
    for i in range(n):
        # separation at vertex i: U_i lifted <= K_i <= U_{i-1} lifted
        Ki = i + 2 + h[i]
        for q in U[i]:
            if i + 3 + ((q - (i + 3)) % n) > Ki:
                ok = False
        for q in U[i - 1]:
            # lift of U_{i-1} labels into [i+2, i+n-3]
            if i + 2 + ((q - (i + 2)) % n) < Ki:
                ok = False
        if len(U[i]) > max(h[i] - h[(i + 1) % n], 0):
            ok = False
    return h, ok


def descending_runs(h):
    """Lengths of maximal cyclic blocks of descending steps h_i > h_{i+1},
    as (descending_lengths, nondescending_lengths)."""
    n = len(h)
    desc = [h[i] > h[(i + 1) % n] for i in range(n)]
    if all(desc) or not any(desc):
        return ([n], []) if all(desc) else ([], [n])
    # start at a transition
    start = next(i for i in range(n) if desc[i] != desc[i - 1])
    dlen, nlen = [], []
    run = 1
    for k in range(1, n):
        i = (start + k) % n
        if desc[i] == desc[(start + k - 1) % n]:
            run += 1
        else:
            (dlen if desc[(start + k - 1) % n] else nlen).append(run)
            run = 1
    (dlen if desc[(start + n - 1) % n] else nlen).append(run)
    return dlen, nlen


# ---------------------------------------------------------- constructions

def ex_formula(n):
    """Extremal number: (n-1)(n-2)/2 + 1 for odd n >= 5 (Theorem 1.1),
    n(n-2)/2 for even n >= 4 (Furedi et al.)."""
    if n % 2 == 1:
        return (n - 1) * (n - 2) // 2 + 1
    return n * (n - 2) // 2


def form_family(n, kind, param):
    """The families of Definition 1.2 (odd n >= 5), as a set of triangles.

    All ears plus all non-ear pages of the matching books
    M = {e_3, e_5, ..., e_{n-2}}, modified by the form:
      A, t in [3, n-1]:  U_0 = [t, n-2], U_1 = [4, t], F = empty.
      B, k in [4, n-2]:  A at t = k, add E_k = {0,2,k}, delete the
                         remote-v_1 page of the M-book containing v_k.
      C, odd k in [5, n-4]: U_0 = [k+1, n-2], U_1 = [4, k],
                         F = {E_k, E_{k+1}}, delete remote-v_1 page of e_k.
    """
    if n % 2 == 0 or n < 5:
        raise ValueError("forms are defined for odd n >= 5")
    H = set(ears(n))
    matching = list(range(3, n - 1, 2))          # e_3, e_5, ..., e_{n-2}
    books = {i: set(book_remote_labels(i, n)) for i in matching}
    if kind == "A":
        t = param
        if not 3 <= t <= n - 1:
            raise ValueError("form A needs 3 <= t <= n-1")
        U0, U1, F = set(range(t, n - 1)), set(range(4, t + 1)), set()
    elif kind == "B":
        k = param
        if not 4 <= k <= n - 2:
            raise ValueError("form B needs 4 <= k <= n-2")
        U0, U1 = set(range(k, n - 1)), set(range(4, k + 1))
        F = {tuple(sorted((0, 2, k)))}
        for i in matching:
            if k in (i, i + 1):
                books[i].discard(1)
    elif kind == "C":
        k = param
        if not (5 <= k <= n - 4 and k % 2 == 1):
            raise ValueError("form C needs odd k, 5 <= k <= n-4")
        U0, U1 = set(range(k + 1, n - 1)), set(range(4, k + 1))
        F = {tuple(sorted((0, 2, k))), tuple(sorted((0, 2, k + 1)))}
        books[k].discard(1)
    else:
        raise ValueError("kind must be A, B or C")
    for q in U0:
        H.add(page(0, q, n))
    for q in U1:
        H.add(page(1, q, n))
    for i, qs in books.items():
        for q in qs:
            H.add(page(i, q, n))
    return H | F


def all_forms(n):
    """List of (kind, param, family) for every parameter of Definition 1.2."""
    out = [("A", t, form_family(n, "A", t)) for t in range(3, n)]
    out += [("B", k, form_family(n, "B", k)) for k in range(4, n - 1)]
    out += [("C", k, form_family(n, "C", k)) for k in range(5, n - 3, 2)]
    return out


def even_family(n, parity=1):
    """Even-n extremal construction: all ears plus all non-ear pages of
    the matching books e_parity, e_{parity+2}, ... (pairwise nonadjacent,
    hence mutually compatible by Lemma 2.2).  Size n + (n/2)(n-4)."""
    if n % 2 == 1:
        raise ValueError("even_family needs even n")
    H = set(ears(n))
    for i in range(parity, n, 2):
        for q in book_remote_labels(i, n):
            H.add(page(i, q, n))
    return H


# ------------------------------------------------------------- dihedral

def _apply(H, phi, n):
    return frozenset(tuple(sorted(phi(v) % n for v in T)) for T in H)


def dihedral_images(H, n):
    """All distinct images of H under i -> i+s and i -> s-i (mod n)."""
    out = set()
    for s in range(n):
        out.add(_apply(H, lambda v, s=s: v + s, n))
        out.add(_apply(H, lambda v, s=s: s - v, n))
    return out


def canonical(H, n):
    """Least dihedral image (as a sorted tuple) -- orbit invariant."""
    return min(tuple(sorted(img)) for img in dihedral_images(H, n))


def form_orbits(n):
    """Group the Definition 1.2 parameters by dihedral orbit.

    Returns list of dicts: kind, params (list), orbit_size, stabilizer
    (2n / orbit_size), z (type-0 count), canonical representative.
    """
    groups = {}
    for kind, param, H in all_forms(n):
        can = canonical(H, n)
        g = groups.setdefault(can, {"kind": kind, "params": [],
                                    "orbit_size": len(dihedral_images(H, n)),
                                    "z": family_stats(H, n)["z"],
                                    "canonical": can})
        g["params"].append(param)
    out = sorted(groups.values(), key=lambda g: (g["kind"], g["params"]))
    for g in out:
        g["stabilizer"] = 2 * n // g["orbit_size"]
    return out


# ---------------------------------------------------------- exact solver

def compatibility(n):
    """Non-ear triangles and compatibility adjacency bitmasks.

    Ears never conflict (Lemma 2.2) and belong to every maximal family,
    so the extremal problem is a maximum clique in the compatibility
    graph on the non-ear triangles.
    """
    T, adj = _compatibility_cached(n)
    return list(T), list(adj)


@functools.lru_cache(maxsize=None)
def _compatibility_cached(n):
    T = tuple(t for t in triangles(n) if not is_ear(t, n))
    N = len(T)
    adj = [0] * N
    for i in range(N):
        mask = 0
        for j in range(N):
            if i != j and not forms_s3(T[i], T[j], n):
                mask |= 1 << j
        adj[i] = mask
    return T, tuple(adj)


def _reorder(adj):
    """Reorder vertices by decreasing compatibility degree (bitmask remap).
    Returns (adj2, order) with order[new_index] = old_index."""
    N = len(adj)
    order = sorted(range(N), key=lambda i: -bin(adj[i]).count("1"))
    pos = {v: i for i, v in enumerate(order)}
    adj2 = [0] * N
    for i, v in enumerate(order):
        a, m = adj[v], 0
        while a:
            lsb = a & -a
            m |= 1 << pos[lsb.bit_length() - 1]
            a ^= lsb
        adj2[i] = m
    return adj2, order


def _color_sort(adj, P):
    """Greedy coloring of the candidate set P (Tomita MCQ bound)."""
    verts, colors = [], []
    p, color = P, 0
    while p:
        color += 1
        avail = p
        while avail:
            v = (avail & -avail).bit_length() - 1
            verts.append(v)
            colors.append(color)
            p &= ~(1 << v)
            avail &= ~(1 << v)
            avail &= ~adj[v]
    return verts, colors


def extremal_families(n, collect=True):
    """Exact extremal number and (optionally) all labelled extremal
    families, by seeded maximum-clique branch-and-bound.

    The seed is the construction size minus the n ears; the search proves
    no larger clique exists and enumerates every clique attaining the
    seed.  Returns dict: ex, count, families (list of frozensets incl.
    ears, or None), nodes.
    """
    T, adj = compatibility(n)
    adj, order = _reorder(adj)
    N = len(T)
    seed = ex_formula(n) - n
    best = [seed]
    families = []
    count = [0]
    nodes = [0]

    def expand(depth, P, chosen):
        nodes[0] += 1
        verts, colors = _color_sort(adj, P)
        for i in range(len(verts) - 1, -1, -1):
            if depth + colors[i] < best[0]:
                return
            v = verts[i]
            newP = P & adj[v]
            chosen.append(v)
            if newP:
                expand(depth + 1, newP, chosen)
            elif depth + 1 > best[0]:
                best[0] = depth + 1
                count[0] = 1
                families.clear()
                if collect:
                    families.append(tuple(chosen))
            elif depth + 1 == best[0]:
                count[0] += 1
                if collect:
                    families.append(tuple(chosen))
            chosen.pop()
            P &= ~(1 << v)

    if N == 0:
        return {"ex": n, "count": 1,
                "families": [frozenset(ears(n))] if collect else None,
                "nodes": 0}
    expand(0, (1 << N) - 1, [])
    ear_set = ears(n)
    fams = None
    if collect:
        fams = [frozenset(ear_set | {T[order[v]] for v in fam})
                for fam in families]
    return {"ex": best[0] + n, "count": count[0],
            "families": fams, "nodes": nodes[0]}


def count_families_of_size(n, size):
    """Exact number of S_3-free families of the given total size (ears
    forced in, so this counts non-ear parts of size - n; families counted
    need not be maximal).  Clique counting with the coloring bound."""
    T, adj = compatibility(n)
    adj, _ = _reorder(adj)
    N = len(T)
    K = size - n
    if K < 0:
        return {"count": 0, "nodes": 0}
    cnt = [0]
    nodes = [0]

    def expand(depth, P):
        nodes[0] += 1
        if depth == K:
            cnt[0] += 1
            return
        verts, colors = _color_sort(adj, P)
        for i in range(len(verts) - 1, -1, -1):
            if depth + colors[i] < K:
                return
            v = verts[i]
            expand(depth + 1, P & adj[v])
            P &= ~(1 << v)

    expand(0, (1 << N) - 1)
    return {"count": cnt[0], "nodes": nodes[0]}


def classification_check(n):
    """Theorem 1.3 at order n: enumerated extremal families vs the union
    of dihedral images of the Definition 1.2 forms (odd n)."""
    res = extremal_families(n, collect=True)
    enumerated = set(res["families"])
    forms_union = set()
    for _, _, H in all_forms(n):
        forms_union |= dihedral_images(H, n)
    return {
        "ex": res["ex"],
        "count": res["count"],
        "forms_union": len(forms_union),
        "equal": enumerated == forms_union,
        "nodes": res["nodes"],
    }


def saturation_number(n):
    """Smallest maximal S_3-free family (ears included), exact
    branch-and-bound: an uncovered triangle must be covered by including
    it or one of its conflict neighbours.  Returns (size, example, nodes)
    with example a frozenset including ears."""
    T = [t for t in triangles(n) if not is_ear(t, n)]
    N = len(T)
    conf = [0] * N
    for i in range(N):
        mask = 0
        for j in range(N):
            if i != j and forms_s3(T[i], T[j], n):
                mask |= 1 << j
        conf[i] = mask
    full = (1 << N) - 1
    best = [10 ** 9]
    best_mask = [0]
    nodes = [0]

    def expand(chosen_mask, chosen_cnt, covered, forbidden):
        nodes[0] += 1
        if chosen_cnt >= best[0]:
            return
        uncovered = full & ~covered
        if not uncovered:
            best[0] = chosen_cnt
            best_mask[0] = chosen_mask
            return
        v = (uncovered & -uncovered).bit_length() - 1
        cands = [v] + [u for u in range(N)
                       if (conf[v] >> u) & 1
                       and not (forbidden >> u) & 1
                       and not (chosen_mask >> u) & 1]
        cands.sort(key=lambda u: -bin((conf[u] | (1 << u))
                                      & uncovered).count("1"))
        for u in cands:
            if (forbidden >> u) & 1:
                continue
            expand(chosen_mask | (1 << u), chosen_cnt + 1,
                   covered | conf[u] | (1 << u),
                   forbidden | conf[u] | (1 << u))

    expand(0, 0, 0, 0)
    example = frozenset(ears(n) | {T[i] for i in range(N)
                                   if (best_mask[0] >> i) & 1})
    return best[0] + n, example, nodes[0]


# ------------------------------------------------------------- heuristics

def _conf_masks(adj):
    N = len(adj)
    full = (1 << N) - 1
    return [full ^ adj[i] ^ (1 << i) for i in range(N)]


def _greedy_once(conf, rng, chosen=None):
    """Greedy maximal extension of a chosen set (indices), random order."""
    N = len(conf)
    chosen = set(chosen or ())
    blocked = 0
    for v in chosen:
        blocked |= conf[v] | (1 << v)
    order = list(range(N))
    rng.shuffle(order)
    for v in order:
        if not (blocked >> v) & 1:
            chosen.add(v)
            blocked |= conf[v] | (1 << v)
    return chosen


def greedy_maximal(n, rng):
    """Random-order greedy maximal S_3-free family (ears included)."""
    T, adj = compatibility(n)
    chosen = _greedy_once(_conf_masks(adj), rng)
    return frozenset(ears(n) | {T[v] for v in chosen})


def _swap_polish(conf, chosen):
    """(1,2)-swap local search to a local optimum (in place on a copy)."""
    N = len(conf)
    chosen = set(chosen)
    while True:
        chosen_mask = 0
        for u in chosen:
            chosen_mask |= 1 << u
        by_sole = {}
        addable = None
        for v in range(N):
            if v in chosen:
                continue
            inter = conf[v] & chosen_mask
            k = bin(inter).count("1")
            if k == 0:
                addable = v
                break
            if k == 1:
                by_sole.setdefault((inter & -inter).bit_length() - 1,
                                   []).append(v)
        if addable is not None:
            chosen.add(addable)
            continue
        done = False
        for u, vs in by_sole.items():
            for a, b in itertools.combinations(vs, 2):
                if not (conf[a] >> b) & 1:
                    chosen.discard(u)
                    chosen.add(a)
                    chosen.add(b)
                    done = True
                    break
            if done:
                break
        if not done:
            return chosen


def local_search(n, rng, restarts=200):
    """Iterated local search: greedy start, (1,2)-swap polish, then
    perturb by deleting a few chosen triangles and refill, keeping the
    best.  `restarts` bounds the number of perturbation rounds.
    Returns (best_size, best_family, rounds_used)."""
    T, adj = compatibility(n)
    conf = _conf_masks(adj)
    target = ex_formula(n) - n
    best = _swap_polish(conf, _greedy_once(conf, rng))
    current = set(best)
    for r in range(restarts):
        if len(best) >= target:
            break
        k = rng.randint(2, 6)
        trial = set(current)
        for v in rng.sample(sorted(trial), min(k, len(trial))):
            trial.discard(v)
        trial = _swap_polish(conf, _greedy_once(conf, rng, trial))
        if len(trial) > len(best):
            best = set(trial)
            current = set(trial)
        elif len(trial) >= len(current) - 1:
            current = set(trial)
    return len(best) + n, frozenset(ears(n) | {T[v] for v in best}), r + 1


def conflict_degrees(n):
    """Per-type conflict-degree statistics (exact Fractions for means)."""
    T = triangles(n)
    deg = {t: [] for t in (0, 1, 2)}
    edges = 0
    for i, Ti in enumerate(T):
        d = 0
        for j, Tj in enumerate(T):
            if i != j and forms_s3(Ti, Tj, n):
                d += 1
        deg[tri_type(Ti, n)].append(d)
        edges += d
    out = {"edges": edges // 2, "by_type": {}}
    for t, ds in deg.items():
        if ds:
            out["by_type"][t] = {
                "count": len(ds), "min": min(ds), "max": max(ds),
                "mean": Fraction(sum(ds), len(ds)),
            }
    return out
