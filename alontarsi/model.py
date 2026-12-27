"""Exact small-scale model of the Alon--Tarsi number of a graph.

The graph polynomial of ``G`` is ``P_G = prod_{(u,v) in E} (x_u - x_v)``.
The Alon--Tarsi number ``AT(G)`` is the least positive integer ``k`` such
that ``P_G`` has a monomial with nonzero coefficient in which every
exponent is less than ``k``.  By the Combinatorial Nullstellenssatz,
``AT(G) <= k`` implies ``G`` is ``k``-choosable (and ``k``-paintable).

Everything here is exact integer arithmetic with the standard library
only: the polynomial is expanded as a dict mapping exponent tuples to
integer coefficients, list colouring is decided by backtracking, and
the paintability game is solved by exact minimax with memoisation.
"""

from collections import Counter
from functools import lru_cache
from itertools import combinations, product


# ---------------------------------------------------------------- graphs
# A graph is (n, edges) with vertices 0..n-1 and edges (u, v), u < v.

def cycle(n):
    return n, [(i, (i + 1) % n) if i + 1 < n else (0, n - 1) for i in range(n)]


def complete(n):
    return n, list(combinations(range(n), 2))


def complete_bipartite(a, b):
    return a + b, [(i, a + j) for i in range(a) for j in range(b)]


def wheel(n):
    """Rim cycle on 0..n-2 plus hub n-1."""
    rim = [(i, i + 1) for i in range(n - 2)] + [(0, n - 2)]
    return n, rim + [(i, n - 1) for i in range(n - 1)]


def grid(rows, cols):
    edges = []
    for i in range(rows):
        for j in range(cols):
            if j + 1 < cols:
                edges.append((i * cols + j, i * cols + j + 1))
            if i + 1 < rows:
                edges.append((i * cols + j, (i + 1) * cols + j))
    return rows * cols, edges


def triangulated_grid3():
    """3x3 grid with one diagonal per cell: planar, adjacent triangles."""
    n, edges = grid(3, 3)
    return n, edges + [(0, 4), (1, 5), (3, 7), (4, 8)]


def petersen():
    outer = [(0, 1), (1, 2), (2, 3), (3, 4), (0, 4)]
    inner = [(5, 7), (7, 9), (6, 9), (6, 8), (5, 8)]  # 5-point star
    spokes = [(i, 5 + i) for i in range(5)]
    return 10, outer + inner + spokes


def octahedron():
    return 6, [(i, j) for i, j in combinations(range(6), 2) if j != i + 3]


def cube():
    return 8, [(i, j) for i, j in combinations(range(8), 2)
               if bin(i ^ j).count("1") == 1]


def moser_spindle():
    """Triangle-free, 4-chromatic, planar: two rhombi sharing a vertex."""
    return 7, [(0, 1), (1, 3), (2, 3), (0, 2), (1, 2),
               (0, 4), (4, 6), (5, 6), (0, 5), (4, 5), (3, 6)]


def subdivided(graph):
    """Subdivide every edge once."""
    n, edges = graph
    out, nxt = [], n
    for u, v in edges:
        out += [(u, nxt), (nxt, v)]
        nxt += 1
    return nxt, out


# ------------------------------------------------------- graph polynomial

def graph_polynomial(n, edges):
    """Expand prod (x_u - x_v) as {exponent tuple: integer coefficient}."""
    poly = {tuple([0] * n): 1}
    for u, v in edges:
        nxt = {}
        for exp, coeff in poly.items():
            e = list(exp)
            e[u] += 1
            e = tuple(e)
            nxt[e] = nxt.get(e, 0) + coeff
            e = list(exp)
            e[v] += 1
            e = tuple(e)
            nxt[e] = nxt.get(e, 0) - coeff
        poly = {e: c for e, c in nxt.items() if c}
    return poly


def alon_tarsi_number(n, edges):
    """AT(G): least k with a nonzero monomial of all exponents < k."""
    if not edges:
        return 1
    poly = graph_polynomial(n, edges)
    return min(max(exp) for exp in poly) + 1


def witness_monomials(n, edges):
    """Monomials attaining the AT bound: max exponent == AT(G) - 1."""
    poly = graph_polynomial(n, edges)
    cap = min(max(exp) for exp in poly)
    return {e: c for e, c in poly.items() if max(e) == cap}


def orientation_coefficients(n, edges):
    """Coefficient of x^d as (#even - #odd) orientations with outdegree d.

    Each edge (u, v), u < v, contributes +x_u (orient u->v) or -x_v
    (orient v->u); the sign of an orientation is (-1) to the number of
    edges oriented against the reference direction u->v.
    """
    coeffs = Counter()
    for mask in range(1 << len(edges)):
        out = [0] * n
        sign = 1
        for i, (u, v) in enumerate(edges):
            if mask >> i & 1:
                out[v] += 1
                sign = -sign
            else:
                out[u] += 1
        coeffs[tuple(out)] += sign
    return {e: c for e, c in coeffs.items() if c}


def cancellation(n, edges):
    """(sum |coeff|, 2^m): how much of the expansion cancels out."""
    poly = graph_polynomial(n, edges)
    return sum(abs(c) for c in poly.values()), 2 ** len(edges)


# ------------------------------------------------------------ colourings

def adjacency(n, edges):
    adj = [set() for _ in range(n)]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    return adj


def chromatic_number(n, edges):
    adj = adjacency(n, edges)
    order = sorted(range(n), key=lambda x: -len(adj[x]))
    for k in range(1, n + 1):
        colour = [-1] * n

        def bt(i):
            if i == n:
                return True
            v = order[i]
            used = {colour[u] for u in adj[v] if colour[u] >= 0}
            for c in range(k):
                if c not in used:
                    colour[v] = c
                    if bt(i + 1):
                        return True
                    colour[v] = -1
            return False

        if bt(0):
            return k
    return n


def degeneracy(n, edges):
    adj = adjacency(n, edges)
    alive = set(range(n))
    result = 0
    while alive:
        v = min(alive, key=lambda x: len(adj[x] & alive))
        result = max(result, len(adj[v] & alive))
        alive.remove(v)
    return result


def list_colourable(n, edges, lists):
    adj = adjacency(n, edges)
    order = sorted(range(n), key=lambda x: -len(adj[x]))
    colour = [None] * n

    def bt(i):
        if i == n:
            return True
        v = order[i]
        used = {colour[u] for u in adj[v] if colour[u] is not None}
        for c in lists[v]:
            if c not in used:
                colour[v] = c
                if bt(i + 1):
                    return True
                colour[v] = None
        return False

    return bt(0)


def list_census(n, edges, k, palette):
    """(bad, total) list assignments of k-subsets of a palette.

    Palette-bounded: a bad assignment is a genuine certificate that the
    graph is not k-choosable; zero bad is evidence, not a proof, unless
    the palette is known to suffice.
    """
    subsets = list(combinations(range(palette), k))
    bad = total = 0
    for lists in product(subsets, repeat=n):
        total += 1
        if not list_colourable(n, edges, lists):
            bad += 1
    return bad, total


def paintable(n, edges, k):
    """Exact k-paintability game: Lister vs Painter, k tokens per vertex.

    Each round Lister presents a nonempty set S of uncoloured vertices;
    Painter colours an independent subset of S; vertices in S left
    uncoloured lose a token, and a vertex running out of tokens
    uncoloured loses the game for Painter.
    """
    adj = [0] * n
    for u, v in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u

    @lru_cache(maxsize=None)
    def independent_subsets(s_mask):
        verts = [v for v in range(n) if s_mask >> v & 1]
        out = []
        for mask in range(1 << len(verts)):
            chosen = [verts[i] for i in range(len(verts)) if mask >> i & 1]
            if all(not (adj[a] >> b & 1) for a, b in combinations(chosen, 2)):
                out.append(sum(1 << v for v in chosen))
        return tuple(out)

    @lru_cache(maxsize=None)
    def painter_wins(state):
        # state[v] = -1 coloured, else tokens remaining (>= 1)
        uncoloured = [v for v in range(n) if state[v] >= 0]
        if not uncoloured:
            return True
        for smask in range(1, 1 << len(uncoloured)):
            presented = sum(1 << uncoloured[i]
                            for i in range(len(uncoloured)) if smask >> i & 1)
            answered = False
            for chosen in independent_subsets(presented):
                nxt = list(state)
                dead = False
                for v in uncoloured:
                    if presented >> v & 1:
                        if chosen >> v & 1:
                            nxt[v] = -1
                        else:
                            nxt[v] -= 1
                            if nxt[v] == 0:
                                dead = True
                if not dead and painter_wins(tuple(nxt)):
                    answered = True
                    break
            if not answered:
                return False
        return True

    return painter_wins(tuple([k] * n))


def paint_number(n, edges, cap=6):
    for k in range(1, cap + 1):
        if paintable(n, edges, k):
            return k
    return None


# ---------------------------------------------------------------- census

def triangles(n, edges):
    edge_set = {tuple(sorted(e)) for e in edges}
    return [(a, b, c) for a, b, c in combinations(range(n), 3)
            if (a, b) in edge_set and (a, c) in edge_set
            and (b, c) in edge_set]


def has_adjacent_triangles(n, edges):
    tris = triangles(n, edges)
    return any(len(set(t1) & set(t2)) == 2
               for t1, t2 in combinations(tris, 2))


def subgraph_census(n, edges):
    """AT distribution over all spanning subgraphs, split by whether
    two triangles share an edge; also counts monotonicity violations
    (adding an edge must never decrease AT in this census)."""
    dist, no_adj, adj = Counter(), Counter(), Counter()
    at_by_mask = {}
    for mask in range(1 << len(edges)):
        sub = [edges[i] for i in range(len(edges)) if mask >> i & 1]
        a = alon_tarsi_number(n, sub)
        at_by_mask[mask] = a
        dist[a] += 1
        (adj if has_adjacent_triangles(n, sub) else no_adj)[a] += 1
    violations = sum(
        1 for mask, a in at_by_mask.items() for i in range(len(edges))
        if not mask >> i & 1 and at_by_mask[mask | 1 << i] < a)
    return dist, no_adj, adj, violations


def all_graphs_census(n):
    """(chi, AT) distribution over all labelled graphs on n vertices."""
    pairs = list(combinations(range(n), 2))
    dist = Counter()
    for mask in range(1 << len(pairs)):
        edges = [pairs[i] for i in range(len(pairs)) if mask >> i & 1]
        dist[(chromatic_number(n, edges), alon_tarsi_number(n, edges))] += 1
    return dist
