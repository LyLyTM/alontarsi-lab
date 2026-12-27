"""Ten exact tables for the Alon--Tarsi lab. Run from the repo root:

    python3 benchmarks/benchmark.py
"""

import os
import sys
from fractions import Fraction

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from alontarsi.model import (  # noqa: E402
    alon_tarsi_number,
    all_graphs_census,
    cancellation,
    chromatic_number,
    complete,
    complete_bipartite,
    cube,
    cycle,
    degeneracy,
    graph_polynomial,
    grid,
    list_census,
    moser_spindle,
    octahedron,
    orientation_coefficients,
    paint_number,
    petersen,
    subdivided,
    subgraph_census,
    triangulated_grid3,
    wheel,
    witness_monomials,
)


def table(title):
    print(f"\n== {title} ==")


def main():
    families = [
        ("C5", cycle(5)), ("C6", cycle(6)), ("K4", complete(4)),
        ("K2,4", complete_bipartite(2, 4)), ("K3,3", complete_bipartite(3, 3)),
        ("K4,4", complete_bipartite(4, 4)), ("W6", wheel(6)),
        ("W7", wheel(7)), ("grid3x3", grid(3, 3)), ("cube", cube()),
        ("octahedron", octahedron()), ("petersen", petersen()),
        ("moser", moser_spindle()),
    ]

    table("1. AT vs chi vs degeneracy vs counting bound ceil(m/n)+1")
    for name, (n, edges) in families:
        print(f"{name:11s} n={n:2d} m={len(edges):2d} "
              f"AT={alon_tarsi_number(n, edges)} chi={chromatic_number(n, edges)} "
              f"degen={degeneracy(n, edges)} "
              f"count>={-(-len(edges) // n) + 1}")

    table("2. Wheels: rim parity decides AT = chi")
    for n in range(5, 11):
        g = wheel(n)
        print(f"W{n} rim={n - 1} AT={alon_tarsi_number(*g)} "
              f"chi={chromatic_number(*g)}")

    table("3. Complete bipartite: AT jumps by counting, chi stays 2")
    for a, b in [(2, 2), (2, 3), (2, 4), (2, 6), (3, 3), (3, 4), (4, 4)]:
        g = complete_bipartite(a, b)
        print(f"K{a},{b} m={len(g[1]):2d} AT={alon_tarsi_number(*g)} chi=2")

    table("4. Orientation identity and cancellation sum|coeff| / 2^m")
    for name, g in families:
        n, edges = g
        s, total = cancellation(n, edges)
        identity = orientation_coefficients(n, edges) == graph_polynomial(n, edges)
        print(f"{name:11s} identity={identity} sum|coef|={s} 2^m={total} "
              f"kept={Fraction(s, total)}")

    table("5. Witness monomials (max exponent = AT-1) vs all monomials")
    for name, g in families:
        poly = graph_polynomial(*g)
        print(f"{name:11s} AT={alon_tarsi_number(*g)} "
              f"witnesses={len(witness_monomials(*g))} monomials={len(poly)} "
              f"max|coef|={max(abs(c) for c in poly.values())}")

    table("6. List-colouring census (palette-bounded): bad / total")
    for name, g, k, palette in [
            ("C5 k=2 pal3", cycle(5), 2, 3),
            ("C6 k=2 pal3", cycle(6), 2, 3),
            ("K2,4 k=2 pal4", complete_bipartite(2, 4), 2, 4),
            ("K3,3 k=2 pal4", complete_bipartite(3, 3), 2, 4),
            ("moser k=3 pal4", moser_spindle(), 3, 4)]:
        bad, total = list_census(*g, k, palette)
        print(f"{name:16s} bad={bad} total={total} share={Fraction(bad, total)}")

    table("7. Paint number (exact game) vs AT vs chi")
    for name, g in [("C5", cycle(5)), ("C6", cycle(6)),
                    ("K2,4", complete_bipartite(2, 4)),
                    ("K3,3", complete_bipartite(3, 3)),
                    ("K4", complete(4)), ("moser", moser_spindle())]:
        print(f"{name:6s} paint={paint_number(*g)} AT={alon_tarsi_number(*g)} "
              f"chi={chromatic_number(*g)}")

    table("8. All labelled graphs: (chi, AT) distribution")
    for n in (5, 6):
        dist = all_graphs_census(n)
        gap1 = sum(c for (chi, at), c in dist.items() if at == chi + 1)
        print(f"n={n} {dict(sorted(dist.items()))} AT=chi+1 count={gap1}")

    table("9. Spanning-subgraph census: AT split by adjacent triangles")
    for name, g in [("grid3x3", grid(3, 3)), ("octahedron", octahedron()),
                    ("W7", wheel(7)), ("W8", wheel(8))]:
        dist, no_adj, adj, violations = subgraph_census(*g)
        print(f"{name:11s} dist={dict(sorted(dist.items()))} "
              f"no-adj={dict(sorted(no_adj.items()))} "
              f"adj={dict(sorted(adj.items()))} mono-violations={violations}")

    table("10. Triangulated 3x3 grid subgraphs + subdivisions")
    dist, no_adj, adj, violations = subgraph_census(*triangulated_grid3())
    print(f"tri-grid3x3 dist={dict(sorted(dist.items()))} "
          f"no-adj={dict(sorted(no_adj.items()))} "
          f"adj={dict(sorted(adj.items()))} mono-violations={violations}")
    for name, g in [("subdiv K4", subdivided(complete(4))),
                    ("subdiv K5", subdivided(complete(5)))]:
        n, edges = g
        print(f"{name:11s} n={n} m={len(edges)} AT={alon_tarsi_number(n, edges)} "
              f"chi={chromatic_number(n, edges)} degen={degeneracy(n, edges)}")


if __name__ == "__main__":
    main()
