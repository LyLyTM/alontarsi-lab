import unittest
from collections import Counter

from alontarsi.model import (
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
    has_adjacent_triangles,
    list_census,
    moser_spindle,
    octahedron,
    orientation_coefficients,
    paint_number,
    paintable,
    petersen,
    subdivided,
    subgraph_census,
    triangulated_grid3,
    wheel,
    witness_monomials,
)


class TestFamilies(unittest.TestCase):
    def test_cycles(self):
        self.assertEqual(alon_tarsi_number(*cycle(5)), 3)
        self.assertEqual(alon_tarsi_number(*cycle(6)), 2)
        self.assertEqual(alon_tarsi_number(*cycle(7)), 3)
        self.assertEqual(alon_tarsi_number(*cycle(8)), 2)

    def test_complete(self):
        for n in range(2, 7):
            self.assertEqual(alon_tarsi_number(*complete(n)), n)
            self.assertEqual(chromatic_number(*complete(n)), n)

    def test_complete_bipartite(self):
        self.assertEqual(alon_tarsi_number(*complete_bipartite(2, 2)), 2)
        self.assertEqual(alon_tarsi_number(*complete_bipartite(2, 3)), 3)
        self.assertEqual(alon_tarsi_number(*complete_bipartite(2, 4)), 3)
        self.assertEqual(alon_tarsi_number(*complete_bipartite(3, 3)), 3)
        self.assertEqual(alon_tarsi_number(*complete_bipartite(4, 4)), 3)
        # m = 25 > 2n = 20 forces AT >= 4 by counting; AT = 4 exactly.
        self.assertEqual(alon_tarsi_number(*complete_bipartite(5, 5)), 4)
        for a, b in [(2, 4), (3, 3), (5, 5)]:
            self.assertEqual(chromatic_number(*complete_bipartite(a, b)), 2)

    def test_wheels_parity(self):
        # Rim odd (n even): AT = chi = 4. Rim even: AT = chi = 3.
        self.assertEqual(alon_tarsi_number(*wheel(6)), 4)
        self.assertEqual(alon_tarsi_number(*wheel(8)), 4)
        self.assertEqual(alon_tarsi_number(*wheel(7)), 3)
        self.assertEqual(alon_tarsi_number(*wheel(9)), 3)

    def test_named_graphs(self):
        self.assertEqual(alon_tarsi_number(*petersen()), 3)
        self.assertEqual(alon_tarsi_number(*octahedron()), 3)
        self.assertEqual(alon_tarsi_number(*cube()), 3)
        self.assertEqual(alon_tarsi_number(*grid(3, 3)), 3)
        self.assertEqual(chromatic_number(*grid(3, 3)), 2)

    def test_moser_spindle(self):
        n, edges = moser_spindle()
        # Each rhombus diagonal creates two triangles sharing that
        # diagonal: the spindle DOES have adjacent triangles.
        self.assertTrue(has_adjacent_triangles(n, edges))
        self.assertEqual(alon_tarsi_number(n, edges), 4)
        self.assertEqual(chromatic_number(n, edges), 4)
        self.assertEqual(degeneracy(n, edges), 3)

    def test_subdivided_complete(self):
        self.assertEqual(alon_tarsi_number(*subdivided(complete(4))), 3)
        self.assertEqual(alon_tarsi_number(*subdivided(complete(5))), 3)

    def test_empty_and_single_edge(self):
        self.assertEqual(alon_tarsi_number(4, []), 1)
        self.assertEqual(alon_tarsi_number(2, [(0, 1)]), 2)


class TestPolynomial(unittest.TestCase):
    def test_orientation_identity(self):
        for graph in [cycle(5), complete_bipartite(3, 3), moser_spindle(),
                      octahedron(), wheel(7)]:
            n, edges = graph
            self.assertEqual(orientation_coefficients(n, edges),
                             graph_polynomial(n, edges))

    def test_bipartite_no_cancellation(self):
        # Sign of a monomial is forced by the bipartition, so nothing
        # cancels: sum |coeff| = 2^m exactly.
        for graph in [cycle(6), complete_bipartite(3, 3), cube(), grid(3, 3)]:
            s, total = cancellation(*graph)
            self.assertEqual(s, total)

    def test_cancellation_values(self):
        self.assertEqual(cancellation(*complete(4)), (24, 64))
        self.assertEqual(cancellation(*moser_spindle()), (672, 2048))
        self.assertEqual(cancellation(*octahedron()), (1008, 4096))
        self.assertEqual(cancellation(*cycle(5)), (30, 32))

    def test_octahedron_unique_witness(self):
        # Exactly one monomial has all exponents < 3.
        self.assertEqual(len(witness_monomials(*octahedron())), 1)

    def test_complete_coefficients_pm_one(self):
        poly = graph_polynomial(*complete(5))
        self.assertEqual(len(poly), 120)
        self.assertTrue(all(abs(c) == 1 for c in poly.values()))


class TestColouringGames(unittest.TestCase):
    def test_list_census_bad_assignments(self):
        self.assertEqual(list_census(*cycle(5), 2, 3), (3, 243))
        self.assertEqual(list_census(*cycle(6), 2, 3), (0, 729))
        self.assertEqual(list_census(*complete_bipartite(2, 4), 2, 4),
                         (144, 46656))
        self.assertEqual(list_census(*complete_bipartite(3, 3), 2, 4),
                         (576, 46656))
        # Moser spindle is not 3-choosable: 4 bad assignments already
        # with lists drawn from a 4-colour palette.
        self.assertEqual(list_census(*moser_spindle(), 3, 4), (4, 16384))

    def test_paint_number_matches_at(self):
        for graph in [cycle(5), cycle(6), complete_bipartite(2, 4),
                      complete_bipartite(3, 3), complete(4)]:
            n, edges = graph
            self.assertEqual(paint_number(n, edges),
                             alon_tarsi_number(n, edges))

    def test_paintable_thresholds(self):
        self.assertFalse(paintable(*cycle(5), 2))
        self.assertTrue(paintable(*cycle(5), 3))
        self.assertFalse(paintable(*moser_spindle(), 3))
        self.assertTrue(paintable(*moser_spindle(), 4))


class TestCensus(unittest.TestCase):
    def test_all_graphs_n5(self):
        dist = all_graphs_census(5)
        self.assertEqual(dist, Counter({(1, 1): 1, (2, 2): 365, (2, 3): 10,
                                        (3, 3): 582, (4, 4): 65, (5, 5): 1}))

    def test_subgraph_census_grid(self):
        dist, no_adj, adj, violations = subgraph_census(*grid(3, 3))
        self.assertEqual(dist, Counter({1: 1, 2: 3934, 3: 161}))
        self.assertEqual(adj, Counter())
        self.assertEqual(violations, 0)

    def test_subgraph_census_octahedron(self):
        dist, no_adj, adj, violations = subgraph_census(*octahedron())
        self.assertEqual(dist, Counter({1: 1, 2: 1449, 3: 2646}))
        # Every subgraph with adjacent triangles has AT exactly 3,
        # yet AT = 3 also occurs 1725 times without adjacent triangles.
        self.assertEqual(adj, Counter({3: 921}))
        self.assertEqual(no_adj[3], 1725)
        self.assertEqual(violations, 0)

    def test_subgraph_census_wheel8(self):
        dist, no_adj, adj, violations = subgraph_census(*wheel(8))
        # AT = 4 for exactly one spanning subgraph: the wheel itself,
        # which has adjacent triangles; all no-adjacent-triangle
        # subgraphs have AT <= 3.
        self.assertEqual(dist, Counter({1: 1, 2: 6658, 3: 9724, 4: 1}))
        self.assertNotIn(4, no_adj)
        self.assertEqual(adj[4], 1)
        self.assertEqual(violations, 0)

    def test_adjacent_triangles_triangulated_grid(self):
        n, edges = triangulated_grid3()
        self.assertTrue(has_adjacent_triangles(n, edges))
        self.assertEqual(alon_tarsi_number(n, edges), 3)


if __name__ == "__main__":
    unittest.main()
