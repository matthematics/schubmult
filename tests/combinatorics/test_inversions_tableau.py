from schubmult import Permutation, RCGraph
from schubmult.abc import beta, x
from schubmult.combinatorics.experimental.inversions_tableau import InversionsTableau
from schubmult.combinatorics.wc_graph import WCGraph
from schubmult.symbolic import S, expand
from schubmult.symbolic.common_polys import grothendieck_poly
from schubmult.symbolic.poly.variables import ZeroGeneratingSet


def test_wc_biject():
    for w in Permutation.all_permutations(4):
        tableaux = InversionsTableau.all_set_valued_inversions_tableaux(w)
        graphs = WCGraph.all_wc_graphs(w, 3)
        assert all(t.is_valid for t in tableaux), w
        assert tableaux == {InversionsTableau.from_wc_graph(g) for g in graphs}, w
        assert {t.to_wc_graph(3) for t in tableaux} == graphs, w


def test_wc_roundtrip():
    for w in Permutation.all_permutations(4):
        for graph in WCGraph.all_wc_graphs(w, 3):
            tableau = InversionsTableau.from_wc_graph(graph)
            assert tableau.is_valid, tableau
            assert tableau.perm == w
            assert tableau.to_wc_graph(length=3) == graph


def test_groth_match():
    zz = ZeroGeneratingSet()
    for w in Permutation.all_permutations(4):
        tableaux = InversionsTableau.all_set_valued_inversions_tableaux(w)
        via_it = sum((t.polyvalue(x, beta=beta, prop_beta=True) for t in tableaux), S.Zero)
        direct = grothendieck_poly(w, x, zz, beta)
        assert expand(via_it - direct, deep=True) == S.Zero, w


def test_strict_column_with_unshaded_left_arm():
    w = Permutation([1, 3, 4, 2])
    tableaux = InversionsTableau.all_set_valued_inversions_tableaux(w)
    assert len(tableaux) == 5
    assert InversionsTableau({(2, 4): {1, 2}, (3, 4): {3}}) in tableaux
    assert not InversionsTableau({(2, 4): {2}, (3, 4): {1}}).is_valid
    assert InversionsTableau.all_set_valued_inversions_tableaux(w, max_value=2) == {InversionsTableau({(2, 4): {1}, (3, 4): {2}})}


def test_repeated_descent_labels_the_original_inversion():
    graph = WCGraph([(2,), (3, 2), (3,)])
    tableau = InversionsTableau.from_wc_graph(graph)
    assert tableau[3, 4] == {1, 3}
    assert tableau.reduced_word == (2, 3, 2)
    assert list(tableau.iter_items()) == [((3, 4), 1), ((2, 4), 2), ((2, 3), 2), ((3, 4), 3)]


def test_ordinary_tableau_and_singleton_sets():
    rc = RCGraph([(), (3, 2), (3,)])
    tableau = InversionsTableau.from_rc_graph(rc)
    assert tableau.is_valid
    assert tableau[2, 3] == tableau[2, 4] == 2
    assert tuple(tableau.iter_keys()) == rc.inversions()
    assert tableau.to_rc_graph() == rc
    assert InversionsTableau.from_wc_graph(tableau.to_wc_graph()).to_rc_graph() == rc
    assert not InversionsTableau({(1, 2): 2}).is_valid
    assert not InversionsTableau({(1, 2): 1, (2, 3): 2}).is_valid
