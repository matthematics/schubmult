"""`RCGraph`: reduced (pipe-dream-like) compatible graphs, the central combinatorial model for
Schubert polynomials in this package.

An RC graph is a tuple of rows, row ``i`` (0-indexed) a strictly decreasing tuple of column
labels ``>= i + 1``; reading the rows top-to-bottom, right-to-left within a row, gives a reduced
word for the graph's permutation (``perm``). RC graphs support the crystal structure
(`CrystalGraph`), the KOH/Monk product (`product`), conversions to `PipeDream`/`WCGraph`, and
the squash decomposition used to peel a Grassmannian factor off a general RC graph
(``squash_decomp``/``left_squash``, via `AntiRCGraph`).
"""

from __future__ import annotations

from collections.abc import Sequence
from functools import cache, cached_property
from typing import TYPE_CHECKING

import schubmult.utils.schub_lib as schub_lib
from schubmult.combinatorics.permutation import Permutation, uncode
from schubmult.rings.free_algebra import ASx, FreeAlgebra, FreeAlgebraElement, WordBasis
from schubmult.rings.schubert.nil_hecke import NilHeckeRing
from schubmult.symbolic import Expr, S, prod

if TYPE_CHECKING:
    pass

from schubmult.utils.logging import get_logger, init_logging
from schubmult.utils.perm_utils import add_perm_dict, find_reduced_fail, is_reduced

from .crystal_graph import CrystalGraph
from .nilplactic import NilPlactic
from .plactic import Plactic
from .wc_graph import WCGraph

init_logging(debug=False)
logger = get_logger(__name__)


def _is_row_root(row: int, root: tuple[int, int]) -> bool:
    return row is None or (root[0] <= row and root[1] > row)


FA = FreeAlgebra(WordBasis)


def debug_print(*args: object, debug: bool = False) -> None:  # pragma: no cover
    if debug:
        print(*args)


class RCGraph(WCGraph, CrystalGraph):
    """A reduced compatible graph: a tuple of rows (row ``i`` a strictly decreasing tuple of
    column labels ``>= i + 1``) whose concatenated reading order gives a reduced word for `perm`.
    Construct via the ``WCGraph``/tuple-of-rows constructor, ``RCGraph.principal_rc(perm, n)``, or
    ``RCGraph.all_rc_graphs(perm, n)``.
    """

    @property
    def is_elem_sym(self):
        """Whether ``perm`` is the identity or a single elementary-symmetric-type permutation
        (one descent, code entries all 0 or 1).
        """
        return self.perm.inv == 0 or (len(self.perm.descents()) == 1 and set(self.perm.trimcode).issubset({0, 1}))

    def left_squash(self, other_rc):
        """Squash product with ``other_rc`` stacked to the left (via `AntiRCGraph.squash_product`)."""
        from .anti_rc_graph import AntiRCGraph

        assert len(other_rc) == len(self), "Left squash only defined for RC graphs of the same number of rows"

        a_other = AntiRCGraph.from_rc_graph(other_rc)
        a_self = AntiRCGraph.from_rc_graph(self)

        anti_result = a_other.squash_product(a_self)
        result = anti_result.to_rc_graph()
        return result

    @cache
    def squash_decomp(self):
        """Decompose an n-row RC graph into a pair of n-row RC graph in S_n and an n-grass."""
        from schubmult.combinatorics.crystal_graph import CrystalGraphTensor

        n = len(self)
        rc = self
        grass_descent = n

        hw, raise_seq = rc.to_highest_weight()
        perm = self.perm
        _perm_grass, perm_base = perm.coset_decomp(*(list(range(grass_descent)) + list(range(grass_descent + 1, len(perm)))))

        def decomp_hw():
            stack = [hw]
            seen = set()
            maxes = {hw}
            while stack:
                working_rc = stack.pop()
                new_set = {rcc for rcc in working_rc.right_zero_act() if len(rcc) < len(perm) + n and len(rcc.perm.trimcode) == len(working_rc.perm.trimcode) + 1 and perm_base.bruhat_leq(rcc.perm)}
                working_set = new_set.difference(seen)
                if working_set:
                    max_code = max([len(rcc.perm.trimcode) for rcc in working_set.union(maxes)])
                    maxes = {rcc for rcc in working_set.union(maxes) if len(rcc.perm.trimcode) == max_code}
                stack.extend(working_set)
                seen.update(working_set)
                # print(f"Stack size: {len(stack)}, seen size: {len(seen)}, maxes size: {len(maxes)}")
            min_perm_inv = 0
            the_rc = None
            for rc_max in maxes:
                _grass, base = rc_max.perm.coset_decomp(*(list(range(grass_descent)) + list(range(grass_descent + 1, len(perm)))))
                if the_rc is None:
                    the_rc = rc_max
                    min_perm_inv = base.inv
                elif base.inv < min_perm_inv:
                    the_rc = rc_max
                    min_perm_inv = base.inv
            lower_rc = RCGraph([tuple([a for a in row if a < grass_descent]) for row in tuple(rc_max)]).normalize()
            upper_rc = RCGraph([tuple([a for a in row if a >= grass_descent]) for row in tuple(rc_max)]).resize(len(rc_max))

            upper_rc = upper_rc.vertical_cut(grass_descent)[0]
            return lower_rc, upper_rc

        base_hw, grass = decomp_hw()
        tensor = CrystalGraphTensor(base_hw, grass).reverse_raise_seq(raise_seq)
        return tensor.factors

    def left_squash_decomp(self):
        """Decompose an n-row RC graph into a pair of n-row RC graph in S_n and an n-grass (left variant of ``squash_decomp``)."""
        from schubmult.combinatorics.crystal_graph import CrystalGraphTensor

        from .anti_rc_graph import AntiRCGraph

        n = len(self)

        # hw, raise_seq = self.to_highest_weight()
        if len(self.perm) - 1 < n:
            return self, RCGraph([()]).resize(n)
        hw, raise_seq = self.to_highest_weight()

        def decomp_hw():
            stack = {hw}
            seen = set()
            while stack:
                working_rc = next(iter(stack))
                stack.remove(working_rc)
                if working_rc in seen:
                    continue
                # if len(working_rc) > n + working_rc.inv:
                if len(working_rc) > n + len(self.perm) - 1:
                    continue
                if len(working_rc) < n:
                    # print("What")
                    # print(working_rc)
                    # print(n)
                    raise ValueError("RC graph has too few rows to be decomposed")
                seen.add(working_rc)
                min_cos, residue = working_rc.perm.coset_decomp(*list(range(1, n)))
                # residue = Permutation([residue[i - n] for i in range(n, len(residue))])
                if residue.inv == 0 and len(min_cos.descents()) <= 1:
                    min_cos_ret = AntiRCGraph.from_rc_graph(working_rc).vertical_cut(working_rc.rows - n)[1].to_rc_graph()
                    if min_cos_ret.perm.inv == 0 or min_cos_ret.perm.descents() == {n - 1}:
                        return RCGraph([()]).resize(n), AntiRCGraph.from_rc_graph(working_rc).vertical_cut(working_rc.rows - n)[1].to_rc_graph()
                if min_cos.inv == 0 and len(residue) <= n:
                    return hw, RCGraph([()]).resize(n)
                if len(residue) <= n and len(min_cos.descents()) <= 1 and all(min_cos[i] == i + 1 for i in range(n)):
                    ret_rc = RCGraph([tuple([a for a in row if a < n]) for row in working_rc]).resize(n)
                    grass_rc = RCGraph([()]).resize(len(working_rc))
                    for row, col in [working_rc.left_to_right_inversion_coords(i) for i in range(working_rc.perm.inv)]:
                        if not ret_rc.has_element(row, col):
                            grass_rc = grass_rc.toggle_ref_at(row, col)
                    # print("The gasga")
                    # print(grass_rc)
                    grass_rc = grass_rc.vertical_cut(n)[0]
                    assert len(grass_rc.perm.trimcode) <= len(grass_rc), f"Failed to get grass RC of correct size for {self}, got {grass_rc}"
                    assert ret_rc.left_squash(grass_rc) == hw, f"Failed to reconstruct {self} from {ret_rc} and {grass_rc}"
                    if grass_rc.inv == 0 or grass_rc.perm.descents() == {n - 1}:
                        if len(ret_rc.perm) <= n:
                            return ret_rc, grass_rc
                stack.update(working_rc.right_zero_act())
            raise ValueError(f"Failed to find squash decomposition for {self}")

        base_hw, grass = decomp_hw()
        tensor = CrystalGraphTensor(base_hw, grass).reverse_raise_seq(raise_seq)
        return tuple(reversed(tensor.factors))

    @property
    def is_full_grass(self):
        """Whether ``perm`` is the identity or Grassmannian with descent at the last row."""
        return self.perm.inv == 0 or self.perm.descents() == {len(self) - 1}

    @property
    def args(self) -> tuple:
        """Return args for sympy compatibility - prevents traversal into tuple contents."""
        return ()

    def _sympyrepr(self, printer=None) -> str:
        rows = list(self)
        if printer is None:
            return f"RCGraph({rows!r})"
        return f"RCGraph({printer._print(rows)})"

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, RCGraph):
            return NotImplemented
        return tuple(self) == tuple(other)


    def loc_of_inversion(self, a, b):
        """``(row, col)`` where the left-to-right inversion ``(a, b)`` sits, via a lookup over all inversions."""
        lookup = {self.left_to_right_inversion(i): self.left_to_right_inversion_coords(i) for i in range(self.perm.inv)}
        return lookup[(a, b)]

    def index_of_inversion(self, a, b):
        """Position in `perm_word` of the left-to-right inversion ``(a, b)``, or ``-1`` if absent."""
        lookup = {self.left_to_right_inversion(i): i for i in range(self.perm.inv)}
        return lookup.get((a, b), -1)

    def as_reduced_compatible(self):
        """Return ``(perm_word, compatible_sequence)`` where the sequence entry is each letter's row."""
        word = self.perm_word
        seq = tuple([self.left_to_right_inversion_coords(i)[0] for i in range(self.perm.inv)])
        return word, seq

    def little_bump_desc(self):
        """Bump the RC graph at its last descent by one (normalizing first if the graph is too short)."""
        if self.perm.inv == 0:
            return self
        last_desc = max(self.perm.descents()) + 1
        if len(self) > last_desc:
            return self
        if len(self) < last_desc:
            rc = self.normalize()
            return rc.little_bump_desc()
        rc, row = self.exchange_property(last_desc, return_row=True)
        rc = rc.toggle_ref_at(last_desc, 1)
        return rc.pieri_insert(last_desc - 1, [row]).toggle_ref_at(last_desc, 1)

    def inversions(self):
        """All left-to-right inversion roots, in reading order."""
        return tuple([self.left_to_right_inversion(i) for i in range(self.perm.inv)])

    @property
    def vex(self):
        """A vexillary representative in the same crystal component, obtained by iteratively
        extending/zeroing rows until ``perm`` avoids the pattern ``2143``.
        """
        if self.perm.inv == 0:
            return self
        prm = self.perm
        trc = [*prm.trimcode]
        while trc[0] == 0:
            trc.pop(0)

        newlen = len(trc)
        oldlen = len(self.perm.trimcode)
        selfrc = self.to_highest_weight()[0]
        selfrc = selfrc.shiftup(2 * newlen - oldlen).normalize()

        vex_rc = selfrc
        assert vex_rc.perm.inv == self.perm.inv
        while not vex_rc.perm.is_vexillary:
            if len(vex_rc[-1]) == 0:
                vex_rc = vex_rc.zero_out_last_row()
            else:
                vex_rc = vex_rc.resize(len(vex_rc) + 1)
                if len(vex_rc.perm.trimcode) < len(vex_rc):
                    vex_rc = RCGraph(vex_rc.shiftup(len(vex_rc) - len(vex_rc.perm.trimcode)))
                vex_rc = vex_rc.zero_out_last_row()
        mindesc = min([min(row, default=1000) - row_num for row_num, row in enumerate(vex_rc)])
        if mindesc > 1:
            vex_rc = RCGraph(vex_rc.shiftup(1 - mindesc)).normalize()
        return vex_rc

    def hw_tab_rep(self):
        """``(highest_weight_rc, tableau)`` where ``tableau`` is the Yamanouchi tableau of the highest
        weight's shape, reverse-raised back to ``self``.
        """
        from schubmult import Plactic

        hw, raise_seq = self.to_highest_weight()
        shape = [a for a in hw.length_vector if a != 0]
        tab = Plactic.yamanouchi(shape)
        return hw, tab.reverse_raise_seq(raise_seq)

    def hw_grass_rep(self):
        """``(highest_weight_rc, grass)`` pairing the highest weight element with `grass`."""
        return self.to_highest_weight()[0], self.grass

    def all_chute_moves(self):
        """All valid chute moves ``(start, end)`` available on this RC graph (see `ChuteMoveElement`)."""
        chute_moves = set()
        rc = self
        for row_num in range(len(self), 0, -1):
            for col in range(1, self.cols + 1):
                if not rc.has_element(row_num, col):
                    a, b = rc.right_root_at(row_num, col)
                    if b < a:
                        continue
                    if rc.perm[a - 1] > rc.perm[b - 1]:
                        end = (row_num, col)
                        row, poncho = rc.loc_of_inversion(a, b)
                        if row == row_num - 1:
                            chute_moves.add(((row_num - 1, poncho), end))
        return chute_moves

    def chute_lower(self, row_num):
        """Apply a chute move lowering the marked element from ``row_num`` into ``row_num - 1``, or ``None`` if invalid."""
        rc = self
        row_num = row_num + 1
        if row_num > len(self):
            return None
        for col in range(len(self.perm) + len(self), 0, -1):
            if not rc.has_element(row_num, col):
                a, b = rc.right_root_at(row_num, col)
                if b < a:
                    continue
                if rc.perm[a - 1] > rc.perm[b - 1]:
                    end = (row_num, col)
                    row, poncho = rc.loc_of_inversion(a, b)
                    if row == row_num - 1:
                        # chute_moves.add(((row_num - 1, poncho), end))
                        ret = rc.toggle_ref_at(row_num - 1, poncho)
                        ret = ret.toggle_ref_at(*end)
                        return ret
        return None

    def chute_raise(self, row_num):
        """Apply a chute move raising the marked element from ``row_num`` into ``row_num + 1``, or ``None`` if invalid."""
        rc = self
        if row_num >= len(self):
            return None
        for col in range(len(self.perm) + len(self), 0, -1):
            if not rc.has_element(row_num, col):
                a, b = rc.right_root_at(row_num, col)
                if a < b:
                    continue
                if rc.perm[b - 1] > rc.perm[a - 1]:
                    end = (row_num, col)
                    row, poncho = rc.loc_of_inversion(b, a)
                    if row == row_num + 1:
                        # chute_moves.add(((row_num - 1, poncho), end))
                        ret = rc.toggle_ref_at(row_num + 1, poncho)
                        ret = ret.toggle_ref_at(*end)
                        return ret
        return None

    def to_top_rc(self):
        """Push every element as far up (chute-raise) as possible; returns ``(rc, raise_seq)``."""
        rc = self
        found = True
        raise_seq = []
        while found:
            found = False
            for i in range(1, len(rc)):
                new_rc = rc.chute_raise(i)
                if new_rc is not None:
                    rc = new_rc
                    raise_seq.append(i)
                    found = True
                    break
        return rc, tuple(raise_seq)

    def to_bottom_rc(self):
        """Push every element as far down (chute-lower) as possible; returns ``(rc, raise_seq)``."""
        rc = self
        found = True
        raise_seq = []
        while found:
            found = False
            for i in range(len(rc) - 1, 0, -1):
                new_rc = rc.chute_lower(i)
                if new_rc is not None:
                    rc = new_rc
                    raise_seq.append(i)
                    found = True
                    break
        return rc, tuple(raise_seq)

    def all_inverse_chute_moves(self):
        """All valid inverse chute moves ``(start, end)`` (the reverse direction of ``all_chute_moves``)."""
        chute_moves = set()
        rc = self
        for row_num in range(1, len(self)):
            for col in range(len(self.perm) + len(self), 0, -1):
                if not rc.has_element(row_num, col):
                    a, b = rc.right_root_at(row_num, col)
                    if a < b:
                        continue
                    end = (row_num, col)
                    row, poncho = rc.loc_of_inversion(b, a)
                    if row == row_num + 1:
                        chute_moves.add(((row_num + 1, poncho), end))
        return chute_moves

    def to_lowest_weight_demaz(self):
        """Lowest-weight element reached from ``self``'s highest weight by repeated Demazure lowering; ``(rc, raise_seq)``."""
        rc = self.to_highest_weight()[0]
        raise_seq = []
        is_any = True
        while is_any:
            is_any = False
            for i in range(len(self) - 1, 0, -1):
                rc2_new = rc.lowering_operator(i)
                if rc2_new is not None:
                    rc = rc2_new
                    raise_seq.append(i)
                    is_any = True
                    break
        return rc, tuple(raise_seq)

    def extract_demazure_atom(self):
        """
        Extract the Demazure atom associated with this RC graph.

        The Demazure atom is indexed by the right key of the weight tableau,
        computed using the Willis algorithm with Earliest Weakly Increasing Subsequences (EWIS).

        It consists of all RC graphs with the same permutation and length whose
        weight tableaux have the same right key.

        Returns a list of RC graphs forming the Demazure atom.
        """
        # Compute the right key using the Willis algorithm
        weight_tab = self.weight_tableau
        right_key = self._compute_right_key(weight_tab)

        # Get all RC graphs with the same permutation and length
        all_graphs = RCGraph.all_rc_graphs(self.perm, len(self))

        # Filter to those with the same right key
        atom = [rc for rc in all_graphs if self._compute_right_key(rc.weight_tableau) == right_key]

        return atom

    @staticmethod
    def _compute_right_key(tableau):
        """
        Compute the right key of a semistandard Young tableau using the Willis algorithm.
        Based on: "A Direct Way to Find the Right Key of a Semistandard Young Tableau"
        by Matthew J. Willis (arXiv:1110.6184)
        """
        # Extract tableau data
        grid = tableau._grid
        rows, cols = grid.shape
        shape = []
        for j in range(cols):
            col_len = 0
            for i in range(rows):
                if grid[i, j] is not None and grid[i, j] != 0:
                    col_len = i + 1
            if col_len > 0:
                shape.append(col_len)

        if len(shape) == 0:
            return ()

        # Initialize result as empty tableau of same shape
        result = [[] for _ in range(len(shape))]

        # Process each column
        remaining_tab = tableau
        for col_idx in range(len(shape)):
            # Extract bottom entries from remaining columns (left to right)
            bottom_entries = []
            col_positions = []
            for j in range(col_idx, len(shape)):
                for i in range(rows - 1, -1, -1):
                    if remaining_tab._grid[i, j] is not None and remaining_tab._grid[i, j] != 0:
                        bottom_entries.append(remaining_tab._grid[i, j])
                        col_positions.append((i, j))
                        break

            if not bottom_entries:
                break

            # Compute EWIS repeatedly
            marked_positions = set()
            while bottom_entries:
                # Find EWIS
                ewis_indices = []
                last_val = None
                for idx, val in enumerate(bottom_entries):
                    if last_val is None or val >= last_val:
                        ewis_indices.append(idx)
                        last_val = val

                if not ewis_indices:
                    break

                # Record last member of this EWIS
                last_ewis_idx = ewis_indices[-1]
                result[col_idx].append(bottom_entries[last_ewis_idx])

                # Mark these positions for removal
                for idx in ewis_indices:
                    marked_positions.add(col_positions[idx])

                # Remove marked entries and rebuild
                new_bottom_entries = []
                new_col_positions = []
                for idx, (val, pos) in enumerate(zip(bottom_entries, col_positions)):
                    if pos not in marked_positions:
                        new_bottom_entries.append(val)
                        new_col_positions.append(pos)

                bottom_entries = new_bottom_entries
                col_positions = new_col_positions

        # Return as tuple of tuples (comparable and hashable)
        return tuple(tuple(col) for col in result)

    @staticmethod
    def raise_seq_word(raise_seq):
        """Collapse consecutive repeated entries out of a raising sequence."""
        last_elem = None
        wrd = []
        for i in raise_seq:
            if last_elem is not None:
                if last_elem == i:
                    continue
            last_elem = i
            wrd.append(last_elem)
        return wrd

    @property
    def grass(self):
        """The Grassmannian RC graph with the same weight as ``self``'s highest weight, reverse-raised back to ``self``."""
        hw, raise_seq = self.to_highest_weight()
        the_weight = [*hw.length_vector]
        while len(the_weight) > len(self.perm.trimcode) and the_weight[-1] == 0:
            the_weight.pop()
        code = list(reversed(the_weight))
        perm = uncode(code)
        top_rc = next(iter(RCGraph.all_rc_graphs(perm, len(self), weight=(*the_weight, *([0] * (len(self) - len(the_weight)))))))
        return top_rc.reverse_raise_seq(raise_seq)

    def transition(self):
        """One step of the Lascoux-Schutzenberger transition: exchange at the last descent and zero out
        rows past ``perm``'s trimcode length.
        """
        if len(self) == 0:
            return self
        if len(self[-1]) == 0:
            return self.zero_out_last_row()
        the_rc = self.exchange_property(len(self.perm.trimcode))
        if len(the_rc.perm.trimcode) <= len(the_rc):
            return the_rc
        the_rc = the_rc.normalize()
        while len(the_rc.perm.trimcode) > len(self.perm.trimcode):
            the_rc = the_rc.zero_out_last_row()
        return the_rc

    def little_bump(self, i=None, j=None):
        """Bump the reduced word at the inversion ``(i, j)`` (default: the last-descent inversion) up by
        one letter, repeatedly re-reducing until valid; the permutation is unchanged.
        """
        if i is not None or j is not None:
            assert i is not None
            assert j is not None
        else:
            i = len(self.perm.trimcode)
            j = len(self.perm.trimcode) + 1
        index_list = [ii for ii in range(len(self.perm_word)) if self.left_to_right_inversion(ii) == (i, j)]
        if len(index_list) == 0:
            raise ValueError("RC graph has no such inversion")
        index = index_list[0]
        word, seq = self.as_reduced_compatible()
        word = [*word]
        # m is index
        while True:
            word[index] = word[index] + 1
            if is_reduced(word):
                break
            index = find_reduced_fail(word, index)
        assert Permutation.ref_product(*word).inv == self.perm.inv
        return RCGraph.from_reduced_compatible(word, seq)

    def little_bump_down(self, i, j):
        """Dual of ``little_bump``: bump the letter at inversion ``(i, j)`` down instead of up."""
        index_list = [ii for ii in range(len(self.perm_word)) if self.left_to_right_inversion(ii) == (i, j)]
        if len(index_list) == 0:
            raise ValueError("RC graph has no such inversion")
        index = index_list[0]
        word, seq = self.as_reduced_compatible()
        word = [*word]
        # m is index
        while True:
            if word[index] == 1:
                word[index] = word[index] + 1
            else:
                word[index] = word[index] - 1
            if is_reduced(word):
                break
            index = find_reduced_fail(word, index)
        return RCGraph.from_reduced_compatible(word, seq)

    @classmethod
    def from_reduced_compatible(cls, word, seq, length=None):
        """Build an RC graph from a reduced word and its compatible sequence (row assignment per letter)."""
        rows = []
        for elem, row in zip(word, seq):
            while row > len(rows):
                rows += [[]]
            rows[-1] += [elem]
        ret = cls([tuple(row) for row in rows])
        if length is None:
            return ret.normalize()
        return ret.resize(length)

    @classmethod
    def from_wc_graph(cls, wc_graph: WCGraph) -> RCGraph:
        """Reduce a `WCGraph` down to an `RCGraph` by canceling matching positive/negative inversion pairs."""
        working = cls(wc_graph)
        changed = True
        while changed:
            changed = False
            for index in range(len(working.perm_word) - 1, -1, -1):
                a, b = working.left_to_right_inversion(index)
                if b < a:
                    matching_positive = (b, a)
                    delete_index = None
                    for index2 in range(index + 1, len(working.perm_word)):
                        if working.left_to_right_inversion(index2) == matching_positive:
                            delete_index = index2
                            break
                    if delete_index is None:
                        continue
                    row, col = working.left_to_right_inversion_coords(delete_index)
                    working = working.toggle_ref_at(row, col)
                    changed = True
                    break
        return working

    @cached_property
    def crystal_weight(self):
        """Alias for ``length_vector``."""
        return self.length_vector

    # UNIQUE
    def tableau_decomp(self) -> tuple[NilPlactic, Plactic]:
        """Split ``self`` into a tuple of RC graphs, one per column of descents (vertical cuts at each descent)."""
        descs = self.perm.descents()
        if len(descs) == 0:
            return (self,)
        dscs = sorted([d + 1 for d in descs], reverse=True)

        tup = (self,)
        for d in dscs:
            tup = (*tup[0].vertical_cut(d), *tup[1:])

        return tup[:-1]

    @cached_property
    def sorted_length_vector(self):
        """``length_vector`` sorted into weakly decreasing order."""
        return tuple(sorted(self.length_vector, reverse=True))

    @classmethod
    @cache
    def _extremal_weight(cls, hw_rc):
        """Weight of the extremal (properly-sortable, minimal-partial-sum) element of ``hw_rc``'s full crystal."""
        import numpy as np
        properly_sortable = [rc for rc in hw_rc.full_crystal if rc.sorted_length_vector == hw_rc.length_vector]
        min_vec = min([(i, np.cumsum(properly_sortable[i].length_vector).tolist()) for i in range(len(properly_sortable))], key=lambda x: x[1])[0]
        return properly_sortable[min_vec].length_vector

    @property
    def extremal_weight(self):
        """The extremal weight of ``self``'s crystal component (via ``_extremal_weight``)."""
        return RCGraph._extremal_weight(self.to_highest_weight()[0])

    @property
    def forest_invariant(self):
        """The forest (indexed by ``omega_invariant``) attached to ``self`` under omega-insertion."""
        return self.omega_invariant[0]

    @property
    @cache
    def omega_invariant(self):
        """Omega-insertion of the reversed ``perm_word`` (P-symbol data used for forest/K-theoretic invariants)."""
        from schubmult.combinatorics.indexed_forests import omega_insertion, word_to_pair_labeled

        word = list(reversed(self.perm_word))

        return omega_insertion(word_to_pair_labeled(word))

    def w0_automorphism(self, n=None):
        """Conjugate the reduced word by ``w0`` on ``n`` letters (or the minimal ``n`` fitting ``self``),
        producing the RC graph for ``w0 * perm * w0`` on the same crystal-compatible footing.
        """
        # from ..rings.combinatorial.eg_plactic_ring import EGPlacticRing
        if n is None:
            n = max(len(self), len(self.perm))
        # assert n>=len(self.perm)
        # r = EGPlacticRing()
        # elem = r.from_rc_graph(self)
        # key = next(iter(elem.keys()))

        # water = tuple([n + 1 - a for a in key[1].row_word])
        # fast = max(water)
        # trans_key = NilPlactic().ed_insert(*tuple(([n + fast - a for a in key[0][0].row_word])))
        # trans_plac = Plactic().rs_insert(*water)
        # new_elem = r((trans_key,key[0][1]), trans_plac)
        # return next(iter(new_elem.to_rc_graph_ring_element())).vertical_cut(n)[0]
        perm_word, compat_seq = self.as_reduced_compatible()
        new_perm_word = [n - a for a in perm_word]
        compat_seq = tuple(reversed([n - a for a in compat_seq]))
        exceed = max([a - b for a, b in zip(compat_seq, new_perm_word)], default=0)
        new_perm_word = [a + exceed for a in new_perm_word]
        return RCGraph.from_reduced_compatible(new_perm_word, compat_seq).resize(n + exceed)

    def antiaut(self):
        """Convert to `AntiRCGraph` (the anti-orientation view)."""
        from .anti_rc_graph import AntiRCGraph

        return AntiRCGraph.from_rc_graph(self)

    @cached_property
    def forest_weight(self):
        """``forest_invariant``'s composition, padded to ``len(self)`` (see `schubmult.combinatorics.indexed_forests`)."""
        from schubmult.utils.tuple_utils import pad_tuple

        return pad_tuple(self.forest_invariant.forest.code, len(self))

    @property
    def is_extremal(self) -> bool:
        """Whether ``self`` is the (unique) extremal element of its Demazure crystal weight class:
        weakly decreasing length vector matching the highest weight, minimal among ties by sorting-permutation length.
        """
        if sorted(self.length_vector, reverse=True) != self.to_highest_weight()[0].length_vector:
            return False
        sorting_perm_self = Permutation.sorting_perm(self.length_vector, reverse=True)
        for rc_lw in RCGraph.all_rc_graphs(self.perm, len(self)):
            if rc_lw == self:
                continue
            if rc_lw.to_highest_weight()[0] != self.to_highest_weight()[0]:
                continue
            if sorted(rc_lw.length_vector, reverse=True) != rc_lw.to_highest_weight()[0].length_vector:
                continue
            sorting_perm_other = Permutation.sorting_perm(rc_lw.length_vector, reverse=True)
            if sorting_perm_self.inv < sorting_perm_other.inv:
                return False
        return True
        # lw_perm = self.lowest_weight_perm()
        # word = lw_perm.code_word
        # working_rc = self
        # for letter in word:
        #     found = False
        #     last_working_rc = working_rc
        #     working_rc = working_rc.raising_operator(letter)
        #     while working_rc is not None:
        #         found = True
        #         last_working_rc = working_rc
        #         working_rc = working_rc.raising_operator(letter)
        #     if not found:
        #         return False
        #     working_rc = last_working_rc
        # #return self.is_lowest_weight and len(RCGraph.raise_seq_word(self.to_highest_weight()[1])) == self.lowest_weight_perm().inv
        # return True

    @property
    def demazure_weight(self) -> tuple[int, ...]:
        """Weight of the distinguished Demazure extremal element."""
        return self.extremal_weight

    @property
    def is_rc(self) -> bool:
        """Whether every entry of row ``i`` (0-indexed) is ``>= i + 1`` (the basic RC graph shape constraint)."""
        for i, row in enumerate(self):
            for a in row:
                if a < i + 1:
                    return False
        return True

    @property
    def is_valid(self) -> bool:
        """Whether ``perm_word`` is reduced for ``perm`` and every entry respects the row-shape constraint."""
        if self.perm.inv != len(self.perm_word):
            return False
        if any(r <= index for index, row in enumerate(self) for r in row):
            return False

        # if len(self.perm.trimcode) > len(self):
        #     return False
        return True

    def shiftup(self, shift: int = 1, check_valid=True) -> RCGraph:
        """Add ``shift`` to every entry of every row."""
        rc = self
        # if len(self) < len(self.perm.trimcode) + shift:
        #     rc = rc.extend(len(self.perm.trimcode) + shift - len(self))

        ret = RCGraph([tuple([a + shift for a in rrow]) for rrow in rc])
        if check_valid:
            assert ret.is_valid
        return ret

    @cache
    def right_root_at(self, i: int, j: int) -> tuple[int, int]:
        """The positive root at grid position ``(i, j)``, transported to the right by the remaining word."""
        if i <= 0 or j <= 0:
            raise IndexError("i and j must be positive")
        if len(self.perm_word) > 0:
            index = self.bisect_left_coords_index(i, j)
            if index < len(self.perm_word):
                if self.left_to_right_inversion_coords(index) == (i, j):
                    return self.perm.right_root_at(index, word=self.perm_word)
                word_piece = list(self.perm_word[index:])
            else:
                word_piece = []
            refl = ~Permutation.ref_product(*word_piece)
            result = refl.act_root(i + j - 1, i + j)

        else:
            result = (i + j - 1, i + j)
        return result

    @cache
    def left_root_at(self, i: int, j: int) -> tuple[int, int] | None:
        """The positive root at grid position ``(i, j)``, transported by everything to its left/above."""
        start_root = (i + j - 1, i + j)
        for j2 in range(j + 1, self.cols):
            if self[i - 1, j2 - 1]:
                start_root = Permutation.ref_product(self[i - 1, j2 - 1]).act_root(*start_root)
        for i2 in range(i - 1, 0, -1):
            for j2 in range(1, self.cols + 1):
                if self[i2 - 1, j2 - 1]:
                    start_root = Permutation.ref_product(self[i2 - 1, j2 - 1]).act_root(*start_root)
        return start_root

    @cache
    def inversion_label(self, i: int, j: int) -> int:
        """Row where the inversion ``(i+1, j+1)`` is crossed (its \"label\" in the weak/Lehmer order sense)."""
        if i >= j:
            raise ValueError("i must be less than j")
        if self.perm[i] < self.perm[j]:
            raise ValueError("Not an inversion")
        for index in range(len(self.perm_word)):
            if self.left_to_right_inversion(index) == (i + 1, j + 1):
                return self.left_to_right_inversion_coords(index)[0]
        raise ValueError("Could not find inversion")

    @cache
    def lehmer_label(self, i: int, j: int) -> int:
        """Rank of ``inversion_label(i, j)`` among the inversion labels of the roots ``(i', j)``, ``i' <= i``."""
        value = self.inversion_label(i, j)
        numeros = set(range(1, value + 1))
        for ip in range(i):
            try:
                numeros.remove(self.inversion_label(ip, j))
            except ValueError:
                pass
            except KeyError:
                pass
        return len(numeros)

    def __new__(cls, *args):
        # Normalize RCGraph([]) to the true empty (zero-row) RC graph.
        if len(args) == 1:
            try:
                if len(args[0]) == 0:
                    args = ()
            except TypeError:
                pass
        new_args = tuple(tuple(arg) for arg in args)
        return RCGraph.__xnew_cached__(cls, *new_args)

    @staticmethod
    @cache
    def __xnew_cached__(_class, *args):
        return RCGraph.__xnew__(_class, *args)

    @staticmethod
    def __xnew__(_class, *args):
        return tuple.__new__(_class, *args)

    def __init__(self, *args: object) -> None:
        pass

    def _rebuild(self, rows=()) -> RCGraph:
        """Construct a fresh instance of this RC graph's concrete type from the given row data.

        All in-class reconstructions (extend, normalize, transpose helpers, raising/lowering
        operators, products, etc.) route through this hook so subclasses that need extra
        construction state only have to override this one method.
        """
        return type(self)(rows)

    @cached_property
    def perm_word(self) -> tuple[int, ...]:
        """Concatenation of the rows, top to bottom: a reduced word for ``perm``."""
        ret = []
        for row in self:
            ret = [*ret, *row]
        return tuple(ret)

    @property
    def reduced_word(self) -> tuple[int, ...]:
        """Alias for ``perm_word``."""
        return self.perm_word

    def is_dom_perm_yamanouchi(self, dom_perm: Permutation, perm: Permutation) -> bool:
        """Whether ``self`` (assumed to have permutation ``dom_perm``) matches the highest weight of the
        Demazure-crystal tensor factor for the ``dom_perm``-part of the product ``S_self.perm * S_dom_perm``
        landing on ``perm``, via matching P/weight tableaux against the principal RC graphs.

        Not implemented: the original body (kept below) relied on ``NilPlactic.exists_ed_tableau_equiv``
        and ``Plactic.exists_ss_tableau_equiv``, which do not exist, and on `edelman_greene`.
        """
        raise NotImplementedError("is_dom_perm_yamanouchi depends on tableau-equivalence tests that were never written")
        # from schubmult.rings.schubert.schubert_ring import Sx
        #
        # if (Sx(self.perm) * Sx(dom_perm)).get(perm, 0) == 0:
        #     return False
        # length = max(len(perm.trimcode), len(dom_perm.trimcode))
        # rc = RCGraph.principal_rc(perm, length)
        # dom_rc = RCGraph.principal_rc(dom_perm, length)
        # weight = tuple([rc.length_vector[i] - dom_rc.length_vector[i] for i in range(len(rc))])
        # if self.length_vector != weight:
        #     return False
        # outer_shape = rc.p_tableau.shape
        # inner_shape = dom_rc.p_tableau.shape
        # if NilPlactic.exists_ed_tableau_equiv(rc.p_tableau, inner_shape, outer_shape) and Plactic.exists_ss_tableau_equiv(rc.weight_tableau, inner_shape, outer_shape):
        #     return True  # should match highest weight of tensor
        # return False

    @property
    def shape(self) -> tuple[int, ...]:
        """Row lengths of the Edelman-Greene P-tableau (``p_tableau``)."""
        P = self.edelman_greene()[0]
        return tuple(len(P[i]) for i in range(len(P)))

    # product = Demazure crystal to Demazure crystal
    # transpose is weight preserving

    def __invert__(self) -> RCGraph:
        """RC graph for ``~perm``, transposed via toggling every marked cell to its mirror position."""
        new_rc = RCGraph([()] * self.cols)
        for i in range(1, self.rows + 1):
            for j in range(1, self.cols + 1):
                if self.has_element(i, j):
                    new_rc = new_rc.toggle_ref_at(j, i)
        return new_rc

    def normalize(self) -> RCGraph:
        """Resize to ``perm.max_descent`` rows (drop or extend trailing empty rows to the canonical length)."""
        return self.resize(self.perm.max_descent)

    def resize(self, new_length: int) -> RCGraph:
        """Truncate (via ``rowrange``) or extend to exactly ``new_length`` rows."""
        if new_length < len(self):
            return self.rowrange(0, new_length)
        return self.extend(new_length - len(self))

    def edelman_greene(self) -> tuple[NilPlactic, Plactic]:
        """Edelman-Greene correspondence: insert the inversions (in reverse reading order) to build the
        ``(P, Q)`` pair of a nilCoxeter tableau and a plactic recording tableau.

        Not implemented: the original body (kept below) calls ``NilPlactic.ed_insert_rsk`` with the
        four-argument signature of the private ``_ed_insert_rsk``, so it always raised ``TypeError``.
        ``p_tableau``, ``q_tableau`` and ``shape`` depend on it.  See the experimental
        `schubmult.combinatorics.experimental.root_tableau.RootTableau.from_rc_graph`
        for the tableau data of an RC graph.
        """
        raise NotImplementedError(
            "edelman_greene was never wired to a working insertion; "
            "see experimental schubmult.combinatorics.experimental.root_tableau.RootTableau.from_rc_graph",
        )
        # word1, word2 = (), ()
        # index = 0
        # for index, (row, col) in enumerate(list(reversed([self.left_to_right_inversion_coords(i) for i in range(self.perm.inv)]))):
        #     to_insert = row + col - 1
        #     word1, word2 = NilPlactic.ed_insert_rsk(word1, word2, to_insert, len(self) - row + 1)
        #     index += 1
        # P = word1
        # Q = word2
        #
        # # reg._rc_graph = self
        # return (NilPlactic(P), Plactic(Q))

    def __mul__(self, other: object) -> object:
        """Multiply as elements of the `RCGraphRing` (delegates to that ring's product for `RCGraph` operands)."""
        if isinstance(other, RCGraph):
            from schubmult.rings.combinatorial.rc_graph_ring import RCGraphRing

            ring = RCGraphRing()
            return ring(self) * ring(other)
        if hasattr(other, "ring"):
            ring = other.ring
            return ring(self) * other
        return NotImplemented

    def asdtype(self, cls: type) -> object:
        """Convert to the combinatorial-ring element type ``cls`` (via ``cls.dtype().ring.from_rc_graph``)."""
        return cls.dtype().ring.from_rc_graph(self)

    def as_nil_hecke(self, x: object, y: object | None = None) -> object:
        """Represent as a `NilHeckeRing` element: ``polyvalue(x, y) * R(perm)``."""
        R = NilHeckeRing(x)
        return self.polyvalue(x, y) * R(self.perm)

    @cache
    def has_element(self, i: int, j: int) -> bool:
        """Whether row ``i`` (1-indexed) contains the reflection at column ``j`` (i.e. label ``i + j - 1``)."""
        return i <= len(self) and i + j - 1 in self[i - 1]

    @cached_property
    def length_vector(self) -> tuple[int]:
        """Row lengths (the crystal weight vector)."""
        return tuple([len(row) for row in self])

    @cache
    def lehmer_partial_leq(self, other: RCGraph) -> bool:
        """Whether every root's `lehmer_label` in ``self`` is ``<=`` the corresponding label in ``other``."""
        try:
            for i in range(self.perm.inv):
                a, b = self.perm.right_root_at(i)
                if self.lehmer_label(a - 1, b - 1) > other.lehmer_label(a - 1, b - 1):
                    return False
        except ValueError:
            return False
        return True

    def rowrange(self, start: int, end: int | None = None) -> RCGraph:
        """Rows ``[start, end)`` as a fresh RC graph, entries shifted down by ``start``."""
        if not end:
            end = len(self)
        if start == end:
            return self._rebuild(())
        return self._rebuild([tuple([a - start for a in row]) for row in self[start:end]])

    def polyvalue(self, x: Sequence[Expr], y: Sequence[Expr] | None = None, *, beta: Expr = None, prop_beta: bool = False, crystal: bool = False) -> Expr:
        """Monomial (``y=None``), double (``y`` given), or beta-deformed Grothendieck contribution of this RC graph.

        With ``crystal=True``, sums ``polyvalue`` over the whole crystal component instead of just ``self``.
        """
        ret = S.One
        if crystal:
            ret = S.Zero
            for rc in self.full_crystal:
                ret += rc.polyvalue(x, y=y, crystal=False)
            return ret
        if beta is None:
            for i, row in enumerate(self):
                if y is None:
                    ret *= x[i + 1] ** len(row)
                else:
                    ret *= prod([x[i + 1] - y[row[j] - i] for j in range(len(row))])
        if beta is not None:
            for i, row in enumerate(self):
                if y is None:
                    ret *= x[i + 1] ** len(row)
                else:
                    ret *= prod([x[i + 1] + y[row[j] - i] + beta * x[i + 1] * y[row[j] - i] for j in range(len(row))])
            if prop_beta:
                ret *= beta ** (len(self.perm_word) - self.hecke_perm.inv)
            else:
                ret *= beta ** (len(self.perm_word))
        return ret

    _graph_cache: dict[tuple[Permutation, int], set[RCGraph]] = {}  # noqa: RUF012
    _unreduced_graph_cache: dict[tuple[Permutation, int], set[RCGraph]] = {}  # noqa: RUF012

    _cache_by_weight: dict[tuple[Permutation, tuple[int, ...]], set[RCGraph]] = {}  # noqa: RUF012

    @classmethod
    def random_rc_graph(cls, perm: Permutation, length: int = -1) -> RCGraph:  # pragma: no cover
        """A uniformly random RC graph for ``perm`` with the given number of rows."""
        import random

        return random.choice(list(RCGraph.all_rc_graphs(perm, length)))

    @classmethod
    def all_rcs_with_word(cls, perm: Permutation, word: tuple[int, ...]) -> set[RCGraph]:
        """All RC graphs for ``perm`` whose ``perm_word`` equals ``word`` exactly."""
        return {rc for rc in RCGraph.all_rc_graphs(perm) if rc.perm_word == word}

    @classmethod
    def all_unreduced_rc_graphs(cls, perm: Permutation, length: int) -> set[RCGraph]:
        raise NotImplementedError("This method is not implemented. Use all_rc_graphs instead.")
        # import itertools

        # if (perm, length) in cls._unreduced_graph_cache:
        #     return cls._unreduced_graph_cache[(perm, length)]
        # if perm.inv == 0:
        #     cls._unreduced_graph_cache[(perm, length)] = {cls([()] * length if length > 0 else [])}
        #     return cls._unreduced_graph_cache[(perm, length)]
        # ret = set()

        # pm = perm
        # L = schub_lib.pull_out_var(1, pm)
        # for _, new_perm in L:
        #     if length == 1 and new_perm.inv != 0:
        #         continue
        #     new_row = [new_perm[i] for i in range(max(len(pm), len(new_perm))) if new_perm[i] == pm[i + 1]]
        #     new_row.sort(reverse=True)
        #     oldset = cls.all_unreduced_rc_graphs(new_perm, length=length - 1)

        #     for old_rc in oldset:
        #         nrc = cls([tuple(new_row), *[tuple([row[i] + 1 for i in range(len(row))]) for row in old_rc]])
        #         assert nrc.perm == perm
        #         assert len(nrc) == length, f"{nrc=}, {length=}, {old_rc=}, {new_row=}"
        #         ret.add(nrc)
        # cls._graph_cache[(perm, length)] = ret
        # return ret

    @classmethod
    def all_rc_graphs(cls, perm: Permutation, length: int = -1, weight: tuple[int, ...] | None = None, *, check_length=False) -> set[RCGraph]:
        """All RC graphs for ``perm`` with ``length`` rows (default: ``len(perm.trimcode)``), optionally
        restricted to a given ``weight`` (row-length vector). Recursively built via ``pull_out_var``
        on the top variable; results are cached by ``(perm, length)`` / ``(perm, weight)``.
        """
        if check_length and length > 0 and length < len(perm.trimcode):
            raise ValueError(f"Length must be at least the last descent of the permutation, permutation has {len(perm.trimcode)} rows and {perm=}, got {length=}")
        if length < 0:
            length = len(perm.trimcode)
        if weight and len(weight) != length:
            raise ValueError("Weight must have length equal to the number of rows")
        if weight:
            if (perm, tuple(weight)) in cls._cache_by_weight:
                return cls._cache_by_weight[(perm, tuple(weight))]
        elif (perm, length) in cls._graph_cache:
            return cls._graph_cache[(perm, length)]
        if perm.inv == 0:
            cls._graph_cache[(perm, length)] = {cls([()] * length if length > 0 else [])}
            return cls._graph_cache[(perm, length)]
        ret = set()
        pm = perm
        L = schub_lib.pull_out_var(1, pm)
        for _, new_perm in L:
            if length == 1 and new_perm.inv != 0:
                continue
            new_row = [new_perm[i] for i in range(max(len(pm), len(new_perm))) if new_perm[i] == pm[i + 1]]
            if weight and len(new_row) != weight[0]:
                continue
            new_row.sort(reverse=True)
            if weight is not None:
                oldset = cls.all_rc_graphs(new_perm, length=length - 1, weight=weight[1:])
            else:
                oldset = cls.all_rc_graphs(new_perm, length=length - 1)

            for old_rc in oldset:
                nrc = cls([tuple(new_row), *[tuple([row[i] + 1 for i in range(len(row))]) for row in old_rc]])
                assert nrc.perm == perm
                assert len(nrc) == length, f"{nrc=}, {length=}, {old_rc=}, {new_row=}"
                try:
                    if weight:
                        assert nrc.length_vector == tuple(weight)
                except AssertionError:
                    continue
                ret.add(nrc)
        if weight:
            cls._cache_by_weight[(perm, tuple(weight))] = ret
        else:
            cls._graph_cache[(perm, length)] = ret
        return ret

    @classmethod
    def count_rc_graphs(cls, perm: Permutation, length: int = -1) -> int:
        """Number of RC graphs of ``perm`` with ``length`` rows (default: all of them, equal to the sum
        of the coefficients of the Schubert polynomial), by the same ``pull_out_var`` recursion as
        `all_rc_graphs` but summing counts instead of building graphs; memoized on ``(perm, length)``.
        """
        perm = Permutation(perm)
        if length < 0:
            length = len(perm.trimcode)
        return cls._count_rc_graphs(perm, length)

    @staticmethod
    @cache
    def _count_rc_graphs(perm: Permutation, length: int) -> int:
        if perm.inv == 0:
            return 1
        if length <= 0 or len(perm.trimcode) > length:
            return 0
        return sum(RCGraph._count_rc_graphs(new_perm, length - 1) for _, new_perm in schub_lib.pull_out_var(1, perm))

    def extend(self, extra_rows: int) -> RCGraph:
        """Append ``extra_rows`` empty rows at the bottom."""
        return self._rebuild([*self, *tuple([()] * extra_rows)])

    def prepend(self, extra_rows: int) -> RCGraph:
        """Insert ``extra_rows`` empty rows at the top (shifting existing entries up accordingly)."""
        return self._rebuild([*tuple([()] * extra_rows), *self.shiftup(extra_rows)])

    def _pieri_insert_row(self, row, descent, dict_by_a, dict_by_b, num_times, start_index=-1, backwards=True, reflection_rows=None, target_row=None, left=False):
        """Insert ``num_times`` new crossings into ``row``, tracking root pairings in ``dict_by_a``/``dict_by_b``
        so `_pieri_rectify` can restore validity afterward; core worker of `pieri_insert`.
        """
        working_rc = self
        if descent is not None and row > descent:
            raise ValueError("All rows must be less than or equal to descent")

        i = start_index
        new_reflections = []  # Track reflections added in THIS call

        if i == -1:
            if backwards or (not backwards and left):
                i = 0
            else:
                i = max(self[row - 1], default=0) + descent + 5
        num_done = 0
        flag = True
        attempts_without_progress = 0
        last_num_done = -1
        max_attempts = 100
        while num_done < num_times:
            if num_done == last_num_done:
                attempts_without_progress += 1
            last_num_done = num_done
            if attempts_without_progress > max_attempts:
                raise ValueError(
                    f"Pieri insertion made no progress after {max_attempts} attempts ({row=}, {descent=}, {num_times=}, {left=}, {backwards=})",
                )
            if i <= 1 and (not backwards or (backwards and left)):
                i = working_rc.cols + descent + 5
            if not backwards or (backwards and left):
                i -= 1
            else:
                i += 1
            flag = False

            if not working_rc.has_element(row, i):
                if left:
                    a, b = working_rc.left_root_at(row, i)
                else:
                    a, b = working_rc.right_root_at(row, i)
                if a < b:
                    flag = False
                    if _is_row_root(descent, (a, b)) and b not in dict_by_b:
                        working_rc = working_rc.toggle_ref_at(row, i)
                        dict_by_a[a] = dict_by_a.get(a, set())
                        dict_by_a[a].add(b)
                        dict_by_b[b] = a
                        if reflection_rows is not None and target_row is not None:
                            reflection_rows[(a, b)] = target_row
                            new_reflections.append((a, b))
                        flag = True
                    elif a in dict_by_b and b > descent and b not in dict_by_b:
                        working_rc = working_rc.toggle_ref_at(row, i)
                        dict_by_a[dict_by_b[a]].add(b)
                        dict_by_b[b] = dict_by_b[a]
                        if reflection_rows is not None and target_row is not None:
                            reflection_rows[(dict_by_b[a], b)] = target_row
                            new_reflections.append((dict_by_b[a], b))
                        flag = True
                    elif descent is None:
                        working_rc = working_rc.toggle_ref_at(row, i)
                        flag = True
                if flag:
                    num_done += 1
                    attempts_without_progress = 0
                if not left and row > 1 and not working_rc.is_valid:
                    working_rc = working_rc._pieri_rectify(row - 1, descent, dict_by_a, dict_by_b, backwards=backwards, reflection_rows=reflection_rows, left=left)  # minus one?
                if left and row < len(working_rc) and not working_rc.is_valid:
                    working_rc = working_rc._pieri_rectify(row + 1, descent, dict_by_a, dict_by_b, backwards=backwards, reflection_rows=reflection_rows, left=left)
        return working_rc, new_reflections

    def _pieri_rectify(self, row_below, descent, dict_by_a, dict_by_b, backwards=True, reflection_rows=None, target_row=None, left=False):
        """Undo invalid crossings introduced by `_pieri_insert_row` by canceling paired roots row by row,
        walking away from the insertion row until ``is_valid`` holds again.
        """
        working_rc = self
        if working_rc.is_valid:
            return working_rc
        if row_below == 0 and not left:
            assert working_rc.is_valid, f"{working_rc=}, {dict_by_a=}, {dict_by_b=}"
            return working_rc
        if left and row_below > len(working_rc):
            if working_rc.is_valid:
                return working_rc
            raise ValueError(f"Left pieri rectify exhausted rows without reaching validity ({row_below=}, {len(working_rc)=})")
        extra = descent if descent is not None else 0
        the_range = range(1, working_rc.cols + extra + 5)
        if left:
            the_range = reversed(the_range)
        for j in the_range:
            flag = False
            if working_rc.is_valid:
                return working_rc

            if working_rc.has_element(row_below, j):
                if left:
                    a, b = working_rc.left_root_at(row_below, j)
                else:
                    a, b = working_rc.right_root_at(row_below, j)

                top, bottom = max(a, b), min(a, b)

                if a < b:
                    continue

                if bottom in dict_by_a and top in dict_by_a[bottom]:
                    new_rc = working_rc.toggle_ref_at(row_below, j)
                    dict_by_a[bottom].remove(top)
                    if len(dict_by_a[bottom]) == 0:
                        del dict_by_a[bottom]
                    del dict_by_b[top]
                    working_rc = new_rc
                    flag = True

                elif bottom in dict_by_b and top in dict_by_b and dict_by_b[top] == dict_by_b[bottom]:
                    new_rc = working_rc.toggle_ref_at(row_below, j)
                    dict_by_a[dict_by_b[bottom]].remove(top)

                    if len(dict_by_a[dict_by_b[top]]) == 0:
                        del dict_by_a[dict_by_b[top]]
                    del dict_by_b[top]
                    flag = True
                    working_rc = new_rc
                elif descent is None:
                    working_rc = working_rc.toggle_ref_at(row_below, j)
                    flag = True
                else:
                    raise ValueError(f"Could not rectify at {(row_below, j)} with root {(a, b)}")
                if flag:
                    working_rc, _ = working_rc._pieri_insert_row(
                        row_below,
                        descent,
                        dict_by_a,
                        dict_by_b,
                        num_times=1,
                        backwards=backwards,
                        reflection_rows=reflection_rows,
                        target_row=target_row,
                        left=left,
                    )
        if left:
            return working_rc._pieri_rectify(row_below + 1, descent, dict_by_a, dict_by_b, backwards=backwards, reflection_rows=reflection_rows, target_row=target_row, left=left)
        return working_rc._pieri_rectify(row_below - 1, descent, dict_by_a, dict_by_b, backwards=backwards, reflection_rows=reflection_rows, target_row=target_row, left=left)

    # VERIFY
    def pieri_insert(self, descent, rows, return_reflections=False, backwards=True, left=False):
        """Insert one crossing per entry of ``rows`` (grouped by row) at the given ``descent``, rectifying
        as needed to stay a valid RC graph; the Pieri-rule building block used by `zero_out_last_row`,
        `pull_out_row`, and related transition-formula operations.
        """
        dict_by_a = {}
        dict_by_b = {}
        reflection_rows = {}  # Track which row each reflection was added to
        # row is descent
        # inserting times

        working_rc = self._rebuild([*self])
        if len(rows) == 0:
            if return_reflections:
                return working_rc, ()
            return self
        rows_grouping = {}

        for r in rows:
            rows_grouping[r] = rows_grouping.get(r, 0) + 1
        if max(rows) > len(working_rc):
            working_rc = working_rc.extend(max(rows) - len(working_rc))
        rows = sorted(rows, reverse=not left)
        reflections = []
        for row in sorted(rows_grouping.keys(), reverse=not left):
            num_times = rows_grouping[row]
            last_working_rc = working_rc
            working_rc, new_reflections = working_rc._pieri_insert_row(row, descent, dict_by_a, dict_by_b, num_times, backwards=backwards, reflection_rows=reflection_rows, target_row=row, left=left)
            reflections += new_reflections
            if (not left and row > 1) and not working_rc.is_valid:
                working_rc = working_rc._pieri_rectify(row - 1, descent, dict_by_a, dict_by_b, backwards=backwards, reflection_rows=reflection_rows, target_row=row, left=left)  # minus one?
            elif (left and row < len(working_rc)) and not working_rc.is_valid:
                working_rc = working_rc._pieri_rectify(row + 1, descent, dict_by_a, dict_by_b, backwards=backwards, reflection_rows=reflection_rows, target_row=row, left=left)
            try:
                assert len(working_rc[row - 1]) == len(last_working_rc[row - 1]) + num_times
            except AssertionError:
                raise
        if return_reflections:
            # Build list of (row, reflection) pairs
            return working_rc, tuple(reflections)
        return working_rc

    @property
    def weight(self) -> tuple[int, ...]:
        """Flat weight sequence: row index (1-indexed) repeated once per crossing in that row."""
        wt = []
        for i, row in enumerate(self):
            wt.extend([i + 1] * len(row))
        return tuple(wt)

    @cached_property
    def perm(self) -> Permutation:
        """The permutation induced by this RC graph: the reduced product of its reflections."""
        perm = Permutation([])
        for row in self:
            for p in row:
                perm = perm.swap(p - 1, p)
        return perm

    @property
    def hecke_perm(self) -> Permutation:
        """The 0-Hecke (Demazure) product of the reflections, allowing non-length-additive steps."""
        perm = Permutation([])
        for row in self:
            for p in row:
                if perm[p - 1] < perm[p]:
                    perm = perm.swap(p - 1, p)
        return perm

    @classmethod
    def multiply_reps(cls, drep1, drep2):
        """Multiply two dicts of ``{tuple-of-RCGraph: coeff}`` representations by squash-producting their
        factors in size order, returning an `RCGraphRing` element.
        """
        from schubmult import RCGraphRing

        r = RCGraphRing()
        ret = r.zero
        for rep1, coeff1 in drep1.items():
            for rep2, coeff2 in drep2.items():
                rc = cls([()])
                rep1_list = list(reversed(rep1))
                rep2_list = list(reversed(rep2))
                while len(rep1_list) > 0 or len(rep2_list) > 0:
                    if len(rep1_list) == 0:
                        to_use = rep2_list.pop()
                        rc = rc.resize(len(to_use)).squash_product(to_use)
                    elif len(rep2_list) == 0:
                        to_use = rep1_list.pop()
                        rc = rc.resize(len(to_use)).squash_product(to_use)
                    else:
                        if len(rep1_list[-1]) <= len(rep2_list[-1]):
                            to_use = rep1_list.pop()
                            rc = rc.resize(len(to_use)).squash_product(to_use)
                        else:
                            to_use = rep2_list.pop()
                            rc = rc.resize(len(to_use)).squash_product(to_use)
                ret += coeff1 * coeff2 * r(rc)
        return ret

    @cached_property
    def cem_rep(self):
        """``self``'s coefficient in the complete-elementary-monomial (CEM) basis expansion of its own permutation."""
        if len(self) == 0:
            return {(): 1}
        bas = RCGraph.in_CEM_basis(self.perm, len(self), tuple((~(self.perm.strict_mul_dominant(len(self)))).trimcode))
        # print(bas)
        return bas[self]

    @cache
    def custom_cem_rep(self, partition):
        """Like ``cem_rep``, but expanding against an explicit dominant ``partition`` rather than the inferred one."""
        length = max(len(partition), partition[0])
        if length is None:
            length = len(self.perm)
        if len(self) == 0:
            return {(): 1}
        bas = RCGraph.in_CEM_basis(self.perm, length - 1, tuple(partition))
        # print(bas)
        return bas[self.resize(length - 1)]

    @cache
    def sem_rep(self, length=None):
        """``custom_cem_rep`` specialized to the staircase partition ``w0(length).trimcode``."""
        if length is None:
            length = len(self.perm)
        if len(self) == 0:
            return {(): 1}
        bas = RCGraph.in_CEM_basis(self.perm, length - 1, tuple(Permutation.w0(length).trimcode))
        # print(bas)
        return bas[self.resize(length - 1)]

    @classmethod
    @cache
    def in_CEM_basis(cls, perm: Permutation, length: int, partition: tuple[int] | None = None) -> dict[RCGraph, dict[tuple[RCGraph], int]]:
        """Expand ``S_perm``'s complete-elementary-monomial (CEM) representation, restricted to the
        pieces landing on RC graphs of the given ``length``: ``{rc: {tuple-of-elem-sym-RCGraphs: coeff}}``.
        """
        import itertools
        import math

        from schubmult import Sx
        from schubmult.rings.polynomial_algebra._core import PA

        if perm.inv == 0:
            return {cls([()] * length): {(): 1}}
        if partition is None:
            partition = (~(perm.mul_dominant())).trimcode
        mu = uncode(partition)
        numnums = max(len(partition), partition[0])

        def elem_sym_pos(p, k):
            offset = (k * (k - 1)) // 2
            return offset + p

        def inv_elem_sym_pos(pos):
            k = math.ceil((-1 + math.sqrt(1 + 8 * pos)) / 2)
            p = pos - (k * (k - 1)) // 2
            return p, k

        the_length = (numnums * (numnums + 1)) // 2

        def word_elem(p, k, *args):  # noqa: ARG001
            import numpy as np

            if p > k or p < 0:
                return 0

            vec = np.zeros(the_length, dtype=int)
            if p > 0:
                vec[elem_sym_pos(p, k) - 1] = 1
            return PA.from_dict({tuple(vec.tolist()): 1})

        the_pa = Sx(perm).cem_rep(mumu=mu, elem_func=word_elem)
        ret = {}
        for monom, coeff in the_pa.items():
            pair_list = []
            for pos, exponent in enumerate(monom, start=1):
                p, k = inv_elem_sym_pos(pos)
                if exponent > 0:
                    pair_list.extend([(p, k)] * exponent)
            for rc_list in itertools.product(*[cls.elem_sym_rcs(p, k) for p, k in pair_list]):
                rc_tup = tuple(rc_list)
                rc = rc_list[0]
                for other in rc_list[1:]:
                    rc = rc.resize(len(other)).squash_product(other)
                if rc.perm != perm:
                    continue
                rc = rc.resize(length)
                toadd_dict = ret.get(rc, {})
                toadd_dict[rc_tup] = toadd_dict.get(rc_tup, 0) + coeff
                ret[rc] = toadd_dict
        return ret

    @classmethod
    @cache
    def full_CEM(cls, perm: Permutation, length: int, partition: tuple[int] | None = None) -> dict[RCGraph, dict[tuple[RCGraph], int]]:
        """Like ``in_CEM_basis`` but expanding against the full staircase-bounded strict dominant permutation."""
        import itertools
        import math

        from schubmult import Sx
        from schubmult.rings.polynomial_algebra._core import PA

        if perm.inv == 0:
            return {cls([()] * length): {(): 1}}
        if partition is None:
            partition = (~(perm.strict_mul_dominant())).trimcode
        mu = uncode(partition)
        numnums = max(len(partition), partition[0])

        def elem_sym_pos(p, k):
            offset = (k * (k - 1)) // 2
            return offset + p

        def inv_elem_sym_pos(pos):
            k = math.ceil((-1 + math.sqrt(1 + 8 * pos)) / 2)
            p = pos - (k * (k - 1)) // 2
            return p, k

        the_length = (numnums * (numnums + 1)) // 2

        def word_elem(p, k, *args):  # noqa: ARG001
            import numpy as np

            if p > k or p < 0:
                return 0

            vec = np.zeros(the_length, dtype=int)
            if p > 0:
                vec[elem_sym_pos(p, k) - 1] = 1
            return PA.from_dict({tuple(vec.tolist()): 1})

        the_pa = Sx(perm).cem_rep(mumu=mu, elem_func=word_elem)
        ret = {}
        for monom, coeff in the_pa.items():
            pair_list = []
            for pos, exponent in enumerate(monom, start=1):
                p, k = inv_elem_sym_pos(pos)
                if exponent > 0:
                    pair_list.extend([(p, k)] * exponent)
            for rc_list in itertools.product(*[cls.elem_sym_rcs(p, k) for p, k in pair_list]):
                rc_tup = tuple(rc_list)
                rc = rc_list[0]
                for other in rc_list[1:]:
                    rc = rc.resize(len(other)).squash_product(other)
                if rc.perm != perm:
                    continue
                rc = rc.resize(length)
                toadd_dict = ret.get(rc, {})
                toadd_dict[rc_tup] = toadd_dict.get(rc_tup, 0) + coeff
                ret[rc] = toadd_dict
        return ret

    def full_double_elem_sym_squash(self, p, yvars, zvars):
        """Sum ``double_elem_sym_squash(p, ...)`` over every elementary-symmetric RC graph of degree ``p``."""
        from ..rings.combinatorial.rc_graph_ring import RCGraphRing

        r = RCGraphRing()
        result = r.zero
        for elem_sym_rc in RCGraph.elem_sym_rcs(p, len(self)):
            result += self.double_elem_sym_squash(p, elem_sym_rc.length_vector, yvars, zvars)
        return result

    def snap_qy(self):
        """Merge adjacent rows where possible to reach a quasi-Yamanouchi representative, raising
        ``ValueError`` if that's not achievable.
        """
        for i in range(1, len(self)):
            if max(self[i], default=0) < min(self[i - 1], default=0) and min(self[i - 1], default=0) >= i + 1:
                new_rc = [*self]
                new_rc[i] = (*self[i - 1], *self[i])
                new_rc[i - 1] = ()
                return RCGraph(new_rc).snap_qy()
        if self.is_quasi_yamanouchi:
            return self
        raise ValueError("Could not snap to quasi-yamanouchi, should have been able to")

    def double_elem_rep(self, yvars, size):
        """Express ``self`` in the double elementary-symmetric basis of `BoundedRCFactorAlgebra`, via its
        (assumed unique) `full_CEM` decomposition, recursively correcting for lower-order terms.
        """
        from ..rings.combinatorial.bounded_rc_factor_algebra import BoundedRCFactorAlgebra

        r = BoundedRCFactorAlgebra()
        if self.perm.inv == 0:
            return r(r.make_key((), size))
        rc_norm = self.normalize()
        if len(rc_norm.perm.descents()) == 1 and len(rc_norm.perm) - 1 <= len(rc_norm):
            return r(r.make_key((rc_norm,), size))
        the_decomp = RCGraph.full_CEM(self.perm, len(self.perm))[rc_norm.resize(len(self.perm))]
        if len(the_decomp) > 1:
            raise ValueError(f"RC graph {self=} does not have a unique decomposition into CEM basis elements, cannot compute double elementary rep, got {the_decomp=}")
        key = next(iter(the_decomp))
        base_elem = key[0]
        for k in key[1:]:
            base_elem = base_elem.resize(len(k)).double_elem_sym_squash(k.perm.inv, k.length_vector, yvars, yvars)
        result_elem = r(r.make_key(key, max(size, len(self.perm))))
        for rc, coeff in base_elem.items():
            norm_rc = rc.normalize()
            if norm_rc != rc_norm:
                result_elem -= coeff * norm_rc.double_elem_rep(yvars, max(size, len(self.perm)))
        return result_elem
        # base, grass = self.resize(len(self.perm) - 1).squash_decomp()
        # base = base.normalize()
        # grass = grass.normalize()
        # print(f"{self=}, {base=}, {grass=}")

        # base_elem = r.zero
        # if len(grass.perm.descents()) == 1 and grass.perm.inv > 0 and len(grass.perm) - 1 <= len(grass):
        #     if len(base.perm.descents()) <= 1 and len(base.perm) - 1 <= len(base):
        #         return r(r.make_key((base,grass), size))
        #     the_elem = base.resize(len(grass)).double_elem_sym_squash(grass.perm.inv, grass.length_vector, yvars, yvars)
        #     the_elem = {rc.normalize(): v for rc, v in the_elem.items() if v != 0 and rc != base.resize(len(grass)).squash_product(grass)}
        #     base_elem += base.double_elem_rep(yvars, size) * r(r.make_key((grass,), size))
        #     for new_rc, coeff2 in the_elem.items():
        #         base_elem -= coeff2 * new_rc.double_elem_rep(yvars, size)
        # #     base_elem0 = base_elem
        # else:
        #     raise ValueError(f"Grassmannian part of RC graph has permutation {grass.perm} which is not Grassmannian or has too long of a permutation for its number of rows, cannot compute double elementary rep for {self=}, {base=}, {grass=}")
        # print(f"{base_elem=}")
        # return base_elem

    def double_elem_sym_squash(self, weight, _yvars, _zvars):
        """Squash-product ``self`` with the elementary-symmetric RC graph of the given ``weight``."""
        from ..rings.combinatorial.rc_graph_ring import RCGraphRing

        r = RCGraphRing()
        k = len(weight)
        p = sum(weight)
        try:
            elem_sym_rc = next(iter(RCGraph.all_rc_graphs(uncode([0] * (k - p) + [1] * p), length=len(weight), weight=weight)))
        except StopIteration:
            return r.zero
        top_rc = self.resize(len(elem_sym_rc)).squash_product(elem_sym_rc)
        return r(top_rc)

    # @classmethod
    # @cache
    # def double_CEM(cls, perm: Permutation, length: int, partition: tuple[int] | None = None) -> dict[RCGraph, dict[tuple[tuple[RCGraph,tuple[int]]], int]]:
    #     import itertools
    #     import math

    #     from schubmult import DSx
    #     from schubmult.rings.polynomial_algebra._core import PA
    #     if perm.inv == 0:
    #         return {cls([()] * length): {(): 1}}
    #     if partition is None:
    #         partition = (~(perm.strict_mul_dominant())).trimcode
    #     mu = uncode(partition)
    #     numnums = max(len(partition), partition[0])
    #     def elem_sym_pos(p, k):
    #         offset = (k * (k - 1))//2
    #         return offset + p
    #     def inv_elem_sym_pos(pos):
    #         k = math.ceil((-1 + math.sqrt(1 + 8 * pos)) / 2)
    #         p = pos - (k * (k - 1)) // 2
    #         return p, k

    #     the_length = (numnums * (numnums + 1))//2
    #     rng = DSx([]).ring
    #     # yvarlen = 20
    #     def word_elem(p, k, xvars, yvars):
    #         import numpy as np
    #         from sympy import prod
    #         if p > k or p < 0:
    #             return 0

    #         vec1 = np.zeros(the_length, dtype=int)
    #         #vec2 = np.zeros(yvarlen, dtype=int)
    #         if p > 0:
    #             vec1[elem_sym_pos(p, k) - 1] = prod(yvars)
    #             # for yv in yvars:
    #             #     vec2[rng.coeff_genset.index(yv)] = 1
    #         return PA.from_dict({tuple(vec1.tolist()): 1}) @ PA.from_dict({tuple(vec2.tolist()): 1})
    #     the_pa = rng(perm).cem_rep(mumu=mu, elem_func=word_elem)
    #     ret = {}
    #     for (monom, yvar_vec), coeff in the_pa.items():
    #         pair_list = []
    #         #index_list = []
    #         for pos, exponent in enumerate(monom, start=1):
    #             p, k = inv_elem_sym_pos(pos)
    #             if exponent > 0:
    #                 pair_list.extend([(p, k)] * exponent)
    #                 #index_list.extend([pos] * exponent)
    #         for rc_list in itertools.product(*[cls.elem_sym_rcs(p,k) for p,k in pair_list]):
    #             rc_tup = tuple(rc_list)
    #             rc = rc_list[0]
    #             for other in rc_list[1:]:
    #                 rc = rc.resize(len(other)).squash_product(other)
    #             # if rc.perm != perm:
    #             #     continue
    #             rc = rc.resize(length)
    #             toadd_dict = ret.get(rc, {})
    #             toadd_dict[rc_tup] = toadd_dict.get(rc_tup, 0) + coeff
    #             ret[rc] = toadd_dict
    #     return ret

    @classmethod
    def elem_sym_rcs(cls, p, k, length=None, weight=None) -> set[RCGraph]:
        """All RC graphs for the elementary-symmetric permutation ``uncode([0]*(k-p) + [1]*p)``."""
        if length is None:
            length = k
        return cls.all_rc_graphs(uncode([0] * (k - p) + [1] * p), length=length, weight=weight)

    def transpose(self, length: int | None = None) -> RCGraph:
        """RC graph for ``~perm``, built by peeling diagonals off the end of each row."""
        newrc = []

        the_self = self
        if length is not None and length < len(self):
            the_self = self.resize(length)
        if length is None:
            length = len((~self.perm).trimcode)
        trimself = [list(row) for row in the_self]
        i = 0

        while len(newrc) < length or any(len(row) > 0 for row in trimself):
            new_row = []
            for index in range(len(trimself)):
                if len(trimself[index]) > 0 and trimself[index][-1] == index + i + 1:
                    new_row += [index + i + 1]
                    trimself[index].pop()
            new_row.reverse()
            newrc.append(tuple(new_row))
            i += 1
        new_rc = (self._rebuild(newrc)).normalize()
        new_rc = new_rc.resize(length)
        # import numpy as np

        # assert self.is_valid, f"Cannot transpose invalid RC graph, got {self=}"
        # if length is not None and len(self) < length:
        #     the_self = self.resize(length)
        # elif length is None and len(self) < len((~self.perm).trimcode):
        #     the_self = self.resize(len((~self.perm).trimcode))
        # else:
        #     the_self = self
        # arr = np.array([[the_self[i, the_self.cols - j - 1] for j in range(the_self.cols)] for i in range(the_self.rows)], dtype=object)
        # if length is not None and arr.shape[1] < length:
        #     arr = np.hstack([arr, np.full((arr.shape[0], length - arr.shape[1]), None, dtype=object)])
        # elif length is None and arr.shape[1] < (len((~self.perm).trimcode)):
        #     arr = np.hstack([arr, np.full((arr.shape[0], len((~self.perm).trimcode) - arr.shape[1]), None, dtype=object)])
        # assert np.count_nonzero(np.not_equal(arr, None)) == self.perm.inv
        # arr = np.transpose(arr)
        # assert np.count_nonzero(np.not_equal(arr, None)) == self.perm.inv
        # # arr = arr.resize(self.cols, self.cols).t

        # new_rc = type(self).from_array(arr, min_length=length if length is not None else len(self))
        # assert new_rc.perm == ~self.perm, f"Transpose does not preserve permutation, got {new_rc.perm=}, expected {~self.perm=}, {tuple(new_rc)=} {tuple(self)=}"
        # if length is not None:
        #     new_rc = new_rc.resize(length)
        # # print("Yay happy")
        # # print(new_rc)
        return new_rc

    @classmethod
    def from_array(cls, arr, min_length=None) -> RCGraph:
        """Build an RC graph from a 2D object array (non-``None``/non-zero cells mark crossings)."""
        rows = []
        if min_length is None:
            min_length = arr.shape[0]
        min_length = max(min_length, arr.shape[0])
        for i in range(min_length):
            row = []
            if i < arr.shape[0]:
                for j in range(arr.shape[1]):
                    if arr[i, j] is not None and arr[i, j] != 0:
                        row.append(int(arr[i, j]))
            rows.append(tuple(reversed(row)))
        return cls(rows)

    @classmethod
    def one_row(cls, p: int) -> RCGraph:
        """The single-row RC graph ``(p, p-1, ..., 1)`` (for the permutation with one nonzero code entry ``p``)."""
        return cls((tuple(range(p, 0, -1)),))

    def weak_order_leq(self, other: RCGraph) -> bool:
        """Whether every root's `lehmer_label`/`inversion_label` in ``self`` is ``<=`` in ``other`` (weak order comparison)."""
        for i in range(self.perm.inv):
            a, b = self.perm.right_root_at(i)
            try:
                if self.inversion_label(a - 1, b - 1) > other.inversion_label(a - 1, b - 1):
                    return False
            except ValueError:
                return False
        return True

    w_key_cache = {}  # noqa: RUF012
    rc_cache = set()  # noqa: RUF012

    def toggle_ref_at(self, i: int, j: int) -> RCGraph:
        """Add or remove the crossing at 1-indexed grid position ``(i, j)``."""
        if i <= 0 or j <= 0:
            raise IndexError()
        new_row = [*self[i - 1]]
        if i + j - 1 in new_row:
            index = new_row.index(i + j - 1)
            new_row = [*new_row[:index], *new_row[index + 1 :]]
        else:
            index = 0
            if len(new_row) > 0:
                while index < len(new_row) and new_row[index] > i + j - 1:
                    index += 1
            new_row.insert(index, i + j - 1)
        return self._rebuild([*self[: i - 1], tuple(new_row), *self[i:]])

    # # THIS IS KEY
    # # EXCHANGE PROPERTY GOES TO UNIQUE PERMUTATION
    # # KOGAN INSERT ENSURES WE GO UP PROPERLY

    _z_cache = {}  # noqa: RUF012

    @classmethod
    @cache
    def principal_rc_factorization(cls, perm: Permutation) -> tuple[RCGraph]:
        """Factor the principal RC graph of ``perm`` into a tuple of elementary-symmetric RC graphs,
        one per nonzero code entry, peeled off from the top descent down.
        """
        n = len(perm)
        length = n - 1
        if perm.inv == 0:
            return (cls([()] * length),)
        cd = [*perm.trimcode] + [0] * (n - len(perm.trimcode))
        inv = sum(cd)
        index = n
        spum = []
        while index > 0 and inv > 0:
            if cd[index - 1] == 0:
                index -= 1
                continue
            index -= 1
            spots = [0] * (index)
            num_spots = 0
            for i in range(index):
                if cd[i] > 0:
                    spots[i] = 1
                    cd[i] -= 1
                    num_spots += 1
            inv -= num_spots

            elem_rc = next(iter(cls.all_rc_graphs(uncode([0] * (index - num_spots) + [1] * num_spots), index, weight=tuple(spots))))
            # buildup_rc = buildup_rc.resize(len(elem_rc)).squash_product(elem_rc)
            spum = [elem_rc, *spum]

        return tuple(spum)

    @cache
    def zero_out_last_row(self) -> RCGraph:
        """Drop the (empty) last row, exchanging descents down via `pieri_insert` so the permutation is preserved.

        Core step of the Lascoux-Schutzenberger transition formula.
        """
        # this is important!
        # transition formula
        # assert len(self.perm.trimcode) <= len(self), (
        #     f"Cannot zero out last row of RC graph with fewer rows than the last descent of the permutation, got {len(self)=}, {len(self.perm.trimcode)=}, {self.perm=}"
        # )
        if len(self.perm.trimcode) > len(self):
            return self.resize(len(self.perm.trimcode)).vertical_cut(len(self) - 1)[0]
        if len(self[-1]) != 0:
            raise ValueError("Last row not empty")
        if self.perm.inv == 0:
            return self.rowrange(0, len(self) - 1)
        interim = self._rebuild([*self])

        diff_rows = []
        descs = []
        extend_amount = 1

        while len(interim.perm.trimcode) > len(self) - 1:
            descs += [len(interim.perm.trimcode)]
            interim, row = interim.exchange_property(len(interim.perm.trimcode), return_row=True)
            diff_rows += [row]

        interim2 = self._rebuild([*interim[:-1], tuple(sorted(descs, reverse=True))])
        interim = interim2.pieri_insert(len(self.perm.trimcode) - extend_amount, diff_rows)

        ret = interim.rowrange(0, len(self) - 1)
        assert len(ret.perm.trimcode) <= len(ret), f"Result of zeroing out last row has fewer rows than the last descent of the permutation, got {len(ret)=}, {len(ret.perm.trimcode)=}, {ret.perm=}"
        return ret

    def zero_out_last_column(self, width) -> RCGraph:
        """Transpose analogue of `zero_out_last_row`: drop the last column down to ``width``."""
        # this is important!
        # transition formula
        if width < len((~self.perm).trimcode):
            raise ValueError("Width smaller than inverse code")
        if width > len((~self.perm).trimcode):
            return self
        if self.perm.inv == 0:
            return self
        interim = self._rebuild([*self])

        diff_rows = []
        descs = []
        extend_amount = 1

        while len((~interim.perm).trimcode) > width - 1:
            descs += [len((~interim.perm).trimcode)]
            interim, row = interim.exchange_property(len((~interim.perm).trimcode), return_row=True, left=True)
            diff_rows += [row]
        dorpletrans = interim.transpose(length=width)
        interim2 = self._rebuild([*dorpletrans[:-1], tuple(sorted(descs, reverse=True))]).transpose()
        interim = interim2.pieri_insert(len((~self.perm).trimcode) - extend_amount, diff_rows, left=True)

        return interim.transpose().resize(width - 1).transpose().resize(len(self))

    def zero_out_in_place(self) -> RCGraph:
        """Normalize then repeatedly `zero_out_last_row`, restoring the original row count."""
        # this is important!
        # transition formula
        if len(self.perm.trimcode) <= len(self):
            return self

        norm = self.normalize()
        return norm.zero_out_last_row().resize(len(self))

    def alt_product(self, other):
        """Alternate product of ``self`` and ``other`` (shifted up), searching the zero-action orbit of
        ``self`` for representatives that stack validly with ``other``.
        """
        zero_up = {self.normalize() if len(self) < len(self.perm.trimcode) else self}
        self_len = len(self)
        other_shifted = other.shiftup(self_len)
        while not any(RCGraph([*rc[:self_len], *other_shifted]).is_valid for rc in zero_up):
            new_set = set()
            for rc in zero_up:
                new_set.update(rc.right_zero_act())
            zero_up = new_set
        ret_module = {}
        for rc in zero_up:
            new_rc = type(rc)([*rc[:self_len], *other_shifted])
            if new_rc.is_valid:
                ret_module = add_perm_dict(ret_module, {new_rc: 1})
        return ret_module

    def crystal_length(self) -> int:
        """Number of rows."""
        return len(self)

    def lowering_operator(self, row: int) -> RCGraph | None:
        """Crystal lowering operator ``f_row``: pair letters of row ``row`` with larger unpaired letters
        of row ``row + 1``, move the least unpaired letter of ``row`` down if that stays a valid RC graph.
        """
        # RF word is just the RC word backwards
        if row >= len(self):
            return None
        row_i = [*self[row - 1]]
        row_ip1 = [*self[row]]

        # pair the letters
        pairings = []
        unpaired = []
        unpaired_b = [*row_ip1]

        for letter in row_i:
            st = [letter2 for letter2 in unpaired_b if letter2 > letter]
            if len(st) == 0:
                unpaired.append(letter)
            else:
                pairings.append((letter, min(st)))
                unpaired_b.remove(min(st))
        if len(unpaired) == 0:
            return None
        b = min(unpaired)
        t = min([j for j in range(b) if b - j - 1 not in row_i])

        if b - t < row + 1:
            return None
        new_row_i = [s for s in row_i if s != b]
        new_row_ip1 = sorted([b - t, *row_ip1], reverse=True)
        ret_rc = self._rebuild([*self[: row - 1], tuple(new_row_i), tuple(new_row_ip1), *self[row + 1 :]])
        if ret_rc.perm != self.perm:
            return None
        return ret_rc

    def quasi_raising_operator(self, row: int) -> RCGraph | None:
        """``raising_operator``, but only if it leaves the reduced word ``perm_word`` unchanged."""
        new_rc = self.raising_operator(row)
        if new_rc is not None and new_rc.perm_word != self.perm_word:
            return None
        return new_rc

    def quasi_lowering_operator(self, row: int) -> RCGraph | None:
        """``lowering_operator``, but only if it leaves the reduced word ``perm_word`` unchanged."""
        new_rc = self.lowering_operator(row)
        if new_rc is not None and new_rc.perm_word != self.perm_word:
            return None
        return new_rc

    def raising_operator(self, row: int) -> RCGraph | None:
        """Crystal raising operator ``e_row``, dual to ``lowering_operator``."""
        # RF word is just the RC word backwards
        if row >= len(self):
            return None
        row_i = [*self[row - 1]]
        row_ip1 = [*self[row]]

        # pair the letters
        pairings = []
        unpaired = []
        unpaired_b = [*row_ip1]

        for letter in row_i:
            st = [letter2 for letter2 in unpaired_b if letter2 > letter]
            if len(st) == 0:
                unpaired.append(letter)
            else:
                pairings.append((letter, min(st)))
                unpaired_b.remove(min(st))
        if len(unpaired_b) == 0:
            return None
        a = max(unpaired_b)
        s = 0
        while a + s + 1 in row_ip1:
            s += 1

        if a + s < row:
            return None
        new_row_ip1 = [let for let in row_ip1 if let != a]
        new_row_i = sorted([a + s, *row_i], reverse=True)
        ret_rc = self._rebuild([*self[: row - 1], tuple(new_row_i), tuple(new_row_ip1), *self[row + 1 :]])
        if ret_rc.perm != self.perm:
            return None
        return ret_rc

    # def vertical_cut(self, row: int) -> tuple[RCGraph, RCGraph]:
    #     if row < 0:
    #         raise ValueError("Row out of range")
    #     if row == 0:
    #         return RCGraph(), self
    #     if row == len(self):
    #         return self, RCGraph()
    #     if row >= len(self):
    #         raise ValueError("Row out of range")
    #     front = self._rebuild([*self[:row]])
    #     front = front.extend(max(len(self), len(front.perm.trimcode)) - row)
    #     flen = len(front)
    #     for _ in range(flen - row):
    #         front = front.zero_out_last_row()
    #     if row == len(self):
    #         back = self._rebuild()
    #     else:
    #         back = self.rowrange(row, len(self))
    #     return (front, back)

    def right_zero_act(self) -> set[RCGraph]:
        """All RC graphs one row longer that reduce back to ``self`` under `zero_out_last_row`
        (the covering set used to build the crystal upward).
        """
        if self.perm.inv == 0:
            return {self._rebuild([*self, ()])}

        if self in RCGraph._z_cache:
            return RCGraph._z_cache[self]

        up_perms = ASx(self.perm, len(self)) * ASx(uncode([0]), 1)

        rc_set = set()

        for perm, _ in up_perms.keys():
            for rc in type(self).all_rc_graphs(perm, len(self) + 1, weight=(*self.length_vector, 0)):
                if rc.zero_out_last_row() == self:
                    rc_set.add(rc)

        RCGraph._z_cache[self] = rc_set
        return rc_set

    def __hash__(self) -> int:
        return hash(tuple(self))

    @cache
    def bisect_left_coords_index(self, row: int, col: int, lo: int = 0, hi: int | None = None) -> int:
        """Binary search over ``perm_word`` positions for the insertion point of grid coordinate ``(row, col)``."""
        from bisect import bisect_left, bisect_right  # noqa: F401

        if hi is None:
            hi = len(self.perm_word)

        while lo < hi:
            mid = (lo + hi) // 2
            i, j = self.left_to_right_inversion_coords(mid)
            if i < row or (i == row and j > col):
                lo = mid + 1
            else:
                hi = mid
        return lo

    def exchange_property(self, descent: int, return_row: bool = False, left: bool = False) -> RCGraph | tuple[RCGraph, int]:
        """Toggle off the crossing realizing the simple root ``(descent, descent + 1)``, per the exchange
        property; optionally also return the row it was found in.
        """
        for i in range(len(self.perm_word)):
            if not left:
                a, b = self.left_to_right_inversion(i)
            else:
                a, b = self.left_to_right_left_inversion(i)
            if a == descent and b == descent + 1:
                row, col = self.left_to_right_inversion_coords(i)
                if return_row:
                    return self.toggle_ref_at(row, col), row
                return self.toggle_ref_at(row, col)
        raise ValueError("No such descent")

    # def left_exchange_property(self, descent: int, return_row: bool = False) -> RCGraph | tuple[RCGraph, int]:
    #     return self.exchange_property(descent, left=True, return_row=return_row)

    @cache
    def left_to_right_inversion(self, index: int) -> tuple[int, int]:
        """Positive root of the ``index``-th letter of ``perm_word``, transported to the right."""
        return self.right_root_at(*self.left_to_right_inversion_coords(index))

    @cache
    def left_to_right_left_inversion(self, index: int) -> tuple[int, int]:
        """Positive root of the ``index``-th letter of ``perm_word``, transported to the left."""
        return self.left_root_at(*self.left_to_right_inversion_coords(index))

    @cache
    def left_to_right_inversion_coords(self, index: int) -> tuple[int, int]:
        """Grid coordinates ``(row, col)`` of the ``index``-th letter of ``perm_word``."""
        if index < 0 or index >= len(self.perm_word):
            raise ValueError(f"Index {index} out of range {self.perm.inv}")
        index_find = 0
        for i in range(len(self)):
            index_find2 = index_find + len(self[i])
            if index_find2 > index:
                break
            index_find = index_find2

        return (i + 1, self[i][(index - index_find)] - i)

    @classmethod
    def principal_rc(cls, perm: Permutation, length: int | None = None) -> RCGraph:
        """The canonical (dominant/staircase-filled) RC graph for ``perm``: row ``i`` is
        ``(i + code[i], ..., i + 1)``.
        """
        if length is None:
            length = len(perm.trimcode)
        cd = perm.trimcode
        graph = []
        for i in range(len(cd)):
            row = tuple(range(i + cd[i], i, -1))
            graph.append(row)
        graph = [*graph, *[()] * (length - len(graph))]
        return cls(graph)

    @cached_property
    def p_tableau(self) -> NilPlactic:
        """Edelman-Greene ``P``-tableau (alias for ``edelman_greene()[0]``)."""
        return self.edelman_greene()[0]

    @cached_property
    def q_tableau(self) -> Plactic:
        """Edelman-Greene ``Q``-tableau, recording tableau (alias for ``edelman_greene()[1]``)."""
        return self.edelman_greene()[1]

    @cached_property
    def weight_tableau(self) -> Plactic:
        """Plactic tableau recording the RC graph's weight, via column Edelman-Greene RSK insertion."""
        _nilp, plac = NilPlactic.ed_column_insert_rsk(self.perm_word, self.compatible_sequence)
        return plac

    def monk_insert(self, row):
        """Insert a new crossing at ``row`` via the (equivariant) Monk rule, cascading corrections
        upward through earlier rows as needed to stay valid.
        """
        if row <= 0:
            raise ValueError("Row must be positive")
        if row > len(self):
            working_rc = self.extend(row - len(self))
        else:
            working_rc = self
        for i in range(1, working_rc.cols + 10):
            if not working_rc.has_element(row, i):
                a, b = working_rc.right_root_at(row, i)
                if a < b:
                    working_rc = working_rc.toggle_ref_at(row, i)
                    for j in range(1, row):
                        for col2 in range(1, working_rc.cols + 10):
                            if working_rc.has_element(j, col2):
                                a2, b2 = working_rc.right_root_at(j, col2)
                                if a2 > b2 and b2 == a and a2 == b:
                                    working_rc = working_rc.toggle_ref_at(j, col2)
                                    return working_rc.monk_insert(j)
                    return working_rc
        raise ValueError("Could not find place to insert")

    def huang_bump(self, a, b):
        """Toggle off the inversion ``(a, b)`` and re-insert it one column to the right, rectifying any
        resulting invalid crossings (a Huang-style bump used in transition-formula bijections).
        """
        assert self.perm[a - 1] > self.perm[b - 1], f"{self=}, {a=}, {b=}"
        new_rc = self
        for i in range(self.perm.inv):
            if new_rc.left_to_right_inversion(i) == (a, b):
                row, col = new_rc.left_to_right_inversion_coords(i)
                new_rc = new_rc.toggle_ref_at(row, col)
                for j in range(col + 1, new_rc.cols + 10):
                    if not new_rc.has_element(row, j):
                        new_rc = new_rc.toggle_ref_at(row, j)
                        break
                while not new_rc.is_valid:
                    for bad_i in range(self.perm.inv):
                        a_bad, b_bad = new_rc.left_to_right_inversion(bad_i)
                        if a_bad > b_bad:
                            row_bad, col = new_rc.left_to_right_inversion_coords(bad_i)
                            new_rc = new_rc.toggle_ref_at(row_bad, col)
                            for j in range(col + 1, new_rc.cols + 10):
                                if not new_rc.has_element(row_bad, j):
                                    new_rc = new_rc.toggle_ref_at(row_bad, j)
                                    break
                            break
        if len(new_rc.perm.trimcode) > len(new_rc):
            new_rc = new_rc.normalize()
        return new_rc

    # THE ZERO MAKES SCHUB PROD
    @cache
    def product(self, other: RCGraph) -> dict[RCGraph, int]:
        """Compute the product of this RC graph with another."""
        self_len = len(self)
        if self.perm.inv == 0:
            return {self._rebuild([*self, *other.shiftup(self_len)]): 1}
        num_zeros = max(len(other), len(other.perm))
        assert len(self.perm.trimcode) <= self_len, f"{self=}, {self.perm=}"
        base_rc = self
        buildup_module = {base_rc: 1}

        for _ in range(num_zeros):
            new_buildup_module = {}
            for rc, coeff in buildup_module.items():
                new_buildup_module = add_perm_dict(new_buildup_module, dict.fromkeys(rc.right_zero_act(), coeff))
            buildup_module = new_buildup_module
        ret_module = {}
        other_shifted = other.shiftup(self_len)
        target_len = self_len + len(other)

        for rc, coeff in buildup_module.items():
            new_rc = type(rc)([*rc[:self_len], *other_shifted])
            assert len(new_rc) == target_len
            if new_rc.is_valid and len(new_rc.perm.trimcode) <= len(new_rc):
                ret_module = add_perm_dict(ret_module, {new_rc: coeff})

        return ret_module

    def prod_with_rc(self, other: RCGraph) -> dict[RCGraph, int]:  # pragma: no cover
        """Deprecated: Use product() instead."""
        return self.product(other)

    def bpd_transpose(self) -> RCGraph:
        """Transpose via the `BPD` model: convert to a bumpless pipe dream, transpose that, and convert back."""
        from .bpd import BPD

        ret = BPD.from_rc_graph(self).transpose().to_rc_graph()
        ret = ret.normalize()
        if len(ret) < len(self):
            ret = ret.extend(len(self) - len(ret))
        return ret

    def is_potential_coproduct(self, rc1: RCGraph, rc2: RCGraph) -> bool:
        """Whether ``(rc1, rc2)`` could be the two factors of a coproduct term for ``self``: necessary
        conditions on descents, Bruhat order, and row-length additivity, checked recursively on vertical cuts.
        """
        if len(rc1) != len(self) or len(rc2) != len(self):
            return False
        if not self.perm.descents().issubset(rc1.perm.descents().union(rc2.perm.descents())):
            return False
        if not rc1.perm.bruhat_leq(self.perm) or not rc2.perm.bruhat_leq(self.perm):
            return False
        if rc2.perm.inv == 0:
            return rc1 == self
        if rc1.perm.inv == 0:
            return rc2 == self
        if any(rc1.length_vector[i] + rc2.length_vector[i] != self.length_vector[i] for i in range(len(self))):
            return False
        max_desc = max(rc2.perm.descents()) + 1
        if max_desc == len(rc2) and len(rc2.perm.descents()) == 1:
            return self == rc1.squash_product(rc2)
        # if len(rc2.perm.descents()) == 1:
        #     cut_point = max_desc
        # else:
        #     cut_point = min(d + 1 for d in rc2.perm.descents() if d + 1 < max_desc)
        cut_point = len(rc2) - 1
        if cut_point == 0:
            return True
        return all(s.is_potential_coproduct(r1, r2) for s, r1, r2 in ((self.vertical_cut(cut_point)[0], rc1.vertical_cut(cut_point)[0], (rc2.vertical_cut(cut_point))[0]),))
        # self.rowrange(max_desc).is_potential_coproduct(rc1.rowrange(max_desc), rc2.rowrange(max_desc))

    def ring_act(self, elem: FreeAlgebraElement) -> dict[RCGraph, Expr]:
        """Act on ``self`` by a `FreeAlgebraElement` (converted to the word basis), applying each word's
        letters right to left via ``act``.
        """
        if isinstance(elem, FreeAlgebraElement):
            wd_dict = elem.change_basis(WordBasis)
            ret = {}
            for k, v in wd_dict.items():
                acted_element = {self: v}
                for a in reversed(k):
                    acted_element2 = {}
                    for k2, v2 in acted_element.items():
                        acted_element2 = add_perm_dict(acted_element2, dict.fromkeys(k2.act(a), v2))
                    acted_element = acted_element2
                ret = add_perm_dict(ret, acted_element)
            return ret
        raise ValueError(f"Cannot act by {type(elem)} {elem=}")

    def act(self, p: int) -> set[RCGraph]:
        """Act by the single free-algebra word letter ``p``: all RC graphs obtained by prepending a new
        top row realizing the length-additive product ``uncode([p]) * perm``.
        """
        pm = self.perm
        elem = FA(pm, len(self))
        bumpup = FA(uncode([p]), 1) * elem
        ret = set()
        for k, v in bumpup.items():
            perm2 = k[0]
            new_row = [pm[i] for i in range(max(len(pm), len(perm2))) if pm[i] == perm2[i + 1]]
            new_row.sort(reverse=True)
            nrc = self._rebuild([tuple(new_row), *[tuple([row[i] + 1 for i in range(len(row))]) for row in self]])
            assert nrc.perm == perm2
            ret.add(nrc)
        assert ret == self.iterative_act(p), f"{ret=}\n{self.iterative_act(p)=}"
        return ret

    def iterative_act(self, p: int, insert: bool = True) -> set[RCGraph]:
        """Iterative implementation of ``act``, building up the new top row one letter at a time."""
        if p == 0:
            if insert:
                return {self._rebuild([(), *[tuple([row[i] + 1 for i in range(len(row))]) for row in self]])}
            return {self._rebuild([*self])}
        last = self.iterative_act(p - 1, insert=insert)
        ret = set()
        for rc in last:
            last_desc = 0
            old_perm = ~rc.perm
            if len(rc[0]) > 0:
                last_desc = rc[0][0]
            mx = len(rc)
            for row in rc:
                if len(row) > 0:
                    mx = max(mx, max(row) + 2)
            for i in range(last_desc + 1, mx + 1):
                if old_perm[i - 1] < old_perm[i]:
                    new_perm = old_perm.swap(i - 1, i)
                    if max((~new_perm).descents()) + 1 > len(rc):
                        continue
                    new_top_row = [i, *rc[0]]
                    new_rc = type(rc)([tuple(new_top_row), *rc[1:]])
                    ret.add(new_rc)
        return ret

    def __ge__(self, other: object) -> bool:
        """``not (self < other)``."""
        return not (self < other)

    def __gt__(self, other: object) -> bool:
        """``not (self <= other)``."""
        return not (self <= other)

    @property
    def inv(self) -> int:
        """Length of ``perm``."""
        return self.perm.inv

    @property
    def rows(self) -> int:
        """Number of rows."""
        return len(self)

    @property
    def width(self) -> int:
        """Alias for ``cols``."""
        return self.cols

    @property
    def height(self) -> int:
        """Alias for ``rows``."""
        return self.rows

    @property
    def compatible_sequence(self) -> tuple[int, ...]:
        """Row index (1-indexed) repeated once per crossing in that row, in reading order (paired with ``perm_word``)."""
        seq = []
        for i in range(len(self)):
            for _ in range(len(self[i])):
                seq.append(i + 1)
        return tuple(seq)

    @property
    def cols(self) -> int:
        """Number of columns: ``len(perm) - 1``."""
        # return max(1, *[self[i][0] - i if len(self[i]) > 0 else 0 for i in range(len(self))]) if len(self) > 0 else 0
        return len(self.perm) - 1

    def leibniz_rep(self) -> tuple:
        """Represent ``self`` as a tuple of permutations via repeated ``shiftcut``, one per row from the bottom."""
        if len(self) == 0:
            return ()
        w0 = Permutation.w0(len(self) + 1)
        the_perm = (~self.perm) * w0
        cut_rc = self.shiftcut()
        return (*cut_rc.leibniz_rep(), the_perm)

    def classify_demazure_crystal(self) -> tuple[tuple[int], Permutation]:
        """``(highest_weight, sorting_perm)`` classifying ``self``'s Demazure crystal isomorphism class."""
        dominant_weight = self.to_highest_weight()[0].length_vector
        return dominant_weight, Permutation.sorting_perm(self.demazure_weight, reverse=True)

    @property
    def demazure_isomorphism_class(self) -> tuple[tuple[int], Permutation]:
        """Alias for classify_demazure_crystal for explicit API usage."""
        return self.classify_demazure_crystal()

    @classmethod
    @cache
    def all_hw_rcs(cls, perm: Permutation, length: int, weight=None) -> set[RCGraph]:
        """All distinct highest-weight elements among the RC graphs for ``perm`` at ``length`` rows."""
        ret = set()
        for rc in cls.all_rc_graphs(perm, length, weight=weight):
            rc_hw, _ = rc.to_highest_weight()
            if rc_hw not in ret:
                ret.add(rc_hw)
        return ret

    @classmethod
    @cache
    def all_forest_rcs(cls, comp: tuple[int, ...], weight=None) -> set[RCGraph]:
        """All RC graphs whose `forest_weight` equals the composition ``comp`` (over every permutation
        appearing in the forest-dual expansion of ``comp``).
        """
        # return {rc for rc in cls.all_rc_graphs(uncode(comp), len(comp), weight=weight) if rc.forest_weight == comp}
        from schubmult.rings.free_algebra import ForestDual, SchubertBasis

        ret_set = set()
        perms = set(ForestDual(*comp).change_basis(SchubertBasis).keys())
        for perm, length in perms:
            if length != len(comp):
                raise ValueError(f"Permutation {perm} has length {length} not equal to expected {len(comp)}")
            ret_set.update({rc for rc in cls.all_rc_graphs(perm, length, weight=weight) if rc.forest_weight == tuple(comp)})
        return ret_set

    @classmethod
    @cache
    def all_key_rcs(cls, comp: tuple[int, ...], weight=None) -> set[RCGraph]:
        """All RC graphs whose `extremal_weight` equals the composition ``comp`` (over every permutation
        appearing in the key-dual expansion of ``comp``).
        """
        from schubmult.rings.free_algebra import FreeAlgebra, KeyBasis, SchubertBasis

        ret_set = set()
        KeyDual = FreeAlgebra(KeyBasis)
        perms = set(KeyDual(*comp).change_basis(SchubertBasis).keys())
        for perm, length in perms:
            if length != len(comp):
                raise ValueError(f"Permutation {perm} has length {length} not equal to expected {len(comp)}")
            ret_set.update({rc for rc in cls.all_rc_graphs(perm, length, weight=weight) if rc.extremal_weight == tuple(comp)})
        return ret_set

    @classmethod
    @cache
    def all_lw_rcs(cls, perm: Permutation, length: int, weight=None) -> set[RCGraph]:
        """All distinct lowest-weight elements among the RC graphs for ``perm`` at ``length`` rows."""
        ret = set()
        for rc in cls.all_rc_graphs(perm, length, weight=weight):
            rc_lw, _ = rc.to_lowest_weight()
            if rc_lw not in ret:
                ret.add(rc_lw)
        return ret

    def shiftcut(self) -> RCGraph:
        """Drop the bottom row and shift every remaining row down by one, discarding entries that would
        become non-positive (companion step of ``leibniz_rep``).
        """
        return RCGraph([tuple([a for a in row if a > i]) for i, row in enumerate(self.shiftup(-1)[:-1])])

    def divdiff_desc(self, desc: int) -> set[RCGraph]:
        """All RC graphs reachable from exchanging then lowering at descent ``desc`` (a single divided-difference step)."""
        ret = set()
        the_rc = self
        try:
            rc, row = the_rc.exchange_property(desc, return_row=True)
        except ValueError:
            return ret
        if row != desc:
            return ret
        rc = rc.normalize()
        if rc.raising_operator(desc) is not None:
            return ret
        ret.add(rc)
        while rc is not None:
            rc = rc.lowering_operator(desc)
            if rc is not None:
                ret.add(rc)
        return ret

    def divdiff_perm(self, u: Permutation) -> set[RCGraph]:
        """Apply the divided-difference operator for each simple reflection in a reduced word of ``u``
        (from the top descent down), via repeated ``divdiff_desc``.
        """
        v = self.perm
        perm2 = v * (~u)
        if perm2.inv != v.inv - u.inv:
            return set()
        # return perm2
        ret = {self}
        working_perm = u
        while working_perm.inv > 0:
            working_set = set()
            desc = max(working_perm.descents()) + 1
            working_perm = working_perm.swap(desc - 1, desc)
            for the_rc in ret:
                assert desc - 1 in the_rc.perm.descents()
                working_set.update(the_rc.divdiff_desc(desc))

            ret = working_set
        return ret

    def last_descent_strip(self) -> tuple[int, ...]:
        """Peel off crossings at (or past) the last descent via ``exchange_property``; returns ``(rc, strip)``."""
        if self.perm.inv == 0:
            return ()
        last_desc = max(self.perm.descents()) + 1
        strip = []
        working_rc = self
        while working_rc.perm.inv > 0 and max(working_rc.perm.descents()) + 1 >= last_desc:
            working_rc, row = working_rc.exchange_property(max(working_rc.perm.descents()) + 1, return_row=True)
            strip.append(row)
        return working_rc, tuple(strip)

    @property
    def is_forest_rc(self) -> bool:
        """Whether ``forest_weight`` matches ``length_vector`` (i.e. ``self`` already realizes its own forest weight)."""
        #return self.forest_invariant == RCGraph.principal_rc(self.perm, len(self)).forest_invariant
        return self.forest_weight == self.length_vector

    def pull_out_row(self, row: int, keep_size=False) -> tuple[tuple, RCGraph]:
        """Remove all crossings of ``row`` (assumed a descent/empty row), reflowing the rows above via
        `pieri_insert`/`_pieri_rectify` to preserve validity.
        """
        # if row - 1 not in self.perm.descents():
        #     raise ValueError("Row not a descent")
        # if len(self[row - 1]) != 0:
        #     raise ValueError("Row not empty")
        if row == 1:
            if keep_size:
                return self.rowrange(1).resize(len(self))
            return self.rowrange(1)
        bottom_cut = self.rowrange(0, row)
        # if len(bottom_cut.perm.trimcode) <= len(bottom_cut):
        #     bottom_cut = bottom_cut.resize(row - 1).extend(1).zero_out_last_row()
        #     ret = RCGraph([*bottom_cut, *RCGraph(self[row:]).shiftup(-1)])
        #     # while not ret.is_valid:
        #     #     ret = RCGraph([*ret.rowrange(0, row - 1).little_bump(), *RCGraph(self[row:]).shiftup(-1)])
        #     if not ret.is_valid:
        #         while not ret.is_valid:
        #             for i in range(len(ret.perm_word)):
        #                 a, b = ret.left_to_right_inversion(i)
        #                 if a > b:
        #                     ret = ret.little_bump_down(a, b)
        #                     break
        #     return ret

        topd = len(bottom_cut.perm.trimcode)
        rows_by_descent = {topd: []}
        while topd > row or len(bottom_cut[row - 1]) != 0:
            while len(bottom_cut.perm.trimcode) >= topd:
                bottom_cut, the_row = bottom_cut.exchange_property(len(bottom_cut.perm.trimcode), return_row=True)
                rows_by_descent[topd] += [the_row]
            topd = len(bottom_cut.perm.trimcode)
            rows_by_descent[topd] = []
        assert topd <= row
        bottom_cut = bottom_cut.zero_out_last_row()
        for descent in sorted(rows_by_descent.keys()):
            rows = rows_by_descent[descent]
            rows = [r for r in rows if r != row]
            if len(rows) == 0:
                continue
            bottom_cut = bottom_cut.pieri_insert(descent - 1, rows)
        ret = RCGraph([*bottom_cut, *RCGraph(self[row:]).shiftup(-1)])
        if not ret.is_valid:
            ret = ret._pieri_rectify(row - 1, descent=None, dict_by_a={}, dict_by_b={})
            # while not ret.is_valid:
            #     for i in range(len(ret.perm_word)):
            #         a, b = ret.left_to_right_inversion(i)
            #         if a > b:
            #             ret = ret.little_bump(a, b)
            #             break
        assert ret.perm.inv == self.perm.inv - len(self[row - 1]), f"\n{tuple(ret)=}, \n{self=} {row=}\n{rows_by_descent=}"
        # while not ret.is_valid:
        #     ret = RCGraph([*ret.rowrange(0, row - 1).little_bump_desc(), *RCGraph(self[row:]).shiftup(-1)])
        if keep_size:
            ret = ret.resize(len(self))
        return ret

    def little_bump_zero(self):
        """Bump the empty last-descent row by one, normalizing and recursing until the descent is fully cleared."""
        if self.perm.inv == 0:
            return self
        last_desc = max(self.perm.descents()) + 1
        if len(self) > last_desc:
            return self.resize(last_desc)
        if len(self) < last_desc:
            rc = self.normalize()
            return rc.little_bump_zero()
        if len(self[last_desc - 1]) != 0:
            raise ValueError("Last row not empty")
        rc, row = self.exchange_property(last_desc, return_row=True)
        rc = rc.toggle_ref_at(last_desc, 1)
        rc = rc.pieri_insert(last_desc - 1, [row]).toggle_ref_at(last_desc, 1)
        if max(rc.perm.descents(), default=-1) + 1 < last_desc:
            return rc.resize(last_desc - 1)
        return rc.little_bump_zero().resize(last_desc - 1)

    def dualpieri(self, mu: Permutation, w: Permutation) -> set[tuple[tuple, RCGraph]]:
        """Dual Pieri expansion (RC graph analogue of `schubmult.mult.positivity.dualpieri`): peels one
        column of variables at a time via `divdiff_perm`/`pull_out_row`.
        """
        from schubmult.combinatorics.bpd import BPD  # noqa: F401
        from schubmult.rings.combinatorial.rc_graph_ring import RCGraphRing
        from schubmult.utils.schub_lib import pull_out_var

        if mu.inv == 0:
            return set({((), rc) for rc in self.divdiff_perm(w)})

        cycle = Permutation.cycle
        lm = (~mu).trimcode
        cn1w = (~w).trimcode
        if len(cn1w) < len(lm):
            return set()
        for i in range(len(lm)):
            if lm[i] > cn1w[i]:
                return set()
        c = Permutation([])
        for i in range(len(lm), len(cn1w)):
            c = cycle(i - len(lm) + 1, cn1w[i]) * c

        res = {((), self)}
        r = RCGraphRing()
        for i in range(len(lm)):
            res2 = set()
            for vlist, self_0 in res:
                vp = self_0

                vpl_list = r(vp).divdiff_perm(cycle(lm[i] + 1, cn1w[i] - lm[i]))

                if len(vpl_list) == 0:
                    continue
                for vpl in vpl_list:
                    vl = pull_out_var(lm[i] + 1, vpl.perm)
                    try:
                        vpl_new = vpl.pull_out_row(lm[i] + 1)
                        pw = tuple(reversed(next(iter([pww for pww, pp in vl if pp == vpl_new.perm]))))
                        res2.add(((*vlist, pw), vpl_new.normalize()))
                    except Exception:
                        pass
            res = res2
        if len(lm) == len(cn1w):
            return res
        res2 = set()
        for vlist, self_0 in res:
            vp = self_0
            vpl_list = vp.divdiff_perm(c)
            if len(vpl_list) == 0:
                continue
            for vpl in vpl_list:
                res2.add((vlist, vpl))
        return res2

    @staticmethod
    def divdiff_act_dict(dct, *s_list) -> dict[RCGraph, Expr]:
        """Apply `divdiff_desc` for each simple reflection index in ``s_list`` (right to left) to every
        RC graph key of ``dct``, accumulating coefficients.
        """
        ret = {**dct}
        for s in reversed(s_list):
            new_ret = {}
            for rc, coeff in ret.items():
                act_set = rc.divdiff_action(s)
                new_ret = add_perm_dict(new_ret, dict.fromkeys(act_set, coeff))
            ret = new_ret
        return ret

    def __getitem__(self, key: int | tuple[int, int]) -> tuple[int, ...] | int:
        """``self[i]`` -> row ``i``; ``self[i, j]`` -> the crossing label at 0-indexed ``(i, j)`` or ``None``."""
        # FLIPPED FOR PRINTING
        if isinstance(key, int):
            return tuple(self)[key]
        if isinstance(key, tuple):
            i, j = key
            if isinstance(i, slice):
                return tuple([self[a, j] for a in range(len(self))[i]])
            if isinstance(j, slice):
                return tuple([self[i, b] for b in range(self.cols)[j]])
            if not self.has_element(i + 1, j + 1):
                return None
            return i + j + 1
        is_slice = isinstance(key, slice)

        if is_slice:
            return tuple(tuple(self)[n] for n in range(len(self))[key])

        raise ValueError(f"Bad indexing {key=}")

    def __lt__(self, other: object) -> bool:
        """Compare first by ``perm.trimcode``, then lexicographically by inversion labels."""
        if not isinstance(other, RCGraph):
            return NotImplemented
        if self.perm.trimcode < other.perm.trimcode:
            return True
        if self.perm.trimcode > other.perm.trimcode:
            return False
        for i in range(self.perm.inv):
            a, b = self.perm.right_root_at(i)

            if self.inversion_label(a - 1, b - 1) < other.inversion_label(a - 1, b - 1):
                return True
            if self.inversion_label(a - 1, b - 1) > other.inversion_label(a - 1, b - 1):
                return False
        return False

    def __le__(self, other: object) -> bool:
        """``self < other or self == other``."""
        if not isinstance(other, RCGraph):
            return NotImplemented
        return self < other or self == other

    # WE CAN DO STUFF WITH THIS
    def weight_bump(self) -> RCGraph:
        """Extend by one row and shift up by one (a crystal-structure-preserving perturbation, used by
        `CrystalGraph.weight_reflection`'s fallback).
        """
        return self.extend(1).shiftup(1)

    def inverse_crystal_product(self, other) -> RCGraph:
        """Product with ``other`` in `RCGraphRing`, projecting each term to its crystal highest weight."""
        from schubmult.rings.combinatorial.rc_graph_ring import RCGraphRing

        rc_ring = RCGraphRing()
        prod = rc_ring(self) * rc_ring(other)
        res = rc_ring.zero
        for w_rc, coeff in prod.items():
            res += coeff * rc_ring(w_rc.to_highest_weight()[0])
        return res

    # def weight_reflection(self, i):
    #     try:
    #         rc = self.crystal_reflection(i)
    #     except Exception:
    #         rc = None
    #     if rc is None:
    #         rc = self.extend(1).shiftup(1).crystal_reflection(i)
    #     return rc

    @classmethod
    def monk_rc(cls, row, descent):
        """The elementary-symmetric RC graph of degree 1 marking ``row`` among ``descent`` rows (used by
        the double Monk-rule squash helpers).
        """
        weight = [0] * descent
        weight[row - 1] = 1
        return next(iter(cls.all_rc_graphs(uncode([0] * (descent - 1) + [1]), descent, weight=tuple(weight))))

    def _double_squash_monk(self, row, descent, genset, subvar=None):
        from schubmult.rings.combinatorial import RCGraphRing

        if descent < len(self.perm.trimcode):
            raise ValueError("Descent must be at least as large as length of trimcode")
        r = RCGraphRing()
        if subvar is not None:
            return (genset[self.perm[row - 1]] - subvar) * r(self) + r(self.squash_product(RCGraph.monk_rc(row, descent).resize(len(self))))
        return genset[self.perm[row - 1]] * r(self) + r(self.squash_product(RCGraph.monk_rc(row, descent).resize(len(self))))

    def _double_elem_sym_squash(self, weight, descent, genset, coeff_subs=None):
        from schubmult.rings.combinatorial import RCGraphRing

        r = RCGraphRing()
        result = r(self)
        if len(weight) != descent or any(weight[i] not in {0, 1} for i in range(len(weight))):
            raise ValueError(f"Weight must be a tuple of 0s and 1s of length {descent=}")
        index = 0
        for i in range(len(weight)):
            if weight[i] == 0:
                continue
            new_result = 0
            subber = 0
            if coeff_subs is not None:
                subber = coeff_subs[index]
                index += 1
            for rc, coeff in result.items():
                new_result += coeff * (rc._double_squash_monk(i + 1, descent, genset))
                if subber != 0:
                    new_result -= coeff * subber * r(rc)
            result = new_result
        return result

    # @property
    # def inverse_crystal(self) -> InverseRCGraph:
    #     return InverseRCGraph(self)

    def forest_poly_value(self, x: Sequence[Expr], y: Sequence[Expr] | None = None) -> Expr:
        """Double polynomial value using the forest/vine-model column convention (``y`` indexed by inversion column)."""
        if y is None:
            return self.polyvalue(x)
        result = 1
        for row, col in [self.left_to_right_inversion_coords(i) for i in range(self.perm.inv)]:
            result *= x[row] - y[col - row + 1]
        return result


# class InverseRCGraph(CrystalGraph):
#     def __init__(self, base_graph: RCGraph):
#         self.base_graph = base_graph

#     @property
#     def crystal_weight(self) -> tuple[int, ...]:
#         return self.base_graph.transpose().crystal_weight

#     def lowering_operator(self, index) -> InverseRCGraph | None:
#         lowered = self.base_graph.transpose().lowering_operator(index)
#         if lowered is None:
#             return None
#         lowered = lowered.transpose(len(self.base_graph))
#         return InverseRCGraph(lowered)

#     def raising_operator(self, index) -> InverseRCGraph | None:
#         raised = self.base_graph.transpose().raising_operator(index)
#         if raised is None:
#             return None
#         raised = raised.transpose(len(self.base_graph))
#         return InverseRCGraph(raised)

#     def crystal_length(self) -> int:
#         return self.base_graph.transpose().crystal_length()
