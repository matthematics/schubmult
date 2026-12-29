"""Inversions tableaux and their set-valued extension.

Use the inversion coordinates, rectangle rule and row flags of Ilani Axelrod-Freed's
[Inversions Tableaux](https://arxiv.org/abs/2507.11516v3) (Definition 3.12 and
Lemma 3.15). In the set-valued case, record repeated 0-Hecke comparisons as
additional labels on the same inversion, as in Yoo and Yun's
[canonical set-valued labelling](https://arxiv.org/abs/1305.0129) (Definition 3.6).
"""

from collections import defaultdict
from functools import cached_property
from itertools import combinations
from operator import index
from typing import ClassVar

from schubmult.combinatorics.permutation import Permutation
from schubmult.combinatorics.rc_graph import RCGraph
from schubmult.combinatorics.wc_graph import WCGraph


def _labels(entry):
    return entry if isinstance(entry, frozenset) else (entry,)


def _allowed_labels(entries, i, k, max_value):
    """Intersect the row flag with the rectangle bounds on the box (i, k)."""
    low, high = 1, min(i, max_value)
    for j in range(i + 1, k):
        left = _labels(entries.get((i, j), 0))
        above = _labels(entries.get((j, k), 0))
        a, c = min(left), min(above)
        # For single labels b at (i, k), either a <= b < c or c < b <= a.
        # Only the first comparison of two pipes swaps them. The earlier arm
        # can repeat before the corner, or after the other arm has crossed.
        # Ties are weak along a row and strict within a column.
        if a < c:
            first = max(r for r in left if r < c)
            last = c - 1
        else:
            first = 1 + max(r for r in above if r <= a)
            last = a
        low, high = max(low, first), min(high, last)
        if low > high:
            break
    return range(low, high + 1)


class InversionsTableau:
    """A dict-like assignment of label sets to roots ``(i, j)`` of a permutation, satisfying the
    three axioms checked by `is_valid`. Build via the constructor (dict of root -> int-or-set),
    `from_rc_graph`, or `from_wc_graph`; convert back via `to_rc_graph`/`to_wc_graph`.
    """

    def __init__(self, _dict, *_, **__):
        """Build from a mapping ``{(i, j): label_or_label_set}`` (roots to integer or set/frozenset labels)."""
        self._dict = {}
        self._reverse_lookup = defaultdict(set)
        for root, value in _dict.items():
            try:
                entry = frozenset(map(int, value)) if isinstance(value, set | frozenset) else int(value)
            except (TypeError, ValueError, OverflowError) as exc:
                raise ValueError("Values must be integers or sets of integers") from exc
            if entry != value:
                raise ValueError("Values must be integers or sets of integers")
            self._dict[root] = entry
            for row in _labels(entry):
                self._reverse_lookup[row].add(root)

    def __getitem__(self, *key):
        if len(key) == 1:
            key = key[0]
        return self._dict[key]

    def __str__(self):
        return f"InversionsTableau({self._dict})"

    def __repr__(self):
        return f"InversionsTableau({self._dict!r})"

    @cached_property
    def _crossings(self):
        """Recover (inversion, row, letter) in word order."""
        if not self.is_valid:
            raise ValueError("Invalid inversions tableau")
        pipes = list(range(1, max((k for _, k in self._dict), default=0) + 1))
        crossings = []
        # Undo the word bottom to top, left to right. Only the minimum
        # label of a root undoes a swap; later comparisons were descents.
        for row in sorted(self._reverse_lookup, reverse=True):
            for letter in range(row, len(pipes)):
                root = pipes[letter - 1], pipes[letter]
                if root in self._reverse_lookup[row]:
                    crossings.append((root, row, letter))
                    if row == min(_labels(self._dict[root])):
                        pipes[letter - 1], pipes[letter] = root[1], root[0]
        return tuple(reversed(crossings))

    def iter_keys(self, reverse=False):
        """Iterate over the inversion roots in word order, once per label."""
        for root, _ in self.iter_items(reverse):
            yield root

    def iter_items(self, reverse=False):
        """Iterate over (inversion, row label) pairs in word order."""
        for root, row, _ in reversed(self._crossings) if reverse else self._crossings:
            yield root, row

    @classmethod
    def from_rc_graph(cls, rc):
        """Build from an `RCGraph`: each left-to-right inversion root gets the row it's crossed at as its label."""
        return cls(dict(zip(rc.inversions(), rc.compatible_sequence, strict=True)))

    @classmethod
    def from_wc_graph(cls, wc):
        """Record the rows of all comparisons of each pair of pipes, including repeated descents."""
        word, sets = wc.to_reduced_compatible_set_sequence()
        return cls({wc.perm.right_root_at(i, word): frozenset(rows) for i, rows in enumerate(sets)})

    @cached_property
    def perm_word(self):
        """The possibly non-reduced word of the tableau, with each row read right to left."""
        return tuple(letter for _, _, letter in self._crossings)

    _sv_cache: ClassVar[dict[tuple[Permutation, int], set["InversionsTableau"]]] = {}

    def __eq__(self, other):
        return type(self) is type(other) and self._dict == other._dict

    @property
    def is_valid(self):
        """Check the inversion shape, row flags, column strictness and rectangle rule.

        Unshaded boxes have label zero. For ``i < j < k``, the labels of ``(i, k)``
        lie between those of ``(i, j)`` and ``(j, k)``, strictly on the column side.
        Repetitions of the earlier arm after the later arm crosses do not bound the corner.
        """
        rows = defaultdict(set)
        for (i, k), entry in self._dict.items():
            if not 1 <= i < k or not entry:
                return False
            rows[i].add(k)
        for (i, k), entry in self._dict.items():
            # Transitivity forces (i, l) whenever (i, k) and (k, l) are present.
            if not rows[k] <= rows[i]:
                return False
            allowed = _allowed_labels(self._dict, i, k, i)
            if any(row not in allowed for row in _labels(entry)):
                return False
        return True

    @staticmethod
    def set_leq(set1, set2):
        """Check if set1 <= set2, i.e. max(set1) <= min(set2)."""
        if len(set1) == 0:
            return False
        if len(set2) == 0:
            return True
        return max(set1) <= min(set2)

    @staticmethod
    def set_lt(set1, set2):
        """Check if set1 < set2, i.e. max(set1) < min(set2)."""
        if len(set1) == 0:
            return False
        if len(set2) == 0:
            return True
        return max(set1) < min(set2)

    def _snap_min(self):
        """Collapse each root's label set to its minimum element (an ordinary, non-set-valued tableau)."""
        return InversionsTableau({k: min(_labels(v)) for k, v in self._dict.items()})

    def _snap_max(self):
        """Collapse each root's label set to its maximum element (an ordinary, non-set-valued tableau)."""
        return InversionsTableau({k: max(_labels(v)) for k, v in self._dict.items()})

    @classmethod
    def all_set_valued_inversions_tableaux(cls, perm, max_value=None):
        """Enumerate all set-valued inversions tableaux for ``perm``.

        Fill only inversions, column by column from top to bottom, so the two
        arms of each rectangle are known before its corner. No graphs are
        constructed. The optional ``max_value`` bounds every label.
        """
        perm = Permutation(perm)
        max_value = perm.max_descent if max_value is None else index(max_value)
        if max_value < 0:
            raise ValueError(f"max_value must be nonnegative, got {max_value}")

        key = (perm, max_value)
        if key in cls._sv_cache:
            return cls._sv_cache[key].copy()

        ret = set()
        roots = sorted(perm.inversion_set, key=lambda root: (root[1], -root[0]))
        entries = {}

        def fill(pos):
            if pos == len(roots):
                ret.add(cls(entries))
                return
            i, k = roots[pos]
            allowed = _allowed_labels(entries, i, k, max_value)
            for size in range(1, len(allowed) + 1):
                for labels in combinations(allowed, size):
                    entries[i, k] = frozenset(labels)
                    fill(pos + 1)
            entries.pop((i, k), None)

        fill(0)
        cls._sv_cache[key] = ret
        return ret.copy()

    @cached_property
    def perm(self):
        """The permutation recovered from `perm_word` via the 0-Hecke (Demazure) product."""
        return Permutation.hecke_ref_product(*self.perm_word)

    @cached_property
    def compatible_sequence(self):
        """The row of each letter of `perm_word`, in weakly increasing order."""
        return tuple(row for _, row, _ in self._crossings)

    @cached_property
    def is_reduced(self):
        """Whether ``perm_word`` is a reduced word for ``perm``."""
        return self.perm.inv == len(self.perm_word)

    def __hash__(self):
        return hash(tuple(sorted(self._dict.items())))

    @cached_property
    def reduced_word(self):
        """A reduced word for ``perm``, retaining only the first comparison of each pair of pipes."""
        return tuple(letter for root, row, letter in self._crossings if row == min(_labels(self._dict[root])))

    @property
    def is_set_valued(self):
        """Whether any root has more than a single label (a genuinely set-valued tableau)."""
        return any(len(_labels(v)) > 1 for v in self._dict.values())

    def to_rc_graph(self, length=None):
        """Convert a reduced (non-set-valued) tableau to an `RCGraph` via ``RCGraph.from_reduced_compatible``."""
        if self.is_set_valued:
            raise ValueError("Inversions tableau must be reduced to convert to RC graph")
        return RCGraph.from_reduced_compatible(self.perm_word, self.compatible_sequence, length=length)

    def to_wc_graph(self, length=None):
        """Convert to a `WCGraph` with one crossing per label."""
        return WCGraph.from_word_compatible(self.perm_word, self.compatible_sequence, length=length)

    def polyvalue(self, x, y=None, *, beta=None, prop_beta=False):
        """Monomial contribution of this tableau to the (beta-deformed) Grothendieck polynomial:
        ``prod_v x[v] ** |labels at v|``, times a power of ``beta`` accounting for non-reduced excess.
        """
        from schubmult import Gx
        from schubmult.symbolic import S

        if y is not None:
            raise NotImplementedError("This is not implemented yet")
        if beta is None:
            beta = Gx._beta
        result = S.One
        degree = 0
        for v, st in self._reverse_lookup.items():
            result *= x[v] ** len(st)
            degree += len(st)

        return result * beta ** (degree - len(self._dict) if prop_beta else degree)
