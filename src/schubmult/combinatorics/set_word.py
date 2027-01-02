"""Set-valued crystal words: `SetLetter` (a subset-of-``{1..n}`` letter with a
GL_n-type crystal structure) and `SetWord` (a tensor of such letters), with
conversions to/from `WCGraph`.
"""

from operator import index

from .crystal_graph import CrystalGraph, CrystalGraphTensor


class SetLetter(CrystalGraph, frozenset):
    """
    A set of ints with a sqrt(gl_n) crystal structure.

    Labels range from 1 to the ambient rank ``length``. If omitted, the rank
    defaults to the largest label, or zero for an empty set.
    """

    def __new__(cls, iterable, length=None):
        obj = frozenset.__new__(cls, map(index, iterable))
        length = max(obj, default=0) if length is None else index(length)
        if length < 0:
            raise ValueError(f"length must be nonnegative, got {length}")
        weight = [0] * length
        for i in obj:
            if not 1 <= i <= length:
                raise ValueError(f"label {i} is outside the range 1..{length}")
            weight[i - 1] = 1
        obj._length = length
        obj._weight = tuple(weight)
        return obj

    def __init__(self, iterable, length=None):
        pass

    def __repr__(self):
        return f"SetLetter({super().__repr__()})"

    def crystal_length(self):
        """The ambient rank ``n`` (number of crystal indices)."""
        return self._length

    @property
    def crystal_weight(self):
        """Weight vector: multiplicity of each value ``1..n`` in the set."""
        return self._weight

    def raising_operator(self, i):
        """``e_i``: move an element from ``i+1`` to ``i`` if that increases the weight at ``i``, else ``None``."""
        if i >= self._length or i < 1:
            return None
        if i + 1 in self and i not in self:
            return SetLetter(set(self) | {i}, length=self._length)
        if i in self and i + 1 in self:
            return SetLetter(set(self) - {i + 1}, length=self._length)
        return None

    def lowering_operator(self, i):
        """``f_i``: the inverse move to ``raising_operator``, or ``None`` if undefined."""
        if i >= self._length or i < 1:
            return None
        if i in self and i + 1 not in self:
            return SetLetter(set(self) | {i + 1}, length=self._length)
        if i in self and i + 1 in self:
            return SetLetter(set(self) - {i}, length=self._length)
        return None

class SetWord(CrystalGraphTensor):
    """
    A tuple of SetLetters with a sqrt(gl_n) crystal structure.
    """

    def __init__(self, *args):
        super().__init__(*args)

    def __repr__(self):
        return f"SetWord({self.factors.__repr__()})"

    def to_wc_graph(self, rows):
        """Convert to a `WCGraph` with the given number of rows: column ``j`` gets a reflection
        at each row in ``self.factors[j-1]``.
        """
        from .wc_graph import WCGraph
        wc = WCGraph([()]).resize(rows)
        for j in range(1, len(self.factors) + 1):
            for i in self.factors[j - 1]:
                wc = wc.toggle_ref_at(i, j)
        return wc

    @classmethod
    def from_wc_graph(cls, wc):
        """Inverse of ``to_wc_graph``: build a `SetWord` from a `WCGraph`, one `SetLetter` per column."""
        columns = wc.cols
        rows = wc.perm.max_descent
        factors = []
        for j in range(1, columns + 1):
            letter = set()
            for i in range(1, rows + 1):
                if wc.has_element(i, j):
                    letter.add(i)
            factors.append(SetLetter(letter, length=rows))
        return cls(*factors)
